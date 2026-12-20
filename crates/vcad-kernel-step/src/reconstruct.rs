//! Analytic edge reconstruction for STEP export.
//!
//! The topology reaching the writer carries no curve references: a circular
//! intersection edge (cylinder ∩ plane) arrives as a chain of chord edges
//! between tessellation vertices, and a pristine primitive's circular
//! boundary arrives as a single closed edge with one vertex. Emitting those
//! as LINEs pairs exact analytic surfaces with polyline boundaries that
//! deviate from the surfaces by the chord sagitta, so conforming importers
//! (with the spec-conventional 1e-6 uncertainty) fail to sew edge to surface
//! and drop the face.
//!
//! This module reconstructs the analytic edges before writing:
//! - chains of consecutive edges between the same face pair whose interior
//!   vertices have total degree 2 are merged into one LINE (collinear) or one
//!   CIRCLE arc (concyclic, verified against every chain vertex);
//! - closed chains (full circles) without a cut-wall seam are split into two arcs, since
//!   many importers reject a closed edge with a single vertex;
//! - a single closed edge bounding a plane and a cylinder/cone (the pristine
//!   primitive case) is rebuilt as a circle from the adjacent surfaces and
//!   split at a synthesized antipodal vertex.
//!
//! Transverse cylinder rings use bounded spline spans. An unverifiable
//! trim in that family is an export error rather than a LINE fallback.

mod transverse;

use crate::error::StepError;
use std::collections::HashMap;

use vcad_kernel_geom::{ConeSurface, CylinderSurface, Plane, SurfaceKind};
use vcad_kernel_math::{Dir3, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{EdgeId, HalfEdgeId, Orientation, VertexId};

/// Endpoint of a reconstructed segment: an existing topology vertex, or an
/// index into [`ChainPlan::synth_points`] for a vertex synthesized to split a
/// closed circle into two arcs.
#[derive(Debug, Clone, Copy)]
pub(crate) enum SegEnd {
    /// An existing topology vertex.
    Topo(VertexId),
    /// Index into the owning chain's `synth_points`.
    Synth(usize),
}

/// One STEP edge replacing a run of topology edges.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Segment {
    /// Start endpoint (in chain-forward direction).
    pub start: SegEnd,
    /// End endpoint.
    pub end: SegEnd,
}

/// The analytic curve a chain was verified to lie on.
#[derive(Debug, Clone)]
pub(crate) enum ChainGeom {
    /// The imported B-spline and whether the chain follows increasing parameter.
    Spline(Box<vcad_kernel_nurbs::NurbsCurve>, bool),
    /// All chain vertices are collinear; the chain becomes one LINE edge.
    Line,
    /// All chain vertices lie on this circle. Chain-forward traversal is
    /// counterclockwise about `normal`.
    Arc {
        /// Circle center.
        center: Point3,
        /// Circle radius.
        radius: f64,
        /// Circle plane normal; chain-forward is CCW about it.
        normal: Dir3,
    },
}

/// A verified run of topology edges to be replaced by analytic segments.
#[derive(Debug)]
pub(crate) struct ChainPlan {
    /// Member edges (unordered; used for run-length accounting).
    pub edges: Vec<EdgeId>,
    /// Ordered vertices along the chain. Open: `edges.len() + 1` entries.
    /// Closed: `edges.len()` entries with an implicit wrap to the first.
    pub vertices: Vec<VertexId>,
    /// Whether the chain closes on itself (a full circle).
    pub closed: bool,
    /// Verified analytic geometry.
    pub geom: ChainGeom,
    /// Replacement segments in chain-forward order.
    pub segments: Vec<Segment>,
    /// Points for synthesized split vertices referenced by `SegEnd::Synth`.
    pub synth_points: Vec<Point3>,
}

/// The full merge plan for one solid.
#[derive(Debug, Default)]
pub(crate) struct EdgeMergePlan {
    /// Verified chains.
    pub chains: Vec<ChainPlan>,
    /// Maps every member edge to its chain index.
    pub edge_chain: HashMap<EdgeId, usize>,
}

/// Absolute + relative tolerance for on-curve verification.
pub(crate) fn fit_tol(scale: f64) -> f64 {
    1e-6 * (1.0 + scale.abs())
}

/// Recover the axial plane/cone hyperbola before a nearly straight
/// stretch can be mistaken for a line or a large-radius circle.
fn axial_hyperbola(
    solid: &BRepSolid,
    pair: (vcad_kernel_topo::FaceId, vcad_kernel_topo::FaceId),
    points: &[Point3],
) -> Option<ChainGeom> {
    use vcad_kernel_nurbs::{NurbsCurve, WeightedPoint};
    let surface = |id: vcad_kernel_topo::FaceId| {
        solid.geometry.surfaces[solid.topology.faces[id].surface_index].as_ref()
    };
    let (a, b) = (surface(pair.0), surface(pair.1));
    let (a, b) = if a.surface_type() == SurfaceKind::Plane { (a, b) } else { (b, a) };
    let plane = a.as_any().downcast_ref::<Plane>()?;
    let cone = b.as_any().downcast_ref::<ConeSurface>()?;
    let n = *plane.normal_dir.as_ref();
    let axis = *cone.axis.as_ref();
    let d = (plane.origin - cone.apex).dot(n);
    if d.abs() < 1e-8 || n.dot(axis).abs() > 16. * f64::EPSILON {
        return None;
    }
    let center = cone.apex + n * d;
    let side = axis.cross(n);
    let major = d.abs() / cone.half_angle.tan();
    let delta = |u: f64| axis * (major * u.cosh()) + side * (d.abs() * u.sinh());
    let parameter = |p: Point3| ((p - center).dot(side) / d.abs()).asinh();
    let (first, last) = (*points.first()?, *points.last()?);
    let (start, end) = (parameter(first), parameter(last));
    if (end - start).abs() < 1e-12 {
        return None;
    }
    let mut prev = start;
    for (i, &p) in points.iter().enumerate() {
        let u = parameter(p);
        let error = ((p - center) - delta(u)).norm();
        if !error.is_finite() || error > 1e-7 || (i > 0 && (u - prev) * (end - start) <= 0.) {
            return None;
        }
        prev = u;
    }
    // The two end tangents meet at the middle control point. The
    // rational weight recovers the entire branch between these ends.
    let weight = ((end - start) * 0.5).cosh();
    let pole = center + delta((start + end) * 0.5) / weight;
    let curve = NurbsCurve::new(
        vec![
            WeightedPoint::unweighted(first),
            WeightedPoint::new(pole, weight),
            WeightedPoint::unweighted(last),
        ],
        vec![0., 0., 0., 1., 1., 1.],
        2,
    );
    Some(ChainGeom::Spline(Box::new(curve), true))
}

#[cfg(test)]
mod axial_tests {
    use super::*;

    #[test]
    fn axial_cut_recovers_exact_rational_quadratic_in_both_directions() {
        let mut solid = vcad_kernel_primitives::make_cube(1., 1., 1.);
        let mut faces = solid.topology.faces.keys();
        let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
        let plane = Plane::new(Point3::new(0., 5., 0.), Vec3::x(), Vec3::z());
        let cone = ConeSurface::new(0.25_f64.atan());
        solid.geometry.surfaces[solid.topology.faces[a].surface_index] = Box::new(plane);
        solid.geometry.surfaces[solid.topology.faces[b].surface_index] = Box::new(cone);
        let p = |t: f64| Point3::new(5. * t.sinh(), 5., 20. * t.cosh());
        for (lo, hi) in [(-2., 1.3), (2.4, 2.25)] {
            let points = [p(lo), p(0.5 * (lo + hi)), p(hi)];
            for pair in [(a, b), (b, a)] {
                let Some(ChainGeom::Spline(curve, true)) = axial_hyperbola(&solid, pair, &points)
                else {
                    panic!("axial section was not reconstructed");
                };
                assert!((curve.eval(0.) - points[0]).norm() < 1e-10);
                assert!((curve.eval(1.) - points[2]).norm() < 1e-10);
                for i in 0..=100 {
                    let q = curve.eval(i as f64 / 100.);
                    assert!((q.y - 5.).abs() < 1e-10);
                    assert!((q.x.hypot(q.y) - 0.25 * q.z).abs() < 1e-10);
                }
                let mut off = points;
                off[1].y += 1e-4;
                assert!(axial_hyperbola(&solid, pair, &off).is_none());
                off = points;
                off.swap(1, 2);
                assert!(axial_hyperbola(&solid, pair, &off).is_none());
            }
        }
    }
}

// Two cuts in different axial bands leave a circular interface. A
// subsequent Boolean invalidates their motion metadata, but preserves
// the two copies of the same stock chart. At a junction even a single
// short interval must be an arc: its chord lies inside both cylinders.
fn divider_arc(
    solid: &BRepSolid,
    pair: (vcad_kernel_topo::FaceId, vcad_kernel_topo::FaceId),
    p: Point3,
    q: Point3,
) -> Option<ChainGeom> {
    let index = |id| solid.topology.faces[id].surface_index;
    let (a, b) = (index(pair.0), index(pair.1));
    if a == b {
        return None;
    }
    let cylinder = |i: usize| solid.geometry.surfaces[i].as_any().downcast_ref::<CylinderSurface>();
    let (stock, other) = (cylinder(a)?, cylinder(b)?);
    if stock.center != other.center || stock.axis != other.axis || stock.radius != other.radius
        || stock.ref_dir != other.ref_dir
    {
        return None;
    }
    let z = *stock.axis.as_ref();
    let center = stock.center + z * (p - stock.center).dot(z);
    let (u, v) = (p - center, q - center);
    if (q - p).dot(z).abs() > 1e-8 || (u.norm() - stock.radius).abs() > 1e-8
        || (v.norm() - stock.radius).abs() > 1e-8 || u.dot(v) <= 0.
    {
        return None;
    }
    let turn = z.dot(u.cross(v));
    if turn == 0. {
        return None;
    }
    Some(ChainGeom::Arc {
        center,
        radius: stock.radius,
        normal: Dir3::new_normalize(z * turn.signum()),
    })
}

/// Build the edge merge plan for a solid.
pub(crate) fn plan_edge_merges(solid: &BRepSolid) -> Result<EdgeMergePlan, StepError> {
    let topo = &solid.topology;

    // Per-edge endpoints and adjacent-face pair (sorted so (a,b) == (b,a)).
    struct EdgeInfo {
        v0: VertexId,
        v1: VertexId,
        faces: Option<(vcad_kernel_topo::FaceId, vcad_kernel_topo::FaceId)>,
    }
    // The first visited edge fixes chain order and traversal in the file.
    let mut info = std::collections::BTreeMap::<EdgeId, EdgeInfo>::new();
    for (eid, edge) in &topo.edges {
        let he = edge.half_edge;
        let v0 = topo.half_edges[he].origin;
        // half_edge_dest panics on a half-edge without `next`; guard.
        if topo.half_edges[he].next.is_none() {
            continue;
        }
        let v1 = topo.half_edge_dest(he);
        let faces = match topo.edge_faces(eid) {
            (Some(a), Some(b)) => {
                let (a, b) = if a <= b { (a, b) } else { (b, a) };
                Some((a, b))
            }
            _ => None,
        };
        info.insert(eid, EdgeInfo { v0, v1, faces });
    }

    // Global vertex degree: edges plus orphan half-edges (edge == None). A
    // vertex is only merged through when nothing else in the model needs a
    // break there.
    let mut vertex_edges: HashMap<VertexId, Vec<EdgeId>> = HashMap::new();
    let mut orphan_touch: HashMap<VertexId, usize> = HashMap::new();
    for (eid, ei) in &info {
        if ei.v0 != ei.v1 {
            vertex_edges.entry(ei.v0).or_default().push(*eid);
            vertex_edges.entry(ei.v1).or_default().push(*eid);
        }
    }
    for (he_id, he) in &topo.half_edges {
        if he.edge.is_none() {
            *orphan_touch.entry(he.origin).or_default() += 1;
            if topo.half_edges[he_id].next.is_some() {
                *orphan_touch.entry(topo.half_edge_dest(he_id)).or_default() += 1;
            }
        }
    }

    // A vertex we may merge through: exactly two incident edges, no orphan
    // half-edges, and both edges bound the same (fully paired) face pair.
    let merge_through = |v: VertexId| -> Option<(EdgeId, EdgeId)> {
        if orphan_touch.contains_key(&v) {
            return None;
        }
        let es = vertex_edges.get(&v)?;
        if es.len() != 2 {
            return None;
        }
        let (a, b) = (es[0], es[1]);
        let fa = info.get(&a)?.faces?;
        let fb = info.get(&b)?.faces?;
        (fa == fb).then_some((a, b))
    };

    // Walk maximal chains through merge-through vertices.
    let mut plan = EdgeMergePlan::default();
    let mut visited: HashMap<EdgeId, bool> = HashMap::new();
    for curve in &solid.geometry.curves_3d {
        let Some(trace) = (curve.as_ref() as &dyn std::any::Any)
            .downcast_ref::<crate::spline_trace::SplineTrace>()
        else {
            continue;
        };
        use crate::spline_trace::StepTrace;
        let Some(chain) = trace.plan(topo) else {
            continue;
        };
        if chain.edges.iter().any(|e| visited.contains_key(e))
            || chain
                .vertices
                .iter()
                .skip(1)
                .take(chain.edges.len() - 1)
                .any(|v| merge_through(*v).is_none())
        {
            continue;
        }
        for &e in &chain.edges {
            visited.insert(e, true);
            plan.edge_chain.insert(e, plan.chains.len());
        }
        plan.chains.push(chain);
    }
    let mut raw_chains: Vec<(Vec<EdgeId>, Vec<VertexId>, bool)> = Vec::new();
    for (eid, ei) in &info {
        if visited.contains_key(eid) || ei.v0 == ei.v1 || ei.faces.is_none() {
            continue;
        }
        // Only start from an edge that can merge with a neighbor at all.
        if merge_through(ei.v0).is_none() && merge_through(ei.v1).is_none() {
            continue;
        }
        let mut chain_edges = vec![*eid];
        let mut chain_verts = vec![ei.v0, ei.v1];
        visited.insert(*eid, true);

        // Extend forward from the tail, then backward from the head.
        loop {
            let tail = *chain_verts.last().unwrap();
            if tail == chain_verts[0] {
                break; // closed
            }
            let Some((a, b)) = merge_through(tail) else {
                break;
            };
            let cur = *chain_edges.last().unwrap();
            let next = if a == cur { b } else { a };
            if visited.contains_key(&next) {
                break;
            }
            let ni = &info[&next];
            let nv = if ni.v0 == tail { ni.v1 } else { ni.v0 };
            visited.insert(next, true);
            chain_edges.push(next);
            chain_verts.push(nv);
        }
        let closed = chain_verts.len() > 2 && chain_verts[0] == *chain_verts.last().unwrap();
        if !closed {
            loop {
                let head = chain_verts[0];
                let Some((a, b)) = merge_through(head) else {
                    break;
                };
                let cur = chain_edges[0];
                let next = if a == cur { b } else { a };
                if visited.contains_key(&next) {
                    break;
                }
                let ni = &info[&next];
                let nv = if ni.v0 == head { ni.v1 } else { ni.v0 };
                visited.insert(next, true);
                chain_edges.insert(0, next);
                chain_verts.insert(0, nv);
            }
        }
        let closed = chain_verts.len() > 2 && chain_verts[0] == *chain_verts.last().unwrap();
        if closed {
            chain_verts.pop(); // implicit wrap
        }
        if chain_edges.len() >= 2 {
            raw_chains.push((chain_edges, chain_verts, closed));
        }
    }

    for (edges, vertices, closed) in raw_chains {
        let points: Vec<Point3> = vertices.iter().map(|v| topo.vertices[*v].point).collect();
        let Some(pair) = info[&edges[0]].faces else { continue };
        let geom = if let Some(ring) = transverse::intersection(solid, pair) {
            if closed {
                // Keep the individual edges of a full ring, including any seam.
                continue;
            }
            Some(ChainGeom::Spline(Box::new(ring.curve(&points)?), true))
        } else {
            (!closed)
                .then(|| axial_hyperbola(solid, pair, &points))
                .flatten()
                .or_else(|| classify_chain(&points, closed))
        };
        let Some(geom) = geom else { continue };
        // At a through-hole seam, the paired cap and wall must share
        // the same closed edge based at the seam endpoint. The chain
        // walk stops there because the axial edge raises its degree to
        // three. Keep the same convention as for twinless bore rims.
        let cut_seam = || {
            let Some((a, b)) = info[&edges[0]].faces else {
                return false;
            };
            vertex_edges[&vertices[0]].iter().any(|edge| {
                let Some((wall, other)) = info[edge].faces else {
                    return false;
                };
                let face = &topo.faces[wall];
                wall == other
                    && (wall == a || wall == b)
                    && a != b
                    && face.orientation == Orientation::Reversed
                    && solid.geometry.surfaces[face.surface_index].surface_type()
                        == SurfaceKind::Cylinder
            })
        };
        let segments = match (&geom, closed) {
            (ChainGeom::Arc { .. }, true) if cut_seam() => vec![Segment {
                start: SegEnd::Topo(vertices[0]),
                end: SegEnd::Topo(vertices[0]),
            }],
            (_, false) => vec![Segment {
                start: SegEnd::Topo(vertices[0]),
                end: SegEnd::Topo(*vertices.last().unwrap()),
            }],
            (ChainGeom::Arc { .. }, true) => {
                let mid = vertices.len() / 2;
                vec![
                    Segment {
                        start: SegEnd::Topo(vertices[0]),
                        end: SegEnd::Topo(vertices[mid]),
                    },
                    Segment {
                        start: SegEnd::Topo(vertices[mid]),
                        end: SegEnd::Topo(vertices[0]),
                    },
                ]
            }
            (ChainGeom::Line | ChainGeom::Spline(..), true) => continue, // impossible; be safe
        };
        let idx = plan.chains.len();
        for e in &edges {
            plan.edge_chain.insert(*e, idx);
        }
        plan.chains.push(ChainPlan {
            edges,
            vertices,
            closed,
            geom,
            segments,
            synth_points: Vec::new(),
        });
    }

    // Pristine-primitive case: a single closed edge (start == end) bounding a
    // plane and a cylinder/cone. Rebuild the circle from the surfaces.
    for (eid, ei) in &info {
        if ei.v0 != ei.v1 || plan.edge_chain.contains_key(eid) {
            continue;
        }
        let Some(chain) = single_closed_circle(solid, *eid, ei.v0) else {
            continue;
        };
        let idx = plan.chains.len();
        plan.edge_chain.insert(*eid, idx);
        plan.chains.push(chain);
    }

    validate_loop_consecutiveness(solid, &mut plan);
    // Junctions can isolate a single span or prevent a loop merge. It
    // still needs the same support check and shared curve as a long run.
    let mut ring_vertices = std::collections::HashSet::new();
    for ei in info.values() {
        if ei.faces.and_then(|pair| transverse::intersection(solid, pair)).is_some() {
            ring_vertices.extend([ei.v0, ei.v1]);
        }
    }
    if ring_vertices.is_empty() {
        return Ok(plan);
    }
    for (&edge, ei) in &info {
        if plan.edge_chain.contains_key(&edge) {
            continue;
        }
        let Some(pair) = ei.faces else { continue };
        let (p, q) = (topo.vertices[ei.v0].point, topo.vertices[ei.v1].point);
        let geom = if let Some(arc) = divider_arc(solid, pair, p, q) {
            arc
        } else if let Some(ring) = transverse::intersection(solid, pair) {
            ChainGeom::Spline(Box::new(ring.curve(&[p, q])?), true)
        } else if ring_vertices.contains(&ei.v0) || ring_vertices.contains(&ei.v1) {
            let Some(curve) = transverse::partition(solid, pair, p, q)? else { continue };
            ChainGeom::Spline(Box::new(curve), true)
        } else {
            continue;
        };
        plan.edge_chain.insert(edge, plan.chains.len());
        plan.chains.push(ChainPlan {
            edges: vec![edge],
            vertices: vec![ei.v0, ei.v1],
            closed: false,
            geom,
            segments: vec![Segment { start: SegEnd::Topo(ei.v0), end: SegEnd::Topo(ei.v1) }],
            synth_points: Vec::new(),
        });
    }
    Ok(plan)
}

/// Verify a candidate chain's points against a line or circle.
///
/// Also used for orphan half-edge runs (boolean sewing leaves the chord
/// chains of curved intersections as orphan half-edges with no twins). The
/// classification depends only on the point sequence, never on which side of
/// the boundary is being walked, so the two loops sharing a boundary always
/// reconstruct identically — a requirement for importers to sew them.
pub(crate) fn classify_chain(points: &[Point3], closed: bool) -> Option<ChainGeom> {
    let n = points.len();
    if n < 3 {
        return None; // only a 2-edge closed chain lands here; nothing to fit
    }

    if !closed {
        // Collinear?
        let p0 = points[0];
        let pk = points[n - 1];
        let d = pk - p0;
        let len = d.norm();
        if len > 1e-9 {
            let dir = d / len;
            let tol = fit_tol(len);
            let collinear = points.iter().all(|p| {
                let w = *p - p0;
                (w - dir * w.dot(dir)).norm() < tol
            });
            if collinear {
                return Some(ChainGeom::Line);
            }
        }
    }

    // Any 3 points are concyclic and 4-6 exactly-concyclic points can be a
    // genuine regular polygon; demand enough samples that "these all lie on
    // one circle to 1e-6" is real evidence of a tessellated circle.
    let min_pts = if closed { 6 } else { 5 };
    if n < min_pts {
        return None;
    }
    circle_fit(points, closed)
}

/// Canonical split indices for a closed circular run: the lexicographically
/// smallest point and the point farthest from it. Both loops sharing the
/// boundary walk the same vertices (in opposite orders), so this yields the
/// same two split vertices on both sides regardless of traversal direction.
pub(crate) fn canonical_split(points: &[Point3]) -> (usize, usize) {
    let lex = |p: &Point3, q: &Point3| {
        p.x.partial_cmp(&q.x)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(p.y.partial_cmp(&q.y).unwrap_or(std::cmp::Ordering::Equal))
            .then(p.z.partial_cmp(&q.z).unwrap_or(std::cmp::Ordering::Equal))
    };
    let mut a = 0;
    for i in 1..points.len() {
        if lex(&points[i], &points[a]) == std::cmp::Ordering::Less {
            a = i;
        }
    }
    let mut b = if a == 0 { 1 } else { 0 };
    let mut best = (points[b] - points[a]).norm_squared();
    for (i, p) in points.iter().enumerate() {
        if i == a {
            continue;
        }
        let d = (*p - points[a]).norm_squared();
        if d > best + 1e-18
            || ((d - best).abs() <= 1e-18 && lex(p, &points[b]) == std::cmp::Ordering::Less)
        {
            best = d;
            b = i;
        }
    }
    (a, b)
}

/// Fit a circle through the points and verify every point lies on it, with
/// monotone CCW traversal. Returns the chain-forward-oriented circle.
fn circle_fit(points: &[Point3], closed: bool) -> Option<ChainGeom> {
    let n = points.len();
    if n < 3 {
        return None;
    }
    // Three well-spread sample points.
    let (i0, i1, i2) = (0, n / 3, (2 * n) / 3);
    if i0 == i1 || i1 == i2 {
        return None;
    }
    let (a, b, c) = (points[i0], points[i1], points[i2]);
    let u = b - a;
    let v = c - a;
    let w = u.cross(v);
    let w2 = w.norm_squared();
    if w2 < 1e-18 {
        return None;
    }
    // Circumcenter of the triangle (a, b, c).
    let center = a + (v.cross(w) * u.norm_squared() + w.cross(u) * v.norm_squared()) / (2.0 * w2);
    let radius = (a - center).norm();
    if radius < 1e-9 {
        return None;
    }
    let mut normal = w / w2.sqrt();
    let tol = fit_tol(radius);

    // Every point on the circle: coplanar and equidistant.
    for p in points {
        let r = *p - center;
        if (r.norm() - radius).abs() > tol || r.dot(normal).abs() > tol {
            return None;
        }
    }

    // Orient the normal so chain order is CCW, then require monotone angles
    // (guards against zigzag point sets that happen to be concyclic).
    let mut signed = Vec3::zeros();
    let last = if closed { n } else { n - 1 };
    for i in 0..last {
        let p = points[i] - center;
        let q = points[(i + 1) % n] - center;
        signed += p.cross(q);
    }
    if signed.dot(normal) < 0.0 {
        normal = -normal;
    }
    let x_dir = (points[0] - center) / radius;
    let y_dir = normal.cross(x_dir);
    let mut prev = 0.0_f64;
    let mut total = 0.0_f64;
    for i in 1..=last {
        let p = points[i % n] - center;
        let mut ang = p.dot(y_dir).atan2(p.dot(x_dir));
        if i == n {
            ang = 2.0 * std::f64::consts::PI; // wrap of a closed chain
        } else if ang <= 0.0 {
            ang += 2.0 * std::f64::consts::PI;
        }
        if ang <= prev + 1e-12 {
            return None;
        }
        total = ang;
        prev = ang;
    }
    if closed && (total - 2.0 * std::f64::consts::PI).abs() > 1e-6 {
        return None;
    }

    Some(ChainGeom::Arc {
        center,
        radius,
        normal: Dir3::new_normalize(normal),
    })
}

/// Rebuild a single closed edge (one vertex, start == end) bounding a plane
/// and a cylinder or cone as a full circle split at a synthesized antipode.
fn single_closed_circle(solid: &BRepSolid, eid: EdgeId, v: VertexId) -> Option<ChainPlan> {
    let topo = &solid.topology;
    let geom = &solid.geometry;

    let he1 = topo.edges[eid].half_edge;
    let he2 = topo.half_edges[he1].twin?;
    let face_of = |he: HalfEdgeId| topo.half_edges[he].loop_id.and_then(|l| topo.loops[l].face);
    let f1 = face_of(he1)?;
    let f2 = face_of(he2)?;

    let surf = |f: vcad_kernel_topo::FaceId| &geom.surfaces[topo.faces[f].surface_index];
    // Identify which side is the plane and which is the curved surface.
    let (planar_he, planar_face, curved_face) =
        match (surf(f1).surface_type(), surf(f2).surface_type()) {
            (SurfaceKind::Plane, SurfaceKind::Cylinder | SurfaceKind::Cone) => (he1, f1, f2),
            (SurfaceKind::Cylinder | SurfaceKind::Cone, SurfaceKind::Plane) => (he2, f2, f1),
            _ => return None,
        };
    let plane = surf(planar_face).as_any().downcast_ref::<Plane>()?;
    let p = topo.vertices[v].point;

    // Circle from the curved surface's axis and the vertex point.
    let (axis, center, radius) = match surf(curved_face).surface_type() {
        SurfaceKind::Cylinder => {
            let cyl = surf(curved_face)
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            let axis = *cyl.axis.as_ref();
            let center = cyl.center + axis * (p - cyl.center).dot(axis);
            let radius = (p - center).norm();
            if (radius - cyl.radius).abs() > fit_tol(cyl.radius) {
                return None;
            }
            (axis, center, radius)
        }
        SurfaceKind::Cone => {
            let cone = surf(curved_face).as_any().downcast_ref::<ConeSurface>()?;
            let axis = *cone.axis.as_ref();
            let h = (p - cone.apex).dot(axis);
            let center = cone.apex + axis * h;
            let radius = (p - center).norm();
            let expected = h.abs() * cone.half_angle.tan();
            if (radius - expected).abs() > fit_tol(radius) {
                return None;
            }
            (axis, center, radius)
        }
        _ => return None,
    };
    if radius < 1e-9 {
        return None;
    }
    // The plane must be perpendicular to the axis (else the intersection is
    // an ellipse, not this circle).
    if plane.normal_dir.as_ref().dot(axis).abs() < 1.0 - 1e-9 {
        return None;
    }

    // Orientation. The planar face's loop winds CCW about the face's outward
    // normal when it is the outer bound, CW when it is an inner bound (hole).
    // Derive the canonical half-edge's direction from that convention, since
    // the topology itself carries no curve direction.
    let planar_loop = topo.half_edges[planar_he].loop_id?;
    let face = &topo.faces[planar_face];
    let sign = if face.orientation == Orientation::Forward {
        1.0
    } else {
        -1.0
    };
    let n_out = *plane.normal_dir.as_ref() * sign;
    let planar_dir = if face.outer_loop == planar_loop {
        n_out
    } else {
        -n_out
    };
    // Chain-forward is the canonical half-edge's direction.
    let canonical_normal = if planar_he == topo.edges[eid].half_edge {
        planar_dir
    } else {
        -planar_dir
    };
    // Snap to the exact axis direction.
    let normal = axis * canonical_normal.dot(axis).signum();

    let antipode = center + (center - p);
    Some(ChainPlan {
        edges: vec![eid],
        vertices: vec![v],
        closed: true,
        geom: ChainGeom::Arc {
            center,
            radius,
            normal: Dir3::new_normalize(normal),
        },
        segments: vec![
            Segment {
                start: SegEnd::Topo(v),
                end: SegEnd::Synth(0),
            },
            Segment {
                start: SegEnd::Synth(0),
                end: SegEnd::Topo(v),
            },
        ],
        synth_points: vec![antipode],
    })
}

/// Drop any chain whose edges do not appear as a consecutive (cyclic) run
/// covering the whole chain in every loop that touches it. The writer replaces
/// runs wholesale, so a fragmented appearance would corrupt that loop.
fn validate_loop_consecutiveness(solid: &BRepSolid, plan: &mut EdgeMergePlan) {
    let topo = &solid.topology;
    let mut dead: Vec<bool> = vec![false; plan.chains.len()];

    for (loop_id, _) in &topo.loops {
        let membership: Vec<Option<usize>> = topo
            .loop_half_edges(loop_id)
            .map(|he| {
                topo.half_edges[he]
                    .edge
                    .and_then(|e| plan.edge_chain.get(&e).copied())
            })
            .collect();
        let n = membership.len();
        let mut counts: HashMap<usize, (usize, usize)> = HashMap::new(); // idx -> (count, blocks)
        for i in 0..n {
            if let Some(ci) = membership[i] {
                let entry = counts.entry(ci).or_default();
                entry.0 += 1;
                let prev = membership[(i + n - 1) % n];
                if prev != Some(ci) {
                    entry.1 += 1;
                }
            }
        }
        for (ci, (count, blocks)) in counts {
            // A periodic face can use both sides of one seam. A retained
            // spline verifies the entire forward run and its reversed
            // twins, so two separate blocks must each be a full run.
            let chain = &plan.chains[ci];
            if matches!(chain.geom, ChainGeom::Spline(..))
                && !chain.closed
                && blocks == 2
                && count == 2 * chain.edges.len()
            {
                continue;
            }
            // blocks == 0 can only happen when EVERY half-edge in the loop
            // belongs to this chain (any non-member creates a transition), so
            // it is exactly the whole-loop case. The count guard applies in
            // both arms on purpose: a whole-loop occurrence with
            // count != edges.len() is a loop traversing chain edges more than
            // once (e.g. both half-edges of an edge in one slit-shaped loop),
            // which write_loops' run consumption cannot represent — the chain
            // must be dropped there, not kept.
            let whole_loop = count == n && blocks == 0; // loop is entirely this chain
            if !(whole_loop || blocks == 1) || count != plan.chains[ci].edges.len() {
                dead[ci] = true;
            }
        }
    }

    if dead.iter().any(|d| *d) {
        let mut remap: Vec<Option<usize>> = Vec::with_capacity(plan.chains.len());
        let mut kept = Vec::new();
        for (i, chain) in plan.chains.drain(..).enumerate() {
            if dead[i] {
                remap.push(None);
            } else {
                remap.push(Some(kept.len()));
                kept.push(chain);
            }
        }
        plan.chains = kept;
        plan.edge_chain = plan
            .edge_chain
            .iter()
            .filter_map(|(e, ci)| remap[*ci].map(|ni| (*e, ni)))
            .collect();
    }
}
