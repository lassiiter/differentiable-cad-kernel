//! Rectangular and circular through cuts in a polynomial height field.
//!
//! When the stock and tool share a rectangular frame and the roof has
//! affine planar coordinates, each wall cuts a constant-u or constant-v
//! curve. Contract just the fixed direction of the control net. Retain
//! the other direction's knots and the directed interval on the result.
mod bore;

use crate::BooleanOp;
use solidgrad_geom::Plane;
use solidgrad_math::{Point3, Vec3};
use solidgrad_nurbs::{BSplineCurve, BSplineSurface, NurbsCurve, SplineTrace, WeightedPoint};
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{FaceId, HalfEdgeId, Orientation, Topology, VertexId};

const EPS: f64 = 1e-8;
const CLEAR: f64 = 1e-5;
const N: usize = 48;

struct Frame {
    origin: Point3,
    axes: [Vec3; 3],
}

struct Block {
    low: [f64; 3],
    high: [f64; 3],
    bottom: FaceId,
}

/// Validate all six planar supports and all eight corners in a supplied frame.
pub(super) fn block_bounds(
    s: &BRepSolid,
    origin: Point3,
    axes: [Vec3; 3],
) -> Option<([f64; 3], [f64; 3])> {
    let b = Frame { origin, axes }.block(s, None)?;
    Some((b.low, b.high))
}

impl Frame {
    fn local(&self, p: Point3) -> [f64; 3] {
        self.axes.map(|a| (p - self.origin).dot(a))
    }

    fn axis_scale(&self, p: Point3, j: usize) -> f64 {
        let a = self.axes[j];
        a.x.abs() * p.x.abs().max(self.origin.x.abs())
            + a.y.abs() * p.y.abs().max(self.origin.y.abs())
            + a.z.abs() * p.z.abs().max(self.origin.z.abs())
    }

    // Check both geometry and topology. A matching bounding box by
    // itself says little about trimmed walls, islands or bevels.
    fn block(&self, s: &BRepSolid, roof: Option<FaceId>) -> Option<Block> {
        let t = &s.topology;
        let pierced = roof.is_some() && roof == t.trimmed_patch;
        let circular = pierced && t.trim_stations.is_empty();
        if t.shells.len() != 1 || t.solids.len() != 1 {
            return None;
        }
        let openings = roof.map_or(0, |id| t.faces[id].inner_loops.len());
        if circular {
            // Both circular rims use the same quarter-arc stations.
            // One extra edge is the generator closing the wall.
            if openings == 0
                || t.faces.len() != 6 + openings
                || t.vertices.len() != 8 + openings * 2 * bore::RIM
                || t.edges.len() != 12 + openings * (1 + 2 * bore::RIM)
            {
                return None;
            }
        } else if pierced {
            // Only the existing rectangular through-cut construction
            // supplies this marker and the complete station table.
            if t.faces.len() != 10
                || t.vertices.len() != 8 + 4 * N + 4
                || t.edges.len() != 12 + 4 * N + 8
                || t.trim_stations.len() != 4 * (N - 1)
            {
                return None;
            }
        } else if t.faces.len() != 6
            || t.vertices.len() != 8
            || t.edges.len() != 12
            || s.geometry
                .curves_3d
                .iter()
                .any(|c| c.curve_type() != solidgrad_geom::CurveKind::Line)
        {
            return None;
        }
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        // Interior control heights can exceed the outer wall height.
        // Bound the original box using only its six outer loops.
        let exterior = |f: &solidgrad_topo::Face| !pierced || t.loop_len(f.outer_loop) == 4;
        let mut include = |point| {
            let p = self.local(point);
            for j in 0..3 {
                low[j] = low[j].min(p[j]);
                high[j] = high[j].max(p[j]);
            }
        };
        if pierced {
            for f in t.faces.values().filter(|f| exterior(f)) {
                for id in t.loop_vertices(f.outer_loop) {
                    include(t.vertices[id].point);
                }
            }
        } else {
            for v in t.vertices.values() {
                include(v.point);
            }
        }
        if (0..3).any(|j| high[j] - low[j] <= CLEAR) {
            return None;
        }
        let mut seen = 0u8;
        let mut bottom = None;
        for (id, f) in &t.faces {
            if !exterior(f) {
                let count = if circular { 2 * bore::RIM + 2 } else { N + 3 };
                if !f.inner_loops.is_empty() || t.loop_len(f.outer_loop) != count {
                    return None;
                }
                continue;
            }
            let vs = t.loop_vertices(f.outer_loop);
            if vs.len() != 4 {
                return None;
            }
            let mut corners = 0u8;
            for v in vs {
                let pt = t.vertices[v].point;
                let p = self.local(pt);
                let mut index = 0;
                for j in 0..3 {
                    let tol = EPS
                        + (8. * f64::EPSILON * self.axis_scale(pt, j))
                            .min(0.25 * (high[j] - low[j]));
                    if (p[j] - high[j]).abs() < tol {
                        index |= 1 << j;
                    } else if (p[j] - low[j]).abs() >= tol || !p[j].is_finite() {
                        return None;
                    }
                }
                corners |= 1 << index;
            }
            // Masks of the four corners on each of the six sides.
            let side = [0x55, 0xaa, 0x33, 0xcc, 0x0f, 0xf0]
                .iter()
                .position(|&m| m == corners)?;
            let expected = if circular && side >= 4 {
                openings
            } else {
                usize::from(pierced && side >= 4)
            };
            if f.inner_loops.len() != expected {
                return None;
            }
            if seen & (1 << side) != 0 {
                return None;
            }
            seen |= 1 << side;
            if side == 4 {
                bottom = Some(id);
            }
            if Some(id) == roof {
                if side != 5 {
                    return None;
                }
            } else {
                let plane = s.geometry.surfaces[f.surface_index]
                    .as_any()
                    .downcast_ref::<Plane>()?;
                let a = side / 2;
                let (sign, value) = if side % 2 == 0 {
                    (-1., low[a])
                } else {
                    (1., high[a])
                };
                let flip = if f.orientation == Orientation::Forward {
                    1.
                } else {
                    -1.
                };
                let plane_tol = EPS
                    + (8. * f64::EPSILON * self.axis_scale(plane.origin, a))
                        .min(0.25 * (high[a] - low[a]));
                if (*plane.normal_dir.as_ref() * flip - self.axes[a] * sign).norm() > EPS
                    || (self.local(plane.origin)[a] - value).abs() > plane_tol
                {
                    return None;
                }
            }
        }
        if seen != 0x3f {
            return None;
        }
        Some(Block {
            low,
            high,
            bottom: bottom?,
        })
    }

    fn separated(
        &self,
        stock: &BRepSolid,
        roof: FaceId,
        host: &Block,
        low: [f64; 3],
        high: [f64; 3],
        cylinder: Option<&bore::Bore>,
    ) -> Option<()> {
        let t = &stock.topology;
        if t.trim_stations.is_empty() {
            let bases = &t.faces[host.bottom].inner_loops;
            let rims = &t.faces[roof].inner_loops;
            if bases.len() != rims.len() || (rims.len() > 1 && cylinder.is_none()) {
                return None;
            }
            let mut walls = Vec::new();
            for (&base, &rim) in bases.iter().zip(rims) {
                let wall = bore::separated(self, stock, host, [base, rim], low, high, cylinder)?;
                if walls.contains(&wall) {
                    return None;
                }
                walls.push(wall);
            }
            return Some(());
        }
        let &[base] = t.faces[host.bottom].inner_loops.as_slice() else {
            return None;
        };
        let &[rim] = t.faces[roof].inner_loops.as_slice() else {
            return None;
        };
        if t.loop_len(base) != 4 || t.loop_len(rim) != 4 * N {
            return None;
        }
        let mut min = [f64::INFINITY; 2];
        let mut max = [f64::NEG_INFINITY; 2];
        for v in t.loop_vertices(base) {
            let p = self.local(t.vertices[v].point);
            if (p[2] - host.low[2]).abs() > EPS {
                return None;
            }
            for i in 0..2 {
                min[i] = min[i].min(p[i]);
                max[i] = max[i].max(p[i]);
            }
        }
        // Verify that the four previous walls lie on the sides of
        // this footprint throughout, including every sampled station.
        let mut sides = 0u8;
        for face in t
            .faces
            .values()
            .filter(|f| t.loop_len(f.outer_loop) == N + 3)
        {
            let plane = stock.geometry.surfaces[face.surface_index]
                .as_any()
                .downcast_ref::<Plane>()?;
            let side = (0..4).find(|&j| {
                let axis = j % 2;
                let value = if j < 2 { min[axis] } else { max[axis] };
                (self.local(plane.origin)[axis] - value).abs() < EPS
                    && (plane.normal_dir.as_ref().dot(self.axes[axis]).abs() - 1.).abs() < EPS
            })?;
            sides |= 1 << side;
            let axis = side % 2;
            let value = if side < 2 { min[axis] } else { max[axis] };
            for v in t.loop_vertices(face.outer_loop) {
                let p = self.local(t.vertices[v].point);
                if (p[axis] - value).abs() > EPS
                    || !(min[1 - axis] - EPS..=max[1 - axis] + EPS).contains(&p[1 - axis])
                {
                    return None;
                }
            }
        }
        (sides == 15 && (0..2).any(|i| low[i] > max[i] + CLEAR || high[i] < min[i] - CLEAR))
            .then_some(())
    }
}

fn clamped(k: &[f64], n: usize, degree: usize) -> bool {
    n > 1
        && degree + 1 == n
        && k.len() == 2 * n
        && k[n] > k[0]
        && k[..n].iter().all(|&x| x == k[0])
        && k[n..].iter().all(|&x| x == k[n])
}

fn section(b: &BSplineSurface, a: [f64; 2], end: [f64; 2]) -> SplineTrace<HalfEdgeId> {
    let u = a[0] != end[0];
    let (n, m, knots, fixed, degree, other) = if u {
        (b.n_u, b.n_v, &b.knots_u, &b.knots_v, b.degree_u, b.degree_v)
    } else {
        (b.n_v, b.n_u, &b.knots_v, &b.knots_u, b.degree_v, b.degree_u)
    };
    let i = usize::from(!u);
    let poles = (0..n)
        .map(|s| {
            let line = (0..m)
                .map(|t| {
                    let (x, y) = if u { (s, t) } else { (t, s) };
                    b.control_points[x + b.n_u * y]
                })
                .collect();
            let curve = BSplineCurve::new(line, fixed.clone(), other);
            WeightedPoint::new(curve.eval(a[1 - i]), 1.)
        })
        .collect();
    SplineTrace {
        curve: NurbsCurve::new(poles, knots.clone(), degree),
        range: (a[i], end[i]),
        chain: vec![],
    }
}

fn pair(t: &mut Topology, a: VertexId, b: VertexId) -> (HalfEdgeId, HalfEdgeId) {
    let x = t.add_half_edge(a);
    let y = t.add_half_edge(b);
    t.add_edge(x, y);
    (x, y)
}

pub(crate) fn through_cut(stock: &BRepSolid, tool: &BRepSolid, op: BooleanOp) -> Option<BRepSolid> {
    if op != BooleanOp::Difference
        || stock.topology.faces.len() < 6
        || !matches!(tool.topology.faces.len(), 3 | 6)
    {
        return None;
    }
    let (roof, f, b) = stock.topology.faces.iter().find_map(|(id, f)| {
        let b = stock.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<BSplineSurface>()?;
        Some((id, f, b))
    })?;
    if !clamped(&b.knots_u, b.n_u, b.degree_u) || !clamped(&b.knots_v, b.n_v, b.degree_v) {
        return None;
    }
    let origin = b.control_points[0];
    let dx = b.control_points[b.n_u - 1] - origin;
    let dy = b.control_points[b.n_u * (b.n_v - 1)] - origin;
    let w = dx.norm();
    let d = dy.norm();
    if w <= CLEAR || d <= CLEAR || dx.dot(dy).abs() > EPS * w.min(d) {
        return None;
    }
    let sign = if f.orientation == Orientation::Forward {
        1.
    } else {
        -1.
    };
    let z = dx.cross(dy).normalize() * sign;
    let frame = Frame {
        origin,
        axes: [dx / w, dy / d, z],
    };
    let host = frame.block(stock, Some(roof))?;
    let bore = bore::recognize(&frame, tool);
    let (low, high) = if let Some(bore) = &bore {
        (bore.low, bore.high)
    } else {
        let cut = frame.block(tool, None)?;
        (cut.low, cut.high)
    };
    if host.low[0].abs() > EPS
        || host.low[1].abs() > EPS
        || host.high[2].abs() > EPS
        || (host.high[0] - w).abs() > EPS
        || (host.high[1] - d).abs() > EPS
        || low[2] >= host.low[2] - CLEAR
        || (0..2).any(|i| low[i] <= CLEAR || high[i] >= host.high[i] - CLEAR)
    {
        return None;
    }
    if !f.inner_loops.is_empty() {
        // Both prisms run along the stock normal. Certify the entire
        // projected footprints independently of chord sampling.
        frame.separated(stock, roof, &host, low, high, bore.as_ref())?;
    }
    // Convex hull bounds prove clearance throughout the patch. On the
    // perimeter require the existing four straight edges to be exact.
    for (i, &p) in b.control_points.iter().enumerate() {
        let (u, v) = (i % b.n_u, i / b.n_u);
        let [x, y, h] = frame.local(p);
        if !h.is_finite()
            || h <= host.low[2] + CLEAR
            || h >= high[2] - CLEAR
            || (x - w * u as f64 / b.degree_u as f64).abs() > EPS
            || (y - d * v as f64 / b.degree_v as f64).abs() > EPS
            || ((u == 0 || v == 0 || u == b.degree_u || v == b.degree_v) && h.abs() > EPS)
        {
            return None;
        }
    }
    // Only a complete patch supplies the natural corner order. Keep
    // that outer-edge contract distinct from the untrimmed face grid.
    let trimmed_patch = f.bezier_grid.map(|_| roof).or(stock.topology.trimmed_patch);
    if let Some(bore) = bore {
        let mut result = bore::cut(stock, roof, &frame, &host, b, bore)?;
        result.topology.trimmed_patch = trimmed_patch;
        return Some(result);
    }
    let uv = |xy: [f64; 3]| {
        [
            b.knots_u[0] + (b.knots_u[b.n_u] - b.knots_u[0]) * (xy[0] / w),
            b.knots_v[0] + (b.knots_v[b.n_v] - b.knots_v[0]) * (xy[1] / d),
        ]
    };
    let [x, y] = uv(low);
    let [r, s] = uv(high);
    let mut ring = [[x, y], [x, s], [r, s], [r, y]];
    if sign < 0. {
        ring.reverse();
    }
    let mut result = stock.clone();
    let t = &mut result.topology;
    // Adding half-edges invalidates generic trim metadata. The
    // separation proof leaves every previous station and support
    // unchanged, so carry them through this append-only operation.
    let previous = std::mem::take(&mut t.trim_stations);
    let shell = t.solids[result.solid_id].outer_shell;
    let top = ring.map(|[u, v]| b.eval(u, v));
    let up = top.map(|p| t.add_vertex(p));
    let low = top.map(|p| t.add_vertex(p + z * (host.low[2] - frame.local(p)[2])));
    let legs = std::array::from_fn::<_, 4, _>(|i| pair(t, up[i], low[i]));
    let mut top_ring = Vec::new();
    let mut base_ring = Vec::new();
    let mut stations = Vec::new();
    let mut walls = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let mut trace = section(b, ring[i], ring[j]);
        let mut wall = Vec::new();
        let mut previous = up[i];
        // Fixed stations keep each material sample stable under edits.
        for k in 1..=N {
            let next = if k == N {
                up[j]
            } else {
                t.add_vertex(trace.sample(k, N))
            };
            if k < N {
                stations.push((next, i, k as f64 / N as f64));
            }
            let (a, b) = pair(t, previous, next);
            trace.chain.push(a);
            wall.push(b);
            previous = next;
        }
        top_ring.extend_from_slice(&trace.chain);
        result.geometry.add_curve_3d(Box::new(trace));
        wall.reverse();
        let (base, twin) = pair(t, low[i], low[j]);
        base_ring.push(twin);
        wall.extend([legs[i].0, base, legs[j].1]);
        let p = t.vertices[low[i]].point;
        let line = t.vertices[low[j]].point - p;
        let plane = result
            .geometry
            .add_surface(Box::new(Plane::new(p, line.normalize(), z)));
        let outer = t.add_loop(&wall);
        let face = t.add_face(outer, plane, Orientation::Forward);
        walls.push(face);
        t.faces[face].shell = Some(shell);
        t.shells[shell].faces.push(face);
    }
    base_ring.reverse();
    for (face, edges) in [(roof, top_ring), (host.bottom, base_ring)] {
        let hole = t.add_loop(&edges);
        t.add_inner_loop(face, hole);
    }
    t.trim_stations = previous;
    for (vertex, i, fraction) in stations {
        let ends = [walls[(i + 3) % 4], walls[(i + 1) % 4]];
        t.trim_stations.insert(vertex, (ends, fraction));
    }
    t.trimmed_patch = trimmed_patch;
    Some(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidgrad_math::Transform;
    use solidgrad_primitives::make_cube;

    fn moved(mut s: BRepSolid, t: Transform) -> BRepSolid {
        for v in s.topology.vertices.values_mut() {
            v.point = t.apply_point(&v.point);
        }
        for surface in &mut s.geometry.surfaces {
            *surface = surface.transform(&t);
        }
        s
    }

    fn patch(skew: f64) -> BRepSolid {
        let mut s = make_cube(9., 6., 3.);
        let mut net = Vec::new();
        for v in 0..3 {
            for u in 0..4 {
                let mid = v == 1 && u == 1;
                net.push(Point3::new(
                    3. * u as f64 + if mid { skew } else { 0. },
                    3. * v as f64,
                    if mid { 6. } else { 3. },
                ));
            }
        }
        let ku = vec![-2., -2., -2., -2., 3., 3., 3., 3.];
        let kv = vec![1., 1., 1., 4., 4., 4.];
        s.geometry.surfaces[1] = Box::new(BSplineSurface::new(net, 4, 3, ku, kv, 3, 2));
        s
    }

    #[test]
    fn exact_cut_preserves_iso_curves_and_wall_stations() {
        let stock = patch(0.);
        let tool = moved(make_cube(4., 2., 9.), Transform::translation(1., 2., -1.));
        let (crate::BooleanResult::BRep(s), report) =
            crate::boolean_op_reported_exact(&stock, &tool, BooleanOp::Difference, 64).unwrap();
        assert!(report.reason.is_none());
        let t = &s.topology;
        assert_eq!(t.faces.len(), 10);
        assert_eq!(t.trim_stations.len(), 4 * 47);
        assert!(t
            .half_edges
            .values()
            .all(|h| h.loop_id.is_some() && h.twin.is_some()));
        let patch = s.geometry.surfaces[1]
            .as_any()
            .downcast_ref::<BSplineSurface>()
            .unwrap();
        for (&v, &([a, b], f)) in &t.trim_stations {
            let p = t.vertices[v].point;
            assert!((p - patch.eval(-2. + 5. * p.x / 9., 1. + p.y / 2.)).norm() < 1e-12);
            let dist = |id| {
                s.geometry.surfaces[t.faces[id].surface_index]
                    .as_any()
                    .downcast_ref::<Plane>()
                    .unwrap()
                    .signed_distance(&p)
            };
            assert!(((1. - f) * dist(a) - f * dist(b)).abs() < 1e-12);
        }
        let traces = s
            .geometry
            .curves_3d
            .iter()
            .filter(|c| c.curve_type() == solidgrad_geom::CurveKind::BSpline)
            .count();
        assert_eq!(traces, 4);
    }

    #[test]
    fn decline_partial_oblique_and_non_affine_cuts() {
        let tool = make_cube(4., 2., 9.);
        let stock = patch(0.);
        let shift = Transform::translation(1., 2., -1.);
        for transform in [
            Transform::translation(1., 2., 1.),
            Transform::translation(1., 2., -6.),
            Transform::translation(-1., 2., -1.),
            Transform::rotation_z(0.1).then(&shift),
        ] {
            let cut = moved(tool.clone(), transform);
            assert!(through_cut(&stock, &cut, BooleanOp::Difference).is_none());
        }
        let cut = moved(tool, shift);
        assert!(through_cut(&patch(0.01), &cut, BooleanOp::Difference).is_none());
        assert!(through_cut(&stock, &cut, BooleanOp::Union).is_none());
        assert!(through_cut(&stock, &cut, BooleanOp::Intersection).is_none());
    }

    #[test]
    fn circular_intersections_are_exact_between_mesh_samples() {
        use solidgrad_primitives::make_cylinder;
        use solidgrad_tessellate::{
            frozen::capture_plan, tessellate_brep_with, TessellationParams,
        };
        let stock = patch(0.);
        let tool = moved(
            make_cylinder(1.3, 10., 32),
            Transform::translation(3.5, 2.75, -1.),
        );
        let (crate::BooleanResult::BRep(s), report) =
            crate::boolean_op_reported_exact(&stock, &tool, BooleanOp::Difference, 64).unwrap();
        assert!(report.reason.is_none());
        assert_eq!(s.topology.faces.len(), 7);
        assert!(s
            .topology
            .half_edges
            .values()
            .all(|h| h.loop_id.is_some() && h.twin.is_some()));
        let roof = s.geometry.surfaces[1]
            .as_any()
            .downcast_ref::<BSplineSurface>()
            .unwrap();
        let arcs: Vec<_> = s
            .geometry
            .curves_3d
            .iter()
            .filter_map(|c| {
                (c.as_ref() as &dyn std::any::Any).downcast_ref::<SplineTrace<HalfEdgeId>>()
            })
            .collect();
        assert_eq!(arcs.len(), 4);
        for (i, arc) in arcs.iter().enumerate() {
            assert_eq!(arc.curve.degree, 10);
            assert!((arc.curve.eval(1.) - arcs[(i + 1) % 4].curve.eval(0.)).norm() < 1e-11);
            for j in 0..=101 {
                let p = arc.sample(j, 101);
                assert!(((p.x - 3.5).hypot(p.y - 2.75) - 1.3).abs() < 1e-11);
                let q = roof.eval(-2. + 5. * p.x / 9., 1. + p.y / 2.);
                assert!((p - q).norm() < 1e-11);
            }
        }
        let params = TessellationParams::from_segments(48);
        let mesh = tessellate_brep_with(&s, params);
        assert!(mesh.boundary_edges().is_empty() && mesh.non_manifold_edges().is_empty());
        let plan = capture_plan(&s, &params).unwrap();
        assert!(!plan.triangles.is_empty());
    }

    #[test]
    fn reject_blind_breakout_and_tilted_bores() {
        use solidgrad_primitives::make_cylinder;
        let stock = patch(0.);
        let cut = make_cylinder(1., 10., 32);
        let shift = Transform::translation(3., 3., -1.);
        for tr in [
            Transform::translation(3., 3., 1.),
            Transform::translation(3., 3., -8.),
            Transform::translation(1., 3., -1.),
            Transform::rotation_x(0.1).then(&shift),
        ] {
            assert!(through_cut(&stock, &moved(cut.clone(), tr), BooleanOp::Difference).is_none());
        }
        let tool = moved(cut, shift);
        assert!(through_cut(&patch(0.1), &tool, BooleanOp::Difference).is_none());
        assert!(through_cut(&stock, &tool, BooleanOp::Intersection).is_none());
        let inverted = moved(
            make_cylinder(1., 10., 32),
            Transform::rotation_x(std::f64::consts::PI),
        );
        let reverse = moved(inverted, Transform::translation(3., 3., 9.));
        assert!(through_cut(&stock, &reverse, BooleanOp::Difference).is_some());
    }

    #[test]
    fn opening_mesh_keeps_connectivity_under_small_edits() {
        use solidgrad_tessellate::{
            frozen::{capture_plan, mesh_volume},
            tessellate_brep_with, TessellationParams,
        };
        let build = |x| {
            let stock = patch(0.);
            let tool = moved(make_cube(4., 2., 9.), Transform::translation(x, 2., -1.));
            through_cut(&stock, &tool, BooleanOp::Difference).unwrap()
        };
        let params = TessellationParams::from_segments(48);
        let plans = [0.9995, 1., 1.0005].map(|x| {
            let b = build(x);
            let plan = capture_plan(&b, &params).unwrap();
            let mesh = tessellate_brep_with(&b, params);
            assert!(mesh.boundary_edges().is_empty());
            let v = mesh_volume(&plan.base_positions, &plan.triangles);
            let u = |x: f64| 1.5 * x * x - 2. * x.powi(3) + 0.75 * x.powi(4);
            let dv = |y: f64| y * y - 2. * y.powi(3) / 3.;
            let exact = 9. * 6. * (3. + 3. / 12.)
                - 24.
                - 3. * 9. * 6. * (u((x + 4.) / 9.) - u(x / 9.)) * (dv(4. / 6.) - dv(2. / 6.));
            assert!((v - exact).abs() < 0.03, "{v} {exact}");
            plan.triangles
        });
        assert_eq!(plans[0], plans[1]);
        assert_eq!(plans[2], plans[1]);
    }
}

/// Reuse the finite cutter checks for the two-cylinder boundary study.
#[cfg(feature = "joined-bore-study")]
pub(crate) fn through_tool(
    tool: &BRepSolid,
    wall: &solidgrad_geom::CylinderSurface,
) -> Option<(solidgrad_geom::CylinderSurface, [f64; 2])> {
    let z = *wall.axis.as_ref();
    let x = *wall.ref_dir.as_ref();
    let frame = Frame {
        origin: wall.center,
        axes: [x, z.cross(x), z],
    };
    let cutter = bore::recognize(&frame, tool)?;
    Some((cutter.surface, [cutter.low[2], cutter.high[2]]))
}
