//! Rejoin two strips of one original cylinder for STEP. The extra
//! generator locates minimum stock thickness during tessellation.

use super::{BRepSolid, ChainGeom, CylinderSurface, EdgeMergePlan, FaceId, Plane, Point3};

pub(super) fn original_arc(solid: &BRepSolid) -> Option<BRepSolid> {
    let t = &solid.topology;
    if !t.split_arc_opening
        || t.faces
            .values()
            .filter(|f| f.inner_loops.len() == 1)
            .count()
            != 2
    {
        return None;
    }
    // Only the internal generator has a marked cylinder on both
    // sides with the very same support index. Preserve true sketch
    // junctions even when their two surfaces happen to coincide.
    let mut seam = None;
    for (id, edge) in &t.edges {
        let a = edge.half_edge;
        let b = t.half_edges[a].twin?;
        let left = t.half_edges[a].loop_id?;
        let right = t.half_edges[b].loop_id?;
        let x = t.loops[left].face?;
        let y = t.loops[right].face?;
        let f = &t.faces[x];
        let g = &t.faces[y];
        if f.surface_index != g.surface_index
            || f.sketch_arc_steps.is_none()
            || g.sketch_arc_steps.is_none()
        {
            continue;
        }
        if x == y
            || f.orientation != g.orientation
            || f.shell != g.shell
            || !f.inner_loops.is_empty()
            || !g.inner_loops.is_empty()
            || !solid.geometry.surfaces[f.surface_index]
                .as_any()
                .is::<CylinderSurface>()
            || seam.replace((id, a, b, left, right, x, y)).is_some()
        {
            return None;
        }
    }
    let (id, a, b, left, right, x, y) = seam?;
    // Splice the two outer loops in an export-only copy. Keep the cap
    // edges and their twins so ordinary circular reconstruction applies.
    let mut export = solid.clone();
    let out = &mut export.topology;
    for h in t.loop_half_edges(right) {
        out.half_edges[h].loop_id = Some(left);
    }
    for (from, to) in [(a, b), (b, a)] {
        let prev = t.half_edges[from].prev?;
        let next = t.half_edges[to].next?;
        out.half_edges[prev].next = Some(next);
        out.half_edges[next].prev = Some(prev);
        out.vertices[t.half_edges[from].origin].half_edge = Some(next);
        out.half_edges.remove(from)?;
    }
    out.loops[left].half_edge = t.half_edges[a].next?;
    out.loops.remove(right)?;
    out.edges.remove(id)?;
    out.faces[x].sketch_arc_steps = None;
    let shell = out.faces.remove(y)?.shell?;
    out.shells[shell].faces.retain(|&f| f != y);
    out.split_arc_opening = false;
    Some(export)
}

pub(super) struct NotchOrder {
    pub reverse: Option<usize>,
    pub wall: FaceId,
}

/// A very short arc followed by a nearly coincident straight edge can
/// be converted into a line by OCCT's FixNotchedEdges. Use the equivalent
/// plane with opposite axis and face sense to put the straight edge first
/// in the support's positive traversal. Keep the oriented wire intact.
pub(super) fn notch_order(solid: &BRepSolid) -> Option<NotchOrder> {
    use super::{HalfEdgeId, Orientation};

    let t = &solid.topology;
    if !t.split_arc_opening {
        return None;
    }
    let adjacent = |h: HalfEdgeId| {
        let twin = t.half_edges[h].twin?;
        t.faces.get(t.loops[t.half_edges[twin].loop_id?].face?)
    };
    let point = |h| t.vertices[t.half_edges[h].origin].point;
    let mut candidate = None;
    let mut first = None;
    let mut competing = false;
    for face in t.faces.values() {
        if face.orientation != Orientation::Forward || !face.inner_loops.is_empty() {
            continue;
        }
        let index = face.surface_index;
        let plane = solid.geometry.surfaces[index]
            .as_any()
            .downcast_ref::<Plane>()?;
        for h in t.loop_half_edges(face.outer_loop) {
            let band = adjacent(h)?;
            if band.sketch_arc_steps != Some(1) {
                continue;
            }
            let cyl = solid.geometry.surfaces[band.surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            if cyl.axis.as_ref().cross(*plane.normal_dir.as_ref()).norm() > 1e-10 {
                continue;
            }
            let line = t.half_edges[h].next?;
            let wall = adjacent(line)?;
            if wall.orientation != Orientation::Forward {
                continue;
            }
            // The other endpoint of the arc projects inside the wall
            // segment within the reader's linear confusion tolerance.
            let chord = point(h) - point(line);
            let side = point(t.half_edges[line].next?) - point(line);
            let along = chord.dot(side);
            if along > 0.
                && along < side.dot(side)
                && chord.cross(side).norm() <= 1e-7 * side.norm()
            {
                // On a cap with two opposite notches neither sense
                // protects both. OCCT also repairs the first face of
                // the shell differently. Lead with a straight wall so
                // both caps get the declared model precision.
                let twin = t.half_edges[line].twin?;
                let id = t.loops[t.half_edges[twin].loop_id?].face?;
                first.get_or_insert(id);
                competing |= candidate.replace(index).is_some();
            }
        }
    }
    let index = candidate?;
    let unique = t
        .faces
        .values()
        .filter(|f| f.surface_index == index)
        .count()
        == 1;
    Some(NotchOrder {
        reverse: (!competing && unique).then_some(index),
        wall: first?,
    })
}

/// A product-wide distance uncertainty in millimetres. Only advertise
/// this on a paired opening whose actual supports and fitted chains fit
/// inside it with headroom for decimal serialization and frame arithmetic.
pub(super) const FINE: f64 = 1e-10;

pub(super) fn fine_supports(solid: &BRepSolid, plan: &EdgeMergePlan) -> bool {
    let t = &solid.topology;
    let tol = FINE / 4.;
    let small = |p: Point3| (p - Point3::origin()).norm() * (128. * f64::EPSILON) < tol;
    if t.shells.len() != 1 || !t.vertices.values().all(|v| small(v.point)) {
        return false;
    }
    for face in t.faces.values() {
        if !face.inner_loops.is_empty() {
            return false;
        }
        let surf = solid.geometry.surfaces[face.surface_index].as_any();
        let points = t.loop_vertices(face.outer_loop);
        if let Some(plane) = surf.downcast_ref::<Plane>() {
            if !small(plane.origin)
                || !points.iter().all(|&v| {
                    (t.vertices[v].point - plane.origin)
                        .dot(*plane.normal_dir.as_ref())
                        .abs()
                        < tol
                })
            {
                return false;
            }
        } else if let Some(c) = surf.downcast_ref::<CylinderSurface>() {
            if !small(c.center)
                || !points.iter().all(|&v| {
                    let u = t.vertices[v].point - c.center;
                    (u.cross(*c.axis.as_ref()).norm() - c.radius).abs() < tol
                })
            {
                return false;
            }
        } else {
            return false;
        }
    }
    for chain in &plan.chains {
        let ChainGeom::Arc {
            center,
            radius,
            normal,
        } = chain.geom
        else {
            return false;
        };
        if !small(center) || chain.closed || !chain.synth_points.is_empty() {
            return false;
        }
        let (Some(a), Some(b)) = t.edge_faces(chain.edges[0]) else {
            return false;
        };
        let axis = *normal.as_ref();
        for id in [a, b] {
            let surf = solid.geometry.surfaces[t.faces[id].surface_index].as_any();
            // Bound the deviation of the entire fitted circle, including
            // between samples, from both of its analytic supports.
            let error = if let Some(p) = surf.downcast_ref::<Plane>() {
                let n = *p.normal_dir.as_ref();
                (center - p.origin).dot(n).abs() + radius * n.cross(axis).norm()
            } else if let Some(c) = surf.downcast_ref::<CylinderSurface>() {
                let n = *c.axis.as_ref();
                (center - c.center).cross(n).norm()
                    + (radius - c.radius).abs()
                    + radius * n.cross(axis).norm()
            } else {
                return false;
            };
            if !error.is_finite() || error > tol {
                return false;
            }
        }
    }
    true
}

// OCCT can drop an edge below its linear confusion tolerance and
// return loose faces even when the STEP shell has opposite edge uses.
// The paired prism stores the lower rail first on every upright.
// Measure complete rails, never the spacing of tessellation samples.
pub(super) fn short_clip_edge(solid: &BRepSolid) -> Option<f64> {
    let t = &solid.topology;
    let clip = t.arc_clip?;
    t.faces
        .iter()
        .filter_map(|(id, face)| {
            let steps = if id == clip {
                1
            } else {
                face.sketch_arc_steps?
            };
            let mut rail = t.loop_vertices(face.outer_loop).into_iter();
            let first = t.vertices[rail.next()?].point;
            let last = t.vertices[rail.nth(steps.checked_sub(1)?)?].point;
            let length = (last - first).norm();
            (length <= 1e-7).then_some(length)
        })
        .min_by(f64::total_cmp)
}

impl super::StepWriter<'_> {
    // A short arc can pass a collinearity test even with several
    // interior stations. Require a complete marked rail, validate
    // every interval on both supports and keep its traversal sense.
    pub(super) fn restore_clip_arcs(&mut self) {
        let t = &self.solid.topology;
        if t.arc_clip.is_none() {
            return;
        }
        for i in 0..self.plan.chains.len() {
            let chain = &self.plan.chains[i];
            if chain.closed || !matches!(chain.geom, ChainGeom::Line) {
                continue;
            }
            let (Some(a), Some(b)) = t.edge_faces(chain.edges[0]) else {
                continue;
            };
            if ![a, b]
                .iter()
                .any(|&id| t.faces[id].sketch_arc_steps == Some(chain.edges.len()))
            {
                continue;
            }
            let point = |v| t.vertices[v].point;
            let Some((center, radius, normal)) = self.cap_arc(
                (a, b),
                point(chain.vertices[0]),
                point(*chain.vertices.last().unwrap()),
            ) else {
                continue;
            };
            if chain.vertices.windows(2).all(|pair| {
                self.cap_arc((a, b), point(pair[0]), point(pair[1]))
                    .is_some_and(|(_, _, n)| normal.as_ref().dot(*n.as_ref()) > 0.)
            }) {
                self.plan.chains[i].geom = ChainGeom::Arc {
                    center,
                    radius,
                    normal,
                };
            }
        }
    }
}

/// OCCT can merge the two generators of a narrow cylindrical trim in
/// parameter space (PConfusion = 1e-9 rad), even when they are distinct
/// in millimetres. Give just this face a length-scaled chart. Other faces
/// on the same cylinder can extend outside the chart.
pub(super) fn narrow_arc(
    solid: &BRepSolid,
    id: FaceId,
) -> Option<(solidgrad_nurbs::NurbsCurve, solidgrad_math::Dir3)> {
    use solidgrad_nurbs::{NurbsCurve, WeightedPoint};

    let t = &solid.topology;
    let face = &t.faces[id];
    if !t.split_arc_opening || face.sketch_arc_steps != Some(1) || !face.inner_loops.is_empty() {
        return None;
    }
    let cyl = solid.geometry.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let axis = *cyl.axis.as_ref();
    let radius = cyl.radius;
    let vertices = t.loop_vertices(face.outer_loop);
    let radial = |v| {
        let p = t.vertices[v].point - cyl.center;
        p - axis * p.dot(axis)
    };
    let start = radial(*vertices.first()?);
    let mut width: f64 = 0.;
    for &v in &vertices {
        let p = radial(v);
        width = width.max((p - start).norm());
    }
    if !(width > 0. && width <= 1e-9 * radius && start.norm() > 0.) {
        return None;
    }

    // A rational quadratic arc with half-angle a has tangent intersection
    // at R / cos(a) and middle weight cos(a). Extend well past both trims
    // to avoid projecting onto a knot. A milliradian keeps the weight
    // well separated from 1 even when cos(trim angle) rounds to 1.
    // The chord sets the knot span so
    // the local speed is approximately one millimetre per parameter unit.
    let u = start / start.norm();
    let v = axis.cross(u);
    let (s, c) = 0.001_f64.sin_cos();
    let half = radius * s;
    let base = cyl.center + u * (radius * c);
    let span = 2. * half;
    let curve = NurbsCurve::new(
        vec![
            WeightedPoint::new(base - v * half, 1.),
            WeightedPoint::new(cyl.center + u * (radius / c), c),
            WeightedPoint::new(base + v * half, 1.),
        ],
        vec![0., 0., 0., span, span, span],
        2,
    );
    Some((curve, cyl.axis))
}
