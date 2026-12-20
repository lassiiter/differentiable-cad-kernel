//! Keep the sampling convention of a simple transverse drill.
//! Surface types alone cannot distinguish these stations from an
//! imported trim or from samples introduced by another split.

use super::{BooleanOp, SsiPairResult};
use crate::cyl_cyl::detect_simple_cylinder;
use crate::split::VertexLookup;
use crate::ssi::IntersectionCurve;
use std::collections::{BTreeMap, BTreeSet};
use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::FaceId;

#[derive(Clone, Copy)]
pub(super) struct Floor {
    pub(super) positive_rim: bool,
    center: Point3,
    axis: Vec3,
    radius: f64,
}

pub(super) struct Drill {
    pub(super) floor: Option<Floor>,
    wall: FaceId,
    drill: FaceId,
    lateral: Vec3,
    half_gap: f64,
    pub(super) shallow: Option<Vec3>,
    fixed_blind: bool,
}

// An axial span bounds the entire cylinder only for planar caps
// perpendicular to the axis. Three faces alone are not sufficient.
pub(super) fn cap_interval(brep: &BRepSolid, wall: FaceId, cylinder: &CylinderSurface) -> Option<[f64; 2]> {
    let axis = *cylinder.axis.as_ref();
    let mut ends = Vec::with_capacity(2);
    for (id, face) in &brep.topology.faces {
        if !face.inner_loops.is_empty() {
            return None;
        }
        if id == wall {
            continue;
        }
        let p = brep.geometry.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<vcad_kernel_geom::Plane>()?;
        let n = *p.normal_dir.as_ref();
        if n.cross(axis).norm() >= 1e-12 {
            return None;
        }
        let t = (p.origin - cylinder.center).dot(n) / axis.dot(n);
        if !t.is_finite() {
            return None;
        }
        ends.push(t);
    }
    let &[a, b] = ends.as_slice() else {
        return None;
    };
    Some([a.min(b), a.max(b)])
}

pub(super) enum Decision {
    Complete(Drill),
    UnresolvedCap,
}

/// None leaves other geometries and operations on ordinary dispatch.
pub(super) fn classify(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    segments: u32,
    fixed_blind: bool,
) -> Option<Decision> {
    if op != BooleanOp::Difference {
        return None;
    }
    let (stock, lo, hi, wall) = detect_simple_cylinder(a)?;
    let (tool, start, end, drill) = detect_simple_cylinder(b)?;
    let frame = vcad_kernel_geom::DrillFrame::new(&stock, &tool)?;
    // Check the actual end planes as well as the lateral trim. An
    // inconsistent wall interval must never enlarge either operand.
    let [bottom, top] = cap_interval(a, wall, &stock)?;
    let [first, last] = cap_interval(b, drill, &tool)?;
    let stock_span = [lo.max(bottom), hi.min(top)];
    let floor = if frame.spans(stock_span, [start.max(first), end.min(last)]) {
        None
    } else {
        let Some(interior) = frame.blind_end(stock_span, [first, last]) else {
            return frame
                .unresolved_cap(stock_span, [first, last])
                .then_some(Decision::UnresolvedCap);
        };
        if frame.blind_end(stock_span, [start, end])? != interior {
            return Some(Decision::UnresolvedCap);
        }
        let axis = *tool.axis.as_ref();
        Some(Floor {
            positive_rim: interior == 0,
            center: tool.center + axis * [first, last][interior],
            axis,
            radius: tool.radius,
        })
    };
    let side = frame.y;
    let offset = frame.offset;
    // For a shallow pocket the removed volume rate is a small
    // difference of two large rates. Resolve the curved opening
    // more finely when the projected depth at the tool axis is
    // less than half a tool radius, independent of axis orientation.
    let half_gap = ((offset.abs() + tool.radius) / stock.radius).acos();
    let shallow = floor.and_then(|f| {
        let pitch =
            std::f64::consts::TAU / crate::split::arc_segments(stock.radius, segments) as f64;
        if half_gap < 4. * pitch {
            return None; // Keep the graded thin-wall treatment.
        }
        let half_chord = ((stock.radius - offset) * (stock.radius + offset)).sqrt();
        let station = (f.center - frame.origin).dot(frame.x);
        let depth = half_chord + if f.positive_rim { -station } else { station };
        (fixed_blind || depth < 0.5 * tool.radius).then_some(if f.positive_rim { frame.x } else { -frame.x })
    });
    Some(Decision::Complete(Drill {
        shallow,
        fixed_blind,
        floor,
        wall,
        drill,
        lateral: offset.signum() * side,
        half_gap,
    }))
}

impl Drill {
    pub(super) fn pair(&self) -> (FaceId, FaceId) {
        (self.wall, self.drill)
    }
}

/// Only the intact two-vertex primitive has a freely movable seam.
/// Keep the physical end planes and check both wall stations before
/// changing parameterization. A trimmed stock cannot be replaced here.
pub(super) fn align_blank(
    a: &BRepSolid,
    b: &BRepSolid,
    segments: u32,
    sampling: &mut crate::api::BlindSampling,
) -> Option<BRepSolid> {
    use vcad_kernel_geom::{DrillFrame, TransverseGuide};
    let (mut stock, lo, hi, wall) = detect_simple_cylinder(a)?;
    let (tool, ..) = detect_simple_cylinder(b)?;
    let ends = super::bands::caps(a, &stock)?;
    let t = &a.topology;
    if t.vertices.len() != 2 || t.edges.len() != 3
        || t.loop_len(t.faces[wall].outer_loop) != 4
        || !t.faces[wall].inner_loops.is_empty()
        || ends.iter().zip([lo, hi]).any(|(&(h, id), height)| {
            t.loop_len(t.faces[id].outer_loop) != 1 || (h - height).abs() > 1e-10
        })
    {
        return None;
    }
    let frame = DrillFrame::new(&stock, &tool)?;
    let guide = sampling.initial.or_else(|| TransverseGuide::new(&stock, &tool))?;
    let (direction, aligned) = guide.aligned(&frame);
    sampling.initial = sampling.initial.map(|_| aligned);
    stock.ref_dir = vcad_kernel_math::Dir3::new_normalize(direction);
    super::bands::blank(a, &stock, ends, segments)
}

/// In a shallow cut a small change of opening moves long stock
/// triangles tangentially. Subdivide cap intervals facing the opening
/// and two pitches on either side. Interpolate only between stock
/// stations so the cap vertices remain fixed under tool motion.
fn refine_opening(
    ring: &[Point3],
    center: Point3,
    radius: f64,
    pitch: f64,
    toward: Vec3,
    floor: Floor,
    lateral: Vec3,
    fixed_blind: bool,
) -> Vec<Point3> {
    let offset = (floor.center - center).dot(lateral);
    let mut refined = vec![ring[0]];
    for pair in ring.windows(2) {
        let (a, b) = (pair[0] - center, pair[1] - center);
        let mid = (a + b) * 0.5;
        // A fixed plan refines the whole entrance half of the stock.
        // Lateral edits no longer add or remove five stations each
        // time a chord midpoint enters the moving footprint.
        let selected = if fixed_blind {
            // Include a chord centered at either quarter turn even
            // if rigid motion changes the sign of the last bit.
            mid.dot(toward) >= -1e-12 * radius
        } else {
            mid.dot(toward) > 0. && (mid.dot(lateral) - offset).abs() < floor.radius + 2. * radius * pitch
        };
        if selected {
            let x = a.normalize();
            let tangent = b - x * b.dot(x);
            let angle = tangent.norm().atan2(b.dot(x));
            if angle > 1e-12 {
                let y = tangent.normalize();
                let count = if fixed_blind { 24 } else { 6 };
                for i in 1..count {
                    let (s, c) = (angle * i as f64 / count as f64).sin_cos();
                    refined.push(center + radius * (x * c + y * s));
                }
            }
        }
        refined.push(pair[1]);
    }
    refined
}

/// Refine stock rim intervals near the thin ligament. Half the
/// angle between opposing trim extrema gives a local length scale.
/// Dyadic midpoints depend only on the stock, so a moving tool selects
/// a refinement level without dragging the cap vertices along with it.
pub(super) fn freeze_stock(a: &mut BRepSolid, cut: Option<&Drill>, segments: u32) {
    let Some(cut) = cut else {
        return crate::freeze::freeze_circle_loops(a, segments);
    };
    crate::freeze::freeze_with_rim(a, |center, radius, normal, seam| {
        let ring = if cut.fixed_blind {
            material_circle(center, normal, seam, crate::split::arc_segments(radius, segments))
        } else {
            crate::split::canonical_arc_points(center, radius, normal, seam, seam, segments)
        };
        let pitch = std::f64::consts::TAU / crate::split::arc_segments(radius, segments) as f64;
        if let (Some(toward), Some(floor)) = (cut.shallow, cut.floor) {
            return refine_opening(&ring, center, radius, pitch, toward, floor, cut.lateral, cut.fixed_blind);
        }
        if 4. * pitch <= cut.half_gap {
            return ring;
        }
        let mut refined = Vec::with_capacity(ring.len());
        refined.push(ring[0]);
        let mut stack = Vec::new();
        for pair in ring.windows(2) {
            stack.push((pair[0], pair[1], 0));
            while let Some((p, q, depth)) = stack.pop() {
                let mid = ((p - center) + (q - center)).normalize();
                let width = 2. * ((q - p).norm() / (2. * radius)).min(1.).asin();
                let distance = mid.dot(cut.lateral).clamp(-1., 1.).acos();
                if depth < 8 && 4. * width > distance.max(cut.half_gap) + 1e-10 {
                    let m = center + radius * mid;
                    stack.push((m, q, depth + 1));
                    stack.push((p, m, depth + 1));
                } else {
                    refined.push(q);
                }
            }
        }
        refined
    });
}

/// The blind floor is a complete material circle shared by a wall
/// and its own cap. Anchor it to the tool seam, so spin carries all
/// samples. In particular, never snap its coordinates to a world
/// plane when the floor passes through zero.
pub(super) fn freeze_blind_tool(b: &mut BRepSolid, segments: u32, fixed: bool) {
    crate::freeze::freeze_with_rim(b, |center, radius, normal, seam| {
        // Keep the same two-to-one angular density as an adaptive
        // shallow cut. A sparse floor can hide a very short wall
        // behind one chord when the opening approaches the disk.
        let n = crate::split::arc_segments(radius, segments).next_multiple_of(4)
            * if fixed { 4 } else { 1 };
        material_circle(center, normal, seam, n)
    });
}

fn material_circle(center: Point3, normal: Vec3, seam: Point3, n: u32) -> Vec<Point3> {
    let arm = seam - center;
    let tangent = normal.cross(arm);
    let mut ring = Vec::with_capacity(n as usize + 1);
    ring.push(seam);
    for i in 1..n {
        let (s, c) = (std::f64::consts::TAU * i as f64 / n as f64).sin_cos();
        ring.push(center + arm * c + tangent * s);
    }
    ring.push(seam);
    ring
}

pub(super) fn samples(cut: &Drill, pairs: &[SsiPairResult]) -> Option<Vec<Point3>> {
    let (wall, drill) = cut.pair();
    let (_, cuts, _, _, _) = pairs
        .iter()
        .find(|(i, _, j, _, _)| (*i, *j) == (wall, drill))?;
    if cuts.len() != (if cut.floor.is_some() { 1 } else { 2 }) {
        return None;
    }
    let mut vertices = Vec::new();
    for (curve, _, _) in cuts {
        let IntersectionCurve::Sampled(ring) = curve else {
            return None;
        };
        if ring.len() < 4 || (ring[0] - *ring.last()?).norm() > 1e-8 {
            return None;
        }
        vertices.extend_from_slice(&ring[..ring.len() - 1]);
    }
    Some(vertices)
}

/// The two walls must share exactly the sampled intersection. Every
/// other tool vertex must belong to the verified terminal circle.
pub(super) fn verify(
    brep: &BRepSolid,
    points: &[Point3],
    floor: Option<Floor>,
) -> Option<[usize; 2]> {
    let t = &brep.topology;
    let mut walls = BTreeMap::new();
    for face in t.faces.values() {
        // STEP reconstructs shared intersection curves from reciprocal
        // edges. Unpaired runs would otherwise export as chord chains.
        for h in t.loop_half_edges(face.outer_loop) {
            let edge = &t.half_edges[h];
            let twin = edge.twin?;
            let other = &t.half_edges[twin];
            if other.twin != Some(h)
                || edge.edge.is_none()
                || edge.edge != other.edge
                || t.half_edge_dest(h) != other.origin
                || t.half_edge_dest(twin) != edge.origin
            {
                return None;
            }
        }
        let idx = face.surface_index;
        let Some(c) = brep.geometry.surfaces[idx]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        else {
            continue;
        };
        if !face.inner_loops.is_empty() {
            return None;
        }
        let (_, ids) = walls
            .entry(idx)
            .or_insert_with(|| (c.radius, BTreeSet::new()));
        ids.extend(t.loop_vertices(face.outer_loop));
    }
    let mut walls = walls.into_iter();
    let (i, (ri, vi)) = walls.next()?;
    let (j, (rj, vj)) = walls.next()?;
    if walls.next().is_some() {
        return None;
    }
    let (pair, stock, tool) = if ri > rj {
        ([i, j], vi, vj)
    } else {
        ([j, i], vj, vi)
    };
    let lookup = VertexLookup::near(brep, 1e-8, points);
    let ids = points
        .iter()
        .map(|p| lookup.find(brep, p))
        .collect::<Option<BTreeSet<_>>>()?;
    if ids.len() != points.len() || !ids.is_subset(&stock) || !ids.is_subset(&tool) {
        return None;
    }
    if let Some(floor) = floor {
        let disk = tool.difference(&ids).copied().collect::<BTreeSet<_>>();
        if disk.len() < 3 || !disk.is_disjoint(&stock) {
            return None;
        }
        let cap = t.faces.values().find(|f| {
            brep.geometry.surfaces[f.surface_index]
                .as_any()
                .is::<vcad_kernel_geom::Plane>()
                && f.inner_loops.is_empty()
                && t.loop_vertices(f.outer_loop)
                    .into_iter()
                    .collect::<BTreeSet<_>>()
                    == disk
        })?;
        let ring = t.loop_vertices(cap.outer_loop);
        if ring.len() != disk.len() {
            return None;
        }
        let mut turn = 0.;
        for (&i, &j) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let p = t.vertices[i].point - floor.center;
            let q = t.vertices[j].point - floor.center;
            if p.dot(floor.axis).abs() > 1e-8 || (p.norm() - floor.radius).abs() > 1e-8 {
                return None;
            }
            turn += floor.axis.dot(p.cross(q)).atan2(p.dot(q)).abs();
        }
        if (turn - std::f64::consts::TAU).abs() > 1e-8 {
            return None;
        }
    } else if tool != ids {
        return None;
    }
    Some(pair)
}

/// Leave clearance outside each extremum to stabilize the partition
/// during small signed edits. Graded caps use the finest local pitch.
/// Try both branches together before replacing the original wall.
pub(super) fn split_wall(
    stock: &mut BRepSolid,
    cutter: &BRepSolid,
    shallow: bool,
    initial: Option<vcad_kernel_geom::TransverseGuide>,
    splits: &std::collections::HashMap<FaceId, super::FaceSplits>,
) -> Option<FaceId> {
    let (_, _, _, wall) = detect_simple_cylinder(stock)?;
    let (first, second) = match splits.get(&wall)?.as_slice() {
        [(IntersectionCurve::Sampled(first), _, _)] => (first, None),
        [(IntersectionCurve::Sampled(first), _, _), (IntersectionCurve::Sampled(second), _, _)] => {
            (first, Some(second))
        }
        _ => return None,
    };
    let (cyl, band) = crate::cyl_band::parse_band(stock, wall)?;
    if !band.full_wrap || band.lo.len() < 9 || band.lo.len() != band.hi.len() {
        return None;
    }
    // Sag divided by radius is the corresponding arc length in
    // radians. Keep the partition close to steep rims as the grid
    // refines, without testing an absolute distance in model units.
    // A locally refined cap has unequal intervals. An average
    // pitch can skip a whole useful station at a narrow opening.
    let half_pitch = 0.5
        * band
            .lo
            .windows(2)
            .map(|w| w[1].0 - w[0].0)
            .filter(|du| *du > 1e-9)
            .reduce(f64::min)?;
    let mean_pitch = std::f64::consts::TAU / (band.lo.len() - 1) as f64;
    // Local refinement at a shallow opening already covers its
    // extrema. The thin-wall envelope would span almost a half turn.
    let graded = !shallow && 2. * half_pitch < 0.75 * mean_pitch;
    let guide = if graded {
        let (tool, ..) = detect_simple_cylinder(cutter)?;
        vcad_kernel_geom::TransverseGuide::new(&cyl, &tool).map(|g| g.envelope(2. * half_pitch))
    } else if let Some(initial) = initial {
        let (tool, ..) = detect_simple_cylinder(cutter)?;
        vcad_kernel_geom::TransverseGuide::new(&cyl, &tool)?
            .local_envelope(initial, 2. * half_pitch)
    } else {
        None
    };
    let setback = if graded {
        // On the refined grid, reserve a quarter of a fine interval
        // for the steep angular motion of the trim near tangency.
        0.5 * half_pitch
    } else {
        1. - half_pitch.cos()
    };
    let mut trial = stock.clone();
    let a = crate::cyl_band::split_patch(&mut trial, wall, first, setback, guide)?;
    let [_, _, _, side] = a.sub_faces.as_slice() else {
        return None;
    };
    if let Some(second) = second {
        let b = crate::cyl_band::split_patch(&mut trial, *side, second, setback, guide)?;
        if b.sub_faces.len() != 5 {
            return None;
        }
    }
    *stock = trial;
    Some(wall)
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Transform;
    use vcad_kernel_primitives::make_cylinder;

    fn certified(a: &BRepSolid, b: &BRepSolid, op: BooleanOp) -> Option<Drill> {
        match classify(a, b, op, 48, false)? {
            Decision::Complete(cut) => Some(cut),
            Decision::UnresolvedCap => None,
        }
    }

    #[test]
    fn only_full_unclipped_difference_gets_two_rings() {
        let stock = make_cylinder(5., 16., 48);
        let drill = |tilt: f64, half: f64, y: f64, z: f64| {
            let mut b = make_cylinder(1.5, 2. * half, 48);
            // Transform products apply the rightmost factor first.
            let t = Transform::translation(0., y, z)
                .then(&Transform::rotation_y((90. - tilt).to_radians()))
                .then(&Transform::translation(0., 0., -half));
            for (_, v) in &mut b.topology.vertices {
                v.point = t.apply_point(&v.point);
            }
            for s in &mut b.geometry.surfaces {
                *s = s.transform(&t);
            }
            b
        };
        for angle in [-30., -0.00001, 0., 0.00001, 30.] {
            let tool = drill(angle, 10., 0.35, 8.);
            assert!(certified(&stock, &tool, BooleanOp::Difference).is_some());
            assert!(certified(&tool, &stock, BooleanOp::Difference).is_none());
            assert!(certified(&stock, &tool, BooleanOp::Union).is_none());
            assert!(certified(&stock, &tool, BooleanOp::Intersection).is_none());
            for clipped in [
                drill(angle, 3., 0.35, 8.),
                drill(angle, 10., 0.35, 1.),
                drill(angle, 10., 0.35, 15.),
                drill(angle, 10., 3.5, 8.),
                drill(angle, 10., -3.6, 8.),
                drill(angle, 10., 7., 8.),
                drill(90., 10., 0.35, 8.),
            ] {
                assert!(certified(&stock, &clipped, BooleanOp::Difference).is_none());
            }
        }
    }
}
