//! Keep the sampling convention of a simple transverse through-drill.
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

struct ThroughDrill {
    wall: FaceId,
    drill: FaceId,
    lateral: Vec3,
    half_gap: f64,
}

// An axial span bounds the entire cylinder only for planar caps
// perpendicular to the axis. Three faces alone are not sufficient.
fn cap_interval(brep: &BRepSolid, wall: FaceId, cylinder: &CylinderSurface) -> Option<[f64; 2]> {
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

fn through_drill(a: &BRepSolid, b: &BRepSolid, op: BooleanOp) -> Option<ThroughDrill> {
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
    if !frame.spans(
        [lo.max(bottom), hi.min(top)],
        [start.max(first), end.min(last)],
    ) {
        return None;
    }
    let side = frame.y;
    let offset = frame.offset;
    Some(ThroughDrill {
        wall,
        drill,
        lateral: offset.signum() * side,
        half_gap: ((offset.abs() + tool.radius) / stock.radius).acos(),
    })
}

/// Only the wall pair of a verified through cut may use a complete
/// inclined intersection. Partial tools and other operations keep
/// the ordinary face intersection dispatch.
pub(super) fn wall_pair(a: &BRepSolid, b: &BRepSolid, op: BooleanOp) -> Option<(FaceId, FaceId)> {
    let cut = through_drill(a, b, op)?;
    Some((cut.wall, cut.drill))
}

/// Refine only stock rim intervals near the thin ligament. Half the
/// angle between opposing trim extrema gives a local length scale.
/// Dyadic midpoints depend only on the stock, so a moving tool selects
/// a refinement level without dragging the cap vertices along with it.
pub(super) fn freeze_stock(a: &mut BRepSolid, b: &BRepSolid, op: BooleanOp, segments: u32) {
    let Some(cut) = through_drill(a, b, op) else {
        return crate::freeze::freeze_circle_loops(a, segments);
    };
    crate::freeze::freeze_with_rim(a, segments, |center, radius, ring| {
        let pitch = std::f64::consts::TAU / crate::split::arc_segments(radius, segments) as f64;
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

pub(super) fn samples(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    pairs: &[SsiPairResult],
) -> Option<Vec<Point3>> {
    let ThroughDrill { wall, drill, .. } = through_drill(a, b, op)?;
    let (_, cuts, _, _, _) = pairs
        .iter()
        .find(|(i, _, j, _, _)| (*i, *j) == (wall, drill))?;
    if cuts.len() != 2 {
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

/// Both branches must still consist of the actual SSI vertices after
/// splitting and sewing. In particular, don't tag a partial or blind cut.
pub(super) fn verify(brep: &BRepSolid, points: &[Point3]) -> Option<[usize; 2]> {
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
    (ids.len() == points.len() && ids == tool && ids.is_subset(&stock)).then_some(pair)
}

/// Leave clearance outside each extremum to stabilize the partition
/// during small signed edits. Graded caps use the finest local pitch.
/// Try both branches together before replacing the original wall.
pub(super) fn split_wall(
    stock: &mut BRepSolid,
    cutter: &BRepSolid,
    splits: &std::collections::HashMap<FaceId, super::FaceSplits>,
) -> Option<FaceId> {
    let (_, _, _, wall) = detect_simple_cylinder(stock)?;
    let [(IntersectionCurve::Sampled(first), _, _), (IntersectionCurve::Sampled(second), _, _)] =
        splits.get(&wall)?.as_slice()
    else {
        return None;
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
    let graded = 2. * half_pitch < 0.75 * mean_pitch;
    let guide = if graded {
        let (tool, ..) = detect_simple_cylinder(cutter)?;
        vcad_kernel_geom::TransverseGuide::new(&cyl, &tool).map(|g| g.envelope(2. * half_pitch))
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
    let b = crate::cyl_band::split_patch(&mut trial, *side, second, setback, guide)?;
    if b.sub_faces.len() != 5 {
        return None;
    }
    *stock = trial;
    Some(wall)
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Transform;
    use vcad_kernel_primitives::make_cylinder;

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
            assert!(wall_pair(&stock, &tool, BooleanOp::Difference).is_some());
            assert!(wall_pair(&tool, &stock, BooleanOp::Difference).is_none());
            assert!(wall_pair(&stock, &tool, BooleanOp::Union).is_none());
            assert!(wall_pair(&stock, &tool, BooleanOp::Intersection).is_none());
            for clipped in [
                drill(angle, 3., 0.35, 8.),
                drill(angle, 10., 0.35, 1.),
                drill(angle, 10., 0.35, 15.),
                drill(angle, 10., 3.5, 8.),
                drill(angle, 10., -3.6, 8.),
                drill(angle, 10., 7., 8.),
                drill(90., 10., 0.35, 8.),
            ] {
                assert!(wall_pair(&stock, &clipped, BooleanOp::Difference).is_none());
            }
        }
    }
}
