//! Keep the sampling convention of a simple transverse through-drill.
//! Surface types alone cannot distinguish these stations from an
//! imported trim or from samples introduced by another split.

use super::{BooleanOp, SsiPairResult};
use crate::cyl_cyl::detect_simple_cylinder;
use crate::split::VertexLookup;
use crate::ssi::IntersectionCurve;
use std::collections::{BTreeMap, BTreeSet};
use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_math::Point3;
use vcad_kernel_primitives::BRepSolid;

pub(super) fn samples(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    pairs: &[SsiPairResult],
) -> Option<Vec<Point3>> {
    if op != BooleanOp::Difference {
        return None;
    }
    let (stock, lo, hi, wall) = detect_simple_cylinder(a)?;
    let (tool, start, end, drill) = detect_simple_cylinder(b)?;
    let z = *stock.axis.as_ref();
    let x = *tool.axis.as_ref();
    let d = tool.center - stock.center;
    if z.dot(x).abs() > 1e-12
        || d.dot(z.cross(x)).abs() + tool.radius >= stock.radius * (1. - 1e-9)
        || d.dot(z) - tool.radius <= lo
        || d.dot(z) + tool.radius >= hi
        || d.dot(x) + start >= -stock.radius
        || d.dot(x) + end <= stock.radius
    {
        return None;
    }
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
