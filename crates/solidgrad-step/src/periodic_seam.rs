//! Recover a cylindrical seam from both explicit parametric traces when
//! rounding of large STEP coordinates has moved its 3D endpoints off the rims.
use crate::entities::{
    curves::{parse_curve, StepCurve},
    parse_edge_curve, parse_oriented_edge, EntityArgs,
};
use std::collections::HashMap;
use solidgrad_step_parser::StepFile;
use solidgrad_geom::CylinderSurface;
use solidgrad_math::Point3;
use solidgrad_topo::{Topology, VertexId};

/// Only a straight, constant-u line on this very cylinder is a witness.
fn longitude(file: &StepFile, id: u64, surface: u64) -> Option<f64> {
    let pc = file.get(id)?;
    if pc.type_name != "PCURVE" || pc.entity_ref(1).ok()? != surface {
        return None;
    }
    let rep = file.get(pc.entity_ref(2).ok()?)?;
    let refs = rep.entity_ref_list(1).ok()?;
    let [line] = refs.as_slice() else { return None };
    let line = file.get(*line)?;
    if line.type_name != "LINE" {
        return None;
    }
    let origin = file.get(line.entity_ref(1).ok()?)?;
    let vector = file.get(line.entity_ref(2).ok()?)?;
    let dir = file.get(vector.entity_ref(1).ok()?)?;
    if origin.type_name != "CARTESIAN_POINT"
        || vector.type_name != "VECTOR"
        || dir.type_name != "DIRECTION"
        || vector.real(2).ok()? <= 0.
    {
        return None;
    }
    let uv = origin.real_list(1).ok()?;
    let d = dir.real_list(1).ok()?;
    if uv.len() != 2 || d.len() != 2 || d[1].abs() < 1e-12 || d[0].abs() > 1e-12 * d[1].abs() {
        return None;
    }
    Some(uv[0])
}

/// Two full rims, joined by one straight seam used in both directions.
/// Reject partial arcs, ambiguous traces and corrections larger than a
/// micron or 0.1% of the radius. No global fitting tolerance is changed.
pub(super) fn recover(
    file: &StepFile,
    surface: u64,
    cyl: &CylinderSurface,
    ids: &[u64],
    vertices: &HashMap<u64, VertexId>,
    topo: &Topology,
    mm: f64,
) -> Option<[(VertexId, Point3); 2]> {
    let mut uses = ids
        .iter()
        .map(|&id| parse_oriented_edge(file, id))
        .collect::<Result<Vec<_>, _>>()
        .ok()?;
    if uses.len() != 4 {
        return None;
    }
    if uses[0].edge_id != uses[2].edge_id {
        uses.rotate_left(1);
    }
    if uses[0].edge_id != uses[2].edge_id
        || uses[0].orientation == uses[2].orientation
        || uses[1].edge_id == uses[3].edge_id
    {
        return None;
    }
    let seam = parse_edge_curve(file, uses[0].edge_id).ok()?;
    let link = file.get(seam.curve_id)?;
    if link.type_name != "SEAM_CURVE" || seam.start_vertex_id == seam.end_vertex_id {
        return None;
    }
    let StepCurve::Line(line) = parse_curve(file, seam.curve_id).ok()? else {
        return None;
    };
    let axis = *cyl.axis.as_ref();
    if line.direction.norm() < 1e-12 || line.direction.normalize().cross(axis).norm() > 1e-9 {
        return None;
    }
    let refs = link.entity_ref_list(2).ok()?;
    let [a, b] = refs.as_slice() else { return None };
    let (u, v) = (longitude(file, *a, surface)?, longitude(file, *b, surface)?);
    let tau = std::f64::consts::TAU;
    if !u.is_finite() || !v.is_finite() || u.min(v).abs() > 1e-10 || (u.max(v) - tau).abs() > 1e-10
    {
        return None;
    }
    let radius = cyl.radius;
    let tol = crate::reconstruct::fit_tol(radius * mm) / mm;
    let limit = (0.001 / mm).min(0.001 * radius);
    if limit <= tol {
        return None;
    }
    let rim = |i: usize| {
        let edge = parse_edge_curve(file, uses[i].edge_id).ok()?;
        if edge.start_vertex_id != edge.end_vertex_id {
            return None;
        }
        let StepCurve::Circle(c) = parse_curve(file, edge.curve_id).ok()? else {
            return None;
        };
        let delta = c.center - cyl.center;
        if (c.radius - radius).abs() > tol
            || delta.cross(axis).norm() > tol
            || c.normal.as_ref().cross(axis).norm() > 1e-9
        {
            return None;
        }
        let id = edge.start_vertex_id;
        if id != seam.start_vertex_id && id != seam.end_vertex_id {
            return None;
        }
        let vertex = *vertices.get(&id)?;
        let p = c.center + *cyl.ref_dir.as_ref() * radius;
        let prior = topo.vertices[vertex].point;
        let change = (p - prior).norm();
        // Only fix a resolved mismatch at a distant placement. The
        // allowance bounds precision loss for 13 significant digits.
        let rounding = 1e-12 * c.center.coords().norm();
        if !change.is_finite()
            || change > limit.min(rounding)
            || change <= tol
            || (prior - line.origin).cross(axis).norm() > tol
        {
            return None;
        }
        Some((vertex, p))
    };
    let pair = [rim(1)?, rim(3)?];
    let span = pair[0].1 - pair[1].1;
    (pair[0].0 != pair[1].0 && span.dot(axis).abs() > tol && span.cross(axis).norm() < tol)
        .then_some(pair)
}
