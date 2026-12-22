//! Exact plane motion for constant box chamfers.

use super::{surfaces_identical, BRepSolid, NodeOp, Plane, Point3, Program, SurfDeriv, Vec3, D};
use crate::expr::eval_vec3;
use crate::program::EdgeQuerySpec;
use std::f64::consts::FRAC_1_SQRT_2;

/// Only rigidly placed boxes stay rectangular under edits. A general
/// solid could happen to have right angles just at the current parameters.
pub(crate) fn rigid_box(program: &Program, mut id: usize) -> bool {
    loop {
        match &program.spec().nodes[id] {
            NodeOp::Cube { .. } => return true,
            NodeOp::Translate { target, .. }
            | NodeOp::Rotate { target, .. }
            | NodeOp::RotateAxis { target, .. } => id = *target,
            _ => return false,
        }
    }
}

/// The matched edges of one box selection.
pub(crate) fn stable(source: &BRepSolid, query: &EdgeQuerySpec, theta: &[f64]) -> Option<usize> {
    let count = selected(source, query, theta)?;
    (count == 4 || !matches!(query, EdgeQuerySpec::Direction { .. })).then_some(count)
}

/// Leave ties, moving hints and angular boundaries to the local probe.
pub(super) fn selected(source: &BRepSolid, query: &EdgeQuerySpec, theta: &[f64]) -> Option<usize> {
    let t = &source.topology;
    let edges = t.edges.values().map(|edge| {
        let he = &t.half_edges[edge.half_edge];
        let a = t.vertices[he.origin].point;
        let b = t.vertices[t.half_edges[he.twin?].origin].point;
        Some((a, b - a))
    });
    match query {
        EdgeQuerySpec::Near { point } => {
            let [x, y, z] = eval_vec3(point, theta).ok()?;
            let p = Point3::new(x, y, z);
            let mut best = f64::INFINITY;
            let mut next = best;
            for edge in edges {
                let (a, v) = edge?;
                let u = ((p - a).dot(v) / v.norm_squared()).clamp(0., 1.);
                let dist = (p - (a + v * u)).norm();
                if dist < best {
                    next = best;
                    best = dist;
                } else {
                    next = next.min(dist);
                }
            }
            (next - best > 1e-8 * (1. + best)).then_some(1)
        }
        EdgeQuerySpec::Direction { axis, tol_deg } => {
            let [x, y, z] = eval_vec3(axis, theta).ok()?;
            let dir = Vec3::new(x, y, z).normalize();
            let limit = tol_deg.eval(theta).ok()?.clamp(0., 90.).to_radians().cos();
            let mut count = 0;
            for edge in edges {
                let (_, v) = edge?;
                let margin = v.normalize().dot(dir).abs() - limit;
                if margin.abs() < 1e-10 {
                    return None;
                }
                count += usize::from(margin > 0.);
            }
            Some(count)
        }
        EdgeQuerySpec::Named { .. } => Some(1),
        EdgeQuerySpec::All => None,
    }
}

pub(super) fn derivatives(
    source: &BRepSolid,
    result: &BRepSolid,
    previous: Option<&[SurfDeriv]>,
    setback: D,
    query: &EdgeQuerySpec,
    theta: &[f64],
) -> Option<Vec<SurfDeriv>> {
    if matches!(query, EdgeQuerySpec::All) {
        return all_derivatives(source, result, previous, setback);
    }
    let stock = &source.geometry.surfaces;
    let out = &result.geometry.surfaces;
    let t = &result.topology;
    if stock.len() != 6
        || out.len() != 6 + stable(source, query, theta)?
        || t.faces.len() != out.len()
    {
        return None;
    }
    let mut seeds = Vec::with_capacity(out.len());
    for (i, face) in t.solid_faces(result.solid_id).enumerate() {
        let f = &t.faces[face];
        if f.surface_index != i || !f.inner_loops.is_empty() {
            return None;
        }
        let plane = out[i].as_any().downcast_ref::<Plane>()?;
        if i < 6 {
            if !surfaces_identical(stock[i].as_ref(), plane) {
                return None;
            }
            seeds.push(match previous {
                None => SurfDeriv::default(),
                Some(ds) => ds.get(i)?.clone(),
            });
            continue;
        }

        // Find the two support walls through the bevel's actual twins.
        // The other two neighbors are end caps perpendicular to the bevel.
        let n = *plane.normal_dir.as_ref();
        let mut sum = Vec3::zeros();
        let mut dn = Vec3::zeros();
        let mut speed = -setback.dual;
        let mut residual = setback.real;
        let mut supports = 0;
        for he in t.loop_half_edges(f.outer_loop) {
            let twin = t.half_edges[he].twin?;
            let adjacent = t.loops[t.half_edges[twin].loop_id?].face?;
            let j = t.faces[adjacent].surface_index;
            let wall = stock.get(j)?.as_any().downcast_ref::<Plane>()?;
            let a = *wall.normal_dir.as_ref();
            if a.dot(n).abs() < 1e-10 {
                continue;
            }
            if (a.dot(n) - FRAC_1_SQRT_2).abs() > 1e-10 {
                return None;
            }
            // Differentiate a·(P-A) + b·(P-B) + setback = 0 at the
            // bevel origin. Tangential motion and normal spin are gauge.
            let d = &seeds[j];
            let delta = plane.origin - wall.origin;
            speed += a.dot(d.vel + d.omega.cross(delta));
            residual += a.dot(delta);
            sum += a;
            dn += d.omega.cross(a);
            supports += 1;
        }
        if supports != 2
            || (sum * FRAC_1_SQRT_2 - n).norm() > 1e-10
            || residual.abs() > 1e-10 * (1. + setback.real)
        {
            return None;
        }
        seeds.push(SurfDeriv {
            vel: n * (speed * FRAC_1_SQRT_2),
            omega: n.cross(dn * FRAC_1_SQRT_2),
            ..Default::default()
        });
    }
    (seeds.len() == out.len()).then_some(seeds)
}

/// Every face of the fully chamfered box has a unique set of supporting
/// stock walls. For m = 1, 2, 3 (wall, bevel, corner) the equation is
///   sum_i n_i · (P - O_i) + (m - 1) d = 0.
/// The wall normals are orthonormal. Recover the supports from the
/// actual oriented planes, including their offsets, independently of
/// how the corner loops were ordered or where their origins were placed.
pub(super) fn all_derivatives(
    source: &BRepSolid,
    result: &BRepSolid,
    previous: Option<&[SurfDeriv]>,
    setback: D,
) -> Option<Vec<SurfDeriv>> {
    let stock = &source.geometry.surfaces;
    let out = &result.geometry.surfaces;
    let t = &result.topology;
    if stock.len() != 6
        || out.len() != 26
        || t.faces.len() != 26
        || t.vertices.len() != 24
        || t.edges.len() != 48
    {
        return None;
    }
    let mut seen = [false; 64];
    let mut counts = [0; 4];
    let mut seeds = Vec::with_capacity(26);
    for surface in out {
        let plane = surface.as_any().downcast_ref::<Plane>()?;
        let n = *plane.normal_dir.as_ref();
        let mut mask = 0usize;
        let mut sum = Vec3::zeros();
        let mut rate = Vec3::zeros();
        let mut residual = 0.;
        let mut speed = 0.;
        for (i, parent) in stock.iter().enumerate() {
            let wall = parent.as_any().downcast_ref::<Plane>()?;
            let a = *wall.normal_dir.as_ref();
            // The smallest nonzero positive projection is 1/sqrt(3).
            if n.dot(a) < 0.5 {
                continue;
            }
            mask |= 1 << i;
            let delta = plane.origin - wall.origin;
            sum += a;
            residual += a.dot(delta);
            if let Some(ds) = previous {
                let d = ds.get(i)?;
                speed += a.dot(d.vel + d.omega.cross(delta));
                rate += d.omega.cross(a);
            }
        }
        let m = mask.count_ones() as usize;
        if !(1..=3).contains(&m) || seen[mask] {
            return None;
        }
        let scale = (m as f64).sqrt();
        let offsets = (m - 1) as f64;
        if (sum / scale - n).norm() > 1e-10
            || (residual + offsets * setback.real).abs() > 1e-10 * (1. + setback.real)
        {
            return None;
        }
        seen[mask] = true;
        counts[m] += 1;
        seeds.push(SurfDeriv {
            vel: n * ((speed - offsets * setback.dual) / scale),
            omega: n.cross(rate / scale),
            ..Default::default()
        });
    }
    (counts == [0, 6, 12, 8]).then_some(seeds)
}
