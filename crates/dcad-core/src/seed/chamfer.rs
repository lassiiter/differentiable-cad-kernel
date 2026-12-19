//! Exact plane motion for constant, non-intersecting box chamfers.

use super::{surfaces_identical, BRepSolid, NodeOp, Plane, Point3, Program, SurfDeriv, Vec3, D};
use crate::expr::eval_vec3;
use crate::program::EdgeQuerySpec;
use std::f64::consts::FRAC_1_SQRT_2;

/// Only rigidly placed boxes stay rectangular under edits. A general
/// solid could happen to have right angles just at the current parameters.
pub(super) fn rigid_box(program: &Program, mut id: usize) -> bool {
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

/// Leave ties, moving hints and angular boundaries to the local probe.
fn stable(source: &BRepSolid, query: &EdgeQuerySpec, theta: &[f64]) -> Option<usize> {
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
            (count == 4).then_some(4)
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
