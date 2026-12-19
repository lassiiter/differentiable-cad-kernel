//! First variation of planar extrusions with line-only outer and inner loops.

use super::{eval_vec3_dual, line_loop, sketch_frame, BRepSolid, DVec3, Plane, SurfDeriv};
use crate::{Expr, HoleLoopSpec, ProfileSpec};

pub(super) fn derivatives(
    profile: &ProfileSpec,
    direction: &[Expr; 3],
    holes: &[HoleLoopSpec],
    brep: &BRepSolid,
    theta: &[f64],
    k: usize,
) -> Option<Vec<SurfDeriv>> {
    let frame = sketch_frame(profile, theta, k)?;
    let direction = DVec3::from_arr(eval_vec3_dual(direction, theta, k).ok()??);
    let mut cap = frame[1].cross(frame[2]).normalize()?;
    let depth = cap.dot(direction).real;
    if !depth.is_finite() || depth.abs() < 1e-10 {
        return None;
    }
    if depth < 0. {
        cap = frame[2].cross(frame[1]).normalize()?;
    }
    let surfaces = &brep.geometry.surfaces;
    let mut out = Vec::with_capacity(surfaces.len());
    let mut push = |point: DVec3, normal: DVec3| {
        let plane = surfaces.get(out.len())?.as_any().downcast_ref::<Plane>()?;
        let omega = normal.real().cross(normal.dual());
        if !((plane.origin.coords() - point.real()).norm() < 1e-10
            && (*plane.normal_dir.as_ref() - normal.real()).norm() < 1e-10
            && omega.norm().is_finite()
            && point.dual().norm().is_finite())
        {
            return None;
        }
        // Only the normal's rotation affects the plane constraint.
        out.push(SurfDeriv {
            vel: point.dual(),
            omega,
            ..Default::default()
        });
        Some(())
    };

    // Both sketch builders insert bottom/top pairs, then one plane per
    // segment, outer ring first. Winding correction and negative depth
    // can reverse each traversal independently about its first point.
    let mut vertices = brep.topology.vertices.values();
    let outer = line_loop(frame, &profile.points, &profile.segments, theta, k)?;
    let start = *outer.first()?;
    let rings = std::iter::once(Some(outer)).chain(
        holes
            .iter()
            .map(|h| line_loop(frame, &h.points, &h.segments, theta, k)),
    );
    for ring in rings {
        let mut ring = ring?;
        if ring.len() < 3 {
            return None;
        }
        let second = vertices.clone().nth(2)?.point.coords();
        let matches = |p: DVec3| (p.real() - second).norm() < 1e-10;
        match (matches(ring[1]), matches(*ring.last()?)) {
            (true, false) => {}
            (false, true) => ring[1..].reverse(),
            _ => return None,
        }
        for (i, &a) in ring.iter().enumerate() {
            for p in [a, a.add(direction)] {
                let error = (vertices.next()?.point.coords() - p.real()).norm();
                if !error.is_finite() || error >= 1e-10 {
                    return None;
                }
            }
            let b = ring[(i + 1) % ring.len()];
            push(a, b.sub(a).cross(direction).normalize()?)?;
        }
    }
    // The bottom loop runs backwards but its plane uses the original
    // first point. The upper cap follows the entire extrusion vector.
    push(start, cap.scale(tang::Dual::new(-1., 0.)))?;
    push(start.add(direction), cap)?;
    (vertices.next().is_none() && out.len() == surfaces.len()).then_some(out)
}
