//! First variation of verified planar extrusions.

mod arc;
pub(crate) use arc::same_point;

use super::{eval_vec3_dual, line_loop, sketch_frame, BRepSolid, DVec3, Plane, SurfDeriv};
use super::{CoreError, ParamSeeding, SurfaceSeed};
use crate::{Expr, HoleLoopSpec, NodeOp, ProfileSpec, Program, SegmentSpec};

/// Only these transforms preserve the wall and cap reference points.
/// In particular, a planar Boolean or a faceted arc is not a sketch loop.
pub(crate) fn line_prism(program: &Program, mut node: usize) -> bool {
    let lines = |segments: &[SegmentSpec]| {
        segments
            .iter()
            .all(|s| matches!(s, SegmentSpec::Line { .. }))
    };
    loop {
        match &program.spec().nodes[node] {
            NodeOp::Translate { target, .. }
            | NodeOp::Rotate { target, .. }
            | NodeOp::RotateAxis { target, .. }
            | NodeOp::Scale { target, .. }
            | NodeOp::Mirror { target, .. } => node = *target,
            NodeOp::Extrude { profile, holes, .. } => {
                return lines(&profile.segments) && holes.iter().all(|h| lines(&h.segments))
            }
            _ => return false,
        }
    }
}

/// Numerical synthesis measures only the normal component. For an intact
/// line prism the builders preserve surface order, so the same two builds
/// also give the tangential motion of each material reference point.
pub(crate) fn restore_tangents(
    base: &BRepSolid,
    plus: &BRepSolid,
    minus: &BRepSolid,
    h: f64,
    seeds: &mut ParamSeeding,
) -> Result<(), CoreError> {
    for i in 0..base.geometry.surfaces.len() {
        let [a, b, c] = [base, plus, minus].map(|solid| {
            solid
                .geometry
                .surfaces
                .get(i)?
                .as_any()
                .downcast_ref::<Plane>()
        });
        let (Some(a), Some(b), Some(c)) = (a, b, c) else {
            return Err(CoreError::Diff(
                "line prism lost a plane during numerical synthesis".into(),
            ));
        };
        let n = *a.normal_dir.as_ref();
        let v = (b.origin - c.origin) / (2. * h);
        let velocity = v - n * n.dot(v);
        seeds.seed(i, SurfaceSeed::Translate { velocity });
    }
    Ok(())
}

/// The implicit cylinder fit removes spin about the axis. On an intact
/// sketch rail the reference direction is the start of an actual arc.
/// Its derivative along the circumferential tangent restores precisely
/// that missing component, including on a shared generator. Interior
/// samples continue to interpolate their two trim endpoints.
pub(crate) fn restore_arc_phase(
    base: &BRepSolid,
    plus: &BRepSolid,
    minus: &BRepSolid,
    h: f64,
    seeds: &mut ParamSeeding,
) -> Result<(), CoreError> {
    use super::CylinderSurface;

    let mut seen = std::collections::HashSet::new();
    for (id, face) in &base.topology.faces {
        let Some(n) = face.sketch_arc_steps else {
            continue;
        };
        let i = face.surface_index;
        let frame = |solid: &BRepSolid| {
            let wall = solid.topology.faces.get(id)?;
            if wall.surface_index != i || wall.sketch_arc_steps != Some(n)
                || wall.orientation != face.orientation
            {
                return None;
            }
            let c = solid.geometry.surfaces.get(i)?.as_any().downcast_ref::<CylinderSurface>()?;
            Some((*c.axis.as_ref(), *c.ref_dir.as_ref()))
        };
        let [Some((axis, u)), Some((ap, up)), Some((am, um))] = [base, plus, minus].map(frame) else {
            return Err(CoreError::Diff("sketch arc changed during numerical synthesis".into()));
        };
        if ap.dot(axis) <= 0. || am.dot(axis) <= 0. || up.dot(u) <= 0. || um.dot(u) <= 0. {
            return Err(CoreError::Diff("sketch arc frame lost during numerical synthesis".into()));
        }
        if seen.insert(i) {
            seeds.seed_cylinder_phase(i, 0., axis.cross(u).dot(up - um) / (2. * h));
        }
    }
    Ok(())
}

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
    if holes.is_empty()
        && profile
            .segments
            .iter()
            .any(|s| matches!(s, SegmentSpec::Arc { .. }))
    {
        return arc::derivatives(&profile.segments, frame, direction, brep, theta, k);
    }
    let surfaces = &brep.geometry.surfaces;
    let mut out = Vec::with_capacity(surfaces.len());
    let mut push = |point, normal| {
        out.push(plane(brep, out.len(), point, normal)?);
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

fn plane(brep: &BRepSolid, index: usize, point: DVec3, normal: DVec3) -> Option<SurfDeriv> {
    let plane = brep
        .geometry
        .surfaces
        .get(index)?
        .as_any()
        .downcast_ref::<Plane>()?;
    let omega = normal.real().cross(normal.dual());
    if !((plane.origin.coords() - point.real()).norm() < 1e-10
        && (*plane.normal_dir.as_ref() - normal.real()).norm() < 1e-10
        && omega.norm().is_finite()
        && point.dual().norm().is_finite())
    {
        return None;
    }
    // Only the normal's rotation affects the plane constraint.
    Some(SurfDeriv {
        vel: point.dual(),
        omega,
        ..Default::default()
    })
}
