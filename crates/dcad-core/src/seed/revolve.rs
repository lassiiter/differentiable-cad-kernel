//! First variation of line profiles swept about a moving axis.

use super::{d_atan, eval_vec3_dual, BRepSolid, DVec3, NodeOp, Plane, SurfDeriv, SurfaceKind};
use crate::{Expr, SegmentSpec};
use vcad_kernel_geom::ConeSurface;
use vcad_kernel_math::Tolerance;

/// Follow the construction order of sketch::revolve: each non-axis
/// generator contributes one support, then partial turns add two planes.
/// Leave ambiguous classifications to the topology-checked probe path.
pub(super) fn derivatives(
    node: &NodeOp,
    brep: &BRepSolid,
    theta: &[f64],
    k: usize,
) -> Option<Vec<SurfDeriv>> {
    let NodeOp::Revolve {
        profile,
        axis_origin,
        axis_dir,
        angle_deg,
    } = node
    else {
        return None;
    };
    let vector = |v| {
        eval_vec3_dual(v, theta, k)
            .ok()
            .flatten()
            .map(DVec3::from_arr)
    };
    let scalar = |v: &Expr| v.eval_dual(theta, k).ok().flatten();
    let origin = vector(&profile.origin)?;
    let ex = vector(&profile.x_dir)?.normalize()?;
    let ey = vector(&profile.y_dir)?.normalize()?;
    let center = vector(axis_origin)?;
    let axis = vector(axis_dir)?.normalize()?;
    let sweep = scalar(angle_deg)?;
    let partial = brep.topology.partial_turn.is_some();
    if !partial {
        // Even if a 360 degree sweep is stationary at this parameter,
        // nearby values can open a new seam.
        let mut used = std::collections::BTreeSet::new();
        angle_deg.collect_params(&mut used);
        if !brep.topology.material_rims || used.contains(&k) {
            return None;
        }
    }

    let points: Vec<_> = if profile.segments.is_empty() {
        profile.points.iter().collect()
    } else {
        let segments = &profile.segments;
        let mut points = Vec::with_capacity(segments.len());
        for (i, segment) in segments.iter().enumerate() {
            let SegmentSpec::Line { start, end } = segment else {
                return None;
            };
            let next = &segments[(i + 1) % segments.len()];
            if !matches!(next, SegmentSpec::Line { start, .. } if start == end) {
                return None;
            }
            points.push(start);
        }
        points
    };
    let tol = Tolerance::DEFAULT.linear;
    let mut stations = Vec::with_capacity(points.len());
    let mut reference = None;
    for [u, v] in points {
        let local = origin
            .add(ex.scale(scalar(u)?))
            .add(ey.scale(scalar(v)?))
            .sub(center);
        let z = local.dot(axis);
        let ray = local.sub(axis.scale(z));
        let on_axis = ray.real().norm() < tol;
        if !on_axis && reference.is_none() {
            reference = ray.normalize();
        }
        stations.push((ray, z, on_axis));
    }

    // A common meridian fixes the unobservable spin of an infinite
    // support. Retain that spin for the sampled wall and end planes.
    let radial = reference?;
    let a = axis.real();
    let tilt = a.cross(axis.dual());
    let omega = tilt + a * a.dot(radial.real().cross(radial.dual()));
    let mut rz = Vec::with_capacity(stations.len());
    for (ray, z, on_axis) in stations {
        let r = ray.dot(radial);
        let drift = ray.sub(radial.scale(r));
        if drift.real().norm() > 1e-9 || drift.dual().norm() > 1e-9 {
            return None;
        }
        if on_axis && (r.real.abs() > 1e-10 || r.dual.abs() > 1e-10) {
            return None;
        }
        rz.push((r, z, on_axis));
    }

    let mut surfaces = brep.geometry.surfaces.iter();
    let mut out = Vec::with_capacity(surfaces.len());
    for i in 0..rz.len() {
        let (r, z, on_axis) = rz[i];
        let (r1, z1, next_axis) = rz[(i + 1) % rz.len()];
        if on_axis && next_axis {
            continue;
        }
        let (dr, dz) = (r1 - r, z1 - z);
        let support = surfaces.next()?;
        let mut d = SurfDeriv {
            omega,
            ..SurfDeriv::default()
        };
        match support.surface_type() {
            SurfaceKind::Plane if dz.real.abs() < tol && dz.dual.abs() < 1e-10 => {
                let plane = support.as_any().downcast_ref::<Plane>()?;
                // Partial caps use an off-axis origin. Include the motion
                // of that lever arm before projecting on the plane normal.
                let foot = center.add(axis.scale(z));
                d.vel = foot.dual() + tilt.cross(plane.origin.coords() - foot.real());
                d.omega = tilt;
            }
            SurfaceKind::Cylinder if dr.real.abs() < tol && dr.dual.abs() < 1e-10 => {
                d.vel = center.dual();
                d.cyl_r = r.dual;
            }
            SurfaceKind::Cone if dr.real.abs() > tol && dz.real.abs() > tol => {
                let apex_z = z - (r / dr) * dz;
                // Rotate the actual support used by the implicit solver.
                // Reconstructing the lever arm from two nearly equal radii
                // amplifies rounding in dr before the rigid terms cancel.
                let cone = support.as_any().downcast_ref::<ConeSurface>()?;
                let arm = cone.apex.coords() - center.real();
                d.vel = center.dual() + tilt.cross(arm) + a * apex_z.dual;
                let slope = dr / dz;
                d.cone_a = slope.real.signum() * d_atan(slope).dual;
            }
            _ => return None,
        }
        out.push(d);
    }
    if partial {
        for rate in [0., sweep.dual.to_radians()] {
            let plane = surfaces.next()?.as_any().downcast_ref::<Plane>()?;
            let w = omega + a * rate;
            out.push(SurfDeriv {
                vel: center.dual() + w.cross(plane.origin.coords() - center.real()),
                omega: w,
                ..SurfDeriv::default()
            });
        }
    }
    surfaces.next().is_none().then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Capture, ProfileSpec, Program, ProgramSpec};
    use std::sync::Arc;

    fn model(sweep: Expr, cylinder: bool, explicit: bool) -> Arc<Program> {
        let p = Expr::param;
        let c = Expr::constant;
        let points = vec![
            [c(0.), c(0.)],
            [p(0), c(0.)],
            [if cylinder { p(0) } else { p(1) }, p(2)],
            [c(0.), p(2)],
        ];
        let segments = if explicit {
            points
                .iter()
                .zip(points.iter().cycle().skip(1))
                .map(|(start, end)| SegmentSpec::Line {
                    start: start.clone(),
                    end: end.clone(),
                })
                .collect()
        } else {
            vec![]
        };
        let axis = [c(0.), c(3.), c(4.)];
        let origin = [p(3), c(2.), c(-1.)];
        let profile = ProfileSpec {
            origin: origin.clone(),
            x_dir: [c(2.), c(0.), c(0.)],
            y_dir: axis.clone(),
            points: if explicit { vec![] } else { points },
            segments,
        };
        Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 5,
                param_names: ["a", "b", "h", "x", "angle"].map(String::from).to_vec(),
                nodes: vec![NodeOp::Revolve {
                    profile,
                    axis_origin: origin,
                    axis_dir: axis,
                    angle_deg: sweep,
                }],
                output: 0,
            })
            .unwrap(),
        )
    }

    #[test]
    fn turn_seeds_do_not_rebuild_stable_generators() {
        for partial in [false, true] {
            for cylinder in [false, true] {
                let angle = if partial {
                    Expr::param(4)
                } else {
                    Expr::constant(360.)
                };
                let program = model(angle, cylinder, cylinder);
                let t = vec![8., 7.9995, 18., 2., 227.5];
                let cap = Capture::new(program, t, 64, 2, None).unwrap();
                for h in [1e-3, 1e-9] {
                    let stats = cap.analytical_seeding_stats(h).unwrap();
                    assert_eq!(stats.local_probe_steps, 0);
                    assert_eq!(stats.full_fallback_params, 0);
                    assert_eq!(
                        stats.analytical_steps,
                        4 + partial as usize - cylinder as usize
                    );
                    let dx = cap.forward_velocities(3, h).unwrap();
                    let dr = cap.forward_velocities(0, h).unwrap();
                    for (i, pos) in cap.positions().iter().enumerate() {
                        let [x, y, z] = *pos;
                        let u = x - 2.;
                        let v = (y - 2.) * 0.8 - (z + 1.) * 0.6;
                        let height = (y - 2.) * 0.6 + (z + 1.) * 0.8;
                        let r = u.hypot(v);
                        let rate = if r < 1e-8 {
                            0.
                        } else if cylinder {
                            1. / r
                        } else {
                            (1. - height / 18.) / r
                        };
                        let expected = [u * rate, 0.8 * v * rate, -0.6 * v * rate];
                        for j in 0..3 {
                            assert!((dx[i][j] - [1., 0., 0.][j]).abs() < 1e-7);
                            assert!(
                                (dr[i][j] - expected[j]).abs() < 1e-6,
                                "{partial} {i} {pos:?} {:?}",
                                dr[i]
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn turn_seeds_leave_topology_transitions_to_checked_probes() {
        for (angle, t, k) in [
            (Expr::param(4), vec![8., 6., 18., 2., 360.], 4),
            (Expr::constant(360.), vec![8., 8., 18., 2., 0.], 1),
        ] {
            let program = model(angle, false, false);
            let b = program.build_brep(&t).unwrap();
            assert!(derivatives(&program.spec().nodes[0], &b, &t, k).is_none());
            let cap = Capture::new(program, t, 64, 2, None).unwrap();
            assert!(cap.forward_velocities(k, 1e-4).is_err());
        }
    }
}
