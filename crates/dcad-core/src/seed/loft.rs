//! Ruled loft first variation, using the actual face loops for correspondence.

use super::{line_vertices, BRepSolid, DVec3, Plane, SurfDeriv};
use crate::ProfileSpec;
use std::collections::HashMap;
use vcad_kernel_geom::BilinearSurface;
use vcad_kernel_math::Vec3;

fn plane_motion(points: &[DVec3], plane: &Plane) -> Option<SurfDeriv> {
    let origin = *points.first()?;
    if (origin.real() - plane.origin.coords()).norm() > 1e-10 {
        return None;
    }
    // Differentiate the same local area vector as sweep::loft::loop_plane.
    let zero = DVec3::from_real_dual(Vec3::zeros(), Vec3::zeros());
    let normal = points
        .windows(2)
        .fold(zero, |sum, edge| {
            sum.add(edge[0].sub(origin).cross(edge[1].sub(origin)))
        })
        .normalize()?;
    if (normal.real() - *plane.normal_dir.as_ref()).norm() > 1e-10 {
        return None;
    }
    for point in points {
        let edge = point.sub(origin);
        let residual = edge.dot(normal);
        // A planar quad whose corners start leaving the plane can change
        // support class. Defer to the topology-checked path in that case.
        let rate = edge.dual().norm() + edge.real().norm() * normal.dual().norm();
        if residual.real.abs() > 1e-10 || residual.dual.abs() > 1e-12 * rate {
            return None;
        }
    }
    // In-plane spin cancels under the frozen plane's anchor projection.
    Some(SurfDeriv {
        vel: origin.dual(),
        omega: normal.real().cross(normal.dual()),
        ..Default::default()
    })
}

pub(super) fn derivatives(
    profiles: &[ProfileSpec],
    brep: &BRepSolid,
    theta: &[f64],
    k: usize,
) -> Option<Vec<SurfDeriv>> {
    let mut rings: Vec<_> = profiles
        .iter()
        .map(|p| line_vertices(p, theta, k))
        .collect::<Option<_>>()?;
    let topo = &brep.topology;
    // loft_ruled inserts vertices ring by ring, possibly reversing all
    // profiles about their first vertex. Verify the entire correspondence
    // before using vertex IDs to connect shared corners, sides and caps.
    let first = rings.first()?;
    let second = topo.vertices.values().nth(1)?.point.coords();
    let near_second = |p: &DVec3| (p.real() - second).norm() < 1e-10;
    match (near_second(first.get(1)?), near_second(first.last()?)) {
        (true, false) => {}
        (false, true) => {
            for ring in &mut rings {
                ring.get_mut(1..)?.reverse();
            }
        }
        _ => return None,
    }
    if rings.iter().map(Vec::len).sum::<usize>() != topo.vertices.len()
        || !rings
            .iter()
            .flatten()
            .zip(topo.vertices.values())
            .all(|(p, v)| (p.real() - v.point.coords()).norm() < 1e-10)
    {
        return None;
    }
    let vertices: HashMap<_, _> = topo
        .vertices
        .keys()
        .zip(rings.into_iter().flatten())
        .collect();
    let mut out = vec![None; brep.geometry.surfaces.len()];
    for face in topo.faces.values() {
        let points: Vec<_> = topo
            .loop_vertices(face.outer_loop)
            .iter()
            .map(|v| vertices.get(v).copied())
            .collect::<Option<_>>()?;
        let surface = brep.geometry.surfaces.get(face.surface_index)?.as_any();
        let motion = if let Some(plane) = surface.downcast_ref::<Plane>() {
            plane_motion(&points, plane)?
        } else {
            let patch = surface.downcast_ref::<BilinearSurface>()?;
            let &[a, b, c, d] = points.as_slice() else {
                return None;
            };
            let corners = [a, b, d, c];
            let base = [patch.p00, patch.p10, patch.p01, patch.p11];
            if corners
                .iter()
                .zip(base)
                .any(|(p, q)| (p.real() - q.coords()).norm() > 1e-10)
            {
                return None;
            }
            SurfDeriv {
                bilinear_corners: corners.map(DVec3::dual),
                ..Default::default()
            }
        };
        if out[face.surface_index].replace(motion).is_some() {
            return None;
        }
    }
    out.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Capture, Expr, NodeOp, Program, ProgramSpec, SegmentSpec};
    use std::sync::Arc;

    fn model(twisting: bool, explicit: bool) -> Arc<Program> {
        let p = Expr::param;
        let c = Expr::constant;
        let mul = |expr: Expr, value| Expr::Mul {
            a: expr.into(),
            b: c(value).into(),
        };
        let add = |a: Expr, b: Expr| Expr::Add {
            a: a.into(),
            b: b.into(),
        };
        let section = |upper: bool| {
            let mut points: Vec<_> = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]
                .into_iter()
                .map(|(x, y)| {
                    if !upper {
                        [c(x), c(y)]
                    } else if twisting {
                        [
                            add(mul(p(0), x), mul(p(1), -y)),
                            add(mul(p(0), y), mul(p(1), x)),
                        ]
                    } else {
                        [mul(p(0), x), mul(p(0), y)]
                    }
                })
                .collect();
            let mut segments = vec![];
            if explicit {
                segments = points
                    .iter()
                    .zip(points.iter().cycle().skip(1))
                    .map(|(start, end)| SegmentSpec::Line {
                        start: start.clone(),
                        end: end.clone(),
                    })
                    .collect();
                points.clear();
            }
            ProfileSpec {
                origin: [c(0.), c(0.), if upper { p(2) } else { c(0.) }],
                x_dir: [c(2.), c(0.), c(0.)],
                y_dir: [c(0.), c(3.), c(0.)],
                points,
                segments,
            }
        };
        Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 3,
                param_names: ["scale", "twist", "height"].map(String::from).to_vec(),
                nodes: vec![NodeOp::Loft {
                    profiles: vec![section(false), section(true)],
                    closed: false,
                }],
                output: 0,
            })
            .unwrap(),
        )
    }

    #[test]
    fn smooth_loft_seeds_never_probe_an_adjacent_singularity() {
        for r in [2., -2.] {
            let program = model(true, r < 0.);
            for k in [1e-7, 1e-6, 1e-5, 1e-4, 0.01, 0.1, 0.5] {
                if r < 0. && k < 1e-5 {
                    continue;
                }
                let cap = Capture::new(program.clone(), vec![r, k, 10.], 32, 2, None).unwrap();
                for step in [1e-4, 1e-6, 1e-8] {
                    let stats = cap.analytical_seeding_stats(step).unwrap();
                    assert_eq!(stats.local_probe_steps, 0);
                    assert_eq!(stats.full_fallback_params, 0);
                    assert_eq!(stats.analytical_steps, 3);
                }
            }
        }
    }

    #[test]
    fn planar_taper_keeps_its_supports_when_height_is_negative() {
        let cap = Capture::new(model(false, true), vec![2., 0., -10.], 32, 2, None).unwrap();
        let stats = cap.analytical_seeding_stats(1e-4).unwrap();
        assert_eq!(stats.local_probe_steps, 0);
        assert_eq!(stats.full_fallback_params, 0);
        assert_eq!(stats.analytical_steps, 2);
        let velocities = cap.forward_velocities(0, 1e-4).unwrap();
        for (&[x, y, z], [dx, dy, dz]) in cap.positions().iter().zip(velocities) {
            let weight = -z / 10.;
            let scale = weight / (1. + weight);
            assert!((dx - scale * x).abs() < 1e-10);
            assert!((dy - scale * y).abs() < 1e-10);
            assert!(dz.abs() < 1e-10);
        }
    }
}
