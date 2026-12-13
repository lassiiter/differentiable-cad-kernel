//! Adaptive single-opening closure and rigid angular derivatives.
use vcad_kernel::vcad_kernel_booleans::{boolean_op_reported, BooleanOp, BooleanResult};
use vcad_kernel::vcad_kernel_geom::Plane;
use vcad_kernel::vcad_kernel_math::{Point3, Transform, Vec3};
use vcad_kernel::vcad_kernel_primitives::{make_cone, make_cube};
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel_diff::{
    evaluate_with_second_derivative, volume_with_second_derivative, SecondOrderSeeding, SurfaceSeed,
};

fn main() {
    for (a, b) in [(12., 26.), (26., 12.), (18., 20.)] {
        let c = make_cone(a, b, 40., 64);
        for side in [-4., 1.] {
            let mut t = make_cube(23., 8., 6.);
            let tr = Transform::translation(12., side, 17.);
            for v in t.topology.vertices.values_mut() {
                v.point = tr.apply_point(&v.point);
            }
            for p in &mut t.geometry.surfaces {
                *p = p.transform(&tr);
            }
            for op in [BooleanOp::Union, BooleanOp::Difference] {
                let (BooleanResult::BRep(s), report) = boolean_op_reported(&c, &t, op, 64).unwrap();
                assert!(report.reason.is_none() && s.topology.faces.len() == 8);
                let mut seed = SecondOrderSeeding::default();
                let axis = Vec3::z();
                // Rotate only the block. Its end planes lie inside
                // the frustum, so the two stock caps remain fixed.
                for (i, surface) in s.geometry.surfaces.iter().enumerate() {
                    let Some(p) = surface.as_any().downcast_ref::<Plane>() else {
                        continue;
                    };
                    if p.origin.z <= 0. || p.origin.z >= 40. {
                        continue;
                    }
                    let vel = axis.cross(p.origin - Point3::origin());
                    seed.velocity
                        .seed(i, SurfaceSeed::Translate { velocity: vel });
                    seed.velocity.seed(
                        i,
                        SurfaceSeed::Rotate {
                            angular_velocity: axis,
                        },
                    );
                    seed.acceleration.seed(
                        i,
                        SurfaceSeed::Translate {
                            velocity: axis.cross(vel),
                        },
                    );
                }
                for (label, chord, angle) in [
                    ("fixed", None, None),
                    ("chord", Some(0.01), None),
                    ("angle", None, Some(0.05)),
                    ("both", Some(0.002), Some(0.03)),
                ] {
                    let params = if label == "fixed" {
                        TessellationParams::from_segments(96)
                    } else {
                        TessellationParams::from_tolerances(chord, angle)
                    };
                    print!("{a} {b} {side} {op:?} {label} ");
                    let plan = match capture_plan(&s, &params) {
                        Ok(p) => p,
                        Err(e) => {
                            println!("capture {e:?}");
                            continue;
                        }
                    };
                    let mesh = match evaluate_plan(&s, &plan) {
                        Ok(m) => m,
                        Err(e) => {
                            println!("evaluate {e:?}");
                            continue;
                        }
                    };
                    print!(
                        "{} {} {} ",
                        mesh.positions.len(),
                        mesh.open_edge_count(),
                        mesh.volume()
                    );
                    if label == "both" {
                        if let Some(root) = std::env::var_os("ADAPTIVE_DUMP") {
                            use std::io::Write;
                            let path = std::path::PathBuf::from(root)
                                .join(format!("{a}_{b}_{side}_{op:?}.txt"));
                            let mut f =
                                std::io::BufWriter::new(std::fs::File::create(path).unwrap());
                            writeln!(f, "{} {}", mesh.positions.len(), mesh.triangles.len())
                                .unwrap();
                            for p in &mesh.positions {
                                writeln!(f, "{} {} {}", p.x, p.y, p.z).unwrap();
                            }
                            for [i, j, k] in &mesh.triangles {
                                writeln!(f, "{i} {j} {k}").unwrap();
                            }
                        }
                    }
                    let m = match evaluate_with_second_derivative(&s, &plan, &seed) {
                        Ok(m) => m,
                        Err(e) => {
                            println!("diff {e:?}");
                            continue;
                        }
                    };
                    let mut err: [f64; 2] = [0., 0.];
                    for (i, p) in m.positions.iter().enumerate() {
                        let vel = axis.cross(*p - Point3::origin());
                        err[0] = err[0].max((m.velocities[i] - vel).norm());
                        err[1] = err[1].max((m.accelerations[i] - axis.cross(vel)).norm());
                    }
                    let (_, v, d) = volume_with_second_derivative(&m);
                    println!("{} {} {v} {d}", err[0], err[1]);
                }
            }
        }
    }
}
