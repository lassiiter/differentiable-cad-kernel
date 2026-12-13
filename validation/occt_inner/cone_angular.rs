//! Angular velocity and acceleration of a cut turning around its stock.
use vcad_kernel::vcad_kernel_booleans::{boolean_op_reported, BooleanOp, BooleanResult};
use vcad_kernel::vcad_kernel_geom::Plane;
use vcad_kernel::vcad_kernel_math::{Point3, Transform, Vec3};
use vcad_kernel::vcad_kernel_primitives::{make_cone, make_cube};
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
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
                for count in [96, 384] {
                    let plan = capture_plan(&s, &TessellationParams::from_segments(count)).unwrap();
                    let m = evaluate_with_second_derivative(&s, &plan, &seed).unwrap();
                    let mut err: [f64; 2] = [0., 0.];
                    for (i, p) in m.positions.iter().enumerate() {
                        let vel = axis.cross(*p - Point3::origin());
                        err[0] = err[0].max((m.velocities[i] - vel).norm());
                        err[1] = err[1].max((m.accelerations[i] - axis.cross(vel)).norm());
                    }
                    let (_, v, d) = volume_with_second_derivative(&m);
                    println!(
                        "{a} {b} {side} {op:?} {count} {} {} {} {v} {d}",
                        m.positions.len(),
                        err[0],
                        err[1]
                    );
                }
            }
        }
    }
}
