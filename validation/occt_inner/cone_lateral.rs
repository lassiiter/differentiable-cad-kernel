//! Motion of cap generators during a lateral translation of the tool.
use vcad_kernel::vcad_kernel_booleans::{boolean_op_reported, BooleanOp, BooleanResult};
use vcad_kernel::vcad_kernel_geom::Plane;
use vcad_kernel::vcad_kernel_math::{Transform, Vec3};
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
                for (i, surface) in s.geometry.surfaces.iter().enumerate() {
                    let Some(p) = surface.as_any().downcast_ref::<Plane>() else {
                        continue;
                    };
                    if p.normal_dir.as_ref().y.abs() > 0.99 {
                        seed.velocity.seed(
                            i,
                            SurfaceSeed::Translate {
                                velocity: Vec3::y(),
                            },
                        );
                    }
                }
                for count in [96, 512] {
                    let plan = capture_plan(&s, &TessellationParams::from_segments(count)).unwrap();
                    let m = evaluate_with_second_derivative(&s, &plan, &seed).unwrap();
                    let mut err: [f64; 2] = [0., 0.];
                    let mut n = 0;
                    for ray in plan.cone_rays() {
                        let ray = ray.unwrap();
                        // azimuth = constant + weight * asin(y / section_radius)
                        // at a station whose y changes by one mm per unit.
                        let p = m.positions[ray.inputs[3]];
                        let rate = ray.weight / p.x;
                        let accel = ray.weight * p.y / p.x.powi(3);
                        let q = m.positions[ray.node];
                        let r = Vec3::new(q.x, q.y, 0.);
                        let tangent = Vec3::z().cross(r);
                        let v = tangent * rate;
                        let a = tangent * accel - r * (rate * rate);
                        err[0] = err[0].max((m.velocities[ray.node] - v).norm());
                        err[1] = err[1].max((m.accelerations[ray.node] - a).norm());
                        n += 1;
                    }
                    assert!(n > 0);
                    let (_, v, d) = volume_with_second_derivative(&m);
                    println!(
                        "{a} {b} {side} {op:?} {count} {n} {} {} {v} {d}",
                        err[0], err[1]
                    );
                }
            }
        }
    }
}
