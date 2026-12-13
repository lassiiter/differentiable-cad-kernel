//! Translate an adaptive cone cut, reseeding the tool planes only.
use vcad_kernel::vcad_kernel_booleans::{boolean_op_reported, BooleanOp, BooleanResult};
use vcad_kernel::vcad_kernel_geom::Plane;
use vcad_kernel::vcad_kernel_math::{Transform, Vec3};
use vcad_kernel::vcad_kernel_primitives::{make_cone, make_cube, BRepSolid};
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel_diff::{
    evaluate_with_second_derivative, volume_with_second_derivative, SecondOrderSeeding, SurfaceSeed,
};

fn result(c: &BRepSolid, op: BooleanOp, y: f64, z: f64) -> BRepSolid {
    let mut t = make_cube(23., 8., 6.);
    let tr = Transform::translation(12., y, z);
    for v in t.topology.vertices.values_mut() {
        v.point = tr.apply_point(&v.point);
    }
    for p in &mut t.geometry.surfaces {
        *p = p.transform(&tr);
    }
    let (BooleanResult::BRep(s), report) = boolean_op_reported(c, &t, op, 64).unwrap();
    assert!(report.reason.is_none() && s.topology.faces.len() == 8);
    *s
}

fn main() {
    let params = TessellationParams::from_tolerances(Some(0.002), Some(0.03));
    for (a, b) in [(12., 26.), (26., 12.), (18., 20.)] {
        let c = make_cone(a, b, 40., 64);
        for side in [-4., 1.] {
            for op in [BooleanOp::Union, BooleanOp::Difference] {
                let s = result(&c, op, side, 17.);
                let plan = capture_plan(&s, &params).unwrap();
                for (label, velocity) in [("y", Vec3::y()), ("z", Vec3::z())] {
                    let mut seed = SecondOrderSeeding::default();
                    for (i, surface) in s.geometry.surfaces.iter().enumerate() {
                        let Some(p) = surface.as_any().downcast_ref::<Plane>() else {
                            continue;
                        };
                        if p.origin.z > 0. && p.origin.z < 40. {
                            seed.velocity.seed(i, SurfaceSeed::Translate { velocity });
                        }
                    }
                    let jet = evaluate_with_second_derivative(&s, &plan, &seed).unwrap();
                    let (v, d, dd) = volume_with_second_derivative(&jet);
                    for h in [0.01, 0.005] {
                        let rebuild = |step: f64| {
                            let b =
                                result(&c, op, side + step * velocity.y, 17. + step * velocity.z);
                            let p = capture_plan(&b, &params).unwrap();
                            let m = evaluate_plan(&b, &p).unwrap();
                            assert_eq!(m.open_edge_count(), 0);
                            (m.volume(), m.positions.len(), p.triangles == plan.triangles)
                        };
                        let (lo, n0, same0) = rebuild(-h);
                        let (hi, n1, same1) = rebuild(h);
                        println!("{a} {b} {side} {op:?} {label} {h} {v} {d} {dd} {lo} {hi} {n0} {} {n1} {same0} {same1}",jet.positions.len());
                    }
                }
            }
        }
    }
}
