//! The circular floor must survive sewing on either side of the stock axis.

use vcad_kernel_booleans::{boolean_op_reported_exact, BooleanOp, BooleanResult};
use vcad_kernel_math::Transform;
use vcad_kernel_primitives::make_cylinder;

#[test]
fn centered_floor_keeps_one_rim() {
    let stock = make_cylinder(5., 16., 48);
    for angle in [0., 1e-6_f64, -5e-6, 30.] {
        for depth in [0., 1e-6, -1e-6] {
            let mut b = make_cylinder(1.5, 10. + depth, 48);
            let t = Transform::translation(0., 0., 8.)
                .then(&Transform::rotation_y((90. - angle).to_radians()))
                .then(&Transform::translation(0., 0., -10.));
            for (_, v) in &mut b.topology.vertices {
                v.point = t.apply_point(&v.point);
            }
            for s in &mut b.geometry.surfaces {
                *s = s.transform(&t);
            }
            let (BooleanResult::BRep(body), report) =
                boolean_op_reported_exact(&stock, &b, BooleanOp::Difference, 48)
                    .unwrap_or_else(|err| panic!("{angle} {depth} {err:?}"));
            assert!(!report.degraded_p());
            assert!(body.topology.transverse_drill.is_some());
        }
    }
}
