//! A close partition point must still belong to the same cap on replay.
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan, FrozenError},
    TessellationParams,
};

#[test]
fn replay_rechecks_cap_support_on_a_short_edge() {
    use vcad_kernel::{
        vcad_kernel_booleans::{boolean_op, BooleanOp, BooleanResult},
        vcad_kernel_math::{Point2, Point3},
        vcad_kernel_sketch::{SketchProfile, SketchSegment::*},
        Solid,
    };
    use vcad_kernel_math::Vec3;
    let p = Point2::new;
    let k = 0.6;
    let radius = 1.7 * k;
    let phi = 73_f64.to_radians();
    let mid = p(radius * phi.cos(), radius * phi.sin());
    for rev in [false, true] {
        let r = if rev { -radius } else { radius };
        let segments = vec![
            Arc {
                start: p(r, 0.),
                end: mid,
                center: p(0., 0.),
                ccw: !rev,
            },
            Arc {
                start: mid,
                end: p(-r, 0.),
                center: p(0., 0.),
                ccw: !rev,
            },
            Line {
                start: p(-r, 0.),
                end: p(r, 0.),
            },
        ];
        let profile =
            SketchProfile::new(Point3::new(0., 0., 0.), Vec3::x(), Vec3::y(), segments).unwrap();
        let angle = 33_f64.to_radians();
        let cx = 12. * k - radius + 0.1645811808127058;
        let cy = 5. * k - 0.4557721150877371;
        let tool = Solid::extrude(profile, Vec3::z() * (12. * k))
            .unwrap()
            .rotate(0., 0., -33.)
            .translate(cx, cy, -k);
        let stock = Solid::cube(12. * k, 10. * k, 10. * k);
        let part = stock.try_difference(&tool).unwrap();
        let paired = part.as_brep().unwrap();
        let corner = Point3::new(cx - radius * angle.cos(), cy + radius * angle.sin(), 0.);
        assert!(paired.topology.split_arc_opening);
        assert!(paired
            .topology
            .vertices
            .values()
            .all(|v| !(0.0007..0.0008).contains(&(v.point - corner).norm())));

        // Without original sketch rails the general Boolean still
        // produces the short cap subdivision. Exercise its matcher.
        let mut unmarked = tool.as_brep().unwrap().clone();
        for f in unmarked.topology.faces.values_mut() {
            f.sketch_arc_steps = None;
        }
        let BooleanResult::BRep(mut b) = boolean_op(
            stock.as_brep().unwrap(),
            &unmarked,
            BooleanOp::Difference,
            32,
        )
        .unwrap();
        assert!(!b.topology.split_arc_opening);
        let params = TessellationParams {
            circle_segments: 48,
            ..Default::default()
        };
        evaluate_plan(paired, &capture_plan(paired, &params).unwrap()).unwrap();
        let plan = capture_plan(&b, &params).unwrap();
        evaluate_plan(&b, &plan).unwrap();

        // Keep the connectivity and distance within the match tolerance.
        // Moving the neighboring partition off its plane must invalidate
        // the evidence that allowed the matcher to skip it.
        let t = &mut b.topology;
        let mut close = t
            .solid_faces(b.solid_id)
            .into_iter()
            .flat_map(|f| t.loop_vertices(t.faces[f].outer_loop))
            .filter(|v| (0.0007..0.0008).contains(&(t.vertices[*v].point - corner).norm()))
            .collect::<std::collections::HashSet<_>>();
        assert_eq!(close.len(), 1);
        let split = close.drain().next().unwrap();
        t.vertices[split].point.z += 1e-5;
        assert!(matches!(
            evaluate_plan(&b, &plan),
            Err(FrozenError::CorrespondenceLost { .. })
        ));
    }
}
