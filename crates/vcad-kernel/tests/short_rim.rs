//! Check edge sharing and curvature at a split cylindrical wall.
#[test]
fn circular_cap_trim_survives_a_nearby_junction() {
    use vcad_kernel::{
        vcad_kernel_math::{Point2, Point3},
        vcad_kernel_sketch::{SketchProfile, SketchSegment::*},
        Solid,
    };
    use vcad_kernel_math::Vec3;
    let p = Point2::new;
    let k = 0.4;
    let base = 1.7 * k;
    let evaluate = |radius: f64, rev: bool| {
        let phi = 73_f64.to_radians();
        let mid = p(radius * phi.cos(), radius * phi.sin());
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
        let x = 12. * k - base + 0.09631997724488746;
        let cy = 5. * k - 0.037174823455967634;
        let tool = Solid::extrude(profile, Vec3::z() * (12. * k))
            .unwrap()
            .rotate(0., 0., -30.86)
            .translate(x, cy, -k);
        let part = Solid::cube(12. * k, 10. * k, 10. * k)
            .try_difference(&tool)
            .unwrap();
        let bytes =
            vcad_kernel::vcad_kernel_step::write_step_to_buffer_checked(part.as_brep().unwrap())
                .unwrap();
        let text = String::from_utf8(bytes).unwrap();
        // The cap partition splits one additional circular interval
        // per end for the reversed sketch. No interval may become a line.
        let intervals_per_end = if rev { 3 } else { 2 };
        assert_eq!(text.matches("= CIRCLE(").count(), 2 * intervals_per_end);
    };
    evaluate(base, false);
    evaluate(base, true);
}
