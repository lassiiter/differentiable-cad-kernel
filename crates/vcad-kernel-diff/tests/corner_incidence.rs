//! Check both ends of a cut near the cylinder incidence tolerance.
use vcad_kernel_diff::{
    evaluate_with_second_derivative, ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

#[test]
fn chord_and_circle_keep_distinct_radius_accelerations() {
    use vcad_kernel::{
        vcad_kernel_math::{Point2, Point3},
        vcad_kernel_sketch::{SketchProfile, SketchSegment::*},
        Solid,
    };
    use vcad_kernel_math::Vec3;
    let p = Point2::new;
    let radius = 1.7 * 0.75;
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
        let angle = 16_f64.to_radians();
        let d = radius * angle.cos() - 0.0003 * angle.sin() * angle.cos();
        let cy = 4.34369872154913;
        let tool = Solid::extrude(profile, Vec3::z() * 9.)
            .unwrap()
            .rotate(0., 0., -16.)
            .translate(9. - d, cy, -0.75);
        let part = Solid::cube(9., 7.5, 7.5).try_difference(&tool).unwrap();
        let b = part.as_brep().unwrap();
        let params = TessellationParams {
            circle_segments: 48,
            ..Default::default()
        };
        let plan = capture_plan(b, &params).unwrap();
        let mut seed = ParamSeeding::new();
        for (id, surface) in b.geometry.surfaces.iter().enumerate() {
            if surface.surface_type() == SurfaceKind::Cylinder {
                seed.seed(id, SurfaceSeed::CylinderRadius { rate: 1. });
            }
        }
        let mesh =
            evaluate_with_second_derivative(b, &plan, &SecondOrderSeeding::linear(seed)).unwrap();
        let span = (radius * radius - d * d).sqrt();
        for z in [0., 7.5] {
            // Only the upper point moves as the tool radius changes.
            // Its y coordinate is cy + sqrt(radius^2 - d^2).
            for (y, speed, accel) in [
                (cy - d * angle.tan(), 0., 0.),
                (cy + span, radius / span, -d * d / span.powi(3)),
            ] {
                let target = Point3::new(9., y, z);
                let i = mesh
                    .positions
                    .iter()
                    .position(|q| (*q - target).norm() < 1e-8)
                    .unwrap();
                assert!((mesh.velocities[i] - Vec3::y() * speed).norm() < 1e-7);
                assert!((mesh.accelerations[i] - Vec3::y() * accel).norm() < 1e-6);
            }
        }
    }
}
