//! Check moving fan acceleration against fresh radius edits.
use vcad_kernel_diff::{
    evaluate_with_second_derivative, ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

#[test]
fn cylindrical_fan_acceleration_tracks_fresh_velocities() {
    use vcad_kernel::{
        vcad_kernel_math::{Point2, Point3},
        vcad_kernel_sketch::{SketchProfile, SketchSegment::*},
        Solid,
    };
    use vcad_kernel_math::Vec3;
    let p = Point2::new;
    let k = 0.6;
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
        let x = 12. * k - base + 0.1645811808127058;
        let cy = 5. * k - 0.4557721150877371;
        let tool = Solid::extrude(profile, Vec3::z() * (12. * k))
            .unwrap()
            .rotate(0., 0., -33.)
            .translate(x, cy, -k);
        let part = Solid::cube(12. * k, 10. * k, 10. * k)
            .try_difference(&tool)
            .unwrap();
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
        let mut centers = plan.cylinder_fans();
        let (i, _, ring) = centers.next().unwrap().unwrap();
        assert!(centers.next().is_none());
        (
            mesh.positions[i],
            mesh.velocities[i],
            mesh.accelerations[i],
            ring.len(),
        )
    };
    for rev in [false, true] {
        let (_, velocity, acceleration, degree) = evaluate(base, rev);
        assert!(acceleration.norm() > 1e-3);
        for step in [5e-7, 2.5e-7] {
            let a = evaluate(base - step, rev);
            let b = evaluate(base + step, rev);
            assert_eq!((a.3, b.3), (degree, degree));
            assert!(((b.0 - a.0) / (2. * step) - velocity).norm() < 1e-6);
            assert!(((b.1 - a.1) / (2. * step) - acceleration).norm() < 1e-6);
        }
    }
}
