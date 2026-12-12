//! The cap opposite a blind cut retains a split on the radial meridian.
//! Differentiate the two witnesses x = cx ± sqrt(r² - cy²).
use vcad_kernel::Solid;
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_sketch::SketchProfile;
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

#[test]
fn blind_cut_projects_both_intersections_to_the_opposite_cap() {
    let (r, x, y) = (0.9_f64, 9.5, 0.3);
    let d = (r * r - y * y).sqrt();
    for sweep in [90., 180., 227.5] {
        let profile =
            SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
        let stock = Solid::revolve(profile, Point3::origin(), Vec3::z(), sweep).unwrap();
        let part = stock.difference(&Solid::cylinder(r, 18., 32).translate(x, y, 5.));
        let b = part.as_brep().unwrap();
        let plan = capture_plan(b, &TessellationParams::from_segments(192)).unwrap();
        for (seed, v, a) in [
            (
                SurfaceSeed::CylinderRadius { rate: 1. },
                r / d,
                -y * y / d.powi(3),
            ),
            (
                SurfaceSeed::Translate {
                    velocity: Vec3::y(),
                },
                -y / d,
                -r * r / d.powi(3),
            ),
            (
                SurfaceSeed::Translate {
                    velocity: Vec3::x(),
                },
                1.,
                0.,
            ),
        ] {
            let mut s = ParamSeeding::new();
            assert!(
                s.seed_where(
                    &b.geometry,
                    |surface| surface
                        .as_any()
                        .downcast_ref::<CylinderSurface>()
                        .is_some_and(|c| (c.radius - r).abs() < 1e-9),
                    seed
                ) > 0
            );
            let first = evaluate_with_sensitivity(b, &plan, &s).unwrap();
            let second = evaluate_with_second_derivative(
                b,
                &plan,
                &SecondOrderSeeding {
                    velocity: s.clone(),
                    acceleration: ParamSeeding::new(),
                },
            )
            .unwrap();
            for side in [-1., 1.] {
                let sign = if v == 1. { 1. } else { side };
                let p = Point3::new(x + side * d, 0., 0.);
                let i = plan
                    .base_positions
                    .iter()
                    .position(|&q| (q - p).norm() < 1e-8)
                    .unwrap();
                let mut w = vec![Vec3::zeros(); plan.nodes.len()];
                w[i] = Vec3::x();
                let rev = evaluate_with_pullback(b, &plan, &w)
                    .unwrap()
                    .contract_checked(&s)
                    .unwrap();
                assert!(
                    (rev - sign * v).abs() < 1e-8,
                    "sweep={sweep} side={side} native={rev} expected={}",
                    sign * v
                );
                assert!((first.velocities[i] - Vec3::x() * (sign * v)).norm() < 1e-8);
                assert!((second.accelerations[i] - Vec3::x() * (sign * a)).norm() < 1e-8);
            }
        }
    }
}
