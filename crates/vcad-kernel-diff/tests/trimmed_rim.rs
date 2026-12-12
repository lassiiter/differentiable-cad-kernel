//! A cutter intersects the outside rim. Uniform short-arc samples between
//! the moving intersection and an ordinary grid point change azimuth.
use vcad_kernel::Solid;
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_sketch::SketchProfile;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};

#[test]
fn clipped_rim_follows_endpoint_through_second_order() {
    let build = |r| {
        let profile =
            SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
        let body = Solid::revolve(profile, Point3::origin(), Vec3::z(), 90.).unwrap();
        let x = 11.7 / 2_f64.sqrt();
        let tool = Solid::cylinder(r, 18., 32).translate(x, x, -1.);
        body.difference(&tool).as_brep().unwrap().clone()
    };
    let r = 0.9;
    for h in [0.0006, 0.0008] {
        let base = build(r);
        let mut params = TessellationParams::from_segments(192);
        params.height_segments = 2;
        let plan = capture_plan(&base, &params).unwrap();
        let mut seed = ParamSeeding::new();
        seed.seed_where(
            &base.geometry,
            |s| {
                s.as_any()
                    .downcast_ref::<CylinderSurface>()
                    .is_some_and(|c| (c.radius - r).abs() < 1e-9)
            },
            SurfaceSeed::CylinderRadius { rate: 1. },
        );
        let first = evaluate_with_sensitivity(&base, &plan, &seed).unwrap();
        let pull = |w| {
            evaluate_with_pullback(&base, &plan, w)
                .unwrap()
                .contract_checked(&seed)
                .unwrap()
        };
        let second = evaluate_with_second_derivative(
            &base,
            &plan,
            &SecondOrderSeeding {
                velocity: seed.clone(),
                acceleration: ParamSeeding::new(),
            },
        )
        .unwrap();
        let [lo, hi] = [r - h, r + h].map(|t| {
            let b = build(t);
            let fresh = capture_plan(&b, &params).unwrap();
            let frozen = evaluate_plan(&b, &plan).unwrap();
            assert_eq!(fresh.nodes.len(), plan.nodes.len());
            (fresh.base_positions, frozen.positions)
        });
        let mut weights = vec![Vec3::zeros(); plan.nodes.len()];
        let mut expected = 0.;
        let mut curved = 0;
        for station in plan.rim_samples() {
            let s = station.unwrap();
            let i = s.node;
            let p = plan.base_positions[i];
            let paired = |(fresh, frozen): &(Vec<Point3>, Vec<Point3>)| {
                let candidates: Vec<_> =
                    fresh.iter().filter(|&&q| (q - p).norm() < 0.001).collect();
                assert_eq!(candidates.len(), 1);
                assert!((*candidates[0] - frozen[i]).norm() < 1e-10);
                *candidates[0]
            };
            let (a, b) = (paired(&lo), paired(&hi));
            let v = (b - a) / (2. * h);
            let acc = ((b - p) + (a - p)) / (h * h);
            assert!((first.velocities[i] - v).norm() < 1e-6);
            assert!((second.velocities[i] - v).norm() < 1e-6);
            assert!((second.accelerations[i] - acc).norm() < 1e-5);
            // Independent second derivative. The intersection angle relative
            // to the line of centers obeys cos(phi)=(R²-d²-r²)/(2dr).
            let d = 11.7;
            let e = (Vec3::x() + Vec3::y()).normalize();
            let radial = |q: Point3| Vec3::new(q.x, q.y, 0.) - e * d;
            if (radial(p).norm() - r).abs() < 1e-8 {
                let k = (12. * 12. - d * d) / (2. * d);
                let c = k / r - r / (2. * d);
                let mut speed = 0.;
                let mut accel = 0.;
                for (j, w) in s.ends.into_iter().zip([1. - s.fraction, s.fraction]) {
                    let q = plan.base_positions[j];
                    if (q.x.hypot(q.y) - 12.).abs() < 1e-8 {
                        let sin = e.cross(radial(q)).z / r;
                        let rate = (k / (r * r) + 0.5 / d) / sin;
                        speed += w * rate;
                        accel -= w * (2. * k / r.powi(3) + c * rate * rate) / sin;
                    }
                }
                let u = radial(p) / r;
                let tangent = Vec3::z().cross(u);
                let exact = tangent * (2. * speed + r * accel) - u * (r * speed * speed);
                assert!((first.velocities[i] - u - tangent * (r * speed)).norm() < 1e-9);
                assert!((second.accelerations[i] - exact).norm() < 1e-9);
                if speed.abs() > 1e-4 {
                    curved += 1;
                }
            }
            weights[i] = Vec3::new((i as f64).cos(), (i as f64).sin(), 0.);
            expected += weights[i].dot(v);
        }
        assert!(curved > 0);
        assert!((pull(&weights) - expected).abs() < 1e-6);
    }
}
