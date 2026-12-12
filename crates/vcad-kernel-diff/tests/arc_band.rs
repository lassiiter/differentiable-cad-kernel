//! Independent five-lobe case for reentrant arc-fillets.
use std::f64::consts::{PI, TAU};
use vcad_kernel::Solid;
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_geom::TorusSurface;
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_sketch::{SketchProfile, SketchSegment};
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan, NodeRecipe},
    TessellationParams,
};

const N: usize = 5;
const H: f64 = 14.;
const R: f64 = 2.3;

fn stock() -> Solid {
    let p = |k: f64, scale: f64| {
        let phi = k * TAU / N as f64;
        Point2::new(scale * phi.cos(), scale * phi.sin())
    };
    let segments = (0..N)
        .map(|i| SketchSegment::Arc {
            start: p(i as f64, 20.),
            end: p(((i + 1) % N) as f64, 20.),
            center: p(i as f64 + 0.5, 12.),
            ccw: true,
        })
        .collect();
    let profile = SketchProfile::new(Point3::origin(), Vec3::x(), Vec3::y(), segments).unwrap();
    Solid::extrude(profile, Vec3::z() * H).unwrap()
}

fn build(r: f64) -> BRepSolid {
    let body = stock().fillet(r).unwrap();
    let b = body.as_brep().unwrap();
    assert_eq!(b.topology.faces.len(), 6 * N + 2);
    assert!(b.topology.half_edges.iter().all(|(_, e)| e.twin.is_some()));
    b.clone()
}

#[test]
fn tangent_bands_move_with_the_sector_and_both_meridians() {
    let b = build(R);
    let mut settings = TessellationParams::from_segments(24);
    settings.height_segments = 3;
    let plan = capture_plan(&b, &settings).unwrap();
    assert!(plan
        .nodes
        .iter()
        .any(|n| matches!(n, NodeRecipe::TangentBand(_))));
    assert!(plan
        .nodes
        .iter()
        .any(|n| matches!(n, NodeRecipe::Ruling { .. })));
    let mut seeds = SecondOrderSeeding::default();
    // Symmetry puts each new center on the corner bisector, at
    // 12 cos(phi) + sqrt((wall_radius + r)^2 - (12 sin(phi))^2).
    let phi = PI / N as f64;
    let side = 12. * phi.sin();
    let wall = ((20. - 12. * phi.cos()).powi(2) + side * side).sqrt();
    let a = ((wall + R).powi(2) - side * side).sqrt();
    for (i, s) in b.geometry.surfaces.iter().enumerate() {
        let Some(t) = s.as_any().downcast_ref::<TorusSurface>() else {
            continue;
        };
        let mut v = -*t.axis.as_ref();
        let inner = (t.major_radius - 2. * R).abs() < 1e-8;
        if inner {
            let bisector = Vec3::new(t.center.x, t.center.y, 0.).normalize();
            v += bisector * ((wall + R) / a);
            seeds.acceleration.seed(
                i,
                SurfaceSeed::Translate {
                    velocity: bisector * (-side * side / a.powi(3)),
                },
            );
        }
        seeds
            .velocity
            .seed(i, SurfaceSeed::Translate { velocity: v });
        seeds.velocity.seed(
            i,
            SurfaceSeed::TorusMajorRadius {
                rate: if inner { 2. } else { -1. },
            },
        );
        seeds
            .velocity
            .seed(i, SurfaceSeed::TorusMinorRadius { rate: 1. });
    }
    let fwd = evaluate_with_sensitivity(&b, &plan, &seeds.velocity).unwrap();
    let second = evaluate_with_second_derivative(&b, &plan, &seeds).unwrap();
    let h = 1e-4;
    let minus = evaluate_plan(&build(R - h), &plan).unwrap();
    let plus = evaluate_plan(&build(R + h), &plan).unwrap();
    let mut weights = Vec::new();
    let mut projected = 0.;
    let mut first_max = 0.0_f64;
    let mut second_max = 0.0_f64;
    for (i, &p) in fwd.positions.iter().enumerate() {
        let left = p - minus.positions[i];
        let right = plus.positions[i] - p;
        let fd = (left + right) / (2. * h);
        let accel = (right - left) / (h * h);
        first_max = first_max.max((fd - fwd.velocities[i]).norm());
        second_max = second_max.max((accel - second.accelerations[i]).norm());
        assert!((fwd.velocities[i] - second.velocities[i]).norm() < 1e-10);
        let w = Vec3::new(
            (i as f64).cos(),
            (i as f64 * 2.3).sin(),
            (i as f64 * 0.3).cos(),
        );
        projected += fd.dot(w);
        weights.push(w);
    }
    let rev = evaluate_with_pullback(&b, &plan, &weights)
        .unwrap()
        .contract_checked(&seeds.velocity)
        .unwrap();
    println!(
        "nodes={} velocity_max={first_max:e} acceleration_max={second_max:e} projection_delta={:e}",
        weights.len(),
        (rev - projected).abs()
    );
    assert!(first_max < 1e-7);
    assert!(second_max < 1e-5);
    assert!((rev - projected).abs() < 1e-6);
}

#[test]
fn reject_overlapping_rims() {
    assert!(stock().fillet(H * 0.51).is_err());
}
