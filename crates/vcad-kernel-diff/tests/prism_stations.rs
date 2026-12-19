//! Sliding a sketch station changes a material point even if its walls stay fixed.
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity, DiffError,
    SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_sketch::{extrude, SketchProfile, SketchSegment};
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

#[test]
fn station_seed_requires_provenance_and_consistent_supports() {
    let points =
        [(0., 0.), (4., 0.), (10., 0.), (10., 6.), (0., 6.)].map(|(x, y)| Point2::new(x, y));
    let segments = (0..points.len())
        .map(|i| SketchSegment::Line {
            start: points[i],
            end: points[(i + 1) % points.len()],
        })
        .collect();
    let sketch = SketchProfile::new(Point3::origin(), Vec3::x(), Vec3::y(), segments).unwrap();
    let brep = extrude(&sketch, Vec3::z() * 5.).unwrap();
    let mut plan = capture_plan(&brep, &TessellationParams::from_segments(32)).unwrap();
    let mut seeds = SecondOrderSeeding::default();
    let shift = |v| SurfaceSeed::Translate {
        velocity: Vec3::x() * v,
    };
    // x(t) = 4 + 2t + 3t². The outgoing wall starts at the station.
    seeds.velocity.seed(1, shift(2.));
    seeds.acceleration.seed(1, shift(6.));
    let generic = evaluate_with_sensitivity(&brep, &plan, &seeds.velocity).unwrap();
    assert!(generic.velocities.iter().all(|v| v.norm() < 1e-12));

    plan.line_prism = true;
    let mesh = evaluate_with_second_derivative(&brep, &plan, &seeds).unwrap();
    let mut loads = vec![Vec3::zeros(); mesh.positions.len()];
    let mut count = 0;
    for (i, p) in mesh.positions.iter().enumerate() {
        if (p.x - 4.).abs() < 1e-12 {
            count += 1;
            loads[i] = Vec3::x();
            assert!((mesh.velocities[i] - Vec3::x() * 2.).norm() < 1e-12);
            assert!((mesh.accelerations[i] - Vec3::x() * 6.).norm() < 1e-12);
        }
    }
    assert_eq!(count, 2);
    let cot = evaluate_with_pullback(&brep, &plan, &loads).unwrap();
    assert!((cot.contract_checked(&seeds.velocity).unwrap() - 4.).abs() < 1e-12);

    // The incoming plane alone moves normal to the span. No velocity
    // satisfies both the material point and its supporting planes.
    seeds.velocity.seed(
        0,
        SurfaceSeed::Translate {
            velocity: Vec3::y(),
        },
    );
    assert!(matches!(
        evaluate_with_sensitivity(&brep, &plan, &seeds.velocity),
        Err(DiffError::InconsistentConstraints { .. })
    ));
    assert!(matches!(
        cot.contract_checked(&seeds.velocity),
        Err(DiffError::InconsistentConstraints { .. })
    ));
}
