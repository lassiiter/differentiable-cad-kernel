//! Trace one cap-to-wall opening. Global work counters require an isolated test.
#![cfg(feature = "architecture-trace")]

use solidgrad_core::{trace, Capture, Program};

#[test]
fn transverse_slot_uses_the_same_native_records_for_mesh_and_integrals() {
    check_frozen_build_counts();
    check_short_slot_work();
    for shift in [6.1, 6.0001] {
        let p = Program::from_json(include_str!("fixtures/slot_inertia.json")).unwrap();
        let cap = Capture::new(p.into(), vec![1., 6., 0., shift], 48, 2, None).unwrap();
        trace::take();
        let moments = cap.plate_moments_jacobian().unwrap();
        let inertia = cap.plate_inertia_jacobian().unwrap();
        let first = trace::take();
        assert_eq!(first.moment_columns, 8);
        assert_eq!(first.slot_transfers, 8 * 12);
        assert_eq!(first.surface_comparisons, 0);
        assert_eq!(
            first.full_builds + first.local_probes + first.output_probes + first.built_nodes,
            0
        );
        let half = (1. - (7. - shift).powi(2)).sqrt();
        assert!((moments[3][0] - 20. * half).abs() < 1e-10);
        let load = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5];
        let grad = cap.plate_inertia_pullback(load).unwrap();
        let work = trace::take();
        assert_eq!(work.graph_reverse, [4, 3, 2, 1, 0]);
        assert!(work.scalar_reverse > 0);
        assert_eq!(
            work,
            trace::Work {
                graph_reverse: work.graph_reverse.clone(),
                scalar_reverse: work.scalar_reverse,
                ..Default::default()
            }
        );
        for (row, g) in inertia.iter().zip(grad) {
            let dot: f64 = row.iter().zip(load).map(|(x, y)| x * y).sum();
            assert!((g - dot).abs() < 1e-8);
        }
        let velocities = cap.forward_velocities(3, 1e-6).unwrap();
        let mesh = trace::take();
        assert_eq!(mesh.slot_transfers, 12);
        assert_eq!(mesh.surface_comparisons, 0);
        assert_eq!(
            mesh.full_builds + mesh.local_probes + mesh.output_probes + mesh.built_nodes,
            0
        );
        let mut count = 0;
        for (p, v) in cap.positions().iter().zip(velocities) {
            if (p[0] - 20.).abs() < 1e-10 && (p[1] - 7.5).abs() < 1. {
                assert!(v[0].abs() < 1e-9);
                assert!((v[1] * (p[1] - 7.5) - (7. - shift)).abs() < 1e-9);
                count += 1;
            }
        }
        assert_eq!(count, 4);
    }
}

// Exercise the normal path, recovery and a vetoed change in connectivity
// in the same isolated process as the derivative counters above.
fn check_frozen_build_counts() {
    let p = Program::from_json(include_str!("fixtures/slot_inertia.json")).unwrap();
    let p = std::sync::Arc::new(p);
    let theta = |gap: f64| {
        let a = (0.9999 - gap).acos();
        vec![1., 6., a.to_degrees(), 10. - 0.9999 - 3. * a.cos()]
    };
    for n in [48, 128] {
        let cap = Capture::new(p.clone(), theta(0.), n, 2, None).unwrap();
        for (gap, checks) in [(0., 0), (-2e-5, 1), (0., 0)] {
            for evaluate in [
                Capture::evaluate_frozen_at,
                Capture::evaluate_frozen_normals_at,
            ] {
                trace::take();
                let result = evaluate(&cap, &theta(gap));
                let work = trace::take();
                assert_eq!(result.is_ok(), n == 48 || checks == 0);
                assert_eq!(work.full_builds, 1);
                assert_eq!(work.slot_recaptures, checks);
                assert_eq!(work.local_probes + work.output_probes, 0);
            }
        }
    }
}

// One chord needs a connectivity check on edits, never in the derivative.
fn check_short_slot_work() {
    let p = Program::from_json(include_str!("fixtures/slot_inertia.json")).unwrap();
    let a = 15_f64.to_radians();
    let theta = |dx| vec![1., 6., 15., 10. - a.sin() - 3. * a.cos() + dx];
    let h = Capture::new(p.into(), theta(-5e-7), 48, 2, None).unwrap();
    trace::take();
    h.plate_inertia_jacobian().unwrap();
    h.forward_velocities(3, 1e-6).unwrap();
    h.backward(&vec![[1., -2., 3.]; h.positions().len()], 1e-6)
        .unwrap();
    let work = trace::take();
    assert_eq!(
        work.slot_recaptures + work.full_builds + work.built_nodes,
        0
    );
    assert_eq!(work.local_probes + work.output_probes, 0);
    for dx in [-5e-7, -6e-7] {
        h.evaluate_frozen_at(&theta(dx)).unwrap();
        let work = trace::take();
        assert_eq!(work.full_builds, 1);
        assert_eq!(work.slot_recaptures, usize::from(dx != -5e-7));
    }
}
