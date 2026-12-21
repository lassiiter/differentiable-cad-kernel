//! Check actual analytical work and fail before executing a numerical probe.
#![cfg(feature = "architecture-trace")]

use solidgrad_core::{trace, Capture, Expr, NodeOp, Program, SegmentSpec};

#[test]
fn continuous_inertia_rejects_unsupported_motion_before_probing() {
    let p = Program::from_json(include_str!("fixtures/slot_inertia.json")).unwrap();
    let mut spec = p.spec().clone();
    for output in [4, 2] {
        spec.output = output;
        let p = Program::from_spec(spec.clone()).unwrap();
        let cap = Capture::new(p.into(), vec![1., 6., 0., 0.], 48, 2, None).unwrap();
        trace::take();
        let inertia = cap.plate_inertia().unwrap();
        assert!(inertia[0] > 0. && inertia[3].abs() < 1e-10);
        assert_eq!(trace::take(), trace::Work::default());
        let jac = cap.plate_inertia_jacobian().unwrap();
        assert_eq!(jac.len(), 4);
        assert!(jac[2][3].abs() > 1.);
        let w = trace::take();
        println!("inertia,{output},{}", serde_json::to_string(&w).unwrap());
        assert_eq!(
            (
                w.local_probes,
                w.output_probes,
                w.full_builds,
                w.built_nodes
            ),
            (0, 0, 0, 0)
        );
        assert_eq!(w.moment_columns, 4);
        assert!(w.seed_nodes > 0);
        assert_eq!(w.surface_comparisons, 0);
        assert_eq!(w.slot_transfers, if output == 4 { 4 * 10 } else { 0 });
        for (j, load) in [[0.3, -0.7, 0.4, -0.2, 0.8, -0.5], [0.; 6], [-1.; 6]]
            .into_iter()
            .enumerate()
        {
            let g = cap.plate_inertia_pullback(load).unwrap();
            let work = trace::take();
            println!(
                "reverse,{output},{j},{}",
                serde_json::to_string(&work).unwrap()
            );
            assert_eq!(work.graph_reverse, (0..=output).rev().collect::<Vec<_>>());
            assert!(work.scalar_reverse > 0);
            assert_eq!(
                work,
                trace::Work {
                    graph_reverse: work.graph_reverse.clone(),
                    scalar_reverse: work.scalar_reverse,
                    ..Default::default()
                }
            );
            assert_eq!(g.len(), jac.len());
            for (row, actual) in jac.iter().zip(g) {
                let expected: f64 = row.iter().zip(load).map(|(x, y)| x * y).sum();
                assert!(
                    (actual - expected).abs() < 1e-9 * expected.abs().max(1.),
                    "{output} {j}: {actual} vs {expected}"
                );
            }
        }
    }

    // Bind and reuse the translated-stock graph. The shift parameter
    // also places the tool, so their horizontal forces must cancel.
    let mut shifted = spec.clone();
    shifted.nodes[4] = NodeOp::Translate {
        target: 3,
        x: Expr::param(3),
        y: Expr::constant(0.),
        z: Expr::constant(0.),
    };
    shifted.nodes.push(NodeOp::Difference { a: 4, b: 2 });
    shifted.nodes.push(NodeOp::Translate {
        target: 5,
        x: Expr::param(2),
        y: Expr::constant(100_000.),
        z: Expr::constant(0.),
    });
    shifted.output = 6;
    let p = Program::from_spec(shifted).unwrap();
    let cap = Capture::new(p.into(), vec![1., 6., 12., 2.], 48, 2, None).unwrap();
    trace::take();
    for load in [[0.3, -0.7, 0.4, -0.2, 0.8, -0.5], [-1.; 6]] {
        let g = cap.plate_inertia_pullback(load).unwrap();
        assert_eq!(g[3], 0.);
        let work = trace::take();
        assert_eq!(work.graph_reverse, [6, 5, 4, 3, 2, 1, 0]);
        assert!(work.scalar_reverse > 0);
        assert_eq!(
            work,
            trace::Work {
                graph_reverse: work.graph_reverse.clone(),
                scalar_reverse: work.scalar_reverse,
                ..Default::default()
            }
        );
    }

    spec.output = 0;
    let NodeOp::Extrude { profile, .. } = &mut spec.nodes[0] else {
        unreachable!()
    };
    let origin = [Expr::constant(0.), Expr::constant(0.)];
    let start = [Expr::constant(1.), Expr::constant(0.)];
    let end = [
        Expr::Cos {
            a: Box::new(Expr::param(0)),
        },
        Expr::Sin {
            a: Box::new(Expr::param(0)),
        },
    ];
    profile.segments = vec![
        SegmentSpec::Line {
            start: origin.clone(),
            end: start.clone(),
        },
        SegmentSpec::Arc {
            start,
            end: end.clone(),
            center: origin.clone(),
            ccw: true,
        },
        SegmentSpec::Line {
            start: end,
            end: origin,
        },
    ];
    let p = Program::from_spec(spec).unwrap();
    let cap = Capture::new(p.into(), vec![1., 6., 0., 0.], 48, 2, None).unwrap();
    cap.plate_inertia().unwrap();
    trace::take();
    assert!(cap.plate_inertia_pullback([0.; 6]).is_err());
    assert!(trace::take().graph_reverse.is_empty());
    let err = cap.plate_inertia_jacobian().unwrap_err();
    assert!(err.to_string().contains("analytic surface rates"));
    let work = trace::take();
    println!("inertia,refused,{}", serde_json::to_string(&work).unwrap());
    assert_eq!(
        work,
        trace::Work {
            seed_nodes: 1,
            ..Default::default()
        }
    );
}
