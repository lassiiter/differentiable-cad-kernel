//! Check actual analytical work and fail before executing a numerical probe.
#![cfg(feature = "architecture-trace")]

use solidgrad_core::{trace, Capture, EdgeQuerySpec, Expr, NodeOp, Program, ProgramSpec, SegmentSpec};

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

#[test]
fn drilled_plate_shared_reverse_scales_independently_of_parameter_count() {
    let c = Expr::constant;
    let sum_range = |base: f64, indices: &[usize]| {
        let mut expr = c(base);
        for &idx in indices {
            expr = Expr::Add {
                a: Box::new(expr),
                b: Box::new(Expr::Mul {
                    a: Box::new(c(0.01)),
                    b: Box::new(Expr::param(idx)),
                }),
            };
        }
        expr
    };

    let load1 = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5];
    let load2 = [-0.4, 0.5, -0.2, 0.6, -0.3, 0.9];
    let mut bind_comparisons = None;

    for n_params in [8usize, 32, 128] {
        // Distribute all P active parameters across 8 geometric/pose channels.
        let mut buckets: [Vec<usize>; 8] = Default::default();
        for k in 0..n_params {
            buckets[k % 8].push(k);
        }
        let spec = ProgramSpec {
            num_params: n_params,
            param_names: Vec::new(),
            output: 9,
            nodes: vec![
                NodeOp::Cube {
                    sx: sum_range(26.0, &buckets[0]),
                    sy: sum_range(18.0, &buckets[1]),
                    sz: sum_range(10.0, &buckets[2]),
                },
                NodeOp::EdgeBlend {
                    target: 0,
                    query: EdgeQuerySpec::Direction {
                        axis: [c(0.), c(0.), c(1.)],
                        tol_deg: c(5.),
                    },
                    size: sum_range(2.2, &buckets[3]),
                    shape: c(1.0),
                },
                NodeOp::Cylinder {
                    radius: sum_range(1.8, &buckets[4]),
                    height: c(18.),
                    segments: 32,
                },
                NodeOp::Translate {
                    target: 2,
                    x: sum_range(8.5, &buckets[5]),
                    y: c(7.0),
                    z: c(-4.),
                },
                NodeOp::Difference { a: 1, b: 3 },
                NodeOp::Cylinder {
                    radius: c(2.0),
                    height: c(18.),
                    segments: 32,
                },
                NodeOp::Translate {
                    target: 5,
                    x: c(17.5),
                    y: c(10.5),
                    z: c(-4.),
                },
                NodeOp::Difference { a: 4, b: 6 },
                NodeOp::EdgeBlend {
                    target: 7,
                    query: EdgeQuerySpec::Near {
                        point: [c(10.3), c(7.0), c(10.0)],
                    },
                    size: sum_range(0.55, &buckets[6]),
                    shape: c(1.0),
                },
                NodeOp::Rotate {
                    target: 8,
                    x_deg: sum_range(24.0, &buckets[7]),
                    y_deg: c(-17.0),
                    z_deg: c(31.0),
                },
            ],
        };
        let theta: Vec<f64> = (0..n_params).map(|k| ((k % 7) as f64 - 3.0) * 0.25).collect();
        let prog = Program::from_spec(spec).unwrap();
        let cap = Capture::new(prog.into(), theta, 24, 2, None).unwrap();

        trace::take();
        let g1 = cap.plate_inertia_pullback(load1).unwrap();
        let w1 = trace::take();
        println!(
            "drilled_reverse_first,{n_params},{}",
            serde_json::to_string(&w1).unwrap()
        );
        assert_eq!(w1.graph_reverse, (0..=9).rev().collect::<Vec<_>>());
        assert_eq!(
            (
                w1.full_builds,
                w1.built_nodes,
                w1.seed_nodes,
                w1.local_probes,
                w1.output_probes,
                w1.moment_columns,
                w1.fillet_wall_tests,
            ),
            (0, 0, 0, 0, 0, 0, 0)
        );
        assert!(w1.scalar_reverse > 0);
        // Bind-time surface comparisons stay O(1) independent of parameter count P.
        if let Some(prev) = bind_comparisons {
            assert_eq!(w1.surface_comparisons, prev);
        } else {
            bind_comparisons = Some(w1.surface_comparisons);
        }

        // Repeat pullback reuses the bound graph with ZERO surface comparisons.
        let g2 = cap.plate_inertia_pullback(load2).unwrap();
        let w2 = trace::take();
        println!(
            "drilled_reverse_repeat,{n_params},{}",
            serde_json::to_string(&w2).unwrap()
        );
        assert_eq!(w2.graph_reverse, (0..=9).rev().collect::<Vec<_>>());
        assert_eq!(
            w2,
            trace::Work {
                graph_reverse: w2.graph_reverse.clone(),
                scalar_reverse: w2.scalar_reverse,
                ..Default::default()
            }
        );
        assert_eq!(g1.len(), n_params);
        assert_eq!(g2.len(), n_params);

        // Verify exact transpose agreement with forward Jacobian on P = 8 and P = 32.
        if n_params <= 32 {
            let jac = cap.plate_inertia_jacobian().unwrap();
            let wj = trace::take();
            assert_eq!(wj.moment_columns, n_params);
            for (load, g) in [(load1, &g1), (load2, &g2)] {
                for (k, (row, &actual)) in jac.iter().zip(g).enumerate() {
                    let expected: f64 = row.iter().zip(load).map(|(a, b)| a * b).sum();
                    assert!(
                        (actual - expected).abs() < 1e-11 * expected.abs().max(1.0),
                        "P={n_params} k={k}: {actual} vs {expected}"
                    );
                }
            }
        }
    }
}
