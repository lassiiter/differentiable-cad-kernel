//! Process-wide trace counters need an isolated test executable.
#![cfg(feature = "architecture-trace")]

use solidgrad_core::{program::rim_motion::RimMotion, trace, Expr, NodeOp, Program, ProgramSpec};
use solidgrad_math::Vec3;

#[test]
fn one_implicit_solve_and_transpose_per_rim_station() {
    let program = Program::from_json(include_str!("fixtures/shared_tool.json")).unwrap();
    let build = program.build_with_history(&[1.5, 4.]).unwrap();
    let construction = trace::take();
    assert_eq!((construction.full_builds, construction.built_nodes), (1, 6));
    let mut count = 0;
    for rule in build.rim_rules(5).unwrap() {
        let rates = RimMotion {
            radius: 1.,
            ..Default::default()
        };
        let v = rule.jvp(rates).unwrap();
        count += v.len();
        let pullback = rule.vjp(&vec![Vec3::x(); v.len()]).unwrap();
        pullback.contract_checked(rates).unwrap();
        pullback
            .contract_checked(RimMotion {
                tool: Vec3::x(),
                ..Default::default()
            })
            .unwrap();
    }
    let work = trace::take();
    assert!(count > 0);
    assert_eq!(
        work,
        trace::Work {
            rim_solves: count,
            rim_transposes: count,
            ..Default::default()
        }
    );
    println!("Local derivative work {work:?}");
    branches(false);
    branches(true);
    for (params, depth) in [
        (1, 1),
        (1, 8),
        (1, 32),
        (1, 64),
        (8, 64),
        (32, 64),
        (64, 64),
    ] {
        translation_chain(params, depth);
    }
}

// Same offsets and geometry as benchmarks.gradients.architecture.
// Inspect the work of the two independent rim adapters only.
fn translation_chain(params: usize, depth: usize) {
    let c = Expr::constant;
    let mut nodes = vec![
        NodeOp::Cylinder {
            radius: c(2.),
            height: c(12.),
            segments: 32,
        },
        NodeOp::Translate {
            target: 0,
            x: c(8.),
            y: c(7.),
            z: c(-1.),
        },
    ];
    for i in 0..depth {
        nodes.push(NodeOp::Translate {
            target: i + 1,
            x: Expr::param(i % params),
            y: c(0.),
            z: c(0.),
        });
    }
    nodes.push(NodeOp::Cube {
        sx: c(20.),
        sy: c(15.),
        sz: c(10.),
    });
    nodes.push(NodeOp::Difference {
        a: depth + 2,
        b: depth + 1,
    });
    let output = depth + 3;
    let program = Program::from_spec(ProgramSpec {
        num_params: params,
        param_names: Vec::new(),
        nodes,
        output,
    })
    .unwrap();
    let build = program
        .build_with_history(&vec![1. / depth as f64; params])
        .unwrap();
    let construction = trace::take();
    assert_eq!(
        (construction.full_builds, construction.built_nodes),
        (1, depth + 4)
    );
    let mut count = 0;
    let rules = build.rim_rules(output).unwrap();
    assert_eq!(rules.len(), 2);
    for rule in &rules {
        let bound = build.bind_rim(rule).unwrap();
        let v = bound.jvp(&vec![1.; params]).unwrap();
        count += v.len();
        assert!(v
            .iter()
            .all(|&p| (p - Vec3::x() * depth as f64).norm() < 1e-10));
        let pb = bound.vjp(&vec![Vec3::x(); v.len()]).unwrap();
        let expected = (v.len() * depth / params) as f64;
        let gradient = pb.gradient().unwrap();
        assert_eq!(gradient.len(), params);
        assert!(gradient.iter().all(|&g| (g - expected).abs() < 1e-9));
    }
    let work = trace::take();
    assert_eq!(
        work,
        trace::Work {
            rim_solves: count,
            rim_transposes: count,
            scalar_forward: 2 * depth,
            scalar_reverse: 2 * depth,
            ..Default::default()
        }
    );
    println!(
        "chain,{params},{depth},{count},{},{}",
        work.scalar_forward, work.scalar_reverse
    );
    let graph = build.rim_graph(output).unwrap();
    let v = graph.jvp(&vec![1.; params]).unwrap();
    assert!(v
        .iter()
        .flatten()
        .all(|&u| (u - Vec3::x() * depth as f64).norm() < 1e-10));
    let w: Vec<_> = v.iter().map(|rim| vec![Vec3::x(); rim.len()]).collect();
    let pb = graph.vjp(&w).unwrap();
    let expected = (count * depth / params) as f64;
    assert!(pb
        .gradient()
        .unwrap()
        .iter()
        .all(|&g| (g - expected).abs() < 1e-9));
    let work = trace::take();
    assert_eq!(
        work,
        trace::Work {
            rim_solves: count,
            rim_transposes: count,
            graph_forward: (0..=output).collect(),
            graph_reverse: (0..=output).rev().collect(),
            ..Default::default()
        }
    );
    println!(
        "shared_chain,{params},{depth},{count},{},{}",
        work.graph_forward.len(),
        work.graph_reverse.len()
    );
}

// Run the old local adapter on exactly the same programs as the shared
// traversal. A nonlinear variant uses x² twice and one shared r².
fn branches(square: bool) {
    let mut spec: ProgramSpec =
        serde_json::from_str(include_str!("fixtures/shared_tool.json")).unwrap();
    let theta = if square {
        let squared = |i| Expr::Mul {
            a: Expr::param(i).into(),
            b: Expr::param(i).into(),
        };
        let NodeOp::Cylinder { radius, .. } = &mut spec.nodes[0] else {
            unreachable!()
        };
        *radius = squared(0);
        let NodeOp::Translate { x, .. } = &mut spec.nodes[1] else {
            unreachable!()
        };
        *x = squared(1);
        let NodeOp::Translate {
            x: Expr::Sub { b, .. },
            ..
        } = &mut spec.nodes[2]
        else {
            unreachable!()
        };
        **b = squared(1);
        [1.5_f64.sqrt(), 2.]
    } else {
        [1.5, 4.]
    };
    let program = Program::from_spec(spec).unwrap();
    let build = program.build_with_history(&theta).unwrap();
    let construction = trace::take();
    assert_eq!((construction.full_builds, construction.built_nodes), (1, 6));
    let rules = build.rim_rules(5).unwrap();
    let direction = [0.7, -0.4];
    let mut gradient = [0.; 2];
    let mut count = 0;
    let mut inputs = Vec::new();
    let mut weights = Vec::new();
    let mut velocities = Vec::new();
    for (i, rule) in rules.iter().enumerate() {
        let (_, tool) = rule.inputs();
        inputs.push((tool.base, tool.operand, rule.rim().created_at));
        let local = build.bind_rim(rule).unwrap();
        let v = local.jvp(&direction).unwrap();
        count += v.len();
        let w: Vec<_> = (0..v.len())
            .map(|j| Vec3::new(i as f64 + 0.1, (j as f64).sin(), -0.5))
            .collect();
        let pb = local.vjp(&w).unwrap();
        for (total, part) in gradient.iter_mut().zip(pb.gradient().unwrap()) {
            *total += part;
        }
        weights.push(w);
        velocities.push(v);
    }
    let local = trace::take();
    let steps = if square { 14 } else { 6 };
    assert_eq!(inputs, [(0, 1, 4), (0, 1, 4), (0, 2, 5), (0, 2, 5)]);
    assert_eq!(
        local,
        trace::Work {
            rim_solves: count,
            rim_transposes: count,
            scalar_forward: steps,
            scalar_reverse: steps,
            ..Default::default()
        }
    );
    println!(
        "local,{square},{count},{steps},{},{}",
        gradient[0], gradient[1]
    );
    let graph = build.rim_graph(5).unwrap();
    assert_eq!(graph.jvp(&direction).unwrap(), velocities);
    let pb = graph.vjp(&weights).unwrap();
    let actual = pb.gradient().unwrap();
    assert_eq!(actual.len(), 2);
    for (&g, expected) in actual.iter().zip(gradient) {
        assert!((g - expected).abs() < 1e-10);
    }
    // The graph has two placement records. Only r², x² and 20-x²
    // remain scalar operations in the nonlinear case.
    let shared = trace::take();
    let expressions = if square { 3 } else { 1 };
    assert_eq!(
        shared,
        trace::Work {
            rim_solves: count,
            rim_transposes: count,
            scalar_forward: expressions,
            scalar_reverse: expressions,
            graph_forward: vec![0, 1, 2, 3, 4, 5],
            graph_reverse: vec![5, 4, 3, 2, 1, 0],
            ..Default::default()
        }
    );
    println!(
        "shared,{square},{count},{expressions},{},{}",
        actual[0], actual[1]
    );

    let plate = build.plate_graph(5).unwrap();
    let load = [0.2, 0.1, -0.04, 0.15];
    let rates = plate.jvp(&direction).unwrap();
    let continuous = plate.vjp(load).unwrap();
    let g = continuous.gradient().unwrap();
    assert_eq!(g[1], 0.);
    assert_eq!(
        trace::take(),
        trace::Work {
            scalar_forward: expressions,
            scalar_reverse: expressions,
            graph_forward: vec![0, 1, 2, 3, 4, 5],
            graph_reverse: vec![5, 4, 3, 2, 1, 0],
            ..Default::default()
        }
    );
    let joint = plate.with_rims().unwrap();
    assert_eq!(joint.jvp(&direction).unwrap(), (rates, velocities));
    let mixed = joint.vjp(load, &weights).unwrap();
    let grad = mixed.gradient().unwrap();
    for k in 0..2 {
        assert!((grad[k] - g[k] - gradient[k]).abs() < 1e-10);
    }
    assert_eq!(trace::take(), shared);
    println!(
        "joint,{square},{count},{expressions},{},{},{},{}",
        g[0], g[1], grad[0], grad[1]
    );

    let mesh = build
        .mesh_graph(
            5,
            &solidgrad_tessellate::TessellationParams {
                circle_segments: 128,
                height_segments: 4,
                ..Default::default()
            },
        )
        .unwrap();
    let query = mesh.with_moments().unwrap();
    let n = mesh.plan().nodes.len();
    assert_eq!(n, 1748);
    let w: Vec<_> = (0..n)
        .map(|i| Vec3::new((i as f64).sin(), 0.2, -0.4))
        .collect();
    assert_eq!(trace::take(), trace::Work::default());
    let (dm, dp) = query.jvp(&direction).unwrap();
    let total = query.vjp(&w, load).unwrap();
    assert_eq!(trace::take(), shared);
    let dot = dm.into_iter().zip(load).map(|(a, b)| a * b).sum::<f64>()
        + w.iter().zip(dp).map(|(&a, b)| a.dot(b)).sum::<f64>();
    let error = (dot - total.contract_checked(&direction).unwrap()).abs();
    assert!(error < 1e-10);
    println!("full,{square},{n},{count},{expressions},{error:e}");
}
