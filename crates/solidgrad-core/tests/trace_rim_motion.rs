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
}
