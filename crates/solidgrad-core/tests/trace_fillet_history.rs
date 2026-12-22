//! Isolate process-wide counters. The legacy box seeder checks every
//! input wall for each output surface without calling surfaces_identical.
#![cfg(feature = "architecture-trace")]

use solidgrad_core::{trace, Capture, Program};
use solidgrad_diff::{evaluate_with_pullback, DiffError, ParamSeeding, SurfaceSeed};
use solidgrad_fillet::history::Generator;
use solidgrad_math::Vec3;
use solidgrad_tessellate::{
    frozen::{capture_plan, NodeRecipe},
    TessellationParams,
};
use std::sync::Arc;

#[test]
fn count_wall_scans_and_preserve_checks_at_zero_loss() {
    let program = Arc::new(Program::from_json(include_str!("fixtures/fillet_all.json")).unwrap());
    let theta = [10., 1.5];
    let build = program.build_with_history(&theta).unwrap();
    let history = build.box_fillet(1).unwrap();
    assert_eq!(
        trace::take(),
        trace::Work {
            full_builds: 1,
            built_nodes: 2,
            ..Default::default()
        }
    );
    let body = build.solids()[1].as_brep().unwrap();
    let plan = capture_plan(
        body,
        &TessellationParams {
            circle_segments: 24,
            height_segments: 2,
            ..Default::default()
        },
    )
    .unwrap();
    let mut counts = [0; 4];
    for recipe in &plan.nodes {
        counts[match recipe {
            NodeRecipe::TopoVertex { .. } => 0,
            NodeRecipe::Boundary { .. } => 1,
            NodeRecipe::SurfaceUv { .. } => 2,
            _ => 3,
        }] += 1;
    }
    assert_eq!(counts, [24, 0, 392, 0]);
    println!(
        "recipes,{},{},{},{}",
        counts[0], counts[1], counts[2], counts[3]
    );
    // Seed one sphere independently of its tangent strips. Zero weights
    // give a zero unconstrained contraction but must not legalize the motion.
    let pb = evaluate_with_pullback(body, &plan, &vec![Vec3::default(); plan.nodes.len()]).unwrap();
    let empty = ParamSeeding::new();
    assert_eq!(pb.contract_checked(&empty).unwrap(), 0.);
    assert_eq!(
        trace::take(),
        trace::Work {
            checked_rows: 120,
            ..Default::default()
        }
    );
    let mut refused = 0;
    for patch in history.patches() {
        if !matches!(patch.generator, Generator::Corner { .. }) {
            continue;
        }
        let mut bad = ParamSeeding::new();
        bad.seed(
            body.topology.faces[patch.output.key()].surface_index,
            SurfaceSeed::SphereRadius { rate: 1. },
        );
        assert_eq!(pb.contract(&bad), 0.);
        assert!(matches!(
            pb.contract_checked(&bad),
            Err(DiffError::InconsistentConstraints { .. })
        ));
        refused += 1;
    }
    assert_eq!(refused, 8);
    trace::take();
    let capture = Capture::new(program.clone(), theta.to_vec(), 24, 2, None).unwrap();
    trace::take();
    let weights = vec![[0.1, 0.4, -0.9]; plan.nodes.len()];
    let (first, _) = capture.backward(&weights, 1e-6).unwrap();
    let fresh = trace::take();
    assert_eq!(
        fresh,
        trace::Work {
            seed_nodes: 3,
            // Two replays, each checked against all 26 stored surfaces.
            surface_comparisons: 2 * 26,
            fillet_replays: 2,
            contractions: 2,
            checked_rows: 240,
            ..Default::default()
        }
    );
    assert_eq!(capture.backward(&weights, 1e-6).unwrap().0, first);
    let cached = trace::take();
    assert_eq!(
        cached,
        trace::Work {
            contractions: 2,
            checked_rows: 240,
            ..Default::default()
        }
    );
    println!(
        "reference,{},{},{},{},{refused}",
        fresh.fillet_replays, cached.fillet_replays, fresh.checked_rows, cached.checked_rows
    );

    let graph = build
        .fillet_graph(
            1,
            &TessellationParams {
                circle_segments: 24,
                height_segments: 2,
                ..Default::default()
            },
        )
        .unwrap();
    assert_eq!(trace::take(), trace::Work::default());
    graph.jvp(&[1., -1.]).unwrap();
    assert_eq!(
        trace::take(),
        trace::Work {
            graph_forward: vec![0, 1],
            ..Default::default()
        }
    );
    for scale in [1., 0.] {
        let w = vec![Vec3::new(0.1, 0.4, -0.9) * scale; plan.nodes.len()];
        let grad = graph.vjp(&w).unwrap();
        for (&a, &b) in grad.iter().zip(&first) {
            assert!((a - b * scale).abs() < 1e-9);
        }
        let work = trace::take();
        assert_eq!(
            work,
            trace::Work {
                graph_reverse: vec![1, 0],
                checked_rows: 120,
                ..Default::default()
            }
        );
        println!(
            "projected,{scale},{},{},{}",
            work.fillet_replays,
            work.checked_rows,
            work.graph_reverse.len()
        );
    }
    // The same scalar product supplies both a dimension and the
    // radius. Accumulate both uses before traversing its expression.
    use solidgrad_core::{Expr, NodeOp};
    let mut spec = program.spec().clone();
    let q = Expr::Mul {
        a: Box::new(Expr::param(0)),
        b: Box::new(Expr::param(1)),
    };
    if let NodeOp::Cube { sx, .. } = &mut spec.nodes[0] {
        *sx = Expr::Add {
            a: Box::new(q.clone()),
            b: Box::new(Expr::constant(8.5)),
        };
    }
    spec.nodes[1] = NodeOp::Fillet {
        target: 0,
        radius: q,
    };
    let shared = Program::from_spec(spec).unwrap();
    let b = shared.build_with_history(&[3., 0.5]).unwrap();
    let g = b
        .fillet_graph(
            1,
            &TessellationParams {
                circle_segments: 24,
                height_segments: 2,
                ..Default::default()
            },
        )
        .unwrap();
    trace::take();
    let grad = g
        .vjp(&vec![Vec3::new(0.1, 0.4, -0.9); plan.nodes.len()])
        .unwrap();
    assert_eq!(
        trace::take(),
        trace::Work {
            graph_reverse: vec![1, 0],
            scalar_reverse: 2,
            checked_rows: 120,
            ..Default::default()
        }
    );
    for (&a, b) in grad.iter().zip([0.5, 3.]) {
        assert!((a - b * (first[0] + first[1])).abs() < 1e-9);
    }

    // A placement can be the final observation while the fillet retains
    // ownership of the generating faces and trim records.
    let mut placed = program.spec().clone();
    placed.nodes.push(NodeOp::Rotate {
        target: 1,
        x_deg: Expr::param(0),
        y_deg: Expr::constant(21.),
        z_deg: Expr::constant(-17.),
    });
    placed.nodes.push(NodeOp::Translate {
        target: 2,
        x: Expr::constant(3.),
        y: Expr::param(1),
        z: Expr::constant(-1.),
    });
    placed.output = 3;
    let p = Program::from_spec(placed).unwrap();
    let placed = p.build_with_history(&[10., 1.5]).unwrap();
    let graph = placed
        .fillet_graph(3, &TessellationParams::default())
        .unwrap();
    assert_eq!(
        trace::take(),
        trace::Work {
            full_builds: 1,
            built_nodes: 4,
            ..Default::default()
        }
    );
    graph
        .vjp(&vec![Vec3::new(1., -0.5, 0.3); graph.plan().nodes.len()])
        .unwrap();
    let work = trace::take();
    println!("placed,{}", serde_json::to_string(&work).unwrap());
    assert_eq!(
        work,
        trace::Work {
            graph_reverse: vec![3, 2, 1, 0],
            checked_rows: 120,
            ..Default::default()
        }
    );
}
