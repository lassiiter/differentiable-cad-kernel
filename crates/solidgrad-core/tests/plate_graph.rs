//! The continuous path has no tessellation input. Compare against independent
//! A0 formulas and the existing capture at multiple resolutions.
use solidgrad_core::{program::rim_motion::RimError, Capture, Expr, NodeOp, Program, ProgramSpec};
use std::{f64::consts::PI, sync::Arc};

const GRAPH: &str = include_str!("fixtures/shared_tool.json");

fn close(a: [f64; 4], b: [f64; 4], tol: f64) -> f64 {
    let mut worst = 0_f64;
    for (x, y) in a.into_iter().zip(b) {
        let error = (x - y).abs() / y.abs().max(1.);
        assert!(error < tol, "{a:?} {b:?}");
        worst = worst.max(error);
    }
    worst
}

#[test]
fn one_and_two_holes_agree_with_formula_and_capture() {
    for (paired, r, x) in [(false, 2., 5.), (true, 1.5, 4.), (true, 1.2, 15.)] {
        let mut spec: ProgramSpec = serde_json::from_str(GRAPH).unwrap();
        let width = if paired { 20. } else { 10. };
        if !paired {
            spec.nodes.pop();
            spec.output = 4;
            let NodeOp::Cube { sx, .. } = &mut spec.nodes[3] else {
                unreachable!()
            };
            *sx = Expr::constant(width);
        }
        let output = spec.output;
        let program = Arc::new(Program::from_spec(spec).unwrap());
        let theta = [r, x];
        let build = program.build_with_history(&theta).unwrap();
        let graph = build.plate_graph(output).unwrap();
        let n = if paired { 2. } else { 1. };
        let centers = if paired { width } else { x };
        let area = PI * r * r;
        let stock = [1., width / 2., 5., 3.].map(|v| v * width * 60.);
        let factors = [n, centers, 5. * n, 3. * n];
        let expected = std::array::from_fn(|k| stock[k] - 6. * area * factors[k]);
        let dr = factors.map(|f| -12. * PI * r * f);
        let dx = [0., if paired { 0. } else { -6. * area }, 0., 0.];
        let mut error = close(graph.values(), expected, 1e-11);
        let rates = [graph.jvp(&[1., 0.]).unwrap(), graph.jvp(&[0., 1.]).unwrap()];
        error = error
            .max(close(rates[0], dr, 1e-11))
            .max(close(rates[1], dx, 1e-11));
        for k in 0..4 {
            let mut load = [0.; 4];
            load[k] = 1.;
            let pb = graph.vjp(load).unwrap();
            let g = pb.gradient().unwrap();
            assert!((g[0] - dr[k]).abs() < 1e-10);
            assert!((g[1] - dx[k]).abs() < 1e-10);
            if paired {
                assert_eq!(g[1], 0.);
            }
        }
        let mut previous = 0;
        for (resolution, height) in [(16, 1), (32, 2), (128, 4)] {
            let cap =
                Capture::new(program.clone(), theta.to_vec(), resolution, height, None).unwrap();
            assert!(cap.positions().len() > previous);
            previous = cap.positions().len();
            let rows = cap.plate_moments_jacobian().unwrap();
            let value = close(graph.values(), cap.plate_moments().unwrap(), 1e-11);
            let jac = close(rates[0], rows[0], 1e-11).max(close(rates[1], rows[1], 1e-11));
            println!(
                "capture,{paired},{r},{x},{resolution},{height},{},{error:e},{value:e},{jac:e}",
                cap.positions().len()
            );
        }
        assert!(build.plate_graph(0).is_err());
        assert!(build.plate_graph(usize::MAX).is_err());
        assert!(matches!(graph.vjp([f64::NAN; 4]), Err(RimError::NonFinite)));
        assert!(matches!(
            graph.jvp(&[1.]),
            Err(RimError::DirectionLength { .. })
        ));
    }
}

#[test]
fn stock_dimensions_translation_rotation_and_orbit() {
    let c = Expr::constant;
    let p = Expr::param;
    let program = Program::from_spec(ProgramSpec {
        num_params: 9,
        param_names: Vec::new(),
        output: 6,
        nodes: vec![
            NodeOp::Cube {
                sx: p(0),
                sy: p(1),
                sz: p(2),
            },
            NodeOp::Translate {
                target: 0,
                x: p(3),
                y: p(4),
                z: p(5),
            },
            NodeOp::Rotate {
                target: 1,
                x_deg: c(0.),
                y_deg: c(0.),
                z_deg: p(6),
            },
            NodeOp::Cylinder {
                radius: p(7),
                height: c(10.),
                segments: 32,
            },
            NodeOp::Translate {
                target: 3,
                x: c(4.),
                y: c(5.),
                z: c(-2.),
            },
            NodeOp::Rotate {
                target: 4,
                x_deg: c(0.),
                y_deg: c(0.),
                z_deg: p(8),
            },
            NodeOp::Difference { a: 2, b: 5 },
        ],
    })
    .unwrap();
    let theta = [10., 11., 6., 0.1, -0.2, 0.3, 3., 1.5, 7.];
    let build = program.build_with_history(&theta).unwrap();
    let graph = build.plate_graph(6).unwrap();
    let mesh = build
        .mesh_graph(
            6,
            &solidgrad_tessellate::TessellationParams {
                circle_segments: 128,
                height_segments: 4,
                ..Default::default()
            },
        )
        .unwrap();
    let w: Vec<_> = (0..mesh.plan().nodes.len())
        .map(|i| {
            let t = i as f64;
            solidgrad_math::Vec3::new(t.cos(), (t * 0.7).sin(), (t * 0.3).cos())
        })
        .collect();
    let gradient = mesh.vjp(&w).unwrap();
    let weights = [0.31, 0.04, -0.02, 0.07];
    let pb = graph.vjp(weights).unwrap();
    let h = 1e-5;
    for k in 0..theta.len() {
        let edited = |delta: f64| {
            let mut t = theta;
            t[k] += delta;
            let fresh = program.build_with_history(&t).unwrap();
            (
                fresh.plate_graph(6).unwrap().values(),
                mesh.replay(&fresh).unwrap(),
            )
        };
        let mut dir = [0.; 9];
        dir[k] = 1.;
        let rates = graph.jvp(&dir).unwrap();
        let ((a, pa), (b, pb_mesh)) = (edited(h), edited(-h));
        let rates_mesh = mesh.jvp(&dir).unwrap();
        let mut worst = 0_f64;
        let mut central = 0.;
        let mut dot = 0.;
        for i in 0..w.len() {
            let fd = (pa[i] - pb_mesh[i]) / (2. * h);
            worst = worst.max((rates_mesh[i] - fd).norm());
            central += w[i].dot(fd);
            dot += w[i].dot(rates_mesh[i]);
        }
        let derivative = gradient.gradient().unwrap()[k];
        let fresh = (derivative - central).abs();
        let adjoint = (derivative - dot).abs();
        println!("moving,{k},{},{worst:e},{fresh:e},{adjoint:e}", w.len());
        assert!(worst < 1e-7 && fresh < 1e-6 && adjoint < 1e-10);
        let error = close(
            rates,
            std::array::from_fn(|i| (a[i] - b[i]) / (2. * h)),
            1e-6,
        );
        let value: f64 = rates.into_iter().zip(weights).map(|(a, b)| a * b).sum();
        let dual = (value - pb.gradient().unwrap()[k]).abs();
        assert!(dual < 1e-10);
        println!("stock,{k},{error:e},{dual:e}");
    }
}
