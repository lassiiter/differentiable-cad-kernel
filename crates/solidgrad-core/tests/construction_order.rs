//! Invariance under equivalent feature orders, independent of capture reuse.
#[path = "common/rounded_box.rs"]
mod rounded_box;
use rounded_box::boxes;
use solidgrad_core::{Expr, NodeOp, Program, ProgramSpec};
use solidgrad_math::Vec3;
use solidgrad_tessellate::TessellationParams;

// Insert the fillet before the rotation, before the shift, or after both.
fn rounded(round: usize) -> Program {
    let mut spec = rounded_box::program().spec().clone();
    let fillet = spec.nodes.pop().unwrap();
    spec.nodes.insert(round, fillet);
    for (i, op) in spec.nodes.iter_mut().enumerate().skip(1) {
        match op {
            NodeOp::Rotate { target, .. }
            | NodeOp::Translate { target, .. }
            | NodeOp::Fillet { target, .. } => *target = i - 1,
            _ => unreachable!(),
        }
    }
    Program::from_spec(spec).unwrap()
}

fn grid(circle_segments: u32, height_segments: u32) -> TessellationParams {
    TessellationParams {
        circle_segments,
        height_segments,
        ..Default::default()
    }
}

fn controls() -> impl Iterator<Item = [f64; 10]> {
    let mut near = boxes().next().unwrap();
    near[9] = 4.9999;
    let mut posed = near;
    posed[3..9].copy_from_slice(&boxes().nth(1).unwrap()[3..9]);
    boxes().chain([near, posed])
}

#[test]
fn roundover_and_placement_preserve_the_same_material_samples() {
    let reference = rounded(3);
    for round in [1, 2] {
        let p = rounded(round);
        for (case, t) in controls().enumerate() {
            let stock_first = reference.build_with_history(&t).unwrap();
            let trial = p.build_with_history(&t).unwrap();
            assert!(trial.box_fillet(round).is_ok());
            assert!(trial.box_fillet(3).is_err());
            for (c, h) in [(12, 1), (24, 2), (48, 4)] {
                let settings = grid(c, h);
                let a = stock_first.fillet_graph(3, &settings).unwrap();
                let b = trial.fillet_graph(3, &settings).unwrap();
                let x = &a.plan().base_positions;
                let y = &b.plan().base_positions;
                assert_eq!(x.len(), y.len());
                assert_eq!(a.plan().triangles, b.plan().triangles);
                let position = x
                    .iter()
                    .zip(y)
                    .map(|(&u, &v)| (u - v).norm())
                    .fold(0., f64::max);
                assert!(position < 1e-9);
                // Equal material samples across programs still cannot share a capture.
                assert!(matches!(
                    a.replay(&b),
                    Err(solidgrad_core::program::fillet_motion::FilletError::ForeignCapture)
                ));
                let d = [0.7, -0.3, 0.25, 1.7, -0.8, 0.5, 0.3, 0.1, -0.9, 0.2];
                let va = a.jvp(&d).unwrap();
                let vb = b.jvp(&d).unwrap();
                let velocity = va
                    .iter()
                    .zip(&vb)
                    .map(|(&u, &v)| (u - v).norm())
                    .fold(0., f64::max);
                let weights: Vec<_> = (0..x.len())
                    .map(|j| {
                        let k = j as f64;
                        Vec3::new(k.cos(), (0.33 * k).sin(), (0.7 * k).cos()) / x.len() as f64
                    })
                    .collect();
                let ga = a.vjp(&weights).unwrap();
                let gb = b.vjp(&weights).unwrap();
                let reverse = difference(&ga, &gb);
                let adjoint = (dot(&gb, &d)
                    - weights.iter().zip(&vb).map(|(w, v)| w.dot(*v)).sum::<f64>())
                .abs();
                let step = 1e-5;
                let edit = |s: f64| {
                    let u: [f64; 10] = std::array::from_fn(|i| t[i] + s * step * d[i]);
                    let fresh = p.build_with_history(&u).unwrap();
                    let g = fresh.fillet_graph(3, &settings).unwrap();
                    b.replay(&g).unwrap()
                };
                let plus = edit(1.);
                let minus = edit(-1.);
                let central = vb
                    .iter()
                    .enumerate()
                    .map(|(i, &v)| ((plus[i] - minus[i]) / (2. * step) - v).norm())
                    .fold(0., f64::max);
                println!("box_order,{round},{case},{c},{h},{},{position:e},{velocity:e},{reverse:e},{adjoint:e},{central:e}",x.len());
                assert!(velocity < 1e-9 && reverse < 1e-9 && adjoint < 1e-9 && central < 1e-7);
            }
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn difference(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(x, y)| {
            assert!(x.is_finite() && y.is_finite());
            (x - y).abs()
        })
        .fold(0., f64::max)
}

#[test]
fn two_rotations_after_rounding_compose_in_program_order() {
    let mut spec = rounded(1).spec().clone();
    let p = Expr::param;
    spec.nodes.push(NodeOp::Rotate {
        target: 3,
        x_deg: p(4),
        y_deg: p(5),
        z_deg: p(3),
    });
    spec.output = 4;
    let mut scaled = spec.clone();
    scaled.nodes[4] = NodeOp::Scale {
        target: 3,
        x: Expr::constant(2.),
        y: Expr::constant(2.),
        z: Expr::constant(2.),
    };
    let t = boxes().nth(1).unwrap();
    let scale = Program::from_spec(scaled).unwrap();
    let settings = grid(24, 2);
    let unsupported = scale.build_with_history(&t).unwrap();
    assert!(unsupported.fillet_graph(4, &settings).is_err());
    let program = Program::from_spec(spec).unwrap();
    let base = program.build_with_history(&t).unwrap();
    let graph = base.fillet_graph(4, &settings).unwrap();
    assert!(graph
        .replay(&base.fillet_graph(3, &settings).unwrap())
        .is_err());
    let weights = vec![Vec3::new(0.3, 0.4, -0.1); graph.plan().nodes.len()];
    let g = graph.vjp(&weights).unwrap();
    for k in 0..10 {
        let mut d = [0.; 10];
        d[k] = 1.;
        let v = graph.jvp(&d).unwrap();
        let edited = |s: f64| {
            let mut u = t;
            u[k] += s * 1e-5;
            let fresh = program.build_with_history(&u).unwrap();
            graph
                .replay(&fresh.fillet_graph(4, &settings).unwrap())
                .unwrap()
        };
        let plus = edited(1.);
        let minus = edited(-1.);
        for (i, &rate) in v.iter().enumerate() {
            assert!(((plus[i] - minus[i]) / 2e-5 - rate).norm() < 1e-7);
        }
        let expected: f64 = weights.iter().zip(v).map(|(w, r)| w.dot(r)).sum();
        assert!((expected - g[k]).abs() < 1e-9);
    }
}

fn drilled(order: [usize; 3]) -> Program {
    let p = Expr::param;
    let c = Expr::constant;
    let product = Expr::Mul {
        a: Box::new(p(0)),
        b: Box::new(p(1)),
    };
    let mut nodes = vec![NodeOp::Cube {
        sx: c(24.),
        sy: c(12.),
        sz: c(6.),
    }];
    for (i, radius) in [p(0), p(1), product].into_iter().enumerate() {
        nodes.push(NodeOp::Cylinder {
            radius,
            height: c(8.),
            segments: 32,
        });
        let x = match i {
            1 => Expr::Sub {
                a: Box::new(c(12.)),
                b: Box::new(p(2)),
            },
            _ => Expr::Add {
                a: Box::new(c(if i == 0 { 4. } else { 19. })),
                b: Box::new(p(2)),
            },
        };
        nodes.push(NodeOp::Translate {
            target: nodes.len() - 1,
            x,
            y: c([4., 7., 5.][i]),
            z: c(-1.),
        });
    }
    let mut output = 0;
    for i in order {
        nodes.push(NodeOp::Difference {
            a: output,
            b: 2 * i + 2,
        });
        output = nodes.len() - 1;
    }
    Program::from_spec(ProgramSpec {
        num_params: 3,
        param_names: vec![],
        nodes,
        output,
    })
    .unwrap()
}

// Integrate the rectangular stock and subtract three complete cylinders.
fn formula([a, b, x]: [f64; 3]) -> ([f64; 4], [[f64; 4]; 3]) {
    let mut value = [1., 12., 6., 3.].map(|v| v * 24. * 12. * 6.);
    let mut jac = [[0.; 4]; 3];
    for (r, dr, cx, cy, dx) in [
        (a, [1., 0.], 4. + x, 4., 1.),
        (b, [0., 1.], 12. - x, 7., -1.),
        (a * b, [b, a], 19. + x, 5., 1.),
    ] {
        let volume = 6. * std::f64::consts::PI * r * r;
        for (j, f) in [1., cx, cy, 3.].into_iter().enumerate() {
            value[j] -= volume * f;
            for i in 0..2 {
                jac[i][j] -= 2. * volume / r * dr[i] * f;
            }
        }
        jac[2][1] -= volume * dx;
    }
    (value, jac)
}

#[test]
fn all_three_hole_orders_agree_on_moments_and_symmetric_mesh_loss() {
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let load = [0.3, 0.02, -0.04, 0.07];
    for (case, t) in [[1.5, 1.2, 0.3], [0.8, 1.4, -0.7], [1., 1., 0.]]
        .into_iter()
        .enumerate()
    {
        let (value, jac) = formula(t);
        for (c, h) in [(16, 1), (32, 2), (128, 4)] {
            let settings = grid(c, h);
            let mut reference = None;
            for (id, order) in orders.into_iter().enumerate() {
                let p = drilled(order);
                let output = p.spec().output;
                let build = p.build_with_history(&t).unwrap();
                let mesh = build.mesh_graph(output, &settings).unwrap();
                let joint = mesh.with_moments().unwrap();
                let plan = mesh.plan();
                // A sum over all positions has no dependence on vertex or
                // triangle IDs. Never replay a capture from a different DAG.
                let n = plan.base_positions.len();
                let w: Vec<_> = plan
                    .base_positions
                    .iter()
                    .map(|x| x.coords() / n as f64)
                    .collect();
                let loss = plan
                    .base_positions
                    .iter()
                    .map(|x| x.coords().dot(x.coords()))
                    .sum::<f64>()
                    / (2. * n as f64);
                let pb = joint.vjp(&w, load).unwrap();
                let grad = pb.gradient().unwrap();
                assert_eq!(grad.len(), 3);
                let primal = difference(&value, &joint.values());
                let mut rate = 0_f64;
                let mut adjoint = 0_f64;
                for i in 0..3 {
                    let mut dir = [0.; 3];
                    dir[i] = 1.;
                    let (m, v) = joint.jvp(&dir).unwrap();
                    rate = rate.max(difference(&m, &jac[i]));
                    let expected =
                        dot(&jac[i], &load) + v.iter().zip(&w).map(|(x, y)| x.dot(*y)).sum::<f64>();
                    adjoint = adjoint.max((expected - grad[i]).abs());
                }
                let sample = [loss, grad[0], grad[1], grad[2]];
                let (prev, count, triangles) =
                    reference.get_or_insert_with(|| (sample, n, plan.triangles.clone()));
                assert_eq!(*count, n);
                let drift = difference(prev, &sample);
                let same = u8::from(*triangles == plan.triangles);
                println!("plate_order,{case},{id},{c},{h},{n},{same},{primal:e},{rate:e},{adjoint:e},{drift:e}");
                assert!(primal < 1e-9 && rate < 1e-9 && adjoint < 1e-9 && drift < 1e-9);
            }
        }
    }
}
