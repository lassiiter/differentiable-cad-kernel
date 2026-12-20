//! Independent surface seeds, checked frozen velocities and fresh rebuilds.
#[path = "common/rounded_box.rs"]
mod rounded_box;
use rounded_box::{boxes, program};
use solidgrad_core::{
    program::fillet_motion::FilletError, seed::synthesize_single_analytical, Expr, NodeOp, Program,
};
use solidgrad_diff::{evaluate_with_pullback, evaluate_with_sensitivity, SurfaceSeed};
use solidgrad_math::Vec3;
use solidgrad_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};

fn rates(seeds: &[SurfaceSeed]) -> (Vec3, Vec3, f64) {
    let (mut v, mut w, mut r) = (Vec3::default(), Vec3::default(), 0.);
    for s in seeds {
        match *s {
            SurfaceSeed::Translate { velocity } => v += velocity,
            SurfaceSeed::Rotate { angular_velocity } => w += angular_velocity,
            SurfaceSeed::CylinderRadius { rate } | SurfaceSeed::SphereRadius { rate } => r += rate,
            _ => panic!("unexpected rate on rounded box"),
        }
    }
    (v, w, r)
}

fn compare(p: &Program, theta: &[f64], case: usize, circle_segments: u32, height_segments: u32) {
    let params = TessellationParams {
        circle_segments,
        height_segments,
        ..Default::default()
    };
    let build = p.build_with_history(theta).unwrap();
    let output = p.spec().output;
    let body = build.solids()[output].as_brep().unwrap();
    let graph = build.fillet_graph(output, &params).unwrap();
    let plan = graph.plan();
    let weights: Vec<_> = (0..plan.nodes.len())
        .map(|i| {
            let [x, y, z] = [0, 1, 2].map(|j| ((3 * i + j) as f64 * 0.37).cos());
            Vec3::new(x, y, z)
        })
        .collect();
    let checked = evaluate_with_pullback(body, plan, &weights).unwrap();
    let gradient = graph.vjp(&weights).unwrap();
    for (k, &g) in gradient.iter().enumerate() {
        let mut d = vec![0.; theta.len()];
        d[k] = 1.;
        let seeds = graph.surface_motion(&d).unwrap();
        let (reference, stats) =
            synthesize_single_analytical(p, theta, build.solids(), k, 1e-6).unwrap();
        assert_eq!(
            (stats.local_probe_steps, stats.full_fallback_params),
            (0, 0)
        );
        let mut surface = 0_f64;
        for i in 0..26 {
            let (a, b, c) = rates(seeds.get(i));
            let (v, w, r) = rates(reference.get(i));
            surface = surface
                .max((v - a).norm())
                .max((w - b).norm())
                .max((r - c).abs());
        }
        let velocity = graph.jvp(&d).unwrap();
        let old = evaluate_with_sensitivity(body, plan, &reference).unwrap();
        let error = velocity
            .iter()
            .zip(&old.velocities)
            .map(|(&u, &v)| (u - v).norm())
            .fold(0., f64::max);
        let reverse = (checked.contract_checked(&reference).unwrap() - g).abs();
        let dot = |a: &[Vec3]| a.iter().zip(&weights).map(|(&v, &w)| v.dot(w)).sum::<f64>();
        let adj = (dot(&velocity) - g).abs();
        let h = 1e-5;
        let mut layout = 0;
        let mut rebuild = |sign: f64| {
            let mut t = theta.to_vec();
            t[k] += sign * h;
            let solids = p.build_all_solids(&t).unwrap();
            let edited = solids[output].as_brep().unwrap();
            let replay = evaluate_plan(edited, plan).unwrap().positions;
            let fresh = capture_plan(edited, &params).unwrap();
            if fresh.triangles != plan.triangles
                || fresh.base_positions.len() != replay.len()
                || fresh
                    .base_positions
                    .iter()
                    .zip(&replay)
                    .any(|(&x, &y)| (x - y).norm() > 1e-9)
            {
                layout += 1;
            }
            replay
        };
        let plus = rebuild(1.);
        let minus = rebuild(-1.);
        let central: Vec<_> = plus
            .iter()
            .zip(&minus)
            .map(|(&a, &b)| (a - b) / (2. * h))
            .collect();
        let fd = central
            .iter()
            .zip(&velocity)
            .map(|(&u, &v)| (u - v).norm())
            .fold(0., f64::max);
        let loss = (dot(&central) - g).abs();
        println!("motion,{case},{circle_segments},{height_segments},{k},{},{surface:e},{error:e},{reverse:e},{adj:e},{fd:e},{loss:e},{layout}",velocity.len());
        assert!(surface < 1e-9 && error < 1e-9 && reverse < 1e-9 && adj < 1e-9);
        assert!(fd < 1e-7 && loss < 1e-6);
        assert_eq!(layout, 0);
    }
}

#[test]
fn compare_all_axes_with_checked_loop_and_rebuilt_boxes() {
    let p = program();
    for (case, theta) in boxes().enumerate() {
        compare(&p, &theta, case, 24, 2);
    }
}

#[test]
fn shared_expressions_rotated_offsets_and_multiple_resolutions() {
    let mut spec = program().spec().clone();
    let shared = Expr::Mul {
        a: Box::new(Expr::param(0)),
        b: Box::new(Expr::param(9)),
    };
    if let NodeOp::Cube { sx, .. } = &mut spec.nodes[0] {
        *sx = shared.clone();
    }
    if let NodeOp::Translate { y, .. } = &mut spec.nodes[2] {
        *y = shared.clone();
    }
    spec.nodes.insert(
        3,
        NodeOp::Rotate {
            target: 2,
            x_deg: Expr::param(7),
            y_deg: shared,
            z_deg: Expr::param(6),
        },
    );
    spec.nodes[4] = NodeOp::Fillet {
        target: 3,
        radius: Expr::param(9),
    };
    spec.output = 4;
    let p = Program::from_spec(spec).unwrap();
    for (c, h) in [(12, 1), (24, 2), (48, 4)] {
        compare(&p, &boxes().nth(4).unwrap(), 20, c, h);
    }
}

#[test]
fn check_inputs_even_for_zero_weights() {
    let p = Program::from_json(include_str!("fixtures/fillet_all.json")).unwrap();
    let b = p.build_with_history(&[10., 1.5]).unwrap();
    let mut params = TessellationParams {
        circle_segments: 24,
        height_segments: 2,
        ..Default::default()
    };
    assert!(matches!(
        b.fillet_graph(0, &params),
        Err(FilletError::History(_))
    ));
    let graph = b.fillet_graph(1, &params).unwrap();
    assert!(matches!(
        graph.jvp(&[1.]),
        Err(FilletError::Direction { .. })
    ));
    assert!(matches!(
        graph.jvp(&[f64::NAN, 0.]),
        Err(FilletError::NonFinite)
    ));
    assert!(matches!(graph.vjp(&[]), Err(FilletError::Solve(_))));
    let mut weights = vec![Vec3::default(); graph.plan().nodes.len()];
    assert_eq!(graph.vjp(&weights).unwrap(), [0., 0.]);
    weights[0].x = f64::INFINITY;
    assert!(matches!(graph.vjp(&weights), Err(FilletError::NonFinite)));
    params.height_segments = 0;
    assert!(matches!(
        b.fillet_graph(1, &params),
        Err(FilletError::Resolution)
    ));
}

#[test]
fn independent_scale_and_rigid_field() {
    let p = program();
    let params = TessellationParams {
        circle_segments: 24,
        height_segments: 2,
        ..Default::default()
    };
    for (case, theta) in boxes().enumerate() {
        let b = p.build_with_history(&theta).unwrap();
        let graph = b.fillet_graph(3, &params).unwrap();
        // Scale all lengths, including the placement, then add a unit
        // world-X spin (the outer Euler rotation) and a rigid shift.
        let mut dir = theta;
        dir[3..6].copy_from_slice(&[1_f64.to_degrees(), 0., 0.]);
        let shift = Vec3::new(0.1, -0.4, 0.9);
        dir[6] += shift.x;
        dir[7] += shift.y;
        dir[8] += shift.z;
        let pivot = Vec3::new(theta[6], theta[7], theta[8]);
        let velocity = graph.jvp(&dir).unwrap();
        let worst = velocity
            .iter()
            .zip(&graph.plan().base_positions)
            .map(|(&v, &p)| {
                let expected = p.coords() + Vec3::x().cross(p.coords() - pivot) + shift;
                (v - expected).norm()
            })
            .fold(0., f64::max);
        println!("rigid,{case},{},{worst:e}", velocity.len());
        assert!(worst < 1e-9);
    }
}

#[test]
fn positive_span_beside_contact() {
    let p = Program::from_json(include_str!("fixtures/fillet_all.json")).unwrap();
    compare(&p, &[10., 4.99], 21, 24, 2);
    compare(&p, &[10., 4.999], 22, 24, 2);
    compare(
        &program(),
        &[10., 10., 10., 23., 23., 23., -3., 2., 1., 4.999],
        23,
        24,
        2,
    );
    // With 0.0002 straight length, multiple distinct welded vertices
    // are within the generic 0.001 replay radius. Keep that refusal.
    // Differentiate independently captured positions after checking
    // their material slots and triangle indices on both sides.
    let params = TessellationParams {
        circle_segments: 24,
        height_segments: 2,
        ..Default::default()
    };
    let theta = [10., 4.9999];
    let build = p.build_with_history(&theta).unwrap();
    let graph = build.fillet_graph(1, &params).unwrap();
    let plan = graph.plan();
    let weights = vec![Vec3::new(0.2, 0.7, -0.9); plan.nodes.len()];
    let gradient = graph.vjp(&weights).unwrap();
    for (k, &g) in gradient.iter().enumerate() {
        let mut d = [0.; 2];
        d[k] = 1.;
        let v = graph.jvp(&d).unwrap();
        let h = 1e-5;
        let sample = |sign: f64| {
            let mut t = theta;
            t[k] += sign * h;
            let edit = p.build_all_solids(&t).unwrap();
            let body = edit[1].as_brep().unwrap();
            assert!(matches!(
                evaluate_plan(body, plan),
                Err(solidgrad_tessellate::frozen::FrozenError::CorrespondenceLost { .. })
            ));
            let fresh = capture_plan(body, &params).unwrap();
            assert_eq!(fresh.triangles, plan.triangles);
            assert_eq!(fresh.nodes.len(), plan.nodes.len());
            use solidgrad_tessellate::frozen::NodeRecipe::*;
            for (a, b) in fresh.nodes.iter().zip(&plan.nodes) {
                match (a, b) {
                    (TopoVertex { vertex: a }, TopoVertex { vertex: b }) => assert_eq!(a, b),
                    (
                        SurfaceUv { face: a, u, v },
                        SurfaceUv {
                            face: b,
                            u: x,
                            v: y,
                        },
                    ) => {
                        assert_eq!(a, b);
                        assert!((u - x).abs() < 1e-9 && (v - y).abs() < 1e-9);
                    }
                    _ => panic!("different material samples"),
                }
            }
            fresh.base_positions
        };
        let plus = sample(1.);
        let minus = sample(-1.);
        let mut loss = 0.;
        let mut worst = 0_f64;
        for (i, (&a, &b)) in plus.iter().zip(&minus).enumerate() {
            let fd = (a - b) / (2. * h);
            loss += weights[i].dot(fd);
            worst = worst.max((fd - v[i]).norm());
        }
        println!("narrow,{k},{},{worst:e},{:e}", v.len(), (loss - g).abs());
        assert!(worst < 1e-7 && (loss - g).abs() < 1e-6);
    }
    for radius in [5., 5.0001] {
        assert!(p.build_with_history(&[10., radius]).is_err());
    }
}
