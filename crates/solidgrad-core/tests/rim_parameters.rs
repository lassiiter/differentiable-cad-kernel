//! Parameter binding, transform order and correlated motions on a shared cutter.
use solidgrad::solidgrad_booleans::history::StationKind;
use solidgrad_core::{program::rim_motion::RimError, Expr, NodeOp, Program, ProgramSpec};
use solidgrad_math::{Point3, Vec3};

const GRAPH: &str = include_str!("fixtures/shared_tool.json");

fn orbit() -> ProgramSpec {
    use Expr::{Add, Div, Mul, Sin, Sub};
    let p = Expr::param;
    let c = Expr::constant;
    let mut spec: ProgramSpec = serde_json::from_str(GRAPH).unwrap();
    spec.num_params = 5;
    spec.param_names.clear();
    // Translate by x²/4 + sin(b), then rotate the translated tool by
    // a - b degrees around the global origin. The second tool uses 20-x.
    let squared = Mul {
        a: p(1).into(),
        b: p(1).into(),
    };
    let offset = Add {
        a: Div {
            a: squared.into(),
            b: c(4.).into(),
        }
        .into(),
        b: Sin { a: p(3).into() }.into(),
    };
    spec.nodes[1] = NodeOp::Translate {
        target: 0,
        x: offset,
        y: c(5.),
        z: c(-1.),
    };
    spec.nodes.insert(
        2,
        NodeOp::Rotate {
            target: 1,
            x_deg: c(0.),
            y_deg: c(0.),
            z_deg: Sub {
                a: p(2).into(),
                b: p(3).into(),
            },
        },
    );
    spec.nodes[4] = NodeOp::Cube {
        sx: c(20.),
        sy: c(10.),
        sz: p(4),
    };
    spec.nodes[5] = NodeOp::Difference { a: 4, b: 2 };
    spec.nodes[6] = NodeOp::Difference { a: 5, b: 3 };
    spec.output = 6;
    spec
}

fn weights(n: usize) -> Vec<Vec3> {
    (0..n)
        .map(|i| Vec3::new((i as f64).cos(), 0.15, -0.4))
        .collect()
}

#[test]
fn rotation_of_an_offset_tool_and_height_on_inherited_caps() {
    let program = Program::from_spec(orbit()).unwrap();
    let theta = [1.5, 4., 5., 0., 6.];
    let build = program.build_with_history(&theta).unwrap();
    let graph = build.rim_graph(6).unwrap();
    let rules = graph.rules();
    let loads: Vec<_> = rules
        .iter()
        .map(|r| weights(r.rim().stations.len()))
        .collect();
    let objective = graph.vjp(&loads).unwrap();
    let mut aggregate = 0_f64;
    let t = &build.solids()[6].as_brep().unwrap().topology;
    let (s, c) = theta[2].to_radians().sin_cos();
    let mut errors = [0_f64; 3];
    let mut count = 0;
    let h = 1e-5;
    for k in 0..5 {
        let mut dir = [0.; 5];
        dir[k] = 1.;
        let shared = graph.jvp(&dir).unwrap();
        let mut combined = 0.;
        let shifted = |step: f64| {
            let mut x = theta;
            x[k] += step;
            program.build_with_history(&x).unwrap()
        };
        let plus = shifted(h);
        let minus = shifted(-h);
        let a = plus.rims(6).unwrap();
        let b = minus.rims(6).unwrap();
        let ta = &plus.solids()[6].as_brep().unwrap().topology;
        let tb = &minus.solids()[6].as_brep().unwrap().topology;
        assert_eq!((rules.len(), a.len(), b.len()), (4, 4, 4));
        for (i, rule) in rules.iter().enumerate() {
            let bound = build.bind_rim(rule).unwrap();
            let v = bound.jvp(&dir).unwrap();
            let w = weights(v.len());
            let pb = bound.vjp(&w).unwrap();
            assert_eq!(pb.gradient().unwrap().len(), 5);
            let g = pb.gradient().unwrap()[k];
            assert_eq!(g, pb.contract_checked(&dir).unwrap());
            let top = i % 2 == 1;
            let z = if top { theta[4] } else { 0. };
            let center = if i < 2 {
                Point3::new(4. * c - 5. * s, 4. * s + 5. * c, z)
            } else {
                Point3::new(16., 5., z)
            };
            let omega = if i < 2 {
                (dir[2] - dir[3]).to_radians()
            } else {
                0.
            };
            let mut origin = if i < 2 {
                Vec3::new(c, s, 0.) * (2. * dir[1] + dir[3])
                    + Vec3::new(-center.y, center.x, 0.) * omega
            } else {
                -Vec3::x() * dir[1]
            };
            if top {
                origin.z = dir[4];
            }
            assert_eq!(
                (a[i].stations.len(), b[i].stations.len()),
                (v.len(), v.len())
            );
            let mut fd_loss = 0.;
            for (j, p) in rule.rim().stations.iter().enumerate() {
                let (pa, pb) = (a[i].stations[j], b[i].stations[j]);
                assert_eq!((pa.kind, pb.kind), (p.kind, p.kind));
                let arm = t.vertices[p.vertex].point - center;
                let mut exact = origin + arm * (dir[0] / theta[0]);
                if p.kind == StationKind::Seam {
                    exact += Vec3::z().cross(arm) * omega;
                }
                let fd = (ta.vertices[pa.vertex].point - tb.vertices[pb.vertex].point) / (2. * h);
                assert!((shared[i][j] - v[j]).norm() < 1e-10);
                let e = (shared[i][j] - exact).norm();
                let f = (v[j] - fd).norm();
                assert!(e < 1e-10 && f < 1e-7, "{k} {i} {j} {e} {f}");
                errors[0] = errors[0].max(e);
                errors[1] = errors[1].max(f);
                fd_loss += w[j].dot(fd);
                count += 1;
            }
            assert!((g - fd_loss).abs() < 1e-6);
            errors[2] = errors[2].max((g - fd_loss).abs());
            combined += fd_loss;
        }
        let gap = (objective.gradient().unwrap()[k] - combined).abs();
        assert!(gap < 1e-6);
        aggregate = aggregate.max(gap);
    }
    println!("orbit_sum,{aggregate:e}");
    println!(
        "orbit,{count},{:e},{:e},{:e}",
        errors[0], errors[1], errors[2]
    );
}

#[test]
fn admissibility_follows_parameter_correlations_even_under_cancellation() {
    let program = Program::from_spec(orbit()).unwrap();
    let theta = [1.5, 4., 0., 0., 6.];
    let build = program.build_with_history(&theta).unwrap();
    let joint = [0., 0., 1., 1., 0.];
    for rule in build.rim_rules(6).unwrap().iter().take(2) {
        let bound = build.bind_rim(rule).unwrap();
        let v = bound.jvp(&joint).unwrap();
        assert!(v.iter().all(|&u| (u - Vec3::x()).norm() < 1e-12));
        let w = weights(v.len());
        for loss in [w, vec![Vec3::default(); v.len()]] {
            let pb = bound.vjp(&loss).unwrap();
            assert!(matches!(
                pb.gradient(),
                Err(RimError::RestrictedGradient(_))
            ));
            let expected: f64 = loss.iter().map(|x| x.x).sum();
            assert!((pb.contract_checked(&joint).unwrap() - expected).abs() < 1e-10);
            for bad in [
                [0., 0., 1., 0., 0.],
                [0., 0., 0., 1., 0.],
                [0., 0., 1e-14, 0., 0.],
            ] {
                assert!(matches!(bound.jvp(&bad), Err(RimError::ConflictingSeam(_))));
                assert!(matches!(
                    pb.contract_checked(&bad),
                    Err(RimError::ConflictingSeam(_))
                ));
            }
        }
    }
    // With the same scalar on both sides, all parameter directions are legal.
    let mut spec = orbit();
    let NodeOp::Rotate { z_deg, .. } = &mut spec.nodes[2] else {
        unreachable!()
    };
    *z_deg = Expr::Sub {
        a: Expr::param(3).into(),
        b: Expr::param(3).into(),
    };
    let tied = Program::from_spec(spec).unwrap();
    let build = tied.build_with_history(&theta).unwrap();
    for rule in build.rim_rules(6).unwrap().iter().take(2) {
        let bound = build.bind_rim(rule).unwrap();
        let w = weights(rule.rim().stations.len());
        let pb = bound.vjp(&w).unwrap();
        assert!((pb.gradient().unwrap()[3] - w.iter().map(|x| x.x).sum::<f64>()).abs() < 1e-10);
    }
}

#[test]
fn binding_owns_the_original_parameters_and_refuses_stale_or_unsupported_motion() {
    let program = Program::from_spec(orbit()).unwrap();
    let mut theta = [1.5, 4., 0., 0., 6.];
    let build = program.build_with_history(&theta).unwrap();
    let rule = build.rim_rules(6).unwrap().remove(0);
    for x in [4., 4.5] {
        theta[1] = x;
        let other = program.build_with_history(&theta).unwrap();
        assert!(matches!(other.bind_rim(&rule), Err(RimError::StaleBuild)));
    }
    let bound = build.bind_rim(&rule).unwrap();
    let v = bound.jvp(&[0., 1., 0., 0., 0.]).unwrap();
    assert!(v.iter().all(|&x| (x - Vec3::x() * 2.).norm() < 1e-12));
    let pb = bound.vjp(&weights(v.len())).unwrap();
    assert!(matches!(
        bound.jvp(&[]),
        Err(RimError::DirectionLength { .. })
    ));
    assert!(matches!(
        pb.contract_checked(&[]),
        Err(RimError::DirectionLength { .. })
    ));
    assert!(matches!(
        bound.jvp(&[f64::NAN; 5]),
        Err(RimError::NonFinite)
    ));
    assert!(matches!(
        pb.contract_checked(&[f64::INFINITY; 5]),
        Err(RimError::NonFinite)
    ));
    for tilt in [true, false] {
        let mut spec = orbit();
        let NodeOp::Rotate { x_deg, z_deg, .. } = &mut spec.nodes[2] else {
            unreachable!()
        };
        if tilt {
            *x_deg = Expr::param(2);
        } else {
            *z_deg = Expr::Abs {
                a: Expr::param(2).into(),
            };
        }
        let p = Program::from_spec(spec).unwrap();
        let new = p.build_with_history(&theta).unwrap();
        let r = new.rim_rules(6).unwrap().remove(0);
        if tilt {
            assert!(matches!(
                new.bind_rim(&r),
                Err(RimError::UnsupportedNode(2))
            ));
        } else {
            assert!(matches!(
                new.bind_rim(&r),
                Err(RimError::UnsupportedExpression(2))
            ));
        }
    }
}

#[test]
fn angular_constraint_uses_the_authored_order_of_operations() {
    let mut spec = orbit();
    let NodeOp::Rotate { z_deg, .. } = &mut spec.nodes[2] else {
        unreachable!()
    };
    let triple = Expr::Mul {
        a: Expr::constant(3.).into(),
        b: Expr::param(2).into(),
    };
    *z_deg = Expr::Sub {
        a: triple.into(),
        b: Expr::param(3).into(),
    };
    let program = Program::from_spec(spec).unwrap();
    let build = program.build_with_history(&[1.5, 4., 0., 0., 6.]).unwrap();
    let rule = build.rim_rules(6).unwrap().remove(0);
    let bound = build.bind_rim(&rule).unwrap();
    let zero = vec![Vec3::default(); rule.rim().stations.len()];
    let pb = bound.vjp(&zero).unwrap();
    // Distributing the degree conversion over (3a - b) changes the
    // floating-point zero test in *both* directions for these neighbors.
    let joint = [0., 0., 0.3, 3. * 0.3, 0.];
    let split = [0., 0., 0.3, 0.9, 0.];
    assert!(bound.jvp(&joint).is_ok());
    assert!(matches!(
        bound.jvp(&split),
        Err(RimError::ConflictingSeam(_))
    ));
    let graph = build.rim_graph(6).unwrap();
    let loads: Vec<_> = graph
        .rules()
        .iter()
        .map(|r| vec![Vec3::default(); r.rim().stations.len()])
        .collect();
    let combined = graph.vjp(&loads).unwrap();
    assert!(graph.jvp(&joint).is_ok());
    assert!(matches!(
        graph.jvp(&split),
        Err(RimError::ConflictingSeam(_))
    ));
    assert_eq!(combined.contract_checked(&joint).unwrap(), 0.);
    assert!(matches!(
        combined.contract_checked(&split),
        Err(RimError::ConflictingSeam(_))
    ));
    let a = pb.contract_checked(&joint);
    let b = pb.contract_checked(&split);
    assert!(
        matches!(a, Ok(0.)) && matches!(b, Err(RimError::ConflictingSeam(_))),
        "{a:?} {b:?}"
    );
}

#[test]
fn shared_graph_keeps_independent_motion_checks_under_cancellation() {
    let mut spec = orbit();
    // Both holes are aligned. Their two equal-valued angular expressions
    // have independent parameters. The second cut must preserve both.
    let spin = |target, index| NodeOp::Rotate {
        target,
        x_deg: Expr::constant(0.),
        y_deg: Expr::constant(0.),
        z_deg: Expr::Sin {
            a: Expr::param(index).into(),
        },
    };
    spec.nodes[2] = spin(1, 2);
    spec.nodes.insert(4, spin(3, 3));
    spec.nodes[6] = NodeOp::Difference { a: 5, b: 2 };
    spec.nodes[7] = NodeOp::Difference { a: 6, b: 4 };
    spec.output = 7;
    let program = Program::from_spec(spec).unwrap();
    let build = program.build_with_history(&[1.5, 4., 0., 0., 6.]).unwrap();
    let graph = build.rim_graph(7).unwrap();
    let mut loss: Vec<_> = graph
        .rules()
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let sign = if i % 2 == 0 { 1. } else { -1. };
            vec![Vec3::x() * sign; r.rim().stations.len()]
        })
        .collect();
    for zero in [false, true] {
        if zero {
            for w in &mut loss {
                w.fill(Vec3::default());
            }
        }
        let pb = graph.vjp(&loss).unwrap();
        assert!(matches!(
            pb.gradient(),
            Err(RimError::RestrictedGradient(_))
        ));
        for k in 0..5 {
            let mut dir = [0.; 5];
            dir[k] = 1.;
            if k == 2 || k == 3 {
                assert!(matches!(graph.jvp(&dir), Err(RimError::ConflictingSeam(_))));
                assert!(matches!(
                    pb.contract_checked(&dir),
                    Err(RimError::ConflictingSeam(_))
                ));
            } else {
                assert!(graph.jvp(&dir).is_ok());
                assert!(pb.contract_checked(&dir).unwrap().abs() < 1e-10);
            }
        }
    }
    assert!(matches!(
        graph.vjp(&loss[..2]),
        Err(RimError::RimCount { .. })
    ));
    loss[2].pop();
    assert!(matches!(graph.vjp(&loss), Err(RimError::Length { .. })));
    assert!(matches!(
        graph.jvp(&[1.; 3]),
        Err(RimError::DirectionLength { .. })
    ));
    // A subgraph includes only the first tool. The other spin parameter
    // is also used by the translation, which is admissible by itself.
    let early = build.rim_graph(6).unwrap();
    assert_eq!(early.rules().len(), 2);
    let dir = [0., 0., 0., 1., 0.];
    assert!(early
        .jvp(&dir)
        .unwrap()
        .iter()
        .flatten()
        .all(|&v| (v - Vec3::x()).norm() < 1e-10));
    let loads: Vec<_> = early
        .rules()
        .iter()
        .map(|r| vec![Vec3::x(); r.rim().stations.len()])
        .collect();
    let expected = loads.iter().map(Vec::len).sum::<usize>() as f64;
    assert!((early.vjp(&loads).unwrap().contract_checked(&dir).unwrap() - expected).abs() < 1e-10);
}
