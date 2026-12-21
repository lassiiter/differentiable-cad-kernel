//! Differential controls for the first A3 local operation.
use solidgrad::solidgrad_booleans::history::{HistoryError, StationKind};
use solidgrad_core::{
    program::rim_motion::{RimError, RimMotion},
    seed::synthesize_single_analytical,
    Expr, NodeOp, Program, ProgramSpec,
};
use solidgrad_diff::{evaluate_with_pullback, evaluate_with_sensitivity};
use solidgrad_math::{Point3, Vec3};
use solidgrad_tessellate::{
    frozen::{canonical_index, capture_plan, NodeRecipe},
    TessellationParams,
};
use std::collections::HashMap;

const GRAPH: &str = include_str!("fixtures/shared_tool.json");

fn weights(n: usize, offset: usize) -> Vec<Vec3> {
    (0..n)
        .map(|i| {
            let t = (i + offset) as f64;
            Vec3::new((t * 0.3).sin(), (t * 0.21).cos(), (t + 0.2).sin())
        })
        .collect()
}

fn dot(a: &[Vec3], b: &[Vec3]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(v, w)| v.dot(*w)).sum()
}

#[test]
fn shared_tool_matches_checked_parameter_loop() {
    let program = Program::from_json(GRAPH).unwrap();
    for theta in [[1.5, 4.], [1.2, 15.]] {
        let build = program.build_with_history(&theta).unwrap();
        let graph = build.rim_graph(5).unwrap();
        let rules = graph.rules();
        let body = build.solids()[5].as_brep().unwrap();
        let index = canonical_index(body);
        let plan = capture_plan(
            body,
            &TessellationParams {
                circle_segments: 24,
                height_segments: 2,
                ..Default::default()
            },
        )
        .unwrap();
        let slots: HashMap<_, _> = plan
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(i, node)| {
                if let NodeRecipe::TopoVertex { vertex } = node {
                    Some((index.vertices[*vertex as usize], i))
                } else {
                    None
                }
            })
            .collect();
        for k in 0..2 {
            let (seed, stats) =
                synthesize_single_analytical(&program, &theta, build.solids(), k, 1e-6).unwrap();
            assert_eq!(
                (stats.local_probe_steps, stats.full_fallback_params),
                (0, 0)
            );
            let reference = evaluate_with_sensitivity(body, &plan, &seed).unwrap();
            let mut all = vec![Vec3::default(); plan.nodes.len()];
            let mut sum = 0.;
            let mut count = 0;
            let mut max_error = 0_f64;
            let mut direction = [0.; 2];
            direction[k] = 1.;
            let shared = graph.jvp(&direction).unwrap();
            let mut loads = Vec::new();
            for (i, rule) in rules.iter().enumerate() {
                let (stock, cutter) = rule.inputs();
                assert_eq!(cutter.base, 0);
                assert_eq!(stock.operand, rule.rim().created_at - 1);
                let m = if k == 0 {
                    RimMotion {
                        radius: 1.,
                        ..Default::default()
                    }
                } else {
                    RimMotion {
                        tool: if cutter.operand == 1 {
                            Vec3::x()
                        } else {
                            -Vec3::x()
                        },
                        ..Default::default()
                    }
                };
                let bound = build.bind_rim(rule).unwrap();
                let v = bound.jvp(&direction).unwrap();
                assert_eq!(v, shared[i]);
                assert_eq!(v, rule.jvp(m).unwrap());
                let w = weights(v.len(), count);
                loads.push(w.clone());
                let g = bound.vjp(&w).unwrap().gradient().unwrap()[k];
                assert!((g - rule.vjp(&w).unwrap().contract_checked(m).unwrap()).abs() < 1e-10);
                assert!((dot(&v, &w) - g).abs() < 1e-10);
                sum += g;
                for ((p, velocity), weight) in rule.rim().stations.iter().zip(v).zip(w) {
                    let i = slots[&p.vertex];
                    let error = (reference.velocities[i] - velocity).norm();
                    assert!(error < 1e-9);
                    max_error = max_error.max(error);
                    all[i] += weight;
                    count += 1;
                }
            }
            assert_eq!(count, body.topology.vertices.len() - 8);
            let mesh = evaluate_with_pullback(body, &plan, &all).unwrap();
            let shared = graph.vjp(&loads).unwrap().gradient().unwrap()[k];
            assert!((sum - shared).abs() < 1e-10);
            let error = (shared - mesh.contract_checked(&seed).unwrap()).abs();
            assert!(error < 1e-9);
            println!(
                "checked,{},{},{k},{count},{max_error:e},{error:e}",
                theta[0], theta[1]
            );
        }
    }
}

// A moving cap, a spinning and translating cutter and a second use of
// the same primitive. Rotation is authored in degrees before translation.
fn spinning() -> Program {
    let mut spec: ProgramSpec = serde_json::from_str(GRAPH).unwrap();
    let c = Expr::constant;
    let p = Expr::param;
    spec.num_params = 5;
    spec.param_names.clear();
    spec.nodes.insert(
        1,
        NodeOp::Rotate {
            target: 0,
            x_deg: c(0.),
            y_deg: c(0.),
            z_deg: p(2),
        },
    );
    spec.nodes[2] = NodeOp::Translate {
        target: 1,
        x: p(1),
        y: c(5.),
        z: p(4),
    };
    spec.nodes[5] = NodeOp::Translate {
        target: 4,
        x: c(0.),
        y: c(0.),
        z: p(3),
    };
    spec.nodes[6] = NodeOp::Difference { a: 5, b: 2 };
    spec.nodes.push(NodeOp::Difference { a: 6, b: 3 });
    spec.output = 7;
    Program::from_spec(spec).unwrap()
}

#[test]
fn edited_rims_follow_their_own_witnesses() {
    let program = spinning();
    let dir = [0.3, -0.8, 2.3, 0.61, -0.7];
    let controls = [-0.02, 0.02, 12.5].map(|angle| ([1.5, 4., angle, 0.1, -1.], dir));
    let mut state = 0xa3_51d3_u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) as f64) / (1_u64 << 32) as f64
    };
    let seeded = (0..16).map(|_| {
        let theta = [
            0.75 + 1.25 * random(),
            3. + 3. * random(),
            90. * random() - 45.,
            random() * 0.4 - 0.2,
            random() * 0.4 - 1.2,
        ];
        let rates = std::array::from_fn(|_| 2. * random() - 1.);
        (theta, rates)
    });
    let mut changes = Vec::new();
    for (case, (theta, dir)) in controls.into_iter().chain(seeded).enumerate() {
        let degrees = theta[2];
        let build = program.build_with_history(&theta).unwrap();
        let graph = build.rim_graph(7).unwrap();
        let rules = graph.rules();
        let shared = graph.jvp(&dir).unwrap();
        let loads: Vec<_> = shared
            .iter()
            .enumerate()
            .map(|(i, v)| weights(v.len(), i))
            .collect();
        let pb = graph.vjp(&loads).unwrap();
        let shared_loss = pb.contract_checked(&dir).unwrap();
        let shared_dot: f64 = shared.iter().zip(&loads).map(|(v, w)| dot(v, w)).sum();
        assert!((shared_dot - shared_loss).abs() < 1e-10);
        let mesh = build
            .mesh_graph(
                7,
                &TessellationParams {
                    circle_segments: 128,
                    height_segments: 4,
                    ..Default::default()
                },
            )
            .unwrap();
        let mesh_query = mesh.with_moments().unwrap();
        let mesh_weights = weights(mesh.plan().nodes.len(), case);
        let plate = build.plate_graph(7).unwrap();
        let joint = plate.with_rims().unwrap();
        let load = [0.3, 0.02, -0.04, 0.07];
        let (mesh_dm, mesh_rates) = mesh_query.jvp(&dir).unwrap();
        let mesh_loss = mesh_query
            .vjp(&mesh_weights, load)
            .unwrap()
            .contract_checked(&dir)
            .unwrap();
        let mesh_dot = dot(&mesh_rates, &mesh_weights)
            + mesh_dm
                .into_iter()
                .zip(load)
                .map(|(a, b)| a * b)
                .sum::<f64>();
        let mesh_dual = (mesh_loss - mesh_dot).abs();
        assert!(mesh_dual < 1e-10);
        let rates = plate.jvp(&dir).unwrap();
        assert_eq!(joint.jvp(&dir).unwrap(), (rates, shared.clone()));
        let continuous = plate.vjp(load).unwrap().contract_checked(&dir).unwrap();
        let mixed = joint
            .vjp(load, &loads)
            .unwrap()
            .contract_checked(&dir)
            .unwrap();
        let product = |v: [f64; 4]| v.into_iter().zip(load).map(|(a, b)| a * b).sum::<f64>();
        let dual = (mixed - (product(rates) + shared_dot)).abs();
        let split = (mixed - (continuous + shared_loss)).abs();
        assert!(dual < 1e-10 && split < 1e-10 && (product(rates) - continuous).abs() < 1e-10);
        let t = &build.solids()[7].as_brep().unwrap().topology;
        for h in [1e-4, 1e-5, 1e-6] {
            let perturb = |step: f64| {
                let edited: [f64; 5] = std::array::from_fn(|i| theta[i] + step * dir[i]);
                program.build_with_history(&edited).unwrap()
            };
            let plus = perturb(h);
            let minus = perturb(-h);
            let a = plus.rims(7).unwrap();
            let b = minus.rims(7).unwrap();
            let ta = &plus.solids()[7].as_brep().unwrap().topology;
            let tb = &minus.solids()[7].as_brep().unwrap().topology;
            assert_eq!((rules.len(), a.len(), b.len()), (4, 4, 4));
            // Only compare fresh stations when both steps keep the grid.
            // The discrete sampler is outside the differentiated rule.
            let grids = [0., h, -h].map(|step| {
                solidgrad_tessellate::canonical_arc::arc_segments(theta[0] + step * dir[0], 32)
                    as usize
            });
            let stable = grids[0] == grids[1] && grids[0] == grids[2];
            if !stable {
                changes.push((case, h, grids));
            }
            let mut count = 0;
            let mut analytic = 0_f64;
            let mut fresh = 0_f64;
            let mut weighted = 0_f64;
            let mut adjoint = 0_f64;
            let mut total = 0.;
            let mut fresh_loss = 0.;
            for (i, rule) in rules.iter().enumerate() {
                let first = i < 2;
                let m = RimMotion {
                    plane: Vec3::z() * dir[3],
                    tool: if first {
                        Vec3::new(dir[1], 0., dir[4])
                    } else {
                        Vec3::x() * -dir[1]
                    },
                    radius: dir[0],
                    spin: if first { dir[2].to_radians() } else { 0. },
                };
                let bound = build.bind_rim(rule).unwrap();
                let v = bound.jvp(&dir).unwrap();
                assert_eq!(v, rule.jvp(m).unwrap());
                assert_eq!(v, shared[i]);
                let w = weights(v.len(), i);
                let pullback = bound.vjp(&w).unwrap();
                let g = pullback.contract_checked(&dir).unwrap();
                total += g;
                assert!(pullback.gradient().is_ok());
                assert!((g - rule.vjp(&w).unwrap().contract_checked(m).unwrap()).abs() < 1e-10);
                assert!((dot(&v, &w) - g).abs() < 1e-10);
                adjoint = adjoint.max((dot(&v, &w) - g).abs());
                for (rim, n) in [rule.rim(), &a[i], &b[i]].into_iter().zip(grids) {
                    assert_eq!(
                        rim.stations
                            .iter()
                            .filter(|s| s.kind != StationKind::Seam)
                            .count(),
                        n
                    );
                    assert_eq!(rim.stations.len(), n + usize::from(first));
                }
                let center = Point3::new(
                    if first { theta[1] } else { 20. - theta[1] },
                    5.,
                    if i % 2 == 0 { theta[3] } else { theta[3] + 6. },
                );
                let mut fd_dot = 0.;
                for (j, point) in rule.rim().stations.iter().enumerate() {
                    let radial = t.vertices[point.vertex].point - center;
                    let mut exact = Vec3::new(m.tool.x, 0., dir[3]) + radial * (dir[0] / theta[0]);
                    if point.kind == StationKind::Seam {
                        exact += Vec3::z().cross(radial) * m.spin;
                    }
                    assert!((v[j] - exact).norm() < 1e-10);
                    count += 1;
                    analytic = analytic.max((v[j] - exact).norm());
                    if !stable {
                        continue;
                    }
                    let (pa, pb) = (a[i].stations[j], b[i].stations[j]);
                    assert_eq!((pa.kind, pb.kind), (point.kind, point.kind));
                    let fd =
                        (ta.vertices[pa.vertex].point - tb.vertices[pb.vertex].point) / (2. * h);
                    assert!(
                        (fd - v[j]).norm() < 1e-7,
                        "{degrees} {h} {i} {j} {fd:?} {:?}",
                        v[j]
                    );
                    fresh = fresh.max((fd - v[j]).norm());
                    fd_dot += w[j].dot(fd);
                }
                if stable {
                    assert!((g - fd_dot).abs() < 1e-6);
                    weighted = weighted.max((g - fd_dot).abs());
                    fresh_loss += fd_dot;
                }
            }
            let agreement = (total - shared_loss).abs();
            let identity = (shared_dot - shared_loss).abs();
            assert!(agreement < 1e-10);
            // The continuous reference is valid even when the station grid changes.
            let pa = plus.plate_graph(7).unwrap().values();
            let pb = minus.plate_graph(7).unwrap().values();
            let fresh_moments = product(std::array::from_fn(|i| (pa[i] - pb[i]) / (2. * h)));
            let moment_error = (continuous - fresh_moments).abs();
            let (a, b) = (mesh.replay(&plus), mesh.replay(&minus));
            let n = mesh_rates.len();
            if stable {
                let (a, b) = (a.unwrap(), b.unwrap());
                let mut central = fresh_moments;
                let mut worst = 0_f64;
                for i in 0..n {
                    let fd = (a[i] - b[i]) / (2. * h);
                    worst = worst.max((fd - mesh_rates[i]).norm());
                    central += mesh_weights[i].dot(fd);
                }
                let e = (mesh_loss - central).abs();
                println!("sweep,{case},{h},{n},{mesh_dual:e},{worst:e},{e:e}");
                assert!(worst < 1e-7 && e < 1e-6);
            } else {
                assert!(a.is_ok() && matches!(b, Err(RimError::InvalidMesh(_))));
                println!("sweep,{case},{h},{n},{mesh_dual:e},,");
            }
            assert!(moment_error < 1e-6, "{case} {h} {moment_error}");
            let joint_error = if stable {
                let e = (mixed - (fresh_moments + fresh_loss)).abs();
                assert!(e < 1e-6);
                format!("{e:e}")
            } else {
                String::new()
            };
            println!("moments,{case},{h},{dual:e},{split:e},{moment_error:e},{joint_error}");
            if stable {
                let error = (fresh_loss - shared_loss).abs();
                assert!(error < 1e-6);
                println!("combined,{case},{h},{count},{agreement:e},{identity:e},{error:e}");
                println!("edit,{case},{h},{count},{analytic:e},{fresh:e},{weighted:e},{adjoint:e}");
            } else {
                println!("combined,{case},{h},{count},{agreement:e},{identity:e},");
                println!("layout,{case},{h},{count},{analytic:e},,,{adjoint:e}");
            }
        }
    }
    assert_eq!(changes, [(14, 1e-4, [91, 91, 92])]);
}

#[test]
fn cancellation_does_not_hide_incompatible_seam_motion() {
    let program = spinning();
    let build = program.build_with_history(&[1.5, 4., 0., 0., -1.]).unwrap();
    let plate = build.plate_graph(7).unwrap();
    let joint = plate.with_rims().unwrap();
    let zero: Vec<_> = joint
        .rules()
        .iter()
        .map(|r| vec![Vec3::default(); r.rim().stations.len()])
        .collect();
    let spin = [0., 0., 1., 0., 0.];
    let load = [1., 2., 3., 4.];
    assert_eq!(plate.jvp(&spin).unwrap(), [0.; 4]);
    assert_eq!(plate.vjp(load).unwrap().gradient().unwrap()[2], 0.);
    let mesh = build.mesh_graph(7, &TessellationParams::default()).unwrap();
    let zeros = vec![Vec3::default(); mesh.plan().nodes.len()];
    assert!(matches!(mesh.jvp(&spin), Err(RimError::ConflictingSeam(_))));
    assert!(matches!(
        mesh.with_moments()
            .unwrap()
            .vjp(&zeros, load)
            .unwrap()
            .gradient(),
        Err(RimError::RestrictedGradient(_))
    ));
    let mixed = joint.vjp(load, &zero).unwrap();
    assert!(matches!(
        joint.jvp(&spin),
        Err(RimError::ConflictingSeam(_))
    ));
    assert!(matches!(
        mixed.gradient(),
        Err(RimError::RestrictedGradient(_))
    ));
    assert!(matches!(
        mixed.contract_checked(&spin),
        Err(RimError::ConflictingSeam(_))
    ));
    assert_eq!(mixed.contract_checked(&[0., 1., 0., 0., 0.]).unwrap(), 0.);
    for rule in build.rim_rules(7).unwrap() {
        let shift = Vec3::new(0.31, -0.83, 0.42);
        let rigid = RimMotion {
            plane: shift,
            tool: shift,
            ..Default::default()
        };
        let v = rule.jvp(rigid).unwrap();
        assert!(v.iter().all(|p| (*p - shift).norm() < 1e-12));
        let w = weights(v.len(), 0);
        let cancel: Vec<_> = w.iter().map(|&v| v + (-v)).collect();
        for loss in [&w, &cancel] {
            let pb = rule.vjp(loss).unwrap();
            assert!((pb.contract_checked(rigid).unwrap() - dot(&v, loss)).abs() < 1e-10);
            for spin in [-1., 1e-14, 1.] {
                let bad = RimMotion { spin, ..rigid };
                assert!(matches!(rule.jvp(bad), Err(RimError::ConflictingSeam(_))));
                assert!(matches!(
                    pb.contract_checked(bad),
                    Err(RimError::ConflictingSeam(_))
                ));
            }
        }
        assert!(matches!(rule.vjp(&[]), Err(RimError::Length { .. })));
        let mut bad_weights = w;
        bad_weights[0].x = f64::INFINITY;
        assert!(matches!(rule.vjp(&bad_weights), Err(RimError::NonFinite)));
        assert!(matches!(
            rule.jvp(RimMotion {
                radius: f64::NAN,
                ..rigid
            }),
            Err(RimError::NonFinite)
        ));
    }
    for arc in [-5e-7_f64, 5e-7] {
        let near = program
            .build_with_history(&[1.5, 4., (arc / 1.5).to_degrees(), 0., -1.])
            .unwrap();
        assert!(matches!(
            near.plate_graph(6),
            Err(RimError::History(HistoryError::AmbiguousRim))
        ));
        assert!(matches!(
            near.rim_rules(6),
            Err(RimError::History(HistoryError::AmbiguousRim))
        ));
    }
    let ambiguous = program.build_with_history(&[1.5, 4., 0., 0., 0.]).unwrap();
    assert!(matches!(
        ambiguous.rim_rules(6),
        Err(RimError::History(HistoryError::AmbiguousRim))
    ));
}

#[test]
fn equal_counts_do_not_hide_a_seam_crossing() {
    let program = spinning();
    let build = |angle| {
        program
            .build_with_history(&[1.5, 4., angle, 0., -1.])
            .unwrap()
    };
    let before = build(-0.02);
    let after = build(0.02);
    let plan = before
        .mesh_graph(7, &TessellationParams::default())
        .unwrap();
    let other = after.mesh_graph(7, &TessellationParams::default()).unwrap();
    assert_eq!(plan.plan().signature, other.plan().signature);
    assert!(matches!(plan.replay(&after), Err(RimError::InvalidMesh(_))));
    assert!(plan.replay(&build(-0.019)).is_ok());
    assert_eq!(
        before.plate_graph(7).unwrap().values(),
        after.plate_graph(7).unwrap().values()
    );
}

#[test]
fn ordinary_capture_respects_an_inherited_rim_restriction() {
    use solidgrad_core::{Capture, CoreError};
    use std::sync::Arc;
    let p = Arc::new(spinning());
    for angle in [0., 360., -0.02, 0.02] {
        let t = [1.5, 4., angle, 0., -1.];
        let b = p.build_with_history(&t).unwrap();
        for (circle_segments, height_segments) in [(24, 2), (48, 3)] {
            let params = TessellationParams {
                circle_segments,
                height_segments,
                ..Default::default()
            };
            let mesh = b.mesh_graph(7, &params).unwrap();
            let cap = Capture::new(
                p.clone(),
                t.to_vec(),
                circle_segments,
                height_segments,
                None,
            )
            .unwrap();
            let w = weights(cap.positions().len(), 7);
            let load: Vec<_> = w.iter().map(|v| [v.x, v.y, v.z]).collect();
            let pb = mesh.vjp(&w).unwrap();
            let ordinary = cap.backward(&load, 1e-6);
            let restricted = angle == 0. || angle == 360.;
            if restricted {
                assert!(matches!(
                    pb.gradient(),
                    Err(RimError::RestrictedGradient(_))
                ));
                assert!(matches!(ordinary, Err(CoreError::Diff(_))));
            } else {
                for (a, b) in ordinary.unwrap().0.iter().zip(pb.gradient().unwrap()) {
                    assert!((a - b).abs() < 1e-9);
                }
            }
            let mut worst = 0_f64;
            for k in 0..t.len() {
                let mut dir = [0.; 5];
                dir[k] = 1.;
                let rates = cap.forward_velocities(k, 1e-6);
                if restricted && k == 2 {
                    assert!(matches!(rates, Err(CoreError::Diff(_))));
                    assert!(matches!(mesh.jvp(&dir), Err(RimError::ConflictingSeam(_))));
                    continue;
                }
                let recorded = mesh.jvp(&dir).unwrap();
                let rates = rates.unwrap();
                assert_eq!(recorded.len(), rates.len());
                for (v, u) in recorded.iter().zip(rates) {
                    worst = worst.max((*v - Vec3::from(u)).norm());
                }
            }
            println!(
                "inherited,{angle},{circle_segments},{height_segments},{restricted},{worst:e}"
            );
            assert!(worst < 1e-9);
        }
    }
}
