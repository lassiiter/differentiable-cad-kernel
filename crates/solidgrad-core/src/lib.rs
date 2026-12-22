#[cfg(feature = "architecture-trace")]
pub mod trace;
pub mod diff;
#[cfg(feature = "joined-bore-study")]
pub mod joined;
pub mod error;
pub mod expr;
pub mod next;
pub mod program;
pub mod seed;

pub use diff::{BackwardTiming, Capture, SurfaceCensus};
pub use error::{CoreError, TopoSig};
pub use expr::Expr;
pub use program::{
    EdgeQuerySpec, FaceRefSpec, HoleLoopSpec, NodeOp, ProfileSpec, Program, ProgramSpec,
    SegmentSpec,
};
pub use seed::SeedingStats;
pub use solidgrad_tessellate::{checked_f32_positions, FrozenQuery, MeshPrecisionError};

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use solidgrad_diff::volume_gradient;
    use solidgrad_math::Point3;

    #[test]
    fn axial_scale_preserves_circular_sections_and_exact_velocities() {
        let p = Expr::param;
        let c = Expr::constant;
        for (kind, body) in [
            ("cylinder", NodeOp::Cylinder { radius: c(5.), height: c(12.), segments: 64 }),
            ("taper", NodeOp::Cone {
                radius_bottom: c(5.), radius_top: c(2.), height: c(12.), segments: 64,
            }),
            ("tip", NodeOp::Cone {
                radius_bottom: c(0.), radius_top: c(5.), height: c(12.), segments: 64,
            }),
        ] {
            let program = Arc::new(Program::from_spec(ProgramSpec {
                num_params: 2,
                param_names: vec!["radial".into(), "axial".into()],
                nodes: vec![
                    body,
                    NodeOp::Rotate { target: 0, x_deg: c(0.), y_deg: c(90.), z_deg: c(0.) },
                    NodeOp::Translate { target: 1, x: c(4.), y: c(2.), z: c(-3.) },
                    NodeOp::Scale { target: 2, x: p(1), y: p(0), z: p(0) },
                ],
                output: 3,
            }).unwrap());
            for theta in [vec![1.3, 0.7], vec![0.8, 1.6], vec![1., 1.]] {
                let cap = Capture::new(Arc::clone(&program), theta.clone(), 64, 2, None).unwrap();
                let stats = cap.analytical_seeding_stats(1e-6).unwrap();
                assert_eq!(stats.local_probe_steps, 0);
                assert_eq!(stats.full_fallback_params, 0);
                let points = cap.positions();
                let weights: Vec<_> = points.iter().map(|v| [v[0], v[1], v[2]]).collect();
                let (grad, _) = cap.backward(&weights, 1e-6).unwrap();
                for k in 0..2 {
                    let velocity = cap.forward_velocities(k, 1e-6).unwrap();
                    let mut dot = 0.;
                    for (v, d) in points.iter().zip(&velocity) {
                        for axis in 0..3 {
                            let expected = if (axis == 0) == (k == 1) {
                                v[axis] / theta[k]
                            } else {
                                0.
                            };
                            assert!((d[axis] - expected).abs() < 1e-9, "{kind} {v:?} {d:?}");
                            dot += v[axis] * expected;
                        }
                    }
                    assert!((grad[k] - dot).abs() < 1e-7, "{kind} {k}");
                }
            }
        }
    }

    #[test]
    fn capped_meridian_moves_with_the_mesh() {
        let c = Expr::constant;
        let p = Expr::param;
        let profile = ProfileSpec {
            origin: [c(0.), c(0.), c(0.)],
            x_dir: [c(1.), c(0.), c(0.)],
            y_dir: [c(0.), c(0.), c(1.)],
            points: vec![[c(0.), c(0.)], [c(5.), c(0.)], [c(3.), c(8.)], [c(0.), c(8.)]],
            segments: vec![],
        };
        for body in [
            NodeOp::Cylinder { radius: c(5.), height: c(8.), segments: 32 },
            NodeOp::Cone {
                radius_bottom: c(5.), radius_top: c(0.), height: c(8.), segments: 32,
            },
            NodeOp::Revolve {
                profile,
                axis_origin: [c(0.), c(0.), c(0.)],
                axis_dir: [c(0.), c(0.), c(1.)],
                angle_deg: c(360.),
            },
        ] {
            let program = Arc::new(Program::from_spec(ProgramSpec {
                num_params: 2,
                param_names: vec!["yaw".into(), "shift".into()],
                nodes: vec![
                    body,
                    NodeOp::Rotate { target: 0, x_deg: c(0.), y_deg: c(0.), z_deg: p(0) },
                    NodeOp::Translate { target: 1, x: p(1), y: c(0.), z: c(0.) },
                ],
                output: 2,
            }).unwrap());
            let theta = vec![21., 2.];
            let cap = Capture::new(program, theta.clone(), 32, 3, None).unwrap();
            let rad = std::f64::consts::PI / 180.;
            for k in 0..2 {
                let at = |step: f64| {
                    let mut t = theta.clone();
                    t[k] += step;
                    cap.evaluate_frozen_at(&t).unwrap()
                };
                let (lo, hi) = (at(-1e-4), at(1e-4));
                let velocity = cap.forward_velocities(k, 1e-6).unwrap();
                for (i, x) in cap.positions().iter().enumerate() {
                    let expected = if k == 0 {
                        [-rad * x[1], rad * (x[0] - theta[1]), 0.]
                    } else {
                        [1., 0., 0.]
                    };
                    for j in 0..3 {
                        let fd = (hi[i][j] - lo[i][j]) / 2e-4;
                        assert!((fd - expected[j]).abs() < 1e-8, "replay {k} {i} {x:?}");
                        assert!((velocity[i][j] - expected[j]).abs() < 1e-8, "JVP {k} {i} {x:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn capped_meridian_synthesis_recovers_centripetal_acceleration() {
        use solidgrad::Solid;
        use solidgrad_diff::{
            evaluate_with_second_derivative, prepare_synthesis, synthesize_from_builds,
            SecondOrderSeeding,
        };
        use solidgrad_tessellate::{frozen::capture_plan, TessellationParams};

        for mut shape in [Solid::cylinder(5., 8., 32), Solid::cone(5., 3., 8., 32)] {
            shape.track_material_rims();
            let at = |x: f64| shape.rotate(0., 0., x.to_degrees());
            let h = 1e-5;
            let (lo, base, hi) = (at(0.4 - h), at(0.4), at(0.4 + h));
            let b = base.as_brep().unwrap();
            let plan = capture_plan(b, &TessellationParams::from_segments(32)).unwrap();
            let v = synthesize_from_builds(
                &prepare_synthesis(b).unwrap(), hi.as_brep().unwrap(), lo.as_brep().unwrap(), h,
            ).unwrap();
            let m = evaluate_with_second_derivative(b, &plan, &SecondOrderSeeding::linear(v)).unwrap();
            for (p, a) in m.positions.iter().zip(m.accelerations) {
                assert!((a.x + p.x).hypot(a.y + p.y) < 1e-7 && a.z.abs() < 1e-7);
            }
        }
    }

    #[test]
    fn multi_wall_material_motion_matches_rigid_velocity() {
        let c = Expr::constant;
        for points in [
            vec![(8., 0.), (8., 18.), (4., 18.), (4., 0.)],
            vec![(0., 0.), (8., 0.), (8., 5.), (4., 18.), (0., 18.)],
            vec![(0., 0.), (8., 0.), (4., 5.), (8., 18.), (0., 18.)],
            vec![(0., 0.), (8., 0.), (10., 18.), (7., 18.), (5., 3.), (0., 3.)],
        ] {
            let profile = ProfileSpec {
                origin: [c(0.), c(0.), c(0.)],
                x_dir: [c(1.), c(0.), c(0.)],
                y_dir: [c(0.), c(0.), c(1.)],
                points: points.into_iter().map(|(r, z)| [c(r), c(z)]).collect(),
                segments: vec![],
            };
            let program = Arc::new(Program::from_spec(ProgramSpec {
                num_params: 2,
                param_names: vec!["yaw".into(), "shift".into()],
                nodes: vec![
                    NodeOp::Revolve {
                        profile,
                        axis_origin: [c(0.), c(0.), c(0.)],
                        axis_dir: [c(0.), c(0.), c(1.)],
                        angle_deg: c(360.),
                    },
                    NodeOp::Rotate {
                        target: 0, x_deg: c(0.), y_deg: c(0.), z_deg: Expr::param(0),
                    },
                    NodeOp::Translate { target: 1, x: Expr::param(1), y: c(0.), z: c(0.) },
                ],
                output: 2,
            }).unwrap());
            for n in [31, 64] {
                let cap = Capture::new(Arc::clone(&program), vec![19., 2.], n, 2, None).unwrap();
                let shift = cap.forward_velocities(1, 1e-6).unwrap();
                let yaw = cap.forward_velocities(0, 1e-6).unwrap();
                let rad = std::f64::consts::PI / 180.;
                for (i, p) in cap.positions().iter().enumerate() {
                    let v = shift[i];
                    let w = yaw[i];
                    assert!((v[0] - 1.).abs() + v[1].abs() + v[2].abs() < 1e-8, "{i} {p:?}");
                    assert!((w[0] + rad * p[1]).hypot(w[1] - rad * (p[0] - 2.)) < 1e-8);
                    assert!(w[2].abs() < 1e-8);
                }
            }
        }
    }

    #[test]
    fn coaxial_tool_seeds_use_surface_provenance() {
        let c = Expr::constant;
        let p = Expr::param;
        for op in [NodeOp::Intersection { a: 5, b: 4 }, NodeOp::Difference { a: 4, b: 5 }] {
            let program = Arc::new(Program::from_spec(ProgramSpec {
                num_params: 6,
                param_names: ["major", "tube", "radius", "pose", "shift", "spin"].map(String::from).to_vec(),
                nodes: vec![
                    NodeOp::Torus { major_radius: p(0), minor_radius: p(1), segments: 32 },
                    NodeOp::Cylinder { radius: p(2), height: c(12.), segments: 32 },
                    NodeOp::Translate { target: 1, x: c(0.), y: c(0.), z: p(4) },
                    NodeOp::Rotate { target: 2, x_deg: c(0.), y_deg: c(0.), z_deg: p(5) },
                    NodeOp::Rotate { target: 0, x_deg: p(3), y_deg: c(11.), z_deg: c(7.) },
                    NodeOp::Rotate { target: 3, x_deg: p(3), y_deg: c(11.), z_deg: c(7.) },
                    op,
                ],
                output: 6,
            }).unwrap());
            let x = vec![5., 2., 3.23, 34., -5., 23.];
            let cap = Capture::new(program, x, 32, 2, None).unwrap();
            let stats = cap.analytical_seeding_stats(1e-6).unwrap();
            assert_eq!(stats.boolean_provenance_steps, 6, "{stats:?}");
            assert_eq!(stats.local_probe_steps, 0, "{stats:?}");
        }
    }

    #[test]
    fn axial_torus_subtraction_tracks_the_tool_without_local_probes() {
        let c = Expr::constant;
        let p = Expr::param;
        let program = Arc::new(Program::from_spec(ProgramSpec {
            num_params: 4,
            param_names: ["major", "tube", "offset", "pose"].map(String::from).to_vec(),
            nodes: vec![
                NodeOp::Torus { major_radius: p(0), minor_radius: p(1), segments: 32 },
                NodeOp::Cube { sx: c(30.), sy: c(30.), sz: c(20.) },
                NodeOp::Translate { target: 1, x: c(-12.), y: c(-13.), z: p(2) },
                NodeOp::Rotate { target: 0, x_deg: p(3), y_deg: c(11.), z_deg: c(7.) },
                NodeOp::Rotate { target: 2, x_deg: p(3), y_deg: c(11.), z_deg: c(7.) },
                NodeOp::Difference { a: 3, b: 4 },
            ],
            output: 5,
        }).unwrap());
        for z in [-21., -19., -1., 1.] {
            let x = vec![5., 2., z, 34.];
            let cap = Capture::new(Arc::clone(&program), x, 32, 2, None).unwrap();
            let stats = cap.analytical_seeding_stats(1e-6).unwrap();
            assert_eq!(stats.boolean_provenance_steps, 4, "{stats:?}");
            assert_eq!(stats.local_probe_steps, 0, "{stats:?}");
        }
    }

    #[test]
    fn bore_seam_and_trim_follow_distinct_rotations() {
        let c = Expr::constant;
        let p = Expr::param;
        let program = Arc::new(Program::from_spec(ProgramSpec {
            num_params: 4,
            param_names: ["tool", "pose", "floor", "shift"].map(String::from).to_vec(),
            nodes: vec![
                NodeOp::Cube { sx: c(20.), sy: c(20.), sz: c(20.) },
                NodeOp::Cylinder { radius: c(4.), height: c(24.), segments: 32 },
                NodeOp::Rotate { target: 1, x_deg: c(0.), y_deg: c(0.), z_deg: p(0) },
                NodeOp::Translate { target: 2, x: c(0.), y: c(0.), z: p(2) },
                NodeOp::Difference { a: 0, b: 3 },
                NodeOp::Rotate { target: 4, x_deg: c(11.), y_deg: c(23.), z_deg: p(1) },
                NodeOp::Translate { target: 5, x: p(3), y: c(-5.), z: c(4.) },
            ],
            output: 6,
        }).unwrap());
        for floor in [-2., 7.5] {
            let x = vec![12., -37., floor, 7.];
            let cap = Capture::new(Arc::clone(&program), x.clone(), 96, 2, None).unwrap();
            let weights: Vec<_> = (0..cap.positions().len()).map(|i| {
                let (a, b) = (i as f64).sin_cos();
                [a, b, a * b]
            }).collect();
            let (grad, _) = cap.backward(&weights, 1e-6).unwrap();
            for k in 0..x.len() {
                let delta = 1e-4;
                let at = |step: f64| {
                    let mut t = x.clone();
                    t[k] += step;
                    cap.evaluate_frozen_at(&t).unwrap()
                };
                let (lo, hi) = (at(-delta), at(delta));
                let vel = cap.forward_velocities(k, 1e-6).unwrap();
                let mut expected = 0.;
                for i in 0..vel.len() {
                    for j in 0..3 {
                        let fd = (hi[i][j] - lo[i][j]) / (2. * delta);
                        assert!((fd - vel[i][j]).abs() < 1e-7, "parameter {k} vertex {i} axis {j}");
                        expected += weights[i][j] * fd;
                    }
                }
                assert!((expected - grad[k]).abs() < 1e-7, "parameter {k}");
            }
        }
    }

    #[test]
    fn sampled_bore_seam_has_centripetal_acceleration() {
        use solidgrad::Solid;
        use solidgrad_diff::{evaluate_with_second_derivative, ParamSeeding, SecondOrderSeeding};
        use solidgrad_geom::SurfaceKind;
        use solidgrad_tessellate::{frozen::capture_plan, TessellationParams};

        let tool = Solid::cylinder(4., 24., 32).rotate(0., 0., 12.).translate(10., 10., -2.);
        let part = Solid::cube(20., 20., 20.).difference(&tool);
        let b = part.as_brep().unwrap();
        let plan = capture_plan(b, &TessellationParams::from_segments(96)).unwrap();
        let mut v = ParamSeeding::new();
        for (i, s) in b.geometry.surfaces.iter().enumerate() {
            if s.surface_type() == SurfaceKind::Cylinder {
                v.seed_cylinder_phase(i, 0., 1.);
            }
        }
        let result = evaluate_with_second_derivative(b, &plan, &SecondOrderSeeding::linear(v)).unwrap();
        let (s, c) = 12_f64.to_radians().sin_cos();
        let mut moving = 0;
        for (i, p) in result.positions.iter().enumerate() {
            let a = result.accelerations[i];
            if (p.x - 10. - 4. * c).hypot(p.y - 10. - 4. * s) < 1e-8 {
                moving += 1;
                assert!((a.x + 4. * c).hypot(a.y + 4. * s) < 1e-8 && a.z.abs() < 1e-8);
            } else {
                assert!(a.norm() < 1e-8);
            }
        }
        assert!(moving >= 2);
    }

    fn filleted_drilled_box_program() -> Arc<Program> {
        // theta = [sx, sy, sz, r_fillet, r_hole, hole_x]
        let spec = ProgramSpec {
            num_params: 6,
            param_names: vec![
                "sx".into(),
                "sy".into(),
                "sz".into(),
                "r_fillet".into(),
                "r_hole".into(),
                "hole_x".into(),
            ],
            nodes: vec![
                // 0: cube(sx, sy, sz)
                NodeOp::Cube {
                    sx: Expr::param(0),
                    sy: Expr::param(1),
                    sz: Expr::param(2),
                },
                // 1: fillet(node 0, r_fillet)
                NodeOp::Fillet {
                    target: 0,
                    radius: Expr::param(3),
                },
                // 2: cylinder(r_hole, sz + 2.0)
                NodeOp::Cylinder {
                    radius: Expr::param(4),
                    height: Expr::Add {
                        a: Box::new(Expr::param(2)),
                        b: Box::new(Expr::constant(2.0)),
                    },
                    segments: 24,
                },
                // 3: translate(node 2, hole_x, sy * 0.5, -1.0)
                NodeOp::Translate {
                    target: 2,
                    x: Expr::param(5),
                    y: Expr::Mul {
                        a: Box::new(Expr::param(1)),
                        b: Box::new(Expr::constant(0.5)),
                    },
                    z: Expr::constant(-1.0),
                },
                // 4: difference(node 1, node 3)
                NodeOp::Difference { a: 1, b: 3 },
            ],
            output: 4,
        };
        Arc::new(Program::from_spec(spec).expect("valid spec"))
    }

    #[test]
    fn filleted_drilled_box_reverse_matches_central_fd() {
        let prog = filleted_drilled_box_program();
        let theta = vec![10.0, 12.0, 8.0, 1.4, 2.0, 5.2];
        let cap = Capture::new(Arc::clone(&prog), theta.clone(), 16, 2, None).expect("capture");
        assert!(cap.census().all_analytic());

        let pts: Vec<Point3> = cap
            .positions()
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect();
        let dv_dx: Vec<[f64; 3]> = volume_gradient(&pts, cap.triangles())
            .into_iter()
            .map(|v| [v.x, v.y, v.z])
            .collect();

        let (grad_rev, timing) = cap.backward(&dv_dx, 1e-6).expect("backward");
        eprintln!(
            "6-param filleted+drilled box: build={:.2}ms capture={:.2}ms pullback={:.2}ms synth={:.2}ms total_bwd={:.2}ms",
            cap.build_ms(),
            cap.capture_ms(),
            timing.pullback_ms,
            timing.synthesis_ms,
            timing.total_ms
        );

        // Compare against exact same-plan FD oracle (evaluate_plan under frozen plan).
        let h = 1e-6;
        for k in 0..theta.len() {
            let mut tp = theta.clone();
            let mut tm = theta.clone();
            tp[k] += h;
            tm[k] -= h;
            let pp: Vec<Point3> = cap
                .evaluate_frozen_at(&tp)
                .expect("frozen plus")
                .into_iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect();
            let pm: Vec<Point3> = cap
                .evaluate_frozen_at(&tm)
                .expect("frozen minus")
                .into_iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect();
            let vp = solidgrad_diff::mesh_volume(&pp, cap.triangles());
            let vm = solidgrad_diff::mesh_volume(&pm, cap.triangles());
            let fd = (vp - vm) / (2.0 * h);
            let rel = (grad_rev[k] - fd).abs() / fd.abs().max(1.0);
            eprintln!(
                "  param[{k}] ({}): rev={:+.6} same-plan-fd={:+.6} rel={:.2e}",
                prog.param_names()[k],
                grad_rev[k],
                fd,
                rel
            );
            assert!(
                rel < 1e-5,
                "param {k} ({}) mismatch: rev={} vs fd={} (rel={rel:.2e})",
                prog.param_names()[k],
                grad_rev[k],
                fd
            );
        }

        // Native box fillets and surface provenance through Difference keep
        // all six parameters on the analytical path.
        let stats = cap.analytical_seeding_stats(1e-6).expect("stats");
        assert_eq!(stats.boolean_provenance_steps, 6, "{stats:?}");
        assert_eq!(stats.local_probe_steps, 0, "{stats:?}");
        assert_eq!(stats.full_fallback_params, 0, "{stats:?}");

        // Verify STEP export produces valid ISO-10303-21 bytes.
        let step = cap.export_step_bytes().expect("step export");
        let step_str = String::from_utf8_lossy(&step);
        assert!(step_str.contains("ISO-10303-21;"));
    }

    #[test]
    fn stationary_shear_keeps_disk_correspondence() {
        let c = Expr::constant;
        let arc = |r: f64| SegmentSpec::Arc {
            start: [c(r), c(0.)],
            end: [c(-r), c(0.)],
            center: [c(0.), c(0.)],
            ccw: true,
        };
        let profile = ProfileSpec {
            origin: [0., 0., 0.].map(c),
            x_dir: [1., 0., 0.].map(c),
            y_dir: [0., 1., 0.].map(c),
            points: vec![],
            segments: vec![arc(6.), arc(-6.)],
        };
        let spec = ProgramSpec {
            num_params: 1,
            param_names: vec!["lean".into()],
            nodes: vec![NodeOp::Extrude {
                profile,
                holes: vec![],
                direction: [
                    Expr::Mul {
                        a: Box::new(Expr::param(0)),
                        b: Box::new(Expr::param(0)),
                    },
                    c(0.),
                    c(12.),
                ],
            }],
            output: 0,
        };
        let program = Arc::new(Program::from_spec(spec).unwrap());
        let mut count = None;
        for lean in [0., 0.0001, -0.0001, 0.25] {
            let cap = Capture::new(program.clone(), vec![lean], 64, 2, None).unwrap();
            let n = cap.positions().len();
            assert_eq!(*count.get_or_insert(n), n);
            // The upper ring moves by lean^2. Equal angular stations
            // at both ends put mean X at lean^2 / 2.
            let weights = vec![[1. / n as f64, 0., 0.]; n];
            let (grad, _) = cap.backward(&weights, 1e-6).unwrap();
            assert!((grad[0] - lean).abs() < 1e-7, "{lean}: {grad:?}");
        }
    }

    #[test]
    fn revolved_hollow_cup_reverse_matches_fd() {
        // Hollow tapered cup revolved around Z axis:
        // theta = [r_bot, r_top, height, wall_t, floor_t]
        let r_bot = Expr::param(0);
        let r_top = Expr::param(1);
        let height = Expr::param(2);
        let wall_t = Expr::param(3);
        let floor_t = Expr::param(4);

        let r_in_bot = Expr::Sub {
            a: Box::new(r_bot.clone()),
            b: Box::new(wall_t.clone()),
        };
        let r_in_top = Expr::Sub {
            a: Box::new(r_top.clone()),
            b: Box::new(wall_t.clone()),
        };

        let profile = ProfileSpec {
            origin: [Expr::constant(0.0), Expr::constant(0.0), Expr::constant(0.0)],
            x_dir: [Expr::constant(1.0), Expr::constant(0.0), Expr::constant(0.0)],
            y_dir: [Expr::constant(0.0), Expr::constant(0.0), Expr::constant(1.0)],
            points: vec![
                [Expr::constant(0.0), Expr::constant(0.0)],
                [r_bot, Expr::constant(0.0)],
                [r_top, height.clone()],
                [r_in_top, height],
                [r_in_bot, floor_t.clone()],
                [Expr::constant(0.0), floor_t],
            ],
            segments: vec![],
        };

        let spec = ProgramSpec {
            num_params: 5,
            param_names: vec![
                "r_bot".into(),
                "r_top".into(),
                "height".into(),
                "wall_t".into(),
                "floor_t".into(),
            ],
            nodes: vec![NodeOp::Revolve {
                profile,
                axis_origin: [Expr::constant(0.0), Expr::constant(0.0), Expr::constant(0.0)],
                axis_dir: [Expr::constant(0.0), Expr::constant(0.0), Expr::constant(1.0)],
                angle_deg: Expr::constant(360.0),
            }],
            output: 0,
        };
        let prog = Arc::new(Program::from_spec(spec).expect("valid cup"));
        let theta = vec![25.0, 32.0, 70.0, 4.0, 5.0];
        let cap = Capture::new(Arc::clone(&prog), theta.clone(), 24, 2, None).expect("capture cup");
        assert!(cap.census().all_analytic(), "revolved cup must be analytic");
        let step = String::from_utf8(cap.export_step_bytes().unwrap()).unwrap();
        // Outer bottom, both lip rims, and the inner floor. Each closed
        // circle must be shared by its wall and cap, never a zero line.
        assert_eq!(step.matches("= CIRCLE(").count(), 4);
        assert_eq!(step.matches("= LINE(").count(), 2);

        let pts: Vec<Point3> = cap
            .positions()
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect();
        let dv_dx: Vec<[f64; 3]> = volume_gradient(&pts, cap.triangles())
            .into_iter()
            .map(|v| [v.x, v.y, v.z])
            .collect();
        let (grad_rev, _) = cap.backward(&dv_dx, 1e-6).expect("backward cup");

        let h = 1e-4;
        for k in 0..theta.len() {
            let mut tp = theta.clone();
            let mut tm = theta.clone();
            tp[k] += h;
            tm[k] -= h;
            let vp = Capture::new(Arc::clone(&prog), tp, 24, 2, None)
                .expect("plus")
                .volume();
            let vm = Capture::new(Arc::clone(&prog), tm, 24, 2, None)
                .expect("minus")
                .volume();
            let fd = (vp - vm) / (2.0 * h);
            let rel = (grad_rev[k] - fd).abs() / fd.abs().max(1.0);
            eprintln!(
                "  cup param[{k}] ({}): rev={:+.6} fd={:+.6} rel={:.2e}",
                prog.param_names()[k],
                grad_rev[k],
                fd,
                rel
            );
            assert!(
                rel < 1e-3,
                "cup param {k} ({}) mismatch: rev={} vs fd={} (rel={rel:.2e})",
                prog.param_names()[k],
                grad_rev[k],
                fd
            );
        }
    }

    #[test]
    fn spline_controls_follow_affine_chain_without_local_probes() {
        let c = Expr::constant;
        let p = Expr::param;
        let program = Program::from_spec(ProgramSpec {
            num_params: 5,
            param_names: ["r", "dx", "angle", "sx", "tilt"]
                .map(str::to_owned)
                .to_vec(),
            nodes: vec![
                NodeOp::SweepHelix {
                    profile_radius: p(0),
                    helix_radius: c(5.),
                    pitch: c(4.),
                    height: c(9.),
                    turns: c(-1.25),
                    profile_segments: 8,
                    path_segments: 24,
                },
                NodeOp::Translate {
                    target: 0,
                    x: p(1),
                    y: c(-2.),
                    z: c(1.3),
                },
                NodeOp::Scale {
                    target: 1,
                    x: p(3),
                    y: c(0.91),
                    z: c(1.15),
                },
                NodeOp::Rotate {
                    target: 2,
                    x_deg: c(13.),
                    y_deg: p(2),
                    z_deg: c(-17.),
                },
                NodeOp::RotateAxis {
                    target: 3,
                    axis: [c(1.), c(-2.), c(3.)],
                    angle_deg: p(2),
                    origin: [c(0.3), c(-0.7), c(0.2)],
                },
                NodeOp::Mirror {
                    target: 4,
                    plane_origin: [c(1.2), c(-1.7), c(2.)],
                    plane_normal: [c(1.), p(4), c(-0.36)],
                },
            ],
            output: 5,
        })
        .unwrap();
        let x = vec![0.8, 3.5, 24., 1.1, 0.42];
        let cap = Capture::new(Arc::new(program), x.clone(), 16, 2, None).unwrap();
        let stats = cap.analytical_seeding_stats(1e-6).unwrap();
        assert_eq!(stats.local_probe_steps, 0);
        let weights = (0..cap.positions().len())
            .map(|i| {
                let a = i as f64;
                [a.sin(), (a * 2.7).cos(), (a * 0.3).sin()]
            })
            .collect::<Vec<_>>();
        let (grad, _) = cap.backward(&weights, 1e-6).unwrap();
        for j in 0..x.len() {
            let eval = |h: f64| {
                let mut z = x.clone();
                z[j] += h;
                cap.evaluate_frozen_at(&z).unwrap()
            };
            let h = 2e-6;
            let fd: f64 = eval(h)
                .iter()
                .zip(eval(-h))
                .zip(&weights)
                .map(|((a, b), w)| (0..3).map(|k| (a[k] - b[k]) * w[k] / (2. * h)).sum::<f64>())
                .sum();
            assert!(
                (grad[j] - fd).abs() < 1e-6 * fd.abs().max(1.),
                "{j}: {} vs {fd}",
                grad[j]
            );
        }
    }

    #[test]
    fn analytical_seeding_all_transforms_mirror_and_primitives_match_fd() {
        // Exercises Cube, Wedge, Cone, Sphere, Torus, Translate, Rotate (3-axis Euler),
        // Scale (uniform + non-uniform), Mirror (moving plane + normal), and Union/Difference
        // with ZERO local FD probes!
        let check_prog = |label: &str, prog: Arc<Program>, theta: Vec<f64>, rank3_only: bool| {
            let cap = Capture::new(Arc::clone(&prog), theta.clone(), 16, 2, None).expect("capture");
            let stats = cap.analytical_seeding_stats(1e-6).expect("stats");
            assert_eq!(
                stats.local_probe_steps, 0,
                "{label}: expected 0 local probes (100% closed-form analytical), got {stats:?}"
            );
            let pts: Vec<Point3> = cap
                .positions()
                .iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect();
            // 1. Arbitrary non-invariant per-vertex objective: analytical seeding must match
            //    full black-box FD seeding (`retain_for_grad=false`) to < 1e-6 on every param!
            let obj = |ps: &[Point3]| -> f64 {
                ps.iter()
                    .enumerate()
                    .map(|(idx, p)| {
                        let w = ((idx % 7) as f64 - 3.0) * 0.13 + 0.5;
                        w * (0.4 * p.x * p.x - 0.3 * p.y + 0.25 * p.z * p.z + 0.17 * p.x * p.z)
                    })
                    .sum()
            };
            let grad_v: Vec<[f64; 3]> = pts
                .iter()
                .enumerate()
                .map(|(idx, p)| {
                    let w = ((idx % 7) as f64 - 3.0) * 0.13 + 0.5;
                    [w * (0.8 * p.x + 0.17 * p.z), w * (-0.3), w * (0.5 * p.z + 0.17 * p.x)]
                })
                .collect();
            let (grad_rev, timing) = cap.backward(&grad_v, 1e-6).expect("backward");
            let cap_fd = Capture::new_with_options(
                Arc::clone(&prog),
                theta.clone(),
                16,
                2,
                None,
                false,
            )
            .expect("capture fd");
            let (grad_fd_synth, _) = cap_fd.backward(&grad_v, 1e-6).expect("backward fd synth");
            eprintln!(
                "[{label}] K={} synth={:.3}ms stats={stats:?}",
                theta.len(),
                timing.synthesis_ms
            );
            for k in 0..theta.len() {
                let rel_synth =
                    (grad_rev[k] - grad_fd_synth[k]).abs() / grad_fd_synth[k].abs().max(1.0);
                assert!(
                    rel_synth < 1e-6,
                    "{label} param[{k}] ({}): analytical={} vs fd_synth={} (rel={rel_synth:.2e})",
                    prog.param_names()[k],
                    grad_rev[k],
                    grad_fd_synth[k]
                );
            }

            // 2. Also verify against same-plan FD oracle (using per-vertex obj for rank-3
            //    polyhedra, and mesh_volume normalized by solid volume for curved solids where
            //    rank-2 seam vertices carry a tiny O(1/N^2) tangential chord gauge under rigid rotation).
            let grad_vol: Vec<[f64; 3]> = volume_gradient(&pts, cap.triangles())
                .into_iter()
                .map(|v| [v.x, v.y, v.z])
                .collect();
            let base_vol = solidgrad_diff::mesh_volume(&pts, cap.triangles()).abs();
            let (grad_check, _) = if rank3_only {
                (grad_rev, timing)
            } else {
                cap.backward(&grad_vol, 1e-6).expect("backward vol")
            };
            let h = 1e-6;
            for k in 0..theta.len() {
                let mut tp = theta.clone();
                let mut tm = theta.clone();
                tp[k] += h;
                tm[k] -= h;
                let pp: Vec<Point3> = cap
                    .evaluate_frozen_at(&tp)
                    .expect("frozen plus")
                    .into_iter()
                    .map(|p| Point3::new(p[0], p[1], p[2]))
                    .collect();
                let pm: Vec<Point3> = cap
                    .evaluate_frozen_at(&tm)
                    .expect("frozen minus")
                    .into_iter()
                    .map(|p| Point3::new(p[0], p[1], p[2]))
                    .collect();
                let fd = if rank3_only {
                    (obj(&pp) - obj(&pm)) / (2.0 * h)
                } else {
                    (solidgrad_diff::mesh_volume(&pp, cap.triangles())
                        - solidgrad_diff::mesh_volume(&pm, cap.triangles()))
                        / (2.0 * h)
                };
                let scale = if rank3_only {
                    fd.abs().max(1.0)
                } else {
                    fd.abs().max(base_vol * 0.05).max(1.0)
                };
                let rel = (grad_check[k] - fd).abs() / scale;
                let tol = if rank3_only { 1e-6 } else { 5e-4 };
                assert!(
                    rel < tol,
                    "{label} param[{k}] ({}): rev={} vs same-plan-fd={} (rel={rel:.2e})",
                    prog.param_names()[k],
                    grad_check[k],
                    fd
                );
            }
        };

        // Case 1: Wedge + 3-axis Rotate + non-uniform Scale + moving Mirror.
        let p1 = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 11,
                param_names: vec![
                    "wx".into(), "wy".into(), "wz".into(),
                    "rx".into(), "ry".into(), "rz".into(),
                    "sx".into(), "sy".into(), "sz".into(),
                    "mx".into(), "mn_tilt".into(),
                ],
                nodes: vec![
                    NodeOp::Wedge { sx: Expr::param(0), sy: Expr::param(1), sz: Expr::param(2) },
                    NodeOp::Rotate { target: 0, x_deg: Expr::param(3), y_deg: Expr::param(4), z_deg: Expr::param(5) },
                    NodeOp::Scale { target: 1, x: Expr::param(6), y: Expr::param(7), z: Expr::param(8) },
                    NodeOp::Mirror {
                        target: 2,
                        plane_origin: [Expr::param(9), Expr::constant(0.5), Expr::constant(-0.2)],
                        plane_normal: [
                            Expr::Cos { a: Box::new(Expr::param(10)) },
                            Expr::Sin { a: Box::new(Expr::param(10)) },
                            Expr::constant(0.25),
                        ],
                    },
                ],
                output: 3,
            })
            .expect("valid p1"),
        );
        check_prog(
            "wedge+rot+nonuniform_scale+mirror",
            p1,
            vec![8.0, 5.0, 6.0, 14.0, -22.0, 31.0, 1.2, 0.85, 1.35, 3.0, 0.4],
            true,
        );

        // Case 2: Cone + uniform Scale + 3-axis Rotate + Mirror.
        let p2 = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 8,
                param_names: vec![
                    "rb".into(), "rt".into(), "h".into(), "s".into(),
                    "rx".into(), "ry".into(), "rz".into(), "mx".into(),
                ],
                nodes: vec![
                    NodeOp::Cone {
                        radius_bottom: Expr::param(0),
                        radius_top: Expr::param(1),
                        height: Expr::param(2),
                        segments: 16,
                    },
                    NodeOp::Scale { target: 0, x: Expr::param(3), y: Expr::param(3), z: Expr::param(3) },
                    NodeOp::Rotate { target: 1, x_deg: Expr::param(4), y_deg: Expr::param(5), z_deg: Expr::param(6) },
                    NodeOp::Mirror {
                        target: 2,
                        plane_origin: [Expr::param(7), Expr::constant(0.0), Expr::constant(0.0)],
                        plane_normal: [Expr::constant(1.0), Expr::constant(0.2), Expr::constant(-0.1)],
                    },
                ],
                output: 3,
            })
            .expect("valid p2"),
        );
        check_prog(
            "cone+uniform_scale+rot+mirror",
            p2,
            vec![5.0, 2.5, 9.0, 1.15, 12.0, -17.0, 25.0, 1.5],
            false,
        );

        // Case 3: Torus + uniform Scale + Rotate + Translate.
        let p3 = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 7,
                param_names: vec![
                    "R".into(), "r".into(), "s".into(), "rx".into(), "ry".into(), "tx".into(), "tz".into(),
                ],
                nodes: vec![
                    NodeOp::Torus {
                        major_radius: Expr::param(0),
                        minor_radius: Expr::param(1),
                        segments: 16,
                    },
                    NodeOp::Scale { target: 0, x: Expr::param(2), y: Expr::param(2), z: Expr::param(2) },
                    NodeOp::Rotate { target: 1, x_deg: Expr::param(3), y_deg: Expr::param(4), z_deg: Expr::constant(15.0) },
                    NodeOp::Translate { target: 2, x: Expr::param(5), y: Expr::constant(1.0), z: Expr::param(6) },
                ],
                output: 3,
            })
            .expect("valid p3"),
        );
        check_prog(
            "torus+scale+rot+trans",
            p3,
            vec![8.0, 2.0, 1.1, 20.0, -15.0, 2.5, -1.5],
            false,
        );
    }

    #[test]
    fn thirty_param_multi_boolean_block_is_o1_analytical() {
        // 30 parameters: cube(sx, sy, sz) minus 9 cylindrical holes (r_j, x_j, y_j each).
        // Under black-box FD this would require 2 * 30 = 60 rebuilds across 9 sequential
        // Booleans (~300+ Boolean ops!). Under Sprint 3 provenance-tracked analytical
        // seeding it executes ZERO Boolean rebuilds and ZERO local probes!
        let mut param_names = vec!["sx".into(), "sy".into(), "sz".into()];
        let mut theta = vec![60.0, 60.0, 10.0];
        let mut nodes = vec![NodeOp::Cube {
            sx: Expr::param(0),
            sy: Expr::param(1),
            sz: Expr::param(2),
        }];
        let mut cur = 0usize;
        for row in 0..3 {
            for col in 0..3 {
                let p_r = theta.len();
                let p_x = p_r + 1;
                let p_y = p_r + 2;
                let idx = row * 3 + col;
                param_names.push(format!("r{idx}"));
                param_names.push(format!("x{idx}"));
                param_names.push(format!("y{idx}"));
                theta.push(2.2 + 0.15 * (idx as f64));
                theta.push(12.0 + 18.0 * (col as f64));
                theta.push(12.0 + 18.0 * (row as f64));

                let cyl_id = nodes.len();
                nodes.push(NodeOp::Cylinder {
                    radius: Expr::param(p_r),
                    height: Expr::Add {
                        a: Box::new(Expr::param(2)),
                        b: Box::new(Expr::constant(4.0)),
                    },
                    segments: 16,
                });
                let tr_id = nodes.len();
                nodes.push(NodeOp::Translate {
                    target: cyl_id,
                    x: Expr::param(p_x),
                    y: Expr::param(p_y),
                    z: Expr::constant(-2.0),
                });
                let diff_id = nodes.len();
                nodes.push(NodeOp::Difference { a: cur, b: tr_id });
                cur = diff_id;
            }
        }
        assert_eq!(theta.len(), 30);

        let prog = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: theta.len(),
                param_names,
                nodes,
                output: cur,
            })
            .expect("valid 30-param plate"),
        );
        let cap = Capture::new(Arc::clone(&prog), theta.clone(), 12, 1, None).expect("capture plate");
        let stats = cap.analytical_seeding_stats(1e-6).expect("stats");
        assert_eq!(stats.local_probe_steps, 0, "expected ZERO local probes: {stats:?}");
        assert!(
            stats.boolean_provenance_steps > 0,
            "expected boolean provenance propagation: {stats:?}"
        );

        let pts: Vec<Point3> = cap
            .positions()
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect();
        let dv_dx: Vec<[f64; 3]> = volume_gradient(&pts, cap.triangles())
            .into_iter()
            .map(|v| [v.x, v.y, v.z])
            .collect();
        let (grad_rev, timing) = cap.backward(&dv_dx, 1e-6).expect("30-param backward");
        eprintln!(
            "[30-param 9-Boolean plate] forward build={:.2}ms | backward pullback={:.2}ms synth={:.2}ms total={:.2}ms | stats={stats:?}",
            cap.build_ms(),
            timing.pullback_ms,
            timing.synthesis_ms,
            timing.total_ms
        );

        // Exact closed-form checks on block dims + hole translations + exact same-plan
        // FD oracle on hole radii (the SSI boolean circle uses adaptive segment count).
        let expected_dsx = theta[1] * theta[2];
        let expected_dsy = theta[0] * theta[2];
        assert!((grad_rev[0] - expected_dsx).abs() / expected_dsx < 1e-9);
        assert!((grad_rev[1] - expected_dsy).abs() / expected_dsy < 1e-9);
        for j in 0..9 {
            let p_r = 3 + j * 3;
            let p_x = p_r + 1;
            let p_y = p_r + 2;
            let exact_cont_dr = -theta[2] * 2.0 * std::f64::consts::PI * theta[p_r];
            // Within 1% of exact continuous -2*pi*r*h (fine SSI circle polygon):
            assert!(
                (grad_rev[p_r] - exact_cont_dr).abs() / exact_cont_dr.abs() < 1e-2,
                "hole {j} dV/dr={} far from continuous -2*pi*r*h={exact_cont_dr}",
                grad_rev[p_r]
            );
            assert!(
                grad_rev[p_x].abs() < 1e-9 && grad_rev[p_y].abs() < 1e-9,
                "hole {j} translation should have 0 volume gradient, got ({}, {})",
                grad_rev[p_x],
                grad_rev[p_y]
            );
        }
        // Verify exact same-plan FD to < 1e-8 on representative hole radii and sz.
        let h = 1e-6;
        for &k in &[2usize, 3, 15, 27] {
            let mut tp = theta.clone();
            let mut tm = theta.clone();
            tp[k] += h;
            tm[k] -= h;
            let pp: Vec<Point3> = cap
                .evaluate_frozen_at(&tp)
                .expect("frozen plus")
                .into_iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect();
            let pm: Vec<Point3> = cap
                .evaluate_frozen_at(&tm)
                .expect("frozen minus")
                .into_iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect();
            let fd = (solidgrad_diff::mesh_volume(&pp, cap.triangles())
                - solidgrad_diff::mesh_volume(&pm, cap.triangles()))
                / (2.0 * h);
            let rel = (grad_rev[k] - fd).abs() / fd.abs().max(1.0);
            assert!(
                rel < 1e-6,
                "30-param plate param[{k}] mismatch: rev={} vs same-plan-fd={} (rel={rel:.2e})",
                grad_rev[k],
                fd
            );
        }
    }
}
