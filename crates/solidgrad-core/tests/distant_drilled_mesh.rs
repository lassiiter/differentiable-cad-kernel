//! Regressions for v1.164: distant (1e8 mm) tilted drilled-plate mesh closure,
//! outward winding, resolution-invariant subdivision, coaxial rim motion, and
//! strict open-shell / topology-change negative controls.

use std::collections::HashMap;
use std::sync::Arc;

use solidgrad_core::{Capture, EdgeQuerySpec, Expr, NodeOp, Program, ProgramSpec};
use solidgrad_math::Vec3;
use solidgrad_tessellate::{frozen::capture_plan, TessellationParams};

fn mesh_topology_stats(positions: &[[f64; 3]], triangles: &[[u32; 3]]) -> (usize, usize, f64) {
    let mut edges: HashMap<(u32, u32), Vec<(u32, u32)>> = HashMap::new();
    for &[a, b, c] in triangles {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let key = if u < v { (u, v) } else { (v, u) };
            edges.entry(key).or_default().push((u, v));
        }
    }
    let open = edges.values().filter(|v| v.len() != 2).count();
    let bad_winding = edges
        .values()
        .filter(|v| v.len() == 2 && v[0].0 == v[1].0)
        .count();
    // Shifted signed volume (translation-invariant in f64).
    let n = positions.len() as f64;
    let mut mean = [0.0; 3];
    for p in positions {
        mean[0] += p[0];
        mean[1] += p[1];
        mean[2] += p[2];
    }
    mean = [mean[0] / n, mean[1] / n, mean[2] / n];
    let shift = |idx: u32| {
        let p = positions[idx as usize];
        Vec3::new(p[0] - mean[0], p[1] - mean[1], p[2] - mean[2])
    };
    let vol: f64 = triangles
        .iter()
        .map(|&[a, b, c]| shift(a).dot(shift(b).cross(shift(c))) / 6.0)
        .sum();
    (open, bad_winding, vol)
}

fn max_centered_diff(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    assert_eq!(a.len(), b.len());
    let mean = |pts: &[[f64; 3]]| {
        let n = pts.len() as f64;
        let mut m = [0.0; 3];
        for p in pts {
            m[0] += p[0];
            m[1] += p[1];
            m[2] += p[2];
        }
        [m[0] / n, m[1] / n, m[2] / n]
    };
    let (ma, mb) = (mean(a), mean(b));
    a.iter()
        .zip(b)
        .map(|(p, q)| {
            ((p[0] - ma[0]) - (q[0] - mb[0]))
                .abs()
                .max(((p[1] - ma[1]) - (q[1] - mb[1])).abs())
                .max(((p[2] - ma[2]) - (q[2] - mb[2])).abs())
        })
        .fold(0.0_f64, f64::max)
}

#[test]
fn distant_tilted_drilled_plate_families_are_watertight_with_exact_parity() {
    let c = Expr::constant;
    let p = Expr::param;

    // Build origin vs trailing_1e8 vs post_origin_euler_1e8 across 7 representative families:
    // plain_bore, rounded_bore, bore_fillet, bore_chamfer, ext_fillet, chain_fillet, chain_chamfer.
    #[derive(Clone, Copy)]
    enum Kind {
        PlainBore,
        RoundedBore,
        BoreFillet,
        BoreChamfer,
        ExtFillet,
        ChainFillet,
        ChainChamfer,
    }
    #[derive(Clone, Copy)]
    enum Pose {
        Origin,
        Trailing1e8,
        PostEuler1e8,
    }

    let make = |kind: Kind, pose: Pose| -> (Arc<Program>, Vec<f64>) {
        let mut nodes = vec![NodeOp::Cube {
            sx: p(0),
            sy: p(1),
            sz: p(2),
        }];
        let mut cur = 0usize;
        let mut theta = vec![30.0, 24.0, 10.0, 3.0];
        if matches!(
            kind,
            Kind::RoundedBore | Kind::ChainFillet | Kind::ChainChamfer
        ) {
            let pid = theta.len();
            theta.push(4.0);
            nodes.push(NodeOp::EdgeBlend {
                target: cur,
                query: EdgeQuerySpec::Direction {
                    axis: [c(0.), c(0.), c(1.)],
                    tol_deg: c(5.0),
                },
                size: p(pid),
                shape: c(1.0),
            });
            cur = nodes.len() - 1;
        }
        let cyl = nodes.len();
        nodes.push(NodeOp::Cylinder {
            radius: p(3),
            height: c(14.0),
            segments: 32,
        });
        let tr = nodes.len();
        nodes.push(NodeOp::Translate {
            target: cyl,
            x: c(15.0),
            y: c(12.0),
            z: c(-2.0),
        });
        let diff = nodes.len();
        nodes.push(NodeOp::Difference { a: cur, b: tr });
        cur = diff;
        match kind {
            Kind::BoreFillet | Kind::BoreChamfer => {
                let pid = theta.len();
                theta.push(1.2);
                nodes.push(NodeOp::EdgeBlend {
                    target: cur,
                    query: EdgeQuerySpec::Near {
                        point: [c(18.0), c(12.0), c(10.0)],
                    },
                    size: p(pid),
                    shape: c(if matches!(kind, Kind::BoreFillet) { 1.0 } else { 0.0 }),
                });
                cur = nodes.len() - 1;
            }
            Kind::ExtFillet | Kind::ChainFillet | Kind::ChainChamfer => {
                let pid = theta.len();
                theta.push(1.2);
                nodes.push(NodeOp::EdgeBlend {
                    target: cur,
                    query: EdgeQuerySpec::Near {
                        point: [c(15.0), c(0.0), c(10.0)],
                    },
                    size: p(pid),
                    shape: c(if matches!(kind, Kind::ChainChamfer) { 0.0 } else { 1.0 }),
                });
                cur = nodes.len() - 1;
            }
            Kind::PlainBore | Kind::RoundedBore => {}
        }
        match pose {
            Pose::Origin => {
                nodes.push(NodeOp::Rotate {
                    target: cur,
                    x_deg: c(37.0),
                    y_deg: c(-23.0),
                    z_deg: c(51.0),
                });
                cur = nodes.len() - 1;
            }
            Pose::Trailing1e8 => {
                nodes.push(NodeOp::Rotate {
                    target: cur,
                    x_deg: c(37.0),
                    y_deg: c(-23.0),
                    z_deg: c(51.0),
                });
                cur = nodes.len() - 1;
                nodes.push(NodeOp::Translate {
                    target: cur,
                    x: c(1e8),
                    y: c(-2e8),
                    z: c(3e8),
                });
                cur = nodes.len() - 1;
            }
            Pose::PostEuler1e8 => {
                nodes.push(NodeOp::Translate {
                    target: cur,
                    x: c(1e8),
                    y: c(-2e8),
                    z: c(3e8),
                });
                cur = nodes.len() - 1;
                nodes.push(NodeOp::Rotate {
                    target: cur,
                    x_deg: c(37.0),
                    y_deg: c(-23.0),
                    z_deg: c(51.0),
                });
                cur = nodes.len() - 1;
            }
        }
        let prog = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: theta.len(),
                param_names: Vec::new(),
                output: cur,
                nodes,
            })
            .unwrap(),
        );
        (prog, theta)
    };

    for kind in [
        Kind::PlainBore,
        Kind::RoundedBore,
        Kind::BoreFillet,
        Kind::BoreChamfer,
        Kind::ExtFillet,
        Kind::ChainFillet,
        Kind::ChainChamfer,
    ] {
        let (p0, t0) = make(kind, Pose::Origin);
        let c0 = Capture::new(p0, t0.clone(), 24, 2, None).unwrap();
        let (o0, bw0, v0) = mesh_topology_stats(c0.positions(), c0.triangles());
        assert_eq!((o0, bw0), (0, 0));

        for pose in [Pose::Trailing1e8, Pose::PostEuler1e8] {
            let (pf, tf) = make(kind, pose);
            let cf = Capture::new(pf, tf, 24, 2, None).unwrap();
            let (of, bwf, vf) = mesh_topology_stats(cf.positions(), cf.triangles());
            assert_eq!(of, 0, "open edges on distant plate");
            assert_eq!(bwf, 0, "bad winding edges on distant plate");
            assert_eq!(cf.positions().len(), c0.positions().len());
            assert_eq!(cf.triangles().len(), c0.triangles().len());
            assert_eq!(cf.corner_normals().len(), c0.corner_normals().len());
            assert!(
                (vf - v0).abs() / v0.abs() < 1e-8,
                "volume mismatch: {vf} vs {v0}"
            );
            assert!(
                max_centered_diff(c0.positions(), cf.positions()) < 1e-5,
                "vertex ordering mismatch"
            );
            let stats = cf.analytical_seeding_stats(1e-6).unwrap();
            assert_eq!(stats.local_probe_steps, 0);
            assert_eq!(stats.full_fallback_params, 0);
        }
    }

    // Regression for n = 128 torus v-subdivision ULP ceil slack on distant bore fillet.
    let (p0_hi, t0_hi) = make(Kind::BoreFillet, Pose::Origin);
    let (pf_hi, tf_hi) = make(Kind::BoreFillet, Pose::Trailing1e8);
    let c0_hi = Capture::new(p0_hi, t0_hi, 128, 2, None).unwrap();
    let cf_hi = Capture::new(pf_hi, tf_hi, 128, 2, None).unwrap();
    let (of_hi, bwf_hi, vf_hi) = mesh_topology_stats(cf_hi.positions(), cf_hi.triangles());
    let (_, _, v0_hi) = mesh_topology_stats(c0_hi.positions(), c0_hi.triangles());
    assert_eq!((of_hi, bwf_hi), (0, 0));
    assert_eq!(cf_hi.positions().len(), c0_hi.positions().len());
    assert_eq!(cf_hi.triangles().len(), c0_hi.triangles().len());
    assert!((vf_hi - v0_hi).abs() / v0_hi.abs() < 1e-8);
}

#[test]
fn distant_post_origin_bore_chamfer_angular_velocity_and_normals_match_rigid_motion() {
    let c = Expr::constant;
    let p = Expr::param;

    // Both Euler and RotateAxis after a 1e8 mm translation with active rotation parameter.
    for use_rot_axis in [false, true] {
        let mut nodes = vec![
            NodeOp::Cube { sx: p(0), sy: p(1), sz: p(2) },
            NodeOp::Cylinder { radius: p(3), height: c(18.0), segments: 32 },
            NodeOp::Translate { target: 1, x: c(11.0), y: c(8.5), z: c(-4.0) },
            NodeOp::Difference { a: 0, b: 2 },
            NodeOp::EdgeBlend {
                target: 3,
                query: EdgeQuerySpec::Near { point: [c(13.2), c(8.5), c(10.0)] },
                size: p(4),
                shape: c(0.0),
            },
            NodeOp::Translate { target: 4, x: c(1e8), y: c(-6e7), z: c(4e7) },
        ];
        let (omega, origin) = if use_rot_axis {
            nodes.push(NodeOp::RotateAxis {
                target: 5,
                axis: [c(0.3), c(-0.7), c(0.6)],
                angle_deg: p(5),
                origin: [c(2.0), c(-1.0), c(3.0)],
            });
            let ax = Vec3::new(0.3, -0.7, 0.6).normalize();
            (ax * (std::f64::consts::PI / 180.0), Vec3::new(2.0, -1.0, 3.0))
        } else {
            nodes.push(NodeOp::Rotate {
                target: 5,
                x_deg: p(5),
                y_deg: c(-17.0),
                z_deg: c(23.0),
            });
            (Vec3::new(std::f64::consts::PI / 180.0, 0.0, 0.0), Vec3::zeros())
        };
        let prog = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 6,
                param_names: Vec::new(),
                output: 6,
                nodes,
            })
            .unwrap(),
        );
        let theta = vec![24.0, 18.0, 10.0, 2.2, 0.65, 31.0];
        let cap = Capture::new(prog, theta, 24, 2, None).unwrap();
        let (open, bw, _) = mesh_topology_stats(cap.positions(), cap.triangles());
        assert_eq!((open, bw), (0, 0));

        let vel = cap.forward_velocities(5, 1e-6).unwrap();
        let max_v_err = cap
            .positions()
            .iter()
            .zip(&vel)
            .map(|(pos, v)| {
                let exact = omega.cross(Vec3::new(pos[0], pos[1], pos[2]) - origin);
                (Vec3::new(v[0], v[1], v[2]) - exact).norm()
            })
            .fold(0.0_f64, f64::max);
        assert!(
            max_v_err < 1e-6,
            "use_rot_axis={use_rot_axis}: max velocity error {max_v_err:.3e}"
        );

        // Verify split-normal pullback against exact rigid normal rate `omega × n`.
        let normals = cap.corner_normals();
        let gn: Vec<[f64; 3]> = normals
            .iter()
            .enumerate()
            .map(|(i, _)| {
                let t = (i + 1) as f64;
                [(t * 0.37).sin(), (t * 0.71).cos(), (t * 1.13).sin()]
            })
            .collect();
        let gv = vec![[0.0; 3]; cap.positions().len()];
        let (grad, _) = cap.backward_with_normals(&gv, Some(&gn), 1e-6).unwrap();
        let exact_n: f64 = normals
            .iter()
            .zip(&gn)
            .map(|(n, w)| {
                let dn = omega.cross(Vec3::new(n[0], n[1], n[2]));
                dn.x * w[0] + dn.y * w[1] + dn.z * w[2]
            })
            .sum();
        let rel_n = (grad[5] - exact_n).abs() / exact_n.abs().max(1.0);
        assert!(
            rel_n < 1e-7,
            "use_rot_axis={use_rot_axis}: normal pullback got={} exact={} rel={rel_n:.3e}",
            grad[5],
            exact_n
        );
    }
}

#[test]
fn distant_open_brep_and_topology_change_are_never_silently_closed_or_reused() {
    let c = Expr::constant;
    let p = Expr::param;

    // 1. Genuinely open B-rep (5-face open cube with one face removed) translated to 1e8 mm
    //    must keep its 4 open boundary edges (never silently closed).
    let cube_far = Program::from_spec(ProgramSpec {
        num_params: 0,
        param_names: Vec::new(),
        output: 1,
        nodes: vec![
            NodeOp::Cube { sx: c(20.0), sy: c(16.0), sz: c(10.0) },
            NodeOp::Translate { target: 0, x: c(1e8), y: c(-2e8), z: c(3e8) },
        ],
    })
    .unwrap();
    let mut brep = cube_far.build_brep(&[]).unwrap();
    let drop_face = brep.topology.faces.keys().next().unwrap();
    let drop_loop = brep.topology.faces[drop_face].outer_loop;
    let drop_edges: Vec<_> = brep.topology.loop_half_edges(drop_loop).collect();
    for he in drop_edges {
        if let Some(twin) = brep.topology.half_edges[he].twin {
            brep.topology.half_edges[twin].twin = None;
        }
    }
    brep.topology.faces.remove(drop_face);
    for shell in brep.topology.shells.values_mut() {
        shell.faces.retain(|&f| f != drop_face);
    }
    let params = TessellationParams::from_segments(24);
    let plan = capture_plan(&brep, &params).unwrap();
    let pts: Vec<[f64; 3]> = plan.base_positions.iter().map(|q| [q.x, q.y, q.z]).collect();
    let (open, bw, _) = mesh_topology_stats(&pts, &plan.triangles);
    assert_eq!(open, 4, "open 5-face box must retain exactly 4 open boundary edges");
    assert_eq!(bw, 0);

    // 2. Topology change at 1e8 mm must still be strictly refused by evaluate_frozen_at.
    let prog = Arc::new(
        Program::from_spec(ProgramSpec {
            num_params: 4,
            param_names: Vec::new(),
            output: 5,
            nodes: vec![
                NodeOp::Cube { sx: p(0), sy: p(1), sz: p(2) },
                NodeOp::Cylinder { radius: p(3), height: c(18.0), segments: 32 },
                NodeOp::Translate { target: 1, x: c(10.0), y: c(8.0), z: c(-4.0) },
                NodeOp::Difference { a: 0, b: 2 },
                NodeOp::Rotate { target: 3, x_deg: c(31.0), y_deg: c(-19.0), z_deg: c(42.0) },
                NodeOp::Translate { target: 4, x: c(1e8), y: c(-2e8), z: c(3e8) },
            ],
        })
        .unwrap(),
    );
    let cap = Capture::new(prog, vec![20.0, 16.0, 10.0, 2.5], 24, 2, None).unwrap();
    let (open_c, bw_c, _) = mesh_topology_stats(cap.positions(), cap.triangles());
    assert_eq!((open_c, bw_c), (0, 0));
    assert!(
        cap.evaluate_frozen_at(&[20.0, 16.0, 10.0, 12.0]).is_err(),
        "topology change at 1e8 mm must be rejected"
    );
}
