pub mod diff;
pub mod error;
pub mod expr;
pub mod program;

pub use diff::{BackwardTiming, Capture, SurfaceCensus};
pub use error::{CoreError, TopoSig};
pub use expr::Expr;
pub use program::{FaceRefSpec, NodeOp, ProfileSpec, Program, ProgramSpec};

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use vcad_kernel_diff::volume_gradient;
    use vcad_kernel_math::Point3;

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
            let vp = vcad_kernel_diff::mesh_volume(&pp, cap.triangles());
            let vm = vcad_kernel_diff::mesh_volume(&pm, cap.triangles());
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

        // Verify STEP export produces valid ISO-10303-21 bytes.
        let step = cap.export_step_bytes().expect("step export");
        let step_str = String::from_utf8_lossy(&step);
        assert!(step_str.contains("ISO-10303-21;"));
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
}
