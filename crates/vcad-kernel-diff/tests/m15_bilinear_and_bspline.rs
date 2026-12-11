//! M15 — Differentiable Bilinear and BSpline (NURBS) surfaces:
//! forward AD, reverse-mode pullback, analytical normals, and seeding synthesis.

use vcad_kernel::vcad_kernel_sweep::{Helix, SweepOptions};
use vcad_kernel::Solid;
use vcad_kernel_diff::{
    contract_sensitivity, evaluate_corner_normals, evaluate_corner_normals_at,
    evaluate_corner_normals_with_sensitivity, evaluate_with_normals_pullback,
    evaluate_with_pullback, evaluate_with_sensitivity, mesh_volume, prepare_synthesis,
    synthesize_from_builds, volume_gradient,
};
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_nurbs::BSplineSurface;
use vcad_kernel_primitives::{make_cube, BRepSolid};
use vcad_kernel_sketch::SketchProfile;
use vcad_kernel_tessellate::frozen::{capture_plan, evaluate_plan};
use vcad_kernel_tessellate::TessellationParams;

const H: f64 = 1e-6;

fn verify_positions_and_normals(
    name: &str,
    build: impl Fn(&[f64]) -> BRepSolid,
    theta0: &[f64],
    params: &TessellationParams,
) {
    let canonical = build(theta0);
    let plan = capture_plan(&canonical, params).expect("capture_plan");
    let prepared = prepare_synthesis(&canonical).expect("prepare_synthesis");

    // 1. Position / volume objective pullback.
    let dv_dx = volume_gradient(&plan.base_positions, &plan.triangles);
    let pos_cots = evaluate_with_pullback(&canonical, &plan, &dv_dx).expect("pos pullback");

    // 2. Analytical corner normal objective pullback.
    let n0 = evaluate_corner_normals(&canonical, &plan).expect("primal normals");
    assert_eq!(n0.len(), plan.corners.len());
    for n in &n0 {
        assert!((n.norm() - 1.0).abs() < 1e-10, "{name}: non-unit normal {n:?}");
    }
    let light = Vec3::new(0.42, -0.58, 0.70).normalize();
    let normal_grad: Vec<Vec3> = n0
        .iter()
        .enumerate()
        .map(|(i, n)| {
            let phase = (i as f64) * 0.17;
            let w_lin = Vec3::new(phase.sin(), phase.cos(), (2.0 * phase).sin()) * 0.12;
            light * (2.0 * n.dot(light)) + w_lin
        })
        .collect();
    let zero_mesh = vec![Vec3::new(0.0, 0.0, 0.0); plan.nodes.len()];
    let norm_cots =
        evaluate_with_normals_pullback(&canonical, &plan, &zero_mesh, &normal_grad)
            .expect("normals pullback");

    let eval_normal_obj = |brep: &BRepSolid| -> f64 {
        let mesh = evaluate_plan(brep, &plan).expect("eval_plan");
        let ns = evaluate_corner_normals_at(brep, &plan, &mesh.positions).expect("eval normals");
        ns.iter()
            .enumerate()
            .map(|(i, n)| {
                let phase = (i as f64) * 0.17;
                let w_lin = Vec3::new(phase.sin(), phase.cos(), (2.0 * phase).sin()) * 0.12;
                let d = n.dot(light);
                d * d + w_lin.dot(*n)
            })
            .sum()
    };

    for k in 0..theta0.len() {
        let mut tp = theta0.to_vec();
        let mut tm = theta0.to_vec();
        tp[k] += H;
        tm[k] -= H;
        let plus = build(&tp);
        let minus = build(&tm);
        let seeding = synthesize_from_builds(&prepared, &plus, &minus, H).expect("synthesize");
        let seam = evaluate_with_sensitivity(&canonical, &plan, &seeding).expect("seam");

        // Position check (forward vs reverse vs same-plan FD).
        let dv_fwd = contract_sensitivity(&seam, &dv_dx);
        let dv_rev = pos_cots.contract_checked(&seeding).expect("pos rev checked");
        let vp = mesh_volume(&evaluate_plan(&plus, &plan).expect("plus").positions, &plan.triangles);
        let vm = mesh_volume(&evaluate_plan(&minus, &plan).expect("minus").positions, &plan.triangles);
        let dv_fd = (vp - vm) / (2.0 * H);

        let pos_rev_err = (dv_rev - dv_fwd).abs() / dv_fwd.abs().max(1.0);
        let pos_fd_err = (dv_rev - dv_fd).abs() / dv_fd.abs().max(1.0);
        eprintln!(
            "{name}[{k}] VOL : fwd={dv_fwd:+.8} rev={dv_rev:+.8} fd={dv_fd:+.8} rev_rel={pos_rev_err:.2e} fd_rel={pos_fd_err:.2e}"
        );
        assert!(pos_rev_err < 1e-10, "{name}[{k}] vol rev vs fwd err={pos_rev_err:.3e}");
        assert!(pos_fd_err < 1e-5, "{name}[{k}] vol rev vs fd err={pos_fd_err:.3e}");

        // Normal check (forward vs reverse vs same-plan FD).
        let (_, dn_fwd) =
            evaluate_corner_normals_with_sensitivity(&canonical, &plan, &seam, &seeding)
                .expect("fwd normals");
        let dj_fwd: f64 = normal_grad.iter().zip(&dn_fwd).map(|(w, dn)| w.dot(*dn)).sum();
        let dj_rev = norm_cots.contract_checked(&seeding).expect("norm rev checked");
        let dj_fd = (eval_normal_obj(&plus) - eval_normal_obj(&minus)) / (2.0 * H);

        let norm_rev_err = (dj_rev - dj_fwd).abs() / dj_fwd.abs().max(1.0);
        let norm_fd_err = (dj_rev - dj_fd).abs() / dj_fd.abs().max(1.0);
        eprintln!(
            "{name}[{k}] NORM: fwd={dj_fwd:+.8} rev={dj_rev:+.8} fd={dj_fd:+.8} rev_rel={norm_rev_err:.2e} fd_rel={norm_fd_err:.2e}"
        );
        assert!(norm_rev_err < 1e-10, "{name}[{k}] norm rev vs fwd err={norm_rev_err:.3e}");
        assert!(norm_fd_err < 1e-4, "{name}[{k}] norm rev vs fd err={norm_fd_err:.3e}");
    }
}

#[test]
fn m15_sweep_helix_bilinear_positions_and_normals_match_fd() {
    let build_helix = |t: &[f64]| -> BRepSolid {
        let prof = SketchProfile::circle(Point3::origin(), Vec3::z(), t[0], 6);
        let path = Helix::new(t[1], 4.5, t[2], 1.5);
        let opts = SweepOptions {
            path_segments: 16,
            ..Default::default()
        };
        let solid = Solid::sweep(prof, &path, opts).expect("sweep helix");
        solid.as_brep().expect("brep").clone()
    };

    let sample = build_helix(&[1.1, 6.0, 12.0]);
    let n_bilin = sample
        .geometry
        .surfaces
        .iter()
        .filter(|s| s.surface_type() == SurfaceKind::Bilinear)
        .count();
    assert!(n_bilin > 0, "expected Bilinear surfaces in helical sweep");

    let params = TessellationParams {
        circle_segments: 12,
        height_segments: 2,
        ..Default::default()
    };
    verify_positions_and_normals("sweep_helix", build_helix, &[1.1, 6.0, 12.0], &params);
}

#[test]
fn m15_cubic_bspline_dome_positions_and_normals_match_fd() {
    // Closed watertight B-rep box whose top face (surface 1) is a clamped cubic 4x4
    // B-spline dome. Boundary control points sit cleanly along the straight top edges
    // z = sz, while interior control points bulge upward by (h1, h2).
    // theta = [sx, sz, dome_h1, dome_h2]
    let build_dome_box = |t: &[f64]| -> BRepSolid {
        let sx = t[0];
        let sy = 10.0;
        let sz = t[1];
        let h1 = t[2];
        let h2 = t[3];
        let mut brep = make_cube(sx, sy, sz);

        // Row-major: index = v_idx * 4 + u_idx.
        let mut cps = Vec::with_capacity(16);
        for iv in 0..4 {
            let v_frac = iv as f64 / 3.0;
            for iu in 0..4 {
                let u_frac = iu as f64 / 3.0;
                let z_off = match (iu, iv) {
                    (1, 1) | (2, 1) => h1,
                    (1, 2) | (2, 2) => h2,
                    _ => 0.0,
                };
                cps.push(Point3::new(u_frac * sx, v_frac * sy, sz + z_off));
            }
        }
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let bspline = BSplineSurface::new(cps, 4, 4, knots.clone(), knots, 3, 3);
        brep.geometry.surfaces[1] = Box::new(bspline);
        brep
    };

    let sample = build_dome_box(&[12.0, 8.0, 3.2, 2.1]);
    let n_bspline = sample
        .geometry
        .surfaces
        .iter()
        .filter(|s| s.surface_type() == SurfaceKind::BSpline)
        .count();
    assert_eq!(n_bspline, 1);

    let params = TessellationParams {
        circle_segments: 12,
        height_segments: 2,
        ..Default::default()
    };
    verify_positions_and_normals(
        "bspline_dome_box",
        build_dome_box,
        &[12.0, 8.0, 3.2, 2.1],
        &params,
    );
}
