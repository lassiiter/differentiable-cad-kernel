//! Continuous centroidal inertia tests for certified drilled and vertically
//! rounded plates: single/multi through bores, rounded corners, blind/stepped
//! coaxial cavities, rim blends, exterior edge/perimeter blends, arbitrary 3D
//! poses, distant translations and strict negative controls.

use solidgrad_core::{Capture, EdgeQuerySpec, Expr, NodeOp, Program, ProgramSpec};
use std::{f64::consts::PI, sync::Arc};

fn rel_max(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs() / y.abs().max(1.0))
        .fold(0.0_f64, f64::max)
}

fn mat_mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                out[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    out
}

fn mat_transpose(a: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    [
        [a[0][0], a[1][0], a[2][0]],
        [a[0][1], a[1][1], a[2][1]],
        [a[0][2], a[1][2], a[2][2]],
    ]
}

fn euler_xyz_mat(rx_deg: f64, ry_deg: f64, rz_deg: f64) -> [[f64; 3]; 3] {
    let (sx, cx) = rx_deg.to_radians().sin_cos();
    let (sy, cy) = ry_deg.to_radians().sin_cos();
    let (sz, cz) = rz_deg.to_radians().sin_cos();
    let rx = [[1., 0., 0.], [0., cx, -sx], [0., sx, cx]];
    let ry = [[cy, 0., sy], [0., 1., 0.], [-sy, 0., cy]];
    let rz = [[cz, -sz, 0.], [sz, cz, 0.], [0., 0., 1.]];
    mat_mul(mat_mul(rx, ry), rz)
}

/// Independent analytic inertia for a rectangular or vertically rounded plate
/// with arbitrary independent coaxial/through cylindrical segments in 3D pose.
fn analytic_drilled_inertia(
    w: f64,
    d: f64,
    h: f64,
    corner: f64,
    holes: &[(f64, f64, f64, f64, f64)], // (cx, cy, r, z_lo, z_hi) in [0,w]x[0,d]x[0,h]
    pose_deg: [f64; 3],
) -> [f64; 6] {
    let mut v = w * d * h;
    let mut m = [0.0; 3];
    let mut s = [
        [v * w * w / 12., 0., 0.],
        [0., v * d * d / 12., 0.],
        [0., 0., v * h * h / 12.],
    ];
    if corner > 0.0 {
        let a = 0.5 * w - corner;
        let b = 0.5 * d - corner;
        let r2 = corner * corner;
        let r3 = r2 * corner;
        let r4 = r2 * r2;
        let vc = h * (4. - PI) * r2;
        v -= vc;
        s[0][0] -= h * ((4. - PI) * a * a * r2 + (4. / 3.) * a * r3 + (4. / 3. - PI / 4.) * r4);
        s[1][1] -= h * ((4. - PI) * b * b * r2 + (4. / 3.) * b * r3 + (4. / 3. - PI / 4.) * r4);
        s[2][2] -= vc * h * h / 12.;
    }
    for &(cx, cy, r, zlo, zhi) in holes {
        let u = cx - 0.5 * w;
        let vv = cy - 0.5 * d;
        let w0 = 0.5 * (zlo + zhi) - 0.5 * h;
        let len = zhi - zlo;
        let vc = PI * r * r * len;
        v -= vc;
        m[0] -= vc * u;
        m[1] -= vc * vv;
        m[2] -= vc * w0;
        let c = [u, vv, w0];
        let diag = [0.25 * r * r, 0.25 * r * r, len * len / 12.];
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] -= vc * (c[i] * c[j] + if i == j { diag[i] } else { 0.0 });
            }
        }
    }
    let mut q = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            q[i][j] = s[i][j] - m[i] * m[j] / v;
        }
    }
    let r = euler_xyz_mat(pose_deg[0], pose_deg[1], pose_deg[2]);
    let qw = mat_mul(mat_mul(r, q), mat_transpose(r));
    [
        qw[1][1] + qw[2][2],
        qw[0][0] + qw[2][2],
        qw[0][0] + qw[1][1],
        -qw[0][1],
        -qw[0][2],
        -qw[1][2],
    ]
}

#[test]
fn drilled_and_rounded_plates_match_analytic_inertia_and_central_differences() {
    let c = Expr::constant;
    let p = Expr::param;

    // 1. Vertically rounded plate with 2 through holes in 3D Euler pose + trailing 1e8 shift.
    let spec_two_hole = |distant: bool| ProgramSpec {
        num_params: 10,
        param_names: Vec::new(),
        output: if distant { 9 } else { 8 },
        nodes: {
            let mut n = vec![
                NodeOp::Cube { sx: p(0), sy: p(1), sz: p(2) },
                NodeOp::EdgeBlend {
                    target: 0,
                    query: EdgeQuerySpec::Direction { axis: [c(0.), c(0.), c(1.)], tol_deg: c(5.0) },
                    size: p(3),
                    shape: c(1.0),
                },
                NodeOp::Cylinder { radius: p(4), height: c(20.), segments: 32 },
                NodeOp::Translate { target: 2, x: p(5), y: c(6.5), z: c(-4.) },
                NodeOp::Difference { a: 1, b: 3 },
                NodeOp::Cylinder { radius: p(6), height: c(20.), segments: 32 },
                NodeOp::Translate { target: 5, x: c(18.5), y: c(11.0), z: c(-4.) },
                NodeOp::Difference { a: 4, b: 6 },
                NodeOp::Rotate { target: 7, x_deg: p(7), y_deg: p(8), z_deg: p(9) },
            ];
            if distant {
                n.push(NodeOp::Translate { target: 8, x: c(1e8), y: c(-6e7), z: c(4e7) });
            }
            n
        },
    };
    let theta = vec![26.0, 18.0, 10.0, 2.2, 1.8, 7.5, 2.1, 24.0, -19.0, 31.0];
    let p_loc = Arc::new(Program::from_spec(spec_two_hole(false)).unwrap());
    let p_far = Arc::new(Program::from_spec(spec_two_hole(true)).unwrap());
    let h24 = Capture::new(p_loc.clone(), theta.clone(), 24, 2, None).unwrap();
    let h64 = Capture::new(p_loc.clone(), theta.clone(), 64, 2, None).unwrap();
    let hfar = Capture::new(p_far.clone(), theta.clone(), 48, 2, None).unwrap();
    let hinf = Capture::new_with_options(p_far, theta.clone(), 48, 2, None, false).unwrap();

    let expected = analytic_drilled_inertia(
        theta[0], theta[1], theta[2], theta[3],
        &[(theta[5], 6.5, theta[4], 0.0, theta[2]), (18.5, 11.0, theta[6], 0.0, theta[2])],
        [theta[7], theta[8], theta[9]],
    );
    let i24 = h24.plate_inertia().unwrap();
    let i64 = h64.plate_inertia().unwrap();
    let ifar = hfar.plate_inertia().unwrap();
    assert!(rel_max(&i24, &expected) < 1e-12);
    assert!(rel_max(&i24, &i64) < 1e-13);
    assert!(rel_max(&ifar, &i24) < 1e-13);
    assert_eq!(hinf.plate_inertia().unwrap(), ifar);
    assert!(hinf.plate_inertia_jacobian().is_err());
    assert!(hinf.plate_inertia_pullback([1., 0., 0., 0., 0., 0.]).is_err());
    assert!(h24.plate_inertia_pullback([f64::NAN; 6]).is_err());

    let stats = h24.analytical_seeding_stats(1e-6).unwrap();
    assert_eq!((stats.local_probe_steps, stats.full_fallback_params), (0, 0));

    let jac = h24.plate_inertia_jacobian().unwrap();
    let jac_far = hfar.plate_inertia_jacobian().unwrap();
    let load = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5];
    let pb = h24.plate_inertia_pullback(load).unwrap();
    let pb_far = hfar.plate_inertia_pullback(load).unwrap();
    let pb_zero = h24.plate_inertia_pullback([0.0; 6]).unwrap();
    assert_eq!(pb_zero, vec![0.0; theta.len()]);
    let expected_pb: Vec<f64> = jac
        .iter()
        .map(|row| row.iter().zip(load).map(|(a, b)| a * b).sum())
        .collect();
    assert!(rel_max(&pb, &expected_pb) < 1e-12, "pb vs jac: {pb:?} vs {expected_pb:?}");
    assert!(rel_max(&pb_far, &expected_pb) < 1e-12, "pb_far vs jac");
    for k in 0..theta.len() {
        assert!(rel_max(&jac[k], &jac_far[k]) < 1e-12);
        let h_step = 1e-6;
        let mut tp = theta.clone();
        let mut tm = theta.clone();
        tp[k] += h_step;
        tm[k] -= h_step;
        let ep = analytic_drilled_inertia(
            tp[0], tp[1], tp[2], tp[3],
            &[(tp[5], 6.5, tp[4], 0.0, tp[2]), (18.5, 11.0, tp[6], 0.0, tp[2])],
            [tp[7], tp[8], tp[9]],
        );
        let em = analytic_drilled_inertia(
            tm[0], tm[1], tm[2], tm[3],
            &[(tm[5], 6.5, tm[4], 0.0, tm[2]), (18.5, 11.0, tm[6], 0.0, tm[2])],
            [tm[7], tm[8], tm[9]],
        );
        let fd: Vec<f64> = ep.iter().zip(em.iter()).map(|(a, b)| (a - b) / (2. * h_step)).collect();
        let scale = expected.iter().fold(1.0_f64, |m, v| m.max(v.abs()));
        let err = jac[k]
            .iter()
            .zip(&fd)
            .map(|(a, b)| (a - b).abs() / scale)
            .fold(0.0_f64, f64::max);
        assert!(err < 1e-8, "param {k}: analytic FD err={err:.3e}");
    }

    // 2. Stepped coaxial counterbore + post-origin Translate(1e8) -> RotateAxis.
    let spec_stepped = |distant: bool| ProgramSpec {
        num_params: 7,
        param_names: Vec::new(),
        output: if distant { 7 } else { 6 },
        nodes: {
            let mut n = vec![
                NodeOp::Cube { sx: c(24.), sy: c(18.), sz: p(0) },
                NodeOp::Cylinder { radius: p(1), height: c(22.), segments: 32 },
                NodeOp::Translate { target: 1, x: c(10.5), y: c(8.2), z: c(-4.) },
                NodeOp::Difference { a: 0, b: 2 },
                NodeOp::Cylinder { radius: p(2), height: c(12.), segments: 32 },
                NodeOp::Translate { target: 4, x: c(10.5), y: c(8.2), z: p(3) },
                NodeOp::Difference { a: 3, b: 5 },
            ];
            let rot_target = if distant {
                n.push(NodeOp::Translate {
                    target: 6,
                    x: Expr::Add { a: Box::new(c(1e8)), b: Box::new(p(6)) },
                    y: c(-5e7),
                    z: c(3e7),
                });
                7
            } else {
                6
            };
            n.push(NodeOp::RotateAxis {
                target: rot_target,
                axis: [c(0.3), c(-0.7), c(0.6)],
                angle_deg: p(4),
                origin: [p(5), c(-1.), c(2.)],
            });
            n
        },
    };
    // Note: fix output index to last node.
    let mut sp_sl = spec_stepped(false);
    sp_sl.output = sp_sl.nodes.len() - 1;
    let mut sp_sf = spec_stepped(true);
    sp_sf.output = sp_sf.nodes.len() - 1;
    let t_s = vec![12.0, 1.6, 3.0, 6.8, 37.0, 1.5, 0.4];
    let h_sl = Capture::new(Arc::new(Program::from_spec(sp_sl).unwrap()), t_s.clone(), 48, 2, None).unwrap();
    let p_sf = Arc::new(Program::from_spec(sp_sf).unwrap());
    let h_sf = Capture::new(p_sf.clone(), t_s.clone(), 48, 2, None).unwrap();
    let h_si = Capture::new_with_options(p_sf, t_s, 48, 2, None, false).unwrap();
    assert_eq!(h_si.plate_inertia().unwrap(), h_sf.plate_inertia().unwrap());
    assert!(rel_max(&h_sf.plate_inertia().unwrap(), &h_sl.plate_inertia().unwrap()) < 1e-12);
    let j_sl = h_sl.plate_inertia_jacobian().unwrap();
    let j_sf = h_sf.plate_inertia_jacobian().unwrap();
    assert_eq!(j_sf[5], [0.0; 6]);
    assert_eq!(j_sf[6], [0.0; 6]);
    for k in 0..7 {
        assert!(rel_max(&j_sf[k], &j_sl[k]) < 1e-11, "stepped param {k}");
    }
    let pb_sl = h_sl.plate_inertia_pullback(load).unwrap();
    let pb_sf = h_sf.plate_inertia_pullback(load).unwrap();
    let exp_step: Vec<f64> = j_sl
        .iter()
        .map(|row| row.iter().zip(load).map(|(a, b)| a * b).sum())
        .collect();
    assert!(rel_max(&pb_sl, &exp_step) < 1e-12);
    assert!(rel_max(&pb_sf, &exp_step) < 1e-12);
    assert_eq!(pb_sf[5], 0.0);
    assert_eq!(pb_sf[6], 0.0);

    // 3. Negative controls: plain undrilled Cube and non-differentiable Abs(0) remain refused.
    let p_cube = Arc::new(
        Program::from_spec(ProgramSpec {
            num_params: 1,
            param_names: Vec::new(),
            output: 0,
            nodes: vec![NodeOp::Cube { sx: c(10.), sy: c(5.), sz: p(0) }],
        })
        .unwrap(),
    );
    let h_cube = Capture::new(p_cube, vec![3.0], 24, 2, None).unwrap();
    assert!(h_cube.plate_inertia().is_err());
    assert!(h_cube.plate_inertia_pullback([0.0; 6]).is_err());

    let p_abs = Arc::new(
        Program::from_spec(ProgramSpec {
            num_params: 1,
            param_names: Vec::new(),
            output: 4,
            nodes: vec![
                NodeOp::Cube { sx: c(20.), sy: c(15.), sz: c(10.) },
                NodeOp::Cylinder { radius: c(2.), height: c(14.), segments: 32 },
                NodeOp::Translate { target: 1, x: c(8.), y: c(7.), z: c(-2.) },
                NodeOp::Difference { a: 0, b: 2 },
                NodeOp::Translate {
                    target: 3,
                    x: Expr::Add { a: Box::new(c(1e8)), b: Box::new(Expr::Abs { a: Box::new(p(0)) }) },
                    y: c(0.),
                    z: c(0.),
                },
            ],
        })
        .unwrap(),
    );
    let h_abs = Capture::new(p_abs, vec![0.0], 24, 2, None).unwrap();
    assert!(h_abs.plate_inertia_jacobian().is_err());
    assert!(h_abs.plate_inertia_pullback([0.0; 6]).is_err());
}

#[test]
fn drilled_plate_pullback_checks_motion_validity_and_shared_cancellation() {
    let c = Expr::constant;
    let p = Expr::param;
    let load = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5];

    // 1. Independent relative drill tilt at rx=0 MUST be refused even at zero loss weights.
    let p_tilt = Arc::new(
        Program::from_spec(ProgramSpec {
            num_params: 2,
            param_names: Vec::new(),
            output: 4,
            nodes: vec![
                NodeOp::Cube { sx: p(0), sy: c(16.), sz: c(10.) },
                NodeOp::Cylinder { radius: c(2.), height: c(16.), segments: 32 },
                NodeOp::Rotate { target: 1, x_deg: p(1), y_deg: c(0.), z_deg: c(0.) },
                NodeOp::Translate { target: 2, x: c(8.), y: c(7.), z: c(-3.) },
                NodeOp::Difference { a: 0, b: 3 },
            ],
        })
        .unwrap(),
    );
    let h_tilt = Capture::new(p_tilt, vec![22.0, 0.0], 24, 2, None).unwrap();
    assert!(h_tilt.plate_inertia_jacobian().is_err());
    assert!(h_tilt.plate_inertia_pullback([0.0; 6]).is_err());

    // 2. Shared identical pre-cut tilt (stock and drill rotate together) MUST succeed
    //    and match plate_inertia_jacobian()^T * load.
    let p_shared_tilt = Arc::new(
        Program::from_spec(ProgramSpec {
            num_params: 2,
            param_names: Vec::new(),
            output: 5,
            nodes: vec![
                NodeOp::Cube { sx: p(0), sy: c(16.), sz: c(10.) },
                NodeOp::Rotate { target: 0, x_deg: p(1), y_deg: c(0.), z_deg: c(0.) },
                NodeOp::Cylinder { radius: c(2.), height: c(16.), segments: 32 },
                NodeOp::Translate { target: 2, x: c(8.), y: c(7.), z: c(-3.) },
                NodeOp::Rotate { target: 3, x_deg: p(1), y_deg: c(0.), z_deg: c(0.) },
                NodeOp::Difference { a: 1, b: 4 },
            ],
        })
        .unwrap(),
    );
    let h_st = Capture::new(p_shared_tilt, vec![22.0, 23.0], 24, 2, None).unwrap();
    let j_st = h_st.plate_inertia_jacobian().unwrap();
    let pb_st = h_st.plate_inertia_pullback(load).unwrap();
    let exp_st: Vec<f64> = j_st
        .iter()
        .map(|row| row.iter().zip(load).map(|(a, b)| a * b).sum())
        .collect();
    assert!(rel_max(&pb_st, &exp_st) < 1e-12, "shared tilt: {pb_st:?} vs {exp_st:?}");

    // 3. Shared pre-cut translation of stock and drill cancels identically in centroidal inertia.
    let add = |a: Expr, b: Expr| Expr::Add { a: Box::new(a), b: Box::new(b) };
    let p_shift = Arc::new(
        Program::from_spec(ProgramSpec {
            num_params: 3,
            param_names: Vec::new(),
            output: 5,
            nodes: vec![
                NodeOp::Cube { sx: p(0), sy: c(16.), sz: c(10.) },
                NodeOp::Translate { target: 0, x: p(2), y: p(2), z: c(0.) },
                NodeOp::Cylinder { radius: p(1), height: c(16.), segments: 32 },
                NodeOp::Translate {
                    target: 2,
                    x: add(c(8.5), p(2)),
                    y: add(c(6.5), p(2)),
                    z: c(-3.),
                },
                NodeOp::Difference { a: 1, b: 3 },
                NodeOp::Rotate { target: 4, x_deg: c(25.), y_deg: c(-18.), z_deg: c(12.) },
            ],
        })
        .unwrap(),
    );
    let h_sh = Capture::new(p_shift, vec![22.0, 2.0, 5.0], 24, 2, None).unwrap();
    let j_sh = h_sh.plate_inertia_jacobian().unwrap();
    let pb_sh = h_sh.plate_inertia_pullback(load).unwrap();
    let exp_sh: Vec<f64> = j_sh
        .iter()
        .map(|row| row.iter().zip(load).map(|(a, b)| a * b).sum())
        .collect();
    let scale = exp_sh.iter().fold(1.0_f64, |m, v| m.max(v.abs()));
    let err_sh = pb_sh
        .iter()
        .zip(&exp_sh)
        .map(|(a, b)| (a - b).abs() / scale)
        .fold(0.0_f64, f64::max);
    assert!(
        err_sh < 1e-13,
        "shared shift mismatch: err={err_sh:.3e} pb={pb_sh:?} exp={exp_sh:?}"
    );
    assert!(pb_sh[2].abs() < 1e-11, "shared shift should cancel: {}", pb_sh[2]);
}
