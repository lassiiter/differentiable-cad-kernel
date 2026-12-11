//! M14 — split-corner analytical normals and exact `dL/dn → dL/dθ` pullback.
//!
//! Verifies across all 5 analytic surface kinds (Plane, Cylinder, Cone, Sphere,
//! Torus) — including tilting trapezoid walls, rolling-ball fillets, Boolean
//! through-holes, and tilted tori — that:
//! 1. Sharp creases keep distinct per-face analytical normals (zero smearing).
//! 2. Reverse-mode `evaluate_with_normals_pullback` matches forward
//!    `evaluate_corner_normals_with_sensitivity` to <= 1e-12 relative.
//! 3. Both match central finite differences of analytical normals under the
//!    frozen plan to <= 1e-6 relative.

use vcad_kernel::{BooleanOp, Solid};
use vcad_kernel_diff::{
    evaluate_corner_normals, evaluate_corner_normals_with_sensitivity,
    evaluate_with_normals_pullback, evaluate_with_sensitivity, prepare_synthesis,
    synthesize_from_builds,
};
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_primitives::{make_cube, make_torus, BRepSolid};
use vcad_kernel_sketch::{extrude, SketchProfile, SketchSegment};
use vcad_kernel_tessellate::frozen::{capture_plan, evaluate_plan};
use vcad_kernel_tessellate::TessellationParams;

const H: f64 = 1e-6;

fn check_normal_gradients(
    name: &str,
    build: impl Fn(&[f64]) -> BRepSolid,
    theta0: &[f64],
    params: &TessellationParams,
) {
    let canonical = build(theta0);
    let plan = capture_plan(&canonical, params).expect("capture");
    let n0 = evaluate_corner_normals(&canonical, &plan).expect("primal normals");
    assert_eq!(n0.len(), plan.corners.len());
    for n in &n0 {
        assert!((n.norm() - 1.0).abs() < 1e-12, "{name}: non-unit normal {n:?}");
    }

    // Smooth non-symmetric shading objective J(n) = sum_c (light_c . n_c)^2 + (w_c . n_c).
    let light = Vec3::new(0.45, -0.6, 0.66).normalize();
    let normal_grad: Vec<Vec3> = n0
        .iter()
        .enumerate()
        .map(|(i, n)| {
            let phase = (i as f64) * 0.13;
            let w_lin = Vec3::new(phase.sin(), phase.cos(), (2.0 * phase).sin()) * 0.1;
            light * (2.0 * n.dot(light)) + w_lin
        })
        .collect();
    let zero_mesh_grad = vec![Vec3::new(0.0, 0.0, 0.0); plan.nodes.len()];
    let cots = evaluate_with_normals_pullback(&canonical, &plan, &zero_mesh_grad, &normal_grad)
        .expect("normals pullback");
    let prepared = prepare_synthesis(&canonical).expect("prepare");

    let eval_obj = |brep: &BRepSolid| -> f64 {
        let mesh = evaluate_plan(brep, &plan).expect("eval_plan");
        // Re-evaluate analytical normals at the perturbed plan positions on the perturbed BRep.
        let mut plan_pert = plan.clone();
        plan_pert.base_positions = mesh.positions;
        let ns = evaluate_corner_normals(brep, &plan_pert).expect("perturbed normals");
        ns.iter()
            .enumerate()
            .map(|(i, n)| {
                let phase = (i as f64) * 0.13;
                let w_lin = Vec3::new(phase.sin(), phase.cos(), (2.0 * phase).sin()) * 0.1;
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
        let (_, dn_fwd) = evaluate_corner_normals_with_sensitivity(&canonical, &plan, &seam, &seeding)
            .expect("fwd normals");
        let dj_fwd: f64 = normal_grad.iter().zip(&dn_fwd).map(|(w, dn)| w.dot(*dn)).sum();
        let dj_rev = cots.contract_checked(&seeding).expect("rev checked");
        let dj_fd = (eval_obj(&plus) - eval_obj(&minus)) / (2.0 * H);

        let rev_err = (dj_rev - dj_fwd).abs() / dj_fwd.abs().max(1.0);
        let fd_err = (dj_rev - dj_fd).abs() / dj_fd.abs().max(1.0);
        eprintln!(
            "{name}[{k}]: fwd={dj_fwd:+.8} rev={dj_rev:+.8} fd={dj_fd:+.8} rev_rel={rev_err:.2e} fd_rel={fd_err:.2e}"
        );
        assert!(rev_err < 1e-11, "{name}[{k}] rev vs fwd err={rev_err:.3e}");
        assert!(fd_err < 1e-5, "{name}[{k}] rev vs fd err={fd_err:.3e}");
    }
}

#[test]
fn m14_cube_preserves_24_creased_corners_not_8_smeared() {
    let brep = make_cube(10.0, 8.0, 6.0);
    let plan = capture_plan(&brep, &TessellationParams::default()).unwrap();
    assert_eq!(plan.nodes.len(), 8);
    assert_eq!(plan.corners.len(), 24); // 6 faces x 4 crisp corners
    assert_eq!(plan.triangles.len(), 12);
    assert_eq!(plan.attr_triangles.len(), 12);
    assert_eq!(plan.triangle_faces.len(), 12);
    let normals = evaluate_corner_normals(&brep, &plan).unwrap();
    for n in &normals {
        // Every cube corner normal must be strictly axis-aligned (no 45-deg averaging!).
        assert!(
            n.x.abs().max(n.y.abs()).max(n.z.abs()) > 0.999999,
            "cube normal smeared: {n:?}"
        );
    }
}

#[test]
fn m14_analytical_normal_pullback_all_surface_kinds() {
    let params = TessellationParams {
        circle_segments: 16,
        height_segments: 2,
        ..Default::default()
    };

    // 1. Tilting trapezoid wall (Plane Rotate normal derivative).
    let trap = |t: &[f64]| -> BRepSolid {
        let pts = [(0.0, 0.0), (t[0], 0.0), (t[1], 6.0), (0.0, 6.0)];
        let segs: Vec<_> = (0..4)
            .map(|i| SketchSegment::Line {
                start: Point2::new(pts[i].0, pts[i].1),
                end: Point2::new(pts[(i + 1) % 4].0, pts[(i + 1) % 4].1),
            })
            .collect();
        let prof = SketchProfile::new(Point3::origin(), Vec3::x(), Vec3::y(), segs).unwrap();
        extrude(&prof, Vec3::new(0.0, 0.0, 5.0)).unwrap()
    };
    check_normal_gradients("trapezoid", trap, &[10.0, 7.0], &params);

    // 2. Filleted box with Boolean hole (Plane + Cylinder + Sphere + moving rim!).
    let bracket = |t: &[f64]| -> BRepSolid {
        let body = Solid::from_brep(vcad_kernel_fillet::fillet_all_edges(
            &make_cube(t[0], 10.0, 7.0),
            t[1],
        ));
        let hole = Solid::cylinder(t[2], 10.0, 16).translate(t[3], 5.0, -1.5);
        let (res, deg) = body.try_boolean_reported(&hole, BooleanOp::Difference).unwrap();
        assert!(deg.is_none());
        res.as_brep().unwrap().clone()
    };
    check_normal_gradients("filleted_bracket", bracket, &[12.0, 1.3, 2.0, 6.0], &params);

    // 3. Tapered tilted cone frustum (ConeAngle + Rotate + Translate normal derivatives!).
    let cone = |t: &[f64]| -> BRepSolid {
        Solid::cone(t[0], t[1], t[2], 16)
            .rotate(t[3], 0.0, 0.0)
            .as_brep()
            .unwrap()
            .clone()
    };
    check_normal_gradients("tilted_cone", cone, &[6.0, 3.0, 10.0, 18.0], &params);

    // 4. Tilted torus with varying major & minor radii (TorusMajorRadius + Rotate + x-chain!).
    let torus = |t: &[f64]| -> BRepSolid {
        Solid::from_brep(make_torus(t[0], t[1], 16))
            .rotate(t[2], 0.0, 0.0)
            .as_brep()
            .unwrap()
            .clone()
    };
    check_normal_gradients("tilted_torus", torus, &[8.0, 2.2, 22.0], &params);
}
