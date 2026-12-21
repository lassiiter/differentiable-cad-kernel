//! M13 — Sprint 1A soundness regressions:
//! 1. Disjoint coplanar pads initialized to equal heights (no infinite-surface
//!    gradient cross-talk or SAME_EPS collision).
//! 2. Shallow 1-degree draft cone (apex motion > 1e-3 mm at h=1e-6).
//! 3. SI metre-scale parts (0.01 m scale, where mm-hardcoded tolerances broke).
//! 4. Mirrored curved solids keep outward normals (exact positive volume).
//! 5. Plane::new orthogonalizes non-orthogonal basis vectors (Plane::project exact).
//! 6. Reverse-mode `contract_checked` catches inconsistent dependent-row seedings.

use solidgrad::{BooleanOp, Solid};
use solidgrad_diff::{
    evaluate_with_pullback, evaluate_with_sensitivity, mesh_volume, prepare_synthesis,
    synthesize_from_builds, synthesize_seeding, volume_gradient, volume_with_derivative,
    DiffError, ParamSeeding, SurfaceSeed,
};
use solidgrad_geom::Plane;
use solidgrad_math::{Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_tessellate::frozen::{capture_plan, evaluate_plan};
use solidgrad_tessellate::TessellationParams;

const H: f64 = 1e-6;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

#[test]
fn m13_disjoint_coplanar_pads_have_zero_gradient_crosstalk() {
    // Base plate 20x10x4 with two separate 4x4 bosses on top, BOTH initialized
    // to height h1 = h2 = 6.0 so their top faces are coplanar at z = 10.0.
    // Previously: infinite-surface incidence + SAME_EPS routed gradients across pads!
    let build = |t: &[f64]| -> BRepSolid {
        let (h1, h2) = (t[0], t[1]);
        let plate = Solid::cube(20.0, 10.0, 4.0);
        let pad1 = Solid::cube(4.0, 4.0, h1 + 1.0).translate(2.0, 3.0, 3.0);
        let pad2 = Solid::cube(5.0, 4.0, h2 + 1.0).translate(13.0, 3.0, 3.0);
        let (u1, d1) = plate.try_boolean_reported(&pad1, BooleanOp::Union).unwrap();
        assert!(d1.is_none());
        let (u2, d2) = u1.try_boolean_reported(&pad2, BooleanOp::Union).unwrap();
        assert!(d2.is_none());
        u2.as_brep().unwrap().clone()
    };

    let theta0 = [6.0, 6.0];
    let canonical = build(&theta0);
    let params = TessellationParams::default();
    let plan = capture_plan(&canonical, &params).unwrap();
    let w = volume_gradient(&plan.base_positions, &plan.triangles);
    let cots = evaluate_with_pullback(&canonical, &plan, &w).unwrap();
    let prepared = prepare_synthesis(&canonical).unwrap();

    // Exact areas of the two pads: 4*4 = 16.0 and 5*4 = 20.0.
    let expected = [16.0, 20.0];
    for k in 0..2 {
        let mut tp = theta0;
        let mut tm = theta0;
        tp[k] += H;
        tm[k] -= H;
        let plus = build(&tp);
        let minus = build(&tm);
        let seeding = synthesize_from_builds(&prepared, &plus, &minus, H).unwrap();
        let dv_rev = cots.contract_checked(&seeding).unwrap();
        let seam = evaluate_with_sensitivity(&canonical, &plan, &seeding).unwrap();
        let (_v, dv_fwd) = volume_with_derivative(&seam);
        assert!(
            rel(dv_rev, expected[k]) < 1e-6,
            "pad[{k}]: rev={dv_rev} expected={} (fwd={dv_fwd})",
            expected[k]
        );
        assert!(
            rel(dv_rev, dv_fwd) < 1e-10,
            "pad[{k}]: rev={dv_rev} vs fwd={dv_fwd}"
        );
    }
}

#[test]
fn m13_shallow_one_degree_draft_cone_synthesizes_cleanly() {
    // 1-degree draft cone: r_bot=30, r_top=31.745, h=100.
    // d(apex_z)/d(r_bot) ≈ 1042 mm/mm => apex moves > 1e-3 mm at h=1e-6!
    let build = |t: &[f64]| -> BRepSolid {
        Solid::cone(t[0], t[1], t[2], 24)
            .as_brep()
            .unwrap()
            .clone()
    };
    let theta0 = [30.0, 31.745, 100.0];
    let canonical = build(&theta0);
    let params = TessellationParams {
        circle_segments: 24,
        height_segments: 2,
        ..Default::default()
    };
    let plan = capture_plan(&canonical, &params).unwrap();
    let w = volume_gradient(&plan.base_positions, &plan.triangles);
    let cots = evaluate_with_pullback(&canonical, &plan, &w).unwrap();
    let prepared = prepare_synthesis(&canonical).unwrap();

    for k in 0..3 {
        let mut tp = theta0;
        let mut tm = theta0;
        tp[k] += H;
        tm[k] -= H;
        let plus = build(&tp);
        let minus = build(&tm);
        // Verify synthesis works cleanly even at H = 1e-6 (apex moves 1.042e-3 mm > 1e-3 mm!).
        let seeding = synthesize_from_builds(&prepared, &plus, &minus, H).unwrap();
        let dv_rev = cots.contract_checked(&seeding).unwrap();
        // Compare against same-plan FD at h_fd = 1e-7 (stays inside frozen::evaluate_plan anchor tol).
        let h_fd = 1e-7;
        let mut tp_fd = theta0;
        let mut tm_fd = theta0;
        tp_fd[k] += h_fd;
        tm_fd[k] -= h_fd;
        let mp = evaluate_plan(&build(&tp_fd), &plan).unwrap();
        let mm = evaluate_plan(&build(&tm_fd), &plan).unwrap();
        let dv_fd = (mesh_volume(&mp.positions, &mp.triangles)
            - mesh_volume(&mm.positions, &mm.triangles))
            / (2.0 * h_fd);
        assert!(
            rel(dv_rev, dv_fd) < 1e-5,
            "1-deg cone[{k}]: rev={dv_rev} vs fd={dv_fd}"
        );
    }
}

#[test]
fn m13_si_meter_scale_box_and_cylinder_differentiate() {
    // 10 mm cube authored in SI metres (0.01 x 0.012 x 0.008 m):
    // scale-aware synthesis tolerances must handle small velocities (~1e-4).
    let build = |t: &[f64]| -> BRepSolid {
        Solid::cube(t[0], t[1], t[2]).as_brep().unwrap().clone()
    };
    let theta0 = [0.010, 0.012, 0.008];
    let canonical = build(&theta0);
    let plan = capture_plan(&canonical, &TessellationParams::default()).unwrap();
    let w = volume_gradient(&plan.base_positions, &plan.triangles);
    let cots = evaluate_with_pullback(&canonical, &plan, &w).unwrap();

    let expected = [0.012 * 0.008, 0.010 * 0.008, 0.010 * 0.012];
    for k in 0..3 {
        let seeding = synthesize_seeding(&build, &theta0, k, 1e-7).unwrap();
        let dv_rev = cots.contract_checked(&seeding).unwrap();
        let err = (dv_rev - expected[k]).abs() / expected[k];
        assert!(
            err < 1e-6,
            "meter cube[{k}]: rev={dv_rev} expected={} (rel={err:.2e})",
            expected[k]
        );
    }
}

#[test]
fn m13_mirrored_curved_solids_keep_outward_normals_and_positive_volume() {
    let params = TessellationParams {
        circle_segments: 24,
        height_segments: 2,
        ..Default::default()
    };
    let cyl = Solid::cylinder(4.0, 10.0, 24).translate(6.0, 0.0, 0.0);
    let mcyl = cyl.mirror([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let plan_c = capture_plan(mcyl.as_brep().unwrap(), &params).unwrap();
    let vol_c = mesh_volume(&plan_c.base_positions, &plan_c.triangles);
    let expected_c = std::f64::consts::PI * 16.0 * 10.0;
    assert!(
        vol_c > 0.0 && (vol_c - expected_c).abs() / expected_c < 0.02,
        "mirrored cylinder volume {vol_c} vs expected {expected_c}"
    );

    let sph = Solid::sphere(5.0, 24).translate(0.0, 7.0, 0.0);
    let msph = sph.mirror([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let plan_s = capture_plan(msph.as_brep().unwrap(), &params).unwrap();
    let vol_s = mesh_volume(&plan_s.base_positions, &plan_s.triangles);
    let expected_s = 4.0 / 3.0 * std::f64::consts::PI * 125.0;
    assert!(
        vol_s > 0.0 && (vol_s - expected_s).abs() / expected_s < 0.05,
        "mirrored sphere volume {vol_s} vs expected {expected_s}"
    );
}

#[test]
fn m13_plane_new_orthogonalizes_skew_basis() {
    let p = Plane::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.7, 1.0, 0.0), // non-orthogonal!
    );
    assert!(p.x_dir.as_ref().dot(p.y_dir.as_ref()).abs() < 1e-12);
    let q = Point3::new(4.5, -1.2, 3.0);
    let uv = p.project(&q);
    let roundtrip = p.evaluate(uv);
    assert!((roundtrip - q).norm() < 1e-12);
}

#[test]
fn m13_reverse_contract_checked_catches_inconsistent_dependent_rows() {
    // Filleted cube has tangent plane-cylinder rows at every fillet rim vertex.
    // Seeding ONLY the top plane without moving its tangent fillet cylinders
    // violates the plane-cylinder constraint consistency.
    let brep = solidgrad_fillet::fillet_all_edges(&solidgrad_primitives::make_cube(10.0, 10.0, 10.0), 1.5);
    let plan = capture_plan(&brep, &TessellationParams::default()).unwrap();
    let w = volume_gradient(&plan.base_positions, &plan.triangles);
    let cots = evaluate_with_pullback(&brep, &plan, &w).unwrap();

    // Seed ONLY one plane (+Z top face) without seeding its adjacent tangent cylinders.
    let mut bad = ParamSeeding::new();
    let top_idx = brep
        .geometry
        .surfaces
        .iter()
        .position(|s| {
            s.as_any()
                .downcast_ref::<Plane>()
                .map(|p| p.normal_dir.as_ref().z > 0.99 && p.origin.z > 9.0)
                .unwrap_or(false)
        })
        .expect("top plane");
    bad.seed(
        top_idx,
        SurfaceSeed::Translate {
            velocity: Vec3::new(0.0, 0.0, 1.0),
        },
    );

    let err = cots.contract_checked(&bad);
    assert!(
        matches!(err, Err(DiffError::InconsistentConstraints { .. })),
        "expected InconsistentConstraints, got {err:?}"
    );
}

#[test]
fn m13_fillet_motion_validity_is_independent_of_cancelling_loads() {
    let brep =
        solidgrad_fillet::fillet_all_edges(&solidgrad_primitives::make_cube(10., 10., 10.), 1.5);
    let top = brep
        .geometry
        .surfaces
        .iter()
        .position(|s| {
            s.as_any()
                .downcast_ref::<Plane>()
                .is_some_and(|p| p.normal_dir.as_ref().z > 0.99)
        })
        .unwrap();
    let velocity = Vec3::new(0., 0., 1.);
    let mut rigid = ParamSeeding::new();
    let mut independent = ParamSeeding::new();
    assert_eq!(
        rigid.seed_where(
            &brep.geometry,
            |_| true,
            SurfaceSeed::Translate { velocity }
        ),
        26
    );
    independent.seed(top, SurfaceSeed::Translate { velocity });

    for (circle_segments, height_segments) in [(12, 1), (24, 2), (48, 4)] {
        let plan = capture_plan(
            &brep,
            &TessellationParams {
                circle_segments,
                height_segments,
                ..Default::default()
            },
        )
        .unwrap();
        let shared = evaluate_with_sensitivity(&brep, &plan, &rigid).unwrap();
        for &v in &shared.velocities {
            assert!((v - velocity).norm() < 1e-10);
        }
        assert!(matches!(
            evaluate_with_sensitivity(&brep, &plan, &independent),
            Err(DiffError::InconsistentConstraints { .. })
        ));

        // Two consumers measure mean height with opposite signs. Their
        // sum is zero at every vertex, even on a broken motion map.
        let n = plan.nodes.len();
        let up = vec![velocity / n as f64; n];
        let down: Vec<_> = up.iter().map(|&w| -w).collect();
        let sum: Vec<_> = up.iter().zip(&down).map(|(&a, &b)| a + b).collect();
        for (weights, expected) in [(&up, 1.), (&down, -1.), (&sum, 0.)] {
            let pb = evaluate_with_pullback(&brep, &plan, weights).unwrap();
            let checked = pb.contract_checked(&rigid).unwrap();
            let projected = pb
                .project_checked(
                    |rows| rows.values().map(|c| c.translate.z).sum::<f64>(),
                    |v| v.abs(),
                )
                .unwrap();
            assert!((checked - expected).abs() < 1e-10);
            assert!((projected - expected).abs() < 1e-10);
            if expected == 0. {
                assert_eq!(pb.contract(&independent), 0.);
            }
            assert!(matches!(
                pb.contract_checked(&independent),
                Err(DiffError::InconsistentConstraints { .. })
            ));
            assert!(matches!(
                pb.project_checked(
                    |rows| rows.get(&top).map_or(0., |c| c.translate.z),
                    |v| v.abs(),
                ),
                Err(DiffError::InconsistentConstraints { .. })
            ));
            println!("fillet_load,{circle_segments},{height_segments},{n},{expected},{checked:e},{projected:e}");
        }
    }
}
