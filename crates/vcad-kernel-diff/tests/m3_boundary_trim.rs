//! M3 — multi-surface boundary recipes: the moving trim lives on a *plane*.
//!
//! This is the exact case the M0–M2 recipe-priority heuristic got wrong (and
//! documented as its known limitation): a cylinder whose **height** is θ.
//! The cap-rim ring is not carried by topology vertices (the primitive's cap
//! loops are degenerate single-vertex circles), and binding rim nodes to the
//! *fixed* cylinder wall at frozen `(u, v)` would freeze them at the old
//! height — the frozen mesh would differentiate a slightly different body,
//! and the FD oracle (replaying the same recipes) would agree with the wrong
//! answer. With `NodeRecipe::Boundary`, rim nodes are Newton-tracked on
//! {cap plane} ∩ {cylinder} and ride up with the moving cap, so both the
//! analytic seam and the FD oracle now measure the true solid:
//! `dV/dh = A_N(r)` (the inscribed N-gon area) exactly.

use vcad_kernel_diff::{
    compare_velocities, evaluate_with_sensitivity, fd_velocities, fd_volume_derivative,
    ParamSeeding, SurfaceSeed,
};
use vcad_kernel_geom::Plane;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::{make_cylinder, BRepSolid};
use vcad_kernel_tessellate::frozen::{capture_plan, NodeRecipe};
use vcad_kernel_tessellate::TessellationParams;

const R: f64 = 5.0;
const H0: f64 = 8.0;
const SEGMENTS: u32 = 24;
const H_FD: f64 = 1e-6;
const GATE: f64 = 1e-6;

fn build(h: f64) -> BRepSolid {
    make_cylinder(R, h, SEGMENTS)
}

#[test]
fn translated_rim_keeps_the_full_tangential_velocity() {
    let base = build(H0);
    let params = TessellationParams {
        circle_segments: SEGMENTS,
        ..Default::default()
    };
    let plan = capture_plan(&base, &params).unwrap();
    let velocity = Vec3::new(0.75, -0.25, 0.0);
    let mut seeds = ParamSeeding::new();
    seeds.seed_where(&base.geometry, |_| true, SurfaceSeed::Translate { velocity });
    let seam = evaluate_with_sensitivity(&base, &plan, &seeds).unwrap();
    let mut weights = vec![Vec3::zeros(); plan.nodes.len()];
    let mut count = 0;
    for (i, recipe) in plan.nodes.iter().enumerate() {
        if matches!(recipe, NodeRecipe::Boundary { .. }) {
            assert!((seam.velocities[i] - velocity).norm() < 1e-10);
            weights[i] = velocity;
            count += 1;
        }
    }
    assert_eq!(count, 2 * (SEGMENTS - 1));
    let pullback = vcad_kernel_diff::evaluate_with_pullback(&base, &plan, &weights).unwrap();
    let derivative = pullback.contract_checked(&seeds).unwrap();
    assert!((derivative - count as f64 * velocity.norm_squared()).abs() < 1e-9);
}

/// θ = height: the only moving surface is the top cap plane (z = h),
/// translating at ẑ per unit θ. The cylinder wall is fixed.
fn seeding(brep: &BRepSolid, h: f64) -> ParamSeeding {
    let mut seeding = ParamSeeding::new();
    let n = seeding.seed_where(
        &brep.geometry,
        |s| {
            s.as_any()
                .downcast_ref::<Plane>()
                .map(|p| {
                    p.normal_dir.as_ref().cross(Vec3::z()).norm() < 1e-12
                        && p.signed_distance(&Point3::new(0.0, 0.0, h)).abs() < 1e-9
                })
                .unwrap_or(false)
        },
        SurfaceSeed::Translate {
            velocity: Vec3::z(),
        },
    );
    assert_eq!(n, 1, "expected exactly the top cap plane, got {n}");
    seeding
}

#[test]
fn boundary_nodes_track_a_moving_plane_trim() {
    let params = TessellationParams {
        circle_segments: SEGMENTS,
        height_segments: 4,
        ..Default::default()
    };
    let base = build(H0);
    let plan = capture_plan(&base, &params).expect("capture");

    // The cap rims must have been captured as Boundary nodes: one ring per
    // cap, minus the seam anchor vertex that topology carries.
    let boundary_nodes = plan
        .nodes
        .iter()
        .filter(|n| matches!(n, NodeRecipe::Boundary { .. }))
        .count();
    assert_eq!(
        boundary_nodes,
        2 * (SEGMENTS as usize - 1),
        "expected a Boundary ring on each cap"
    );

    let seam = evaluate_with_sensitivity(&base, &plan, &seeding(&base, H0)).expect("seam");

    // Top-rim boundary nodes ride up with the cap at exactly ẑ; bottom-rim
    // boundary nodes are pinned. Each wall row follows its height fraction.
    for (i, recipe) in seam.recipes.iter().enumerate() {
        match recipe {
            NodeRecipe::Ruling { .. } => {
                let expected = Vec3::z() * (seam.positions[i].z / H0);
                assert!((seam.velocities[i] - expected).norm() < 1e-9);
            }
            NodeRecipe::Boundary { .. } if seam.positions[i].z > H0 - 1e-9 => {
                assert!(
                    (seam.velocities[i] - Vec3::z()).norm() < 1e-9,
                    "top rim node {i}: velocity {:?} should be ẑ",
                    seam.velocities[i]
                );
            }
            NodeRecipe::Boundary { .. } => {
                assert!(
                    seam.velocities[i].norm() < 1e-9,
                    "bottom rim node {i}: velocity {:?} should be zero",
                    seam.velocities[i]
                );
            }
            _ => {}
        }
    }

    // dV/dh against the discrete closed form A_N(r) = ½·N·sin(2π/N)·r², and
    // against the FD oracle (which now Newton-tracks the true rim at h ± ε).
    let n = SEGMENTS as f64;
    let area = 0.5 * n * (2.0 * std::f64::consts::PI / n).sin() * R * R;
    let (v, dv) = vcad_kernel_diff::volume_with_derivative(&seam);
    assert!((v - area * H0).abs() / (area * H0) < 1e-9);
    let rel_closed = (dv - area).abs() / area;
    assert!(
        rel_closed <= GATE,
        "seam dV/dh = {dv} vs closed form {area} (rel err {rel_closed:.3e})"
    );
    let dv_fd = fd_volume_derivative(build, H0, H_FD, &plan).expect("fd volume");
    let rel_fd = (dv - dv_fd).abs() / area;
    assert!(
        rel_fd <= GATE,
        "seam dV/dh = {dv} vs FD {dv_fd} (rel err {rel_fd:.3e})"
    );

    // Node-wise gate over the whole mesh.
    let fd = fd_velocities(build, H0, H_FD, &plan).expect("fd velocities");
    let cmp = compare_velocities(&seam.velocities, &fd);
    assert!(
        cmp.max_rel_err <= GATE,
        "dx/dh max rel err {:.3e} at node {}",
        cmp.max_rel_err,
        cmp.worst_node
    );
}

#[test]
fn near_cylindrical_frustum_tracks_rim_radii_in_both_modes() {
    // The moving bottom radius shifts the apex by -3201 mm/mm. No mesh
    // sample should see that speed. At row t the radial rate is 1 - t.
    let base = vcad_kernel_primitives::make_cone(32.0, 33.0, 97.0, 96);
    let mut params = TessellationParams::from_segments(64);
    params.height_segments = 2;
    let plan = capture_plan(&base, &params).unwrap();
    let mut seeds = ParamSeeding::new();
    let wall = |s: &dyn vcad_kernel_geom::Surface| s.as_any().is::<vcad_kernel_geom::ConeSurface>();
    seeds.seed_where(&base.geometry, wall, SurfaceSeed::Translate {
        velocity: Vec3::z() * (-97.0 * 33.0),
    });
    seeds.seed_where(&base.geometry, wall, SurfaceSeed::ConeAngle {
        rate: -97.0 / (97.0 * 97.0 + 1.0),
    });
    let seam = evaluate_with_sensitivity(&base, &plan, &seeds).unwrap();
    assert_eq!(seam.positions.len(), 194);
    let mut weights = vec![Vec3::zeros(); 194];
    for (i, p) in seam.positions.iter().enumerate() {
        let radial = Vec3::new(p.x, p.y, 0.0);
        if radial.norm() > 1.0 {
            weights[i] = radial.normalize() / 194.0;
            let expected = radial.normalize() * (1.0 - p.z / 97.0);
            assert!((seam.velocities[i] - expected).norm() < 1e-9);
        }
    }
    let pullback = vcad_kernel_diff::evaluate_with_pullback(&base, &plan, &weights).unwrap();
    let derivative = pullback.contract_checked(&seeds).unwrap();
    assert!((derivative - 96.0 / 194.0).abs() < 1e-10);
}
