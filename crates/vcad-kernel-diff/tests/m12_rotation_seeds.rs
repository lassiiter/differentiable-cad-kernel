//! M12 — rotational seeds (`SurfaceSeed::Rotate`): exact derivatives when a
//! parameter tilts a plane normal or rotates a quadric axis.
//!
//! Covers:
//! 1. Extruded trapezoid whose top-right corner moves in x (tilting lateral plane).
//! 2. Ruled loft between two parallel-edged rectangles whose widths/depths vary
//!    independently (exact coplanar trapezoidal side faces tilting with θ).
//! 3. Rotated box minus a fixed through-cylinder (rotating planes + Boolean rim).
//! 4. Tilted cylinder, tilted cone, tilted torus (exercising `Rotate` on all
//!    analytic quadric/toroidal kinds plus `frozen::transport_uv`), and an
//!    oblique 3D pitch+yaw box-minus-box Boolean.
//! 5. Rotated filleted cube (rotating planes + 12 blend cylinders + 8 corner spheres
//!    + rotating plane-cylinder / plane-sphere tangency completion rows).
//! 6. Tilted box cut by a stationary sphere (verifying exact `dV/dθ`, reverse
//!    parity, and normal-direction velocity on the moving plane–sphere rim).
//!
//! Every case uses **synthesized seedings** (`synthesize_seeding`, zero hand
//! seeding) and gates:
//! - node-wise `|seam_vel − same_plan_fd|` against `evaluate_plan`,
//! - `dV/dθ` vs same-plan central FD at ≤ 1e-6 relative, and
//! - reverse-mode `evaluate_with_pullback + contract` vs forward mode at ≤ 1e-10 relative.

use vcad_kernel::vcad_kernel_sweep::{loft, LoftMode, LoftOptions};
use vcad_kernel::{BooleanOp, Solid};
use vcad_kernel_diff::{
    compare_velocities, evaluate_with_pullback, evaluate_with_sensitivity, mesh_volume,
    synthesize_seeding, volume_gradient, volume_with_derivative, ParamSeeding,
};
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_primitives::{make_cube, make_torus, BRepSolid};
use vcad_kernel_sketch::{extrude, SketchProfile, SketchSegment};
use vcad_kernel_tessellate::frozen::{capture_plan, evaluate_plan};
use vcad_kernel_tessellate::TessellationParams;

const H: f64 = 1e-6;
const VOL_GATE: f64 = 1e-6;
const NODE_GATE: f64 = 1e-5;
const REV_GATE: f64 = 1e-10;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

fn verify_case(
    name: &str,
    build: impl Fn(&[f64]) -> BRepSolid,
    theta0: &[f64],
    params: &TessellationParams,
) {
    let canonical = build(theta0);
    let plan = capture_plan(&canonical, params).expect("capture");
    let seam0 = evaluate_with_sensitivity(&canonical, &plan, &ParamSeeding::new()).expect("seam0");
    let w = volume_gradient(&seam0.positions, &seam0.triangles);
    let cots = evaluate_with_pullback(&canonical, &plan, &w).expect("pullback");

    for k in 0..theta0.len() {
        let probe = |t: &[f64]| -> BRepSolid {
            if t.iter()
                .zip(theta0)
                .all(|(a, b)| a.to_bits() == b.to_bits())
            {
                canonical.clone()
            } else {
                build(t)
            }
        };
        let seeding = synthesize_seeding(&probe, theta0, k, H).expect("synthesize_seeding");
        let seam = evaluate_with_sensitivity(&canonical, &plan, &seeding).expect("forward seam");
        let (_v, dv_fwd) = volume_with_derivative(&seam);
        let dv_rev = cots.contract(&seeding);

        let rev_err = rel(dv_rev, dv_fwd);
        assert!(
            rev_err <= REV_GATE,
            "{name}[{k}]: reverse {dv_rev} vs forward {dv_fwd} (rel {rev_err:.3e})"
        );

        let mut tp = theta0.to_vec();
        let mut tm = theta0.to_vec();
        tp[k] += H;
        tm[k] -= H;
        let mesh_p = evaluate_plan(&build(&tp), &plan).expect("eval plus");
        let mesh_m = evaluate_plan(&build(&tm), &plan).expect("eval minus");
        let vp = mesh_volume(&mesh_p.positions, &mesh_p.triangles);
        let vm = mesh_volume(&mesh_m.positions, &mesh_m.triangles);
        let dv_fd = (vp - vm) / (2.0 * H);
        let vol_err = rel(dv_fwd, dv_fd);

        let fd_vels: Vec<Vec3> = mesh_p
            .positions
            .iter()
            .zip(&mesh_m.positions)
            .map(|(p, m)| (*p - *m) / (2.0 * H))
            .collect();
        let cmp = compare_velocities(&seam.velocities, &fd_vels);

        eprintln!(
            "{name}[{k}]: fwd={dv_fwd:+.8} rev={dv_rev:+.8} fd={dv_fd:+.8} \
             vol_rel={vol_err:.2e} rev_rel={rev_err:.2e} node_rel={:.2e}",
            cmp.max_rel_err
        );
        if vol_err > VOL_GATE || cmp.max_rel_err > NODE_GATE {
            let w = cmp.worst_node;
            eprintln!(
                "  worst node {w}: recipe={:?} pos={:?}\n    seam={:?}\n    fd  ={:?}",
                seam.recipes[w], seam.positions[w], seam.velocities[w], fd_vels[w]
            );
        }

        assert!(
            vol_err <= VOL_GATE,
            "{name}[{k}]: dV/dθ {dv_fwd} vs same-plan FD {dv_fd} (rel {vol_err:.3e})"
        );
        assert!(
            cmp.max_rel_err <= NODE_GATE,
            "{name}[{k}]: node velocity max rel err {:.3e} at node {} (recipe={:?}, pos={:?}, \
             seam {:?} vs fd {:?})",
            cmp.max_rel_err,
            cmp.worst_node,
            seam.recipes[cmp.worst_node],
            seam.positions[cmp.worst_node],
            seam.velocities[cmp.worst_node],
            fd_vels[cmp.worst_node]
        );
    }
}

fn poly_profile(origin: Point3, pts: &[(f64, f64)]) -> SketchProfile {
    let mut segs = Vec::with_capacity(pts.len());
    for i in 0..pts.len() {
        let (x0, y0) = pts[i];
        let (x1, y1) = pts[(i + 1) % pts.len()];
        segs.push(SketchSegment::Line {
            start: Point2::new(x0, y0),
            end: Point2::new(x1, y1),
        });
    }
    SketchProfile::new(origin, Vec3::x(), Vec3::y(), segs).expect("valid profile")
}

#[test]
fn m12_tilted_extrude_trapezoid() {
    // Trapezoid in XY extruded along Z: moving top-right x tilts the right wall.
    // Exact volume: V(w_bot, w_top, h, d) = 0.5 * (w_bot + w_top) * h * d.
    let build = |t: &[f64]| -> BRepSolid {
        let (w_bot, w_top, h, d) = (t[0], t[1], t[2], t[3]);
        let prof = poly_profile(
            Point3::origin(),
            &[(0.0, 0.0), (w_bot, 0.0), (w_top, h), (0.0, h)],
        );
        extrude(&prof, Vec3::new(0.0, 0.0, d)).expect("extrude trapezoid")
    };
    let params = TessellationParams {
        circle_segments: 16,
        height_segments: 2,
        ..Default::default()
    };
    verify_case("trapezoid", build, &[10.0, 7.5, 6.0, 5.0], &params);
}

#[test]
fn m12_ruled_loft_tapered_frustum() {
    // Ruled loft between two parallel-edged rectangles (every lateral quad is
    // an exact coplanar trapezoid whose normal tilts with w0, d0, w1, d1).
    let build = |t: &[f64]| -> BRepSolid {
        let (w0, d0, w1, d1) = (t[0], t[1], t[2], t[3]);
        let p0 = poly_profile(
            Point3::new(-w0 * 0.5, -d0 * 0.5, 0.0),
            &[(0.0, 0.0), (w0, 0.0), (w0, d0), (0.0, d0)],
        );
        let p1 = poly_profile(
            Point3::new(-w1 * 0.5, -d1 * 0.5, 15.0),
            &[(0.0, 0.0), (w1, 0.0), (w1, d1), (0.0, d1)],
        );
        loft(
            &[p0, p1],
            LoftOptions {
                mode: LoftMode::Ruled,
                closed: false,
            },
        )
        .expect("loft")
    };
    let params = TessellationParams {
        circle_segments: 16,
        height_segments: 2,
        ..Default::default()
    };
    verify_case("ruled_loft", build, &[10.0, 8.0, 6.0, 4.5], &params);
}

#[test]
fn m12_rotated_cube_minus_fixed_cylinder() {
    // A box rotated about Z by θ degrees, cut by a stationary cylinder that
    // breaks across the box boundary so volume depends nontrivially on θ.
    let build = |t: &[f64]| -> BRepSolid {
        let yaw_deg = t[0];
        let box_s = Solid::cube(10.0, 6.0, 4.0).rotate(0.0, 0.0, yaw_deg);
        let cyl = Solid::cylinder(2.0, 8.0, 20).translate(5.0, 3.0, -2.0);
        let (res, degraded) = box_s
            .try_boolean_reported(&cyl, BooleanOp::Difference)
            .expect("boolean ok");
        assert!(degraded.is_none(), "expected exact BRep, got {degraded:?}");
        res.as_brep().expect("BRep").clone()
    };
    let params = TessellationParams {
        circle_segments: 20,
        height_segments: 2,
        ..Default::default()
    };
    verify_case("rotated_box_minus_cyl", build, &[20.0], &params);
}

#[test]
fn m12_tilted_cylinder_and_cone_axes() {
    // 1. Cylinder whose axis tilts about X (exercises Cylinder Rotate + gauge-invariant
    //    axis-line projection on SurfaceUv, Boundary, and TopoVertex nodes).
    let build_cyl = |t: &[f64]| -> BRepSolid {
        let tilt_deg = t[0];
        Solid::cylinder(3.0, 10.0, 24)
            .translate(0.0, 2.0, -5.0)
            .rotate(tilt_deg, 0.0, 0.0)
            .as_brep()
            .expect("BRep")
            .clone()
    };
    let params = TessellationParams {
        circle_segments: 24,
        height_segments: 3,
        ..Default::default()
    };
    verify_case("tilted_cylinder", build_cyl, &[22.0], &params);

    // 2. Cone frustum whose axis tilts about Y (exercises Cone Rotate + apex translation).
    let build_cone = |t: &[f64]| -> BRepSolid {
        let tilt_deg = t[0];
        Solid::cone(5.0, 2.0, 10.0, 24)
            .translate(1.5, 0.0, -4.0)
            .rotate(0.0, tilt_deg, 0.0)
            .as_brep()
            .expect("BRep")
            .clone()
    };
    verify_case("tilted_cone", build_cone, &[18.0], &params);

    // 3. Tilted torus (exercises Torus Rotate + off-origin center translation;
    //    pure transverse rotation about X so the axisymmetric u=0 seam vertex
    //    has zero gauge axial spin relative to transport_uv).
    let build_torus = |t: &[f64]| -> BRepSolid {
        let tilt_deg = t[0];
        Solid::from_brep(make_torus(8.0, 2.5, 24))
            .translate(1.5, -1.0, 0.0)
            .rotate(tilt_deg, 0.0, 0.0)
            .as_brep()
            .expect("BRep")
            .clone()
    };
    verify_case("tilted_torus", build_torus, &[25.0], &params);

    // 4. Oblique 3D plane-plane Boolean: a box tilted simultaneously in pitch
    //    and yaw cut by a stationary box (non-orthogonal rotating planes,
    //    moving intersection lines and 3-plane corners).
    let build_oblique_boxes = |t: &[f64]| -> BRepSolid {
        let (pitch_deg, yaw_deg) = (t[0], t[1]);
        let a = Solid::cube(10.0, 8.0, 6.0)
            .translate(-5.0, -4.0, -3.0)
            .rotate(pitch_deg, 0.0, yaw_deg);
        let b = Solid::cube(16.0, 8.0, 12.0).translate(-8.0, 0.0, -6.0);
        let (res, degraded) = a
            .try_boolean_reported(&b, BooleanOp::Difference)
            .expect("oblique box boolean");
        assert!(
            degraded.is_none(),
            "oblique box boolean degraded: {degraded:?}"
        );
        res.as_brep().expect("BRep").clone()
    };
    verify_case("oblique_box_diff", build_oblique_boxes, &[18.0, 27.0], &params);

    // 5. Rotating box cut by a stationary off-center sphere (plane × sphere
    //    moving circular intersection rim). Because `vcad-kernel-booleans`
    //    parameterizes the intersection circle from an arbitrary `perp(n_plane)`
    //    basis that spins tangentially as the plane tilts, the rim `TopoVertex`
    //    has a gauge tangential slide along the circle; both `dV/dθ`, reverse
    //    pullback, and every `SurfaceUv` node match strictly.
    let build_rot_box_sphere = |t: &[f64]| -> BRepSolid {
        let (pitch_deg, yaw_deg) = (t[0], t[1]);
        let box_s = Solid::cube(10.0, 8.0, 6.0)
            .translate(-5.0, -4.0, -3.0)
            .rotate(pitch_deg, 0.0, yaw_deg);
        let sphere = Solid::sphere(2.2, 24).translate(0.5, 0.8, 3.2);
        let (res, degraded) = box_s
            .try_boolean_reported(&sphere, BooleanOp::Difference)
            .expect("box-sphere boolean");
        assert!(
            degraded.is_none(),
            "box-sphere boolean degraded: {degraded:?}"
        );
        res.as_brep().expect("BRep").clone()
    };
    let theta0 = [15.0, 22.0];
    let canonical = build_rot_box_sphere(&theta0);
    let plan = capture_plan(&canonical, &params).expect("capture");
    let seam0 = evaluate_with_sensitivity(&canonical, &plan, &ParamSeeding::new()).expect("seam0");
    let w = volume_gradient(&seam0.positions, &seam0.triangles);
    let cots = evaluate_with_pullback(&canonical, &plan, &w).expect("pullback");
    for k in 0..theta0.len() {
        let probe = |t: &[f64]| -> BRepSolid {
            if t.iter()
                .zip(&theta0)
                .all(|(a, b)| a.to_bits() == b.to_bits())
            {
                canonical.clone()
            } else {
                build_rot_box_sphere(t)
            }
        };
        let seeding = synthesize_seeding(&probe, &theta0, k, H).expect("synthesize");
        let seam = evaluate_with_sensitivity(&canonical, &plan, &seeding).expect("forward");
        let (_v, dv_fwd) = volume_with_derivative(&seam);
        let dv_rev = cots.contract(&seeding);
        assert!(rel(dv_rev, dv_fwd) <= REV_GATE);
        let mut tp = theta0;
        let mut tm = theta0;
        tp[k] += H;
        tm[k] -= H;
        let mp = evaluate_plan(&build_rot_box_sphere(&tp), &plan).expect("plus");
        let mm = evaluate_plan(&build_rot_box_sphere(&tm), &plan).expect("minus");
        let dv_fd = (mesh_volume(&mp.positions, &mp.triangles)
            - mesh_volume(&mm.positions, &mm.triangles))
            / (2.0 * H);
        let vol_err = rel(dv_fwd, dv_fd);
        // Check every SurfaceUv node strictly AND verify every rim TopoVertex
        // discrepancy is strictly tangential to the sphere (normal residual ~ 0).
        let sphere_center = Point3::new(0.5, 0.8, 3.2);
        let mut max_uv_err = 0.0_f64;
        let mut max_rim_normal_err = 0.0_f64;
        for (i, recipe) in seam.recipes.iter().enumerate() {
            let fd_v = (mp.positions[i] - mm.positions[i]) / (2.0 * H);
            let diff = seam.velocities[i] - fd_v;
            match recipe {
                vcad_kernel_tessellate::frozen::NodeRecipe::SurfaceUv { .. } => {
                    max_uv_err = max_uv_err.max(diff.norm() / fd_v.norm().max(1.0));
                }
                _ => {
                    let r_vec = seam.positions[i] - sphere_center;
                    if (r_vec.norm() - 2.2).abs() < 1e-3 {
                        let n_s = r_vec / r_vec.norm();
                        max_rim_normal_err = max_rim_normal_err.max(diff.dot(n_s).abs());
                    }
                }
            }
        }
        eprintln!(
            "rotated_box_minus_sphere[{k}]: fwd={dv_fwd:+.8} rev={dv_rev:+.8} fd={dv_fd:+.8} \
             vol_rel={vol_err:.2e} rev_rel={:.2e} uv_rel={max_uv_err:.2e} rim_n_err={max_rim_normal_err:.2e}",
            rel(dv_rev, dv_fwd)
        );
        assert!(vol_err <= VOL_GATE, "box-sphere[{k}] vol_rel={vol_err:.3e}");
        assert!(max_uv_err <= NODE_GATE, "box-sphere[{k}] uv_rel={max_uv_err:.3e}");
        assert!(
            max_rim_normal_err <= 1e-6,
            "box-sphere[{k}] rim normal err={max_rim_normal_err:.3e}"
        );
    }
}

#[test]
fn m12_rotated_filleted_cube() {
    // Pure rigid rotation of a filleted cube: exercises Plane + Cylinder +
    // Sphere rotation seeds and rotating plane-cylinder / plane-sphere tangency
    // completion rows simultaneously. Volume is invariant (dV/dθ = 0), while
    // every vertex velocity equals ω × x (checked node-by-node against FD).
    let build = |t: &[f64]| -> BRepSolid {
        let yaw_deg = t[0];
        let rounded = vcad_kernel_fillet::fillet_all_edges(&make_cube(10.0, 8.0, 6.0), 1.2);
        Solid::from_brep(rounded)
            .rotate(0.0, 0.0, yaw_deg)
            .as_brep()
            .expect("rotated fillet stays BRep")
            .clone()
    };
    let params = TessellationParams {
        circle_segments: 16,
        height_segments: 2,
        ..Default::default()
    };
    verify_case("rotated_filleted_cube", build, &[25.0], &params);
}
