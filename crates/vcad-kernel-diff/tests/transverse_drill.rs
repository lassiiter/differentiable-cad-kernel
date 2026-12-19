//! The drill's angular grid follows the stock axis. The extra seam
//! follows the tool frame. Neither coincides with a minimum-norm slide.

use vcad_kernel::Solid;
use vcad_kernel_diff::{
    evaluate_with_second_derivative, ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

fn cut(offset: f64, spin: f64) -> Solid {
    let tool = Solid::cylinder(1.5, 14., 48)
        .rotate(0., 90., spin)
        .translate(-7., offset, 8.);
    Solid::cylinder(5., 16., 48).difference(&tool)
}

#[test]
fn radius_keeps_both_branches_at_their_material_angles() {
    // The base grid has 88 stations per branch. Spinning adds one
    // seam sample. Local refinement adds 16 and 40 stations at the
    // two smallest clearances. Check derivatives at every station.
    for (y, spin, count) in [
        (0., 0., 176),
        (-3.4, 19., 178),
        (3.49, 0., 208),
        (3.4999, 0., 256),
    ] {
        let body = cut(y, spin);
        let b = body.as_brep().unwrap();
        let [_, drill] = b.topology.transverse_drill.expect("verified crossing");
        let mut vel = ParamSeeding::new();
        vel.seed(drill, SurfaceSeed::CylinderRadius { rate: 1. });
        let plan = capture_plan(b, &TessellationParams::from_segments(48)).unwrap();
        let mesh =
            evaluate_with_second_derivative(b, &plan, &SecondOrderSeeding::linear(vel)).unwrap();
        let mut hits = [0, 0];
        for (i, p) in mesh.positions.iter().enumerate() {
            if ((p.y - y).hypot(p.z - 8.) - 1.5).abs() > 1e-9 || (p.x.hypot(p.y) - 5.).abs() > 1e-9
            {
                continue;
            }
            hits[usize::from(p.x > 0.)] += 1;
            let (dy, dz) = ((p.y - y) / 1.5, (p.z - 8.) / 1.5);
            let dx = -p.y * dy / p.x;
            let ddx = -(dx * dx + dy * dy) / p.x;
            let (v, a) = (mesh.velocities[i], mesh.accelerations[i]);
            assert!((v.x - dx).abs() + (v.y - dy).abs() + (v.z - dz).abs() < 1e-9);
            assert!((a.x - ddx).abs() + a.y.abs() + a.z.abs() < 1e-7);
        }
        assert_eq!(hits, [count / 2; 2]);
    }
}

#[test]
fn provenance_is_local_to_the_sewn_cut() {
    assert!(cut(7., 0.)
        .as_brep()
        .unwrap()
        .topology
        .transverse_drill
        .is_none());
    let body = cut(0.35, 19.);
    let mut t = body.as_brep().unwrap().topology.clone();
    assert!(t.transverse_drill.is_some());
    let id = t.vertices.keys().next().unwrap();
    t.add_half_edge(id);
    assert!(t.transverse_drill.is_none());
}

#[test]
fn replay_checks_the_station_even_when_the_signature_matches() {
    use vcad_kernel_tessellate::frozen::{evaluate_plan, topology_signature, FrozenError};
    let body = cut(3.4999, 0.);
    let b = body.as_brep().unwrap();
    let plan = capture_plan(b, &TessellationParams::from_segments(48)).unwrap();
    evaluate_plan(b, &plan).unwrap();

    // An identical cylinder with a different meridian has the same
    // topology and support, but the seam recipe is no longer valid.
    let mut other = b.clone();
    let [_, drill] = b.topology.transverse_drill.unwrap();
    let mut tool = b.geometry.surfaces[drill]
        .as_any()
        .downcast_ref::<vcad_kernel_geom::CylinderSurface>()
        .unwrap()
        .clone();
    tool.ref_dir = vcad_kernel_math::Dir3::new_normalize(-*tool.ref_dir.as_ref());
    other.geometry.surfaces[drill] = Box::new(tool);
    assert_eq!(topology_signature(&other), plan.signature);
    assert!(matches!(
        evaluate_plan(&other, &plan),
        Err(FrozenError::UnsupportedFace { .. })
    ));
}

#[test]
fn stock_midpoints_follow_both_ends_to_second_order() {
    let body = cut(3.4999, 0.);
    let b = body.as_brep().unwrap();
    let [_, drill] = b.topology.transverse_drill.unwrap();
    let mut vel = ParamSeeding::new();
    vel.seed(drill, SurfaceSeed::CylinderRadius { rate: 1. });
    let plan = capture_plan(b, &TessellationParams::from_segments(48)).unwrap();
    let mesh = evaluate_with_second_derivative(b, &plan, &SecondOrderSeeding::linear(vel)).unwrap();
    // On a fixed stock cylinder, angular speed and acceleration
    // are the planar cross products with velocity and acceleration
    // divided by the same squared radius at every node.
    let motion = |i: usize| {
        let p = mesh.positions[i];
        let v = mesh.velocities[i];
        let a = mesh.accelerations[i];
        [p.x * v.y - p.y * v.x, v.z, p.x * a.y - p.y * a.x, a.z]
    };
    let mut count = 0;
    for s in plan.rim_samples() {
        let s = s.unwrap();
        if !s.helical {
            continue;
        }
        count += 1;
        let [l, r] = s.ends.map(motion);
        let p = mesh.positions[s.node];
        let v = mesh.velocities[s.node];
        let a = mesh.accelerations[s.node];
        assert!((p.x.hypot(p.y) - 5.).abs() < 1e-10);
        assert!((p.x * v.x + p.y * v.y).abs() < 1e-9);
        assert!((p.x * a.x + p.y * a.y + v.x * v.x + v.y * v.y).abs() < 1e-7);
        for (j, value) in motion(s.node).into_iter().enumerate() {
            assert!((value - 0.5 * (l[j] + r[j])).abs() < 1e-7);
        }
    }
    assert!(count > 0);
}

#[test]
fn inclined_meridian_follows_yaw_and_tilt_at_both_orders() {
    use vcad_kernel_geom::CylinderSurface;
    use vcad_kernel_math::{Point3, Vec3};

    for angle in [-30.0_f64, 0., 30.] {
        let tool = Solid::cylinder(1.5, 20., 48)
            .translate(0., 0., -10.)
            .rotate(0., 90. - angle, 0.)
            .translate(0., 0.35, 8.);
        let body = Solid::cylinder(5., 16., 48).difference(&tool);
        let b = body.as_brep().unwrap();
        let [_, drill] = b.topology.transverse_drill.unwrap();
        let c = b.geometry.surfaces[drill]
            .as_any()
            .downcast_ref::<CylinderSurface>()
            .unwrap();
        // Rotate about -Y through the midplane, then about the stock
        // axis Z. Angles advance together at one radian per unit.
        let delta = c.center - Point3::new(0., 0., 8.);
        let w = Vec3::z() - Vec3::y();
        let alpha = Vec3::x();
        let mut motion = SecondOrderSeeding::linear(ParamSeeding::new());
        for (seed, angular_velocity, velocity) in [
            (&mut motion.velocity, w, w.cross(delta)),
            (
                &mut motion.acceleration,
                alpha,
                alpha.cross(delta) + w.cross(w.cross(delta)),
            ),
        ] {
            seed.seed(drill, SurfaceSeed::Rotate { angular_velocity });
            seed.seed(drill, SurfaceSeed::Translate { velocity });
        }
        let plan = capture_plan(b, &TessellationParams::from_segments(48)).unwrap();
        let mesh = evaluate_with_second_derivative(b, &plan, &motion).unwrap();
        let (s, c) = angle.to_radians().sin_cos();
        let mut hits = [0, 0];
        for (i, p) in mesh.positions.iter().enumerate() {
            let z = p.z - 8.;
            if ((p.y - 0.35).hypot(z * c - p.x * s) - 1.5).abs() > 1e-9 {
                continue;
            }
            hits[usize::from(p.x > 0.)] += 1;
            let dz = p.x + z * s / c;
            let ddz = dz * s / c + z / (c * c);
            let v = Vec3::new(-p.y, p.x, dz);
            let a = Vec3::new(-p.x, -p.y, ddz);
            assert!((mesh.velocities[i] - v).norm() < 1e-9);
            assert!((mesh.accelerations[i] - a).norm() < 1e-8);
        }
        assert_eq!(hits, [88, 88]);
    }
}
