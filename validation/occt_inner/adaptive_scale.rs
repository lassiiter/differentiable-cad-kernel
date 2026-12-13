//! Dilation at unit scale with fresh captures on both sides.
use vcad_kernel::vcad_kernel_geom::{
    ConeSurface, CylinderSurface, Plane, SphereSurface, TorusSurface,
};
use vcad_kernel::vcad_kernel_math::Point3;
use vcad_kernel::vcad_kernel_primitives::*;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel_diff::{
    evaluate_with_second_derivative, volume_with_second_derivative, SecondOrderSeeding, SurfaceSeed,
};

fn make(name: &str, k: f64) -> BRepSolid {
    match name {
        "sphere" => make_sphere(20. * k, 64),
        "torus" => make_torus(20. * k, 5. * k, 64),
        "cylinder" => make_cylinder(20. * k, 30. * k, 64),
        "cone" => make_cone(20. * k, 7. * k, 30. * k, 64),
        "reverse" => make_cone(7. * k, 20. * k, 30. * k, 64),
        "point" => make_cone(20. * k, 0., 30. * k, 64),
        _ => unreachable!(),
    }
}

fn main() {
    for name in ["cylinder", "cone", "reverse", "point", "sphere", "torus"] {
        let s = make(name, 1.);
        let mut seed = SecondOrderSeeding::default();
        for (i, f) in s.geometry.surfaces.iter().enumerate() {
            let x = f.as_any();
            let q = &mut seed.velocity;
            if let Some(p) = x.downcast_ref::<Plane>() {
                q.seed(
                    i,
                    SurfaceSeed::Translate {
                        velocity: p.origin - Point3::origin(),
                    },
                );
            } else if let Some(c) = x.downcast_ref::<ConeSurface>() {
                q.seed(
                    i,
                    SurfaceSeed::Translate {
                        velocity: c.apex - Point3::origin(),
                    },
                );
            } else if let Some(c) = x.downcast_ref::<CylinderSurface>() {
                q.seed(i, SurfaceSeed::CylinderRadius { rate: c.radius });
            } else if let Some(c) = x.downcast_ref::<SphereSurface>() {
                q.seed(i, SurfaceSeed::SphereRadius { rate: c.radius });
            } else if let Some(t) = x.downcast_ref::<TorusSurface>() {
                q.seed(
                    i,
                    SurfaceSeed::TorusMajorRadius {
                        rate: t.major_radius,
                    },
                );
                q.seed(
                    i,
                    SurfaceSeed::TorusMinorRadius {
                        rate: t.minor_radius,
                    },
                );
            }
        }
        for (policy, chord, angle) in [
            ("chord", Some(0.01), None),
            ("angle", None, Some(0.05)),
            ("both", Some(0.002), Some(0.03)),
        ] {
            let p = TessellationParams::from_tolerances(chord, angle);
            let plan = capture_plan(&s, &p).unwrap();
            let m = evaluate_with_second_derivative(&s, &plan, &seed).unwrap();
            let (v, d, dd) = volume_with_second_derivative(&m);
            let velocity = m
                .positions
                .iter()
                .zip(&m.velocities)
                .map(|(pt, v)| (pt - Point3::origin() - v).norm())
                .fold(0., f64::max);
            let accel = m.accelerations.iter().map(|a| a.norm()).fold(0., f64::max);
            for h in [0.0005, 0.00025] {
                let rebuild = |k| {
                    let b = make(name, k);
                    let q = capture_plan(&b, &p).unwrap();
                    let mesh = evaluate_plan(&b, &q).unwrap();
                    assert_eq!(mesh.open_edge_count(), 0);
                    (mesh.volume(), mesh.positions.len())
                };
                let (l, nl) = rebuild(1. - h);
                let (r, nr) = rebuild(1. + h);
                println!(
                    "{name} {policy} {h} {nl} {} {nr} {l} {v} {r} {d} {dd} {velocity} {accel}",
                    m.positions.len()
                );
            }
        }
    }
}
