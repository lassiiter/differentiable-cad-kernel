//! Moving top face and moving corners on two independently defined solids.
use vcad_kernel::vcad_kernel_sweep::{loft, LoftMode, LoftOptions};
use vcad_kernel::Solid;
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_second_derivative, volume_gradient,
    volume_with_second_derivative, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_geom::{BilinearSurface, Plane};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_nurbs::BSplineSurface;
use vcad_kernel_primitives::{make_cube, BRepSolid};
use vcad_kernel_sketch::SketchProfile;
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

fn build(dome: bool, t: f64) -> BRepSolid {
    let h = 8. + 0.8 * t - 0.15 * t * t;
    if dome {
        let mut body = make_cube(12., 10., h);
        let mut cp = Vec::new();
        for j in 0..4 {
            for i in 0..4 {
                let dz = match (i, j) {
                    (1 | 2, 1) => 3.2 + 0.7 * t + 0.2 * t * t,
                    (1 | 2, 2) => 2.1 - 0.4 * t + 0.3 * t * t,
                    _ => 0.,
                };
                cp.push(Point3::new(i as f64 * 4., j as f64 * 10. / 3., h + dz));
            }
        }
        let k = vec![0., 0., 0., 0., 1., 1., 1., 1.];
        body.geometry.surfaces[1] = Box::new(BSplineSurface::new(cp, 4, 4, k.clone(), k, 3, 3));
        body
    } else {
        let phi = 0.25 + 0.33 * t - 0.13 * t * t;
        let x = Vec3::new(phi.cos(), phi.sin(), 0.);
        let y = Vec3::new(-phi.sin(), phi.cos(), 0.);
        let base =
            SketchProfile::rectangle(Point3::new(-6., -5., 0.), Vec3::x(), Vec3::y(), 12., 10.);
        let top = SketchProfile::rectangle(Point3::new(0., 0., h) - x * 4. - y * 3., x, y, 8., 6.);
        loft(
            &[base, top],
            LoftOptions {
                mode: LoftMode::Ruled,
                closed: false,
            },
        )
        .unwrap()
    }
}

fn motion(b: &BRepSolid) -> SecondOrderSeeding {
    let mut result = SecondOrderSeeding::default();
    let dz = Vec3::z() * 0.8;
    let ddz = Vec3::z() * -0.3;
    for (i, s) in b.geometry.surfaces.iter().enumerate() {
        let any = s.as_any();
        if let Some(q) = any.downcast_ref::<BilinearSurface>() {
            for (corner, p) in [(2, q.p01), (3, q.p11)] {
                let r = p.coords();
                let spin = Vec3::z().cross(r);
                let v = dz + spin * 0.33;
                let a = ddz - spin * 0.26 + Vec3::z().cross(spin) * (0.33 * 0.33);
                result.velocity.seed(
                    i,
                    SurfaceSeed::BilinearCorner {
                        corner,
                        velocity: v,
                    },
                );
                result.acceleration.seed(
                    i,
                    SurfaceSeed::BilinearCorner {
                        corner,
                        velocity: a,
                    },
                );
            }
        } else if any.is::<BSplineSurface>() {
            result
                .velocity
                .seed(i, SurfaceSeed::Translate { velocity: dz });
            result
                .acceleration
                .seed(i, SurfaceSeed::Translate { velocity: ddz });
            for (index, v, a) in [
                (5, 0.7, 0.4),
                (6, 0.7, 0.4),
                (9, -0.4, 0.6),
                (10, -0.4, 0.6),
            ] {
                result.velocity.seed(
                    i,
                    SurfaceSeed::BSplineControlPoint {
                        index,
                        velocity: Vec3::z() * v,
                    },
                );
                result.acceleration.seed(
                    i,
                    SurfaceSeed::BSplineControlPoint {
                        index,
                        velocity: Vec3::z() * a,
                    },
                );
            }
        } else if let Some(p) = any.downcast_ref::<Plane>() {
            if p.origin.z > 7. && p.normal_dir.as_ref().z.abs() > 0.99 {
                result
                    .velocity
                    .seed(i, SurfaceSeed::Translate { velocity: dz });
                result
                    .acceleration
                    .seed(i, SurfaceSeed::Translate { velocity: ddz });
            }
        }
    }
    result
}

fn check(dome: bool) {
    let b = build(dome, 0.);
    let seed = motion(&b);
    let name = if dome { "dome" } else { "twist" };
    let dir = std::env::var_os("DCAD_PATCH_DIR");
    if let Some(folder) = &dir {
        let path = std::path::Path::new(folder).join(format!("{name}.step"));
        Solid::from_brep(b.clone())
            .to_step(path.to_str().unwrap())
            .unwrap();
    }
    for n in if dir.is_some() {
        vec![16, 32, 64, 128]
    } else {
        vec![16]
    } {
        let params = TessellationParams::from_segments(n);
        let plan = capture_plan(&b, &params).unwrap();
        let m = evaluate_with_second_derivative(&b, &plan, &seed).unwrap();
        let (v, dv, ddv) = volume_with_second_derivative(&m);
        let f = volume_gradient(&m.positions, &m.triangles);
        let reverse = evaluate_with_pullback(&b, &plan, &f)
            .unwrap()
            .contract_checked(&seed.velocity)
            .unwrap();
        let mut edges = std::collections::BTreeMap::new();
        for &[i, j, k] in &plan.triangles {
            for (a, b) in [(i, j), (j, k), (k, i)] {
                let e = edges.entry((a.min(b), a.max(b))).or_insert([0, 0]);
                e[usize::from(a > b)] += 1;
            }
        }
        let bad = edges.values().filter(|e| **e != [1, 1]).count();
        println!(
            "solid={name} n={n} nodes={} bad={bad} volume={:?} reverse={reverse}",
            m.positions.len(),
            [v, dv, ddv]
        );
        assert!((dv - reverse).abs() < 1e-8);
        for h in [0.001, 0.0005] {
            let [minus, plus] = [-h, h].map(|t| capture_plan(&build(dome, t), &params).unwrap());
            assert_eq!(minus.nodes.len(), m.positions.len());
            assert_eq!(plus.nodes.len(), m.positions.len());
            assert_eq!(minus.triangles, plan.triangles);
            assert_eq!(plus.triangles, plan.triangles);
            let mut peak = [0_f64; 2];
            for (i, x) in m.positions.iter().enumerate() {
                let l = minus.base_positions[i];
                let r = plus.base_positions[i];
                let ev = ((r - l) / (2. * h) - m.velocities[i]).norm();
                let ea = (((r - *x) + (l - *x)) / (h * h) - m.accelerations[i]).norm();
                assert!(ev.is_finite() && ea.is_finite());
                peak[0] = peak[0].max(ev);
                peak[1] = peak[1].max(ea);
            }
            println!("fresh={name} n={n} h={h} error={peak:?}");
            assert!(peak[0] < 1e-6 && peak[1] < 1e-6);
        }
        assert_eq!(bad, 0);
    }
}
#[test]
fn twisted_loft() {
    check(false);
}
#[test]
fn spline_dome() {
    check(true);
}
