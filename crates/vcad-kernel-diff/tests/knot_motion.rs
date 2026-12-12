//! Simultaneous changes in both knot vectors and the interior control net.
use vcad_kernel_diff::{
    evaluate_corner_normals_at, evaluate_corner_normals_with_sensitivity,
    evaluate_with_normals_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    lift_surface, lift_surface_second, prepare_synthesis, synthesize_from_builds,
    SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_nurbs::BSplineSurface;
use vcad_kernel_primitives::{make_cube, BRepSolid};
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};

fn build(t: f64) -> BRepSolid {
    let mut b = make_cube(12., 10., 8.);
    let mut net = vec![];
    for j in 0..5 {
        for i in 0..5 {
            let z = if i == 0 || j == 0 || i == 4 || j == 4 {
                0.
            } else {
                (i + j) as f64 * 0.4
            };
            let dz = if i == 2 && j == 1 {
                0.7 * t - 0.2 * t * t
            } else {
                0.
            };
            net.push(Point3::new(i as f64 * 3., j as f64 * 2.5, 8. + z + dz));
        }
    }
    let k = |q| vec![0., 0., 0., 0., q, 1., 1., 1., 1.];
    b.geometry.surfaces[1] = Box::new(BSplineSurface::new(
        net,
        5,
        5,
        k(0.41 + 0.2 * t + 0.04 * t * t),
        k(0.62 - 0.16 * t + 0.06 * t * t),
        3,
        3,
    ));
    b
}

fn seed() -> SecondOrderSeeding {
    let b = build(0.);
    let p = prepare_synthesis(&b).unwrap();
    let h = 1e-5;
    let mut seed = SecondOrderSeeding::default();
    seed.velocity = synthesize_from_builds(&p, &build(h), &build(-h), h).unwrap();
    for (along_u, rate) in [(true, 0.08), (false, 0.12)] {
        seed.acceleration.seed(
            1,
            SurfaceSeed::BSplineKnot {
                along_u,
                index: 4,
                rate,
            },
        );
    }
    seed.acceleration.seed(
        1,
        SurfaceSeed::BSplineControlPoint {
            index: 7,
            velocity: Vec3::z() * -0.4,
        },
    );
    seed
}

#[test]
fn moving_patch_jets() {
    let s = seed();
    let b = build(0.);
    let patch = b.geometry.surfaces[1].as_ref();
    let f = lift_surface_second(patch, s.velocity.get(1), s.acceleration.get(1)).unwrap();
    for (u, v) in [
        (0., 0.),
        (0.21, 0.3),
        (0.52, 0.4),
        (0.23, 0.82),
        (0.8, 0.71),
        (1., 1.),
    ] {
        let uv = Point2::new(u, v);
        let (p, d, a) = f.evaluate_with_acceleration(uv);
        println!(
            "uv={:?} p={:?} d={:?} a={:?}",
            [u, v],
            [p.x, p.y, p.z],
            [d.x, d.y, d.z],
            [a.x, a.y, a.z]
        );
        for h in [0.0005, 0.00025] {
            let [l, r] = [-h, h].map(|t| build(t).geometry.surfaces[1].evaluate(uv));
            assert!(((r - l) / (2. * h) - d).norm() < 1e-6);
            assert!((((r - p) + (l - p)) / (h * h) - a).norm() < 1e-6);
        }
    }
    for index in [0, 1, 5, 100] {
        let bad = [SurfaceSeed::BSplineKnot {
            along_u: true,
            index,
            rate: 1.,
        }];
        assert!(lift_surface(patch, &bad).is_err());
        assert!(lift_surface_second(patch, &[], &bad).is_err());
    }
}

#[test]
fn moving_patch_adjoint() {
    let b = build(0.);
    let plan = capture_plan(&b, &TessellationParams::from_segments(16)).unwrap();
    let s = seed();
    let m = evaluate_with_sensitivity(&b, &plan, &s.velocity).unwrap();
    let a = evaluate_with_second_derivative(&b, &plan, &s).unwrap();
    let (_, dn) = evaluate_corner_normals_with_sensitivity(&b, &plan, &m, &s.velocity).unwrap();
    let weights = |n: usize| {
        (0..n)
            .map(|i| {
                let x = i as f64;
                Vec3::new(x.cos(), (1.7 * x).sin(), (0.2 * x).cos())
            })
            .collect::<Vec<_>>()
    };
    let px = weights(m.positions.len());
    let pn = weights(dn.len());
    let dot = |x: &[Vec3], w: &[Vec3]| x.iter().zip(w).map(|(q, r)| q.dot(*r)).sum::<f64>();
    let fw = dot(&m.velocities, &px) + dot(&dn, &pn);
    let pb = evaluate_with_normals_pullback(&b, &plan, &px, &pn).unwrap();
    let rev = pb.contract_checked(&s.velocity).unwrap();
    println!("nodes={} forward={fw} reverse={rev}", px.len());
    assert!(fw.abs() > 1e-4 && (fw - rev).abs() < 1e-8);
    for h in [0.0005, 0.00025] {
        let [(l, nl), (r, nr)] = [-h, h].map(|t| {
            let part = build(t);
            let p = evaluate_plan(&part, &plan).unwrap().positions;
            let normals = evaluate_corner_normals_at(&part, &plan, &p).unwrap();
            (p, normals)
        });
        let mut err = [0_f64; 3];
        for (i, &x) in m.positions.iter().enumerate() {
            err[0] = err[0].max(((r[i] - l[i]) / (2. * h) - m.velocities[i]).norm());
            err[1] = err[1].max((((r[i] - x) + (l[i] - x)) / (h * h) - a.accelerations[i]).norm());
        }
        for (i, &n) in dn.iter().enumerate() {
            err[2] = err[2].max(((nr[i] - nl[i]) / (2. * h) - n).norm());
        }
        println!("h={h} peak={err:?}");
        assert!(err.iter().all(|&x| x < 1e-5));
    }
}

fn part(knot: f64, lift: f64) -> BRepSolid {
    let mut b = make_cube(12., 10., 8.);
    let mut net = vec![];
    for j in 0..3 {
        for (i, x) in [0., 3., 9., 12.].into_iter().enumerate() {
            let extra = match (i, j) {
                (1, 1) => lift,
                (2, 1) => 0.4,
                _ => 0.,
            };
            net.push(Point3::new(x, j as f64 * 5., 8. + extra));
        }
    }
    let u = vec![0., 0., 0., knot, 1., 1., 1.];
    let v = vec![0., 0., 0., 1., 1., 1.];
    b.geometry.surfaces[1] = Box::new(BSplineSurface::new(net, 4, 3, u, v, 2, 2));
    b
}

#[test]
fn quadratic_break_is_not_a_normal_rate() {
    use vcad_kernel_diff::ParamSeeding;
    let b = part(0.5, 2.);
    let h = 1e-5;
    let p = prepare_synthesis(&b).unwrap();
    let seed = synthesize_from_builds(&p, &part(0.5 + h, 2.), &part(0.5 - h, 2.), h).unwrap();
    let patch = b.geometry.surfaces[1].as_ref();
    assert!(lift_surface_second(patch, seed.get(1), &[]).is_err());
    let mut plan = capture_plan(&b, &TessellationParams::from_segments(16)).unwrap();
    // Include a material corner precisely at the moving knot so the
    // guard is exercised independently of adaptive sampling choices.
    use vcad_kernel_tessellate::frozen::NodeRecipe;
    let face = plan
        .nodes
        .iter()
        .find_map(|n| match *n {
            NodeRecipe::SurfaceUv { face, .. } => Some(face),
            _ => None,
        })
        .unwrap();
    let uv = Point2::new(0.5, 0.42);
    let node = plan.nodes.len() as u32;
    plan.nodes.push(NodeRecipe::SurfaceUv {
        face,
        u: uv.x,
        v: uv.y,
    });
    plan.base_positions.push(patch.evaluate(uv));
    plan.patch_uv.resize(plan.corners.len(), None);
    plan.patch_uv.push(Some(uv));
    plan.corners.push((node, face));
    let seam = evaluate_with_sensitivity(&b, &plan, &seed).unwrap();
    assert!(
        evaluate_corner_normals_with_sensitivity(&b, &plan, &seam, &seed)
            .unwrap_err()
            .to_string()
            .contains("quadratic knot")
    );
    let z = Vec3::zeros();
    let mut gn = vec![z; plan.corners.len()];
    *gn.last_mut().unwrap() = Vec3::x();
    let pb = evaluate_with_normals_pullback(&b, &plan, &vec![z; plan.nodes.len()], &gn).unwrap();
    assert!(pb
        .contract_checked(&seed)
        .unwrap_err()
        .to_string()
        .contains("quadratic knot"));
    let mut cp = ParamSeeding::new();
    cp.seed(
        1,
        SurfaceSeed::BSplineControlPoint {
            index: 5,
            velocity: Vec3::z(),
        },
    );
    assert!(pb.contract_checked(&cp).unwrap().is_finite());
    let mut bad = ParamSeeding::new();
    bad.seed(
        1,
        SurfaceSeed::BSplineKnot {
            along_u: true,
            index: 0,
            rate: 1.,
        },
    );
    assert!(pb.contract_checked(&bad).is_err());
}
