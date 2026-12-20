//! Rational patches with simultaneous weight, knot, and pole edits.
use solidgrad::Solid;
use solidgrad_diff::{
    evaluate_corner_normals_at, evaluate_corner_normals_with_sensitivity,
    evaluate_with_normals_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    lift_surface, lift_surface_second, prepare_synthesis, synthesize_from_builds,
    volume_with_second_derivative, ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use solidgrad_math::{Point2, Point3, Vec3};
use solidgrad_nurbs::{NurbsSurface, WeightedPoint};
use solidgrad_primitives::{make_cube, BRepSolid};
use solidgrad_tessellate::{frozen::capture_plan, TessellationParams};

fn build(multi: bool, t: f64, scale: f64) -> BRepSolid {
    scaled_build(multi, t, scale, 1., 1.)
}

fn scaled_build(multi: bool, t: f64, scale: f64, a: f64, v_span: f64) -> BRepSolid {
    let mut b = make_cube(12., 10., 8.);
    let n = if multi { 5 } else { 4 };
    let mut net = vec![];
    for j in 0..n {
        for i in 0..n {
            let edge = i == 0 || j == 0 || i == n - 1 || j == n - 1;
            let z = if edge { 0. } else { 0.4 * (i + j) as f64 };
            let dz = if (i, j) == (2, 1) {
                0.7 * t - 0.2 * t * t
            } else {
                0.
            };
            let w = match (i, j) {
                (1, 1) => 1.7 + 0.6 * t - 0.1 * t * t,
                (1, 2) => 0.6 - 0.4 * t + 0.23 * t * t,
                (2, 1) => 1.3 + 0.2 * t + 0.15 * t * t,
                _ => 1.,
            };
            net.push(WeightedPoint::new(
                Point3::new(
                    i as f64 * 12. / (n - 1) as f64,
                    j as f64 * 10. / (n - 1) as f64,
                    8. + z + dz,
                ),
                w * scale,
            ));
        }
    }
    let k = |x| {
        if multi {
            vec![0., 0., 0., 0., x, 1., 1., 1., 1.]
        } else {
            vec![0., 0., 0., 0., 1., 1., 1., 1.]
        }
    };
    b.geometry.surfaces[1] = Box::new(NurbsSurface::new(
        net,
        n,
        n,
        k(0.41 + 0.2 * t + 0.04 * t * t)
            .into_iter()
            .map(|u| u * a)
            .collect(),
        k(0.62 - 0.16 * t + 0.06 * t * t)
            .into_iter()
            .map(|v| v * v_span)
            .collect(),
        3,
        3,
    ));
    b
}

fn motion(multi: bool, scale: f64) -> SecondOrderSeeding {
    let f = |t| build(multi, t, scale);
    let prep = prepare_synthesis(&f(0.)).unwrap();
    let h = 1e-5;
    let mut s = SecondOrderSeeding::default();
    s.velocity = synthesize_from_builds(&prep, &f(h), &f(-h), h).unwrap();
    let n = if multi { 5 } else { 4 };
    if multi {
        for (along_u, rate) in [(true, 0.08), (false, 0.12)] {
            s.acceleration.seed(
                1,
                SurfaceSeed::BSplineKnot {
                    along_u,
                    index: 4,
                    rate,
                },
            );
        }
    }
    for (index, rate) in [(n + 1, -0.2), (2 * n + 1, 0.46), (n + 2, 0.3)] {
        s.acceleration.seed(
            1,
            SurfaceSeed::NurbsWeight {
                index,
                rate: rate * scale,
            },
        );
    }
    s.acceleration.seed(
        1,
        SurfaceSeed::BSplineControlPoint {
            index: n + 2,
            velocity: Vec3::z() * -0.4,
        },
    );
    s
}

#[test]
fn rational_jets() {
    for multi in [false, true] {
        for scale in [1., 1e-40, 1e40] {
            let s = motion(multi, scale);
            let b = build(multi, 0., scale);
            let patch = b.geometry.surfaces[1].as_ref();
            let f = lift_surface_second(patch, s.velocity.get(1), s.acceleration.get(1)).unwrap();
            for (u, v) in [
                (0., 0.),
                (0.22, 0.31),
                (0.56, 0.48),
                (0.24, 0.87),
                (0.83, 0.71),
                (0., 0.5),
                (1., 1.),
            ] {
                let uv = Point2::new(u, v);
                let (p, d, a) = f.evaluate_with_acceleration(uv);
                println!(
                    "multi={multi} scale={scale} uv={:?} p={:?} d={:?} a={:?}",
                    [u, v],
                    [p.x, p.y, p.z],
                    [d.x, d.y, d.z],
                    [a.x, a.y, a.z]
                );
                for h in [0.0005, 0.00025] {
                    let [l, r] =
                        [-h, h].map(|t| build(multi, t, scale).geometry.surfaces[1].evaluate(uv));
                    assert!(((r - l) / (2. * h) - d).norm() < 1e-6);
                    assert!((((r - p) + (l - p)) / (h * h) - a).norm() < 1e-6);
                }
            }
        }
    }
}

#[test]
fn invalid_weight_seeds() {
    let b = build(false, 0., 1.);
    let p = b.geometry.surfaces[1].as_ref();
    for (index, rate) in [(0, f64::NAN), (16, 1.)] {
        let bad = [SurfaceSeed::NurbsWeight { index, rate }];
        assert!(lift_surface(p, &bad).is_err());
        assert!(lift_surface_second(p, &[], &bad).is_err());
    }
    for scale in [0., -1., f64::INFINITY] {
        let q = build(false, 0., scale);
        assert!(prepare_synthesis(&q).is_err());
        assert!(lift_surface(q.geometry.surfaces[1].as_ref(), &[]).is_err());
    }
}

#[test]
fn rational_solid() {
    let dir = std::env::var_os("SOLIDGRAD_RATIONAL_DIR");
    for multi in [false, true] {
        let b = build(multi, 0., 1.);
        let s = motion(multi, 1.);
        if let Some(folder) = &dir {
            let path = std::path::Path::new(folder).join(format!("roof_{multi}.step"));
            Solid::from_brep(b.clone())
                .to_step(path.to_str().unwrap())
                .unwrap();
        }
        let params = TessellationParams::from_segments(16);
        let plan = capture_plan(&b, &params).unwrap();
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
        let pb = evaluate_with_normals_pullback(&b, &plan, &px, &pn).unwrap();
        let rev = pb.contract_checked(&s.velocity).unwrap();
        let fw = dot(&m.velocities, &px) + dot(&dn, &pn);
        let mut gauge = ParamSeeding::new();
        let surface = b.geometry.surfaces[1]
            .as_any()
            .downcast_ref::<NurbsSurface>()
            .unwrap();
        for (index, cp) in surface.control_points.iter().enumerate() {
            gauge.seed(
                1,
                SurfaceSeed::NurbsWeight {
                    index,
                    rate: cp.weight,
                },
            );
        }
        let null = pb.contract_checked(&gauge).unwrap();
        let mut bad = ParamSeeding::new();
        bad.seed(
            1,
            SurfaceSeed::NurbsWeight {
                index: 999,
                rate: 1.,
            },
        );
        assert!(pb.contract_checked(&bad).is_err());
        println!(
            "solid={multi} nodes={} forward={fw} reverse={rev} gauge={null}",
            px.len()
        );
        assert!(fw.abs() > 1e-4 && (fw - rev).abs() < 1e-8 && null.abs() < 1e-8);
        for h in [0.0005, 0.00025] {
            let [(l, nl), (r, nr)] = [-h, h].map(|t| {
                let part = build(multi, t, 1.);
                let other = capture_plan(&part, &params).unwrap();
                assert_eq!(other.triangles, plan.triangles);
                let p = other.base_positions;
                let normals = evaluate_corner_normals_at(&part, &plan, &p).unwrap();
                (p, normals)
            });
            let mut err = [0_f64; 3];
            for (i, &x) in m.positions.iter().enumerate() {
                let ev = ((r[i] - l[i]) / (2. * h) - m.velocities[i]).norm();
                let ea = (((r[i] - x) + (l[i] - x)) / (h * h) - a.accelerations[i]).norm();
                assert!(ev.is_finite() && ea.is_finite());
                err[0] = err[0].max(ev);
                err[1] = err[1].max(ea);
            }
            for (i, &n) in dn.iter().enumerate() {
                let en = ((nr[i] - nl[i]) / (2. * h) - n).norm();
                assert!(en.is_finite());
                err[2] = err[2].max(en);
            }
            println!("check={multi} h={h} peak={err:?}");
            assert!(err.iter().all(|&x| x < 1e-5));
        }
        for n in if dir.is_some() {
            vec![16, 32, 64, 128, 256, 512]
        } else {
            vec![16]
        } {
            let plan = capture_plan(&b, &TessellationParams::from_segments(n)).unwrap();
            let mut flipped = 0;
            let mut edges = std::collections::BTreeMap::new();
            for &[i, j, k] in &plan.triangles {
                let [a, b, c] = [i, j, k].map(|k| plan.base_positions[k as usize]);
                if a.z >= 8. - 1e-10
                    && b.z >= 8. - 1e-10
                    && c.z >= 8. - 1e-10
                    && (b - a).cross(c - a).z <= 0.
                {
                    flipped += 1;
                }
                for (x, y) in [(i, j), (j, k), (k, i)] {
                    edges.entry((x.min(y), x.max(y))).or_insert([0, 0])[usize::from(x > y)] += 1;
                }
            }
            let bad = edges.values().filter(|e| **e != [1, 1]).count();
            let m = evaluate_with_second_derivative(&b, &plan, &s).unwrap();
            let (v, d, a) = volume_with_second_derivative(&m);
            println!(
                "volume={multi} n={n} bad={bad} flipped={flipped} values={:?}",
                [v, d, a]
            );
            assert_eq!(bad, 0);
            assert_eq!(flipped, 0);
        }
    }
}

#[test]
fn only_ordered_straight_edges_use_the_natural_grid() {
    use solidgrad_geom::Surface;
    let b = build(true, 0., 1.);
    let s = b.geometry.surfaces[1]
        .as_any()
        .downcast_ref::<NurbsSurface>()
        .unwrap();
    let mut q = s.clone();
    q.control_points[2].weight = 0.7;
    assert!(q.has_linear_boundary());
    q.control_points[2].point.y += 0.01;
    assert!(!q.has_linear_boundary());
    let mut q = s.clone();
    q.control_points.swap(1, 2);
    assert!(!q.has_linear_boundary());
    let mut q = s.clone();
    q.control_points[0].weight = -1.;
    assert!(!q.has_linear_boundary());
}

#[test]
fn adaptive_roofs() {
    use solidgrad_tessellate::{tessellate_brep_with, tessellate_solid};
    let extended = std::env::var_os("SOLIDGRAD_ADAPTIVE_CHECK").is_some();
    let local = std::env::var_os("SOLIDGRAD_LOCAL_CHECK").is_some();
    for multi in [false, true] {
        let b = build(multi, 0., 1.);
        let s = motion(multi, 1.);
        let cases = if local {
            vec![(0.0001, 0.)]
        } else if extended {
            vec![
                (0.2, 0.),
                (0.05, 0.),
                (0.01, 0.),
                (0.002, 0.),
                (0., 0.35),
                (0., 0.15),
                (0.01, 0.12),
            ]
        } else {
            vec![(0.01, 0.)]
        };
        for (chord, angle) in cases {
            let params = TessellationParams::from_tolerances(
                (chord > 0.).then_some(chord),
                (angle > 0.).then_some(angle),
            );
            let plan = capture_plan(&b, &params).unwrap();
            for mesh in [
                tessellate_solid(&b, &params),
                tessellate_brep_with(&b, params),
            ] {
                assert!(mesh.boundary_edges().is_empty());
                assert!(mesh.non_manifold_edges().is_empty());
                assert_eq!(mesh.num_triangles(), plan.triangles.len());
                assert_eq!(mesh.num_vertices(), plan.nodes.len());
            }
            let mut edges = std::collections::BTreeMap::new();
            for &[i, j, k] in &plan.triangles {
                for (x, y) in [(i, j), (j, k), (k, i)] {
                    edges.entry((x.min(y), x.max(y))).or_insert([0, 0])[usize::from(x > y)] += 1;
                }
            }
            assert!(edges.values().all(|&e| e == [1, 1]));
            let m = evaluate_with_sensitivity(&b, &plan, &s.velocity).unwrap();
            let step = 0.0001;
            let [left, right] = [-step, step].map(|t| build(multi, t, 1.));
            let [l, r] = [&left, &right].map(|b| capture_plan(b, &params).unwrap());
            let same = l.triangles == plan.triangles && r.triangles == plan.triangles;
            let [lo, hi] = if local {
                use solidgrad_tessellate::frozen::evaluate_plan;
                assert!(plan.nodes.len() > 193 * 193 + 8 && plan.nodes.len() < 257 * 257 + 8);
                println!(
                    "fresh={multi} same={same} minus={} plus={}",
                    l.nodes.len(),
                    r.nodes.len()
                );
                use solidgrad_diff::mesh_volume;
                let frozen = [&left, &right].map(|b| evaluate_plan(b, &plan).unwrap().positions);
                let (v, d, a) = volume_with_second_derivative(
                    &evaluate_with_second_derivative(&b, &plan, &s).unwrap(),
                );
                let [lo, hi] = frozen.each_ref().map(|p| mesh_volume(p, &plan.triangles));
                let rate = (hi - lo) / (2. * step);
                assert!((rate - d).abs() < 1e-5);
                println!(
                    "flux={multi} values={:?} rate={rate} frozen={:?}",
                    [v, d, a],
                    [lo, hi]
                );
                let report =
                    |h: f64,
                     l: &solidgrad_tessellate::frozen::FrozenPlan,
                     r: &solidgrad_tessellate::frozen::FrozenPlan| {
                        let [x, y] = [l, r].map(|q| mesh_volume(&q.base_positions, &q.triangles));
                        let same = [l, r].iter().all(|q| q.triangles == plan.triangles);
                        println!(
                            "rebuilt={multi} step={h} nodes={:?} same={same} values={:?} fd={}",
                            [l.nodes.len(), r.nodes.len()],
                            [x, y],
                            (y - x) / (2. * h)
                        );
                    };
                report(step, &l, &r);
                for h in [1e-5, 1e-6] {
                    let [minus, plus] =
                        [-h, h].map(|t| capture_plan(&build(multi, t, 1.), &params).unwrap());
                    report(h, &minus, &plus);
                }
                frozen
            } else {
                assert!(same);
                [l.base_positions, r.base_positions]
            };
            let mut max = 0_f64;
            for (i, &d) in m.velocities.iter().enumerate() {
                let e = ((hi[i] - lo[i]) / (2. * step) - d).norm();
                assert!(e.is_finite() && e < 1e-6);
                max = max.max(e);
            }
            let uv: Vec<_> = plan
                .patch_uv
                .iter()
                .enumerate()
                .filter_map(|(i, q)| q.map(|p| (plan.corners[i].0 as usize, p)))
                .collect();
            assert!(uv.len() > 100);
            println!(
                "grid={multi} chord={chord} angle={angle} nodes={} tris={} max={max}",
                plan.nodes.len(),
                plan.triangles.len()
            );
            if extended || local {
                for i in 0..13 {
                    let (node, q) = uv[i * (uv.len() - 1) / 12];
                    let p = m.positions[node];
                    let v = m.velocities[node];
                    println!(
                        "probe={multi} chord={chord} angle={angle} uv={:?} point={:?} rate={:?}",
                        [q.x, q.y],
                        [p.x, p.y, p.z],
                        [v.x, v.y, v.z]
                    );
                }
            }
        }
    }
}

#[test]
fn parameter_units_preserve_bicubic_roof_motion() {
    let seeds = motion(false, 1.);
    let sample = |a: f64, b: f64, name: &str| {
        let solid = scaled_build(false, 0., 1., a, b);
        if let Some(folder) = std::env::var_os("SOLIDGRAD_RATIONAL_DIR") {
            for (suffix, t) in [("", 0.), ("_edited", 0.25)] {
                let path = std::path::Path::new(&folder).join(format!("roof_{name}{suffix}.step"));
                Solid::from_brep(scaled_build(false, t, 1., a, b))
                    .to_step(path.to_str().unwrap())
                    .unwrap();
            }
        }
        let plan = capture_plan(&solid, &TessellationParams::from_segments(16)).unwrap();
        let m = evaluate_with_sensitivity(&solid, &plan, &seeds.velocity).unwrap();
        let acc = evaluate_with_second_derivative(&solid, &plan, &seeds).unwrap();
        let (n, dn) =
            evaluate_corner_normals_with_sensitivity(&solid, &plan, &m, &seeds.velocity).unwrap();
        let w: Vec<_> = (0..dn.len())
            .map(|i| Vec3::new((i as f64).cos(), 0.5, -0.4))
            .collect();
        let fw: f64 = dn.iter().zip(&w).map(|(v, g)| v.dot(*g)).sum();
        let zero = vec![Vec3::zeros(); plan.nodes.len()];
        let pb = evaluate_with_normals_pullback(&solid, &plan, &zero, &w).unwrap();
        let rev = pb.contract_checked(&seeds.velocity).unwrap();
        assert!(
            fw.abs() > 1e-6 && (fw - rev).abs() < 1e-9,
            "{name} {fw} {rev}"
        );
        (plan.triangles, [m.velocities, acc.accelerations, n, dn])
    };
    let (faces, reference) = sample(1., 1., "unit");
    for (a, b, name) in [
        (1e9, 1e9, "wide"),
        (1e-40, 1e-40, "tiny"),
        (1e-40, 1e40, "mixed"),
    ] {
        let (triangles, fields) = sample(a, b, name);
        assert_eq!(faces, triangles);
        for (actual, expected) in fields.iter().zip(&reference) {
            assert_eq!(actual.len(), expected.len());
            for (x, y) in actual.iter().zip(expected) {
                assert!((*x - *y).norm() < 1e-9, "{name} {x:?} {y:?}");
            }
        }
    }
}

#[test]
fn projected_normals_transpose_weight_pole_and_knot_motion() {
    for multi in [false, true] {
        let b = build(multi, 0., 1.);
        let s = motion(multi, 1.).velocity;
        let mut plan = capture_plan(&b, &TessellationParams::from_segments(12)).unwrap();
        // Evaluate every corner by projection, keeping the position
        // recipes unchanged. The position and surface contributions
        // must cancel any spurious drift of the material coordinates.
        assert!(plan.patch_uv.iter().any(Option::is_some));
        plan.patch_uv.clear();
        let mesh = evaluate_with_sensitivity(&b, &plan, &s).unwrap();
        let (_, dn) = evaluate_corner_normals_with_sensitivity(&b, &plan, &mesh, &s).unwrap();
        let w: Vec<_> = (0..dn.len())
            .map(|i| Vec3::new((i as f64).sin(), 0.3, -0.7))
            .collect();
        let forward: f64 = dn.iter().zip(&w).map(|(v, g)| v.dot(*g)).sum();
        let zeros = vec![Vec3::zeros(); plan.nodes.len()];
        let pb = evaluate_with_normals_pullback(&b, &plan, &zeros, &w).unwrap();
        let reverse = pb.contract_checked(&s).unwrap();
        assert!(
            forward.abs() > 1e-5 && (forward - reverse).abs() < 1e-8,
            "multi={multi} {forward} {reverse}"
        );
    }
}

// From the adaptive roof study. Re-solve for the vertical line on every
// rebuild, since keeping (u, v) fixed follows a different point.
#[test]
fn rational_roof_height_at_fixed_xy() {
    for multi in [false, true] {
        let intersect = |body: &BRepSolid| {
            let surface = body.geometry.surfaces[1].as_ref();
            let mut uv = Point2::new(2. / 12., 2. / 10.);
            for _ in 0..24 {
                let p = surface.evaluate(uv);
                let (dx, dy) = (2. - p.x, 2. - p.y);
                if dx.abs().max(dy.abs()) < 1e-13 {
                    return p;
                }
                let (du, dv) = (surface.d_du(uv), surface.d_dv(uv));
                let det = du.x * dv.y - dv.x * du.y;
                assert!(det > 0.);
                uv.x += (dx * dv.y - dy * dv.x) / det;
                uv.y += (dy * du.x - dx * du.y) / det;
            }
            panic!("vertical intersection did not converge");
        };
        let body = build(multi, 0., 1.);
        let seeds = motion(multi, 1.);
        let row = solidgrad_diff::constraint_row(
            body.geometry.surfaces[1].as_ref(),
            seeds.velocity.get(1),
            &intersect(&body),
        )
        .unwrap();
        let rate = row.rhs / row.gradient.z;
        let height = |t| intersect(&build(multi, t, 1.)).z;
        let h = 1e-5;
        let fd = (height(h) - height(-h)) / (2. * h);
        assert!((rate - fd).abs() < 1e-7, "multi={multi}: {rate} vs {fd}");
    }
}
