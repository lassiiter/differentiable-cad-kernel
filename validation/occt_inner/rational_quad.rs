//! Integrate the exact lifted roof on each base span. Read quadrature
//! abscissas and weights on [-1, 1] from the validation harness.
use std::io::Read;
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_diff::{lift_surface_second, DualSurface2, SurfaceSeed};
use vcad_kernel_nurbs::{NurbsSurface, WeightedPoint};

fn main() {
    let mut input = String::new();
    std::io::stdin().read_to_string(&mut input).unwrap();
    let rule: Vec<f64> = input
        .split_whitespace()
        .map(|w| w.parse().unwrap())
        .collect();
    assert_eq!(rule.len() % 2, 0);
    let multi = std::env::args().nth(1).unwrap() == "multi";
    let n = if multi { 5 } else { 4 };
    let mut pts = vec![];
    let mut speed = vec![];
    let mut accel = vec![];
    for j in 0..n {
        for i in 0..n {
            let z = if i == 0 || j == 0 || i == n - 1 || j == n - 1 {
                8.
            } else {
                8. + (i + j) as f64 * 0.4
            };
            let (weight, d, a) = match (i, j) {
                (1, 1) => (1.7, 0.6, -0.2),
                (1, 2) => (0.6, -0.4, 0.46),
                (2, 1) => (1.3, 0.2, 0.3),
                _ => (1., 0., 0.),
            };
            if d != 0. {
                speed.push(SurfaceSeed::NurbsWeight {
                    index: pts.len(),
                    rate: d,
                });
                accel.push(SurfaceSeed::NurbsWeight {
                    index: pts.len(),
                    rate: a,
                });
            }
            pts.push(WeightedPoint::new(
                Point3::new(
                    12. * i as f64 / (n - 1) as f64,
                    10. * j as f64 / (n - 1) as f64,
                    z,
                ),
                weight,
            ));
        }
    }
    speed.push(SurfaceSeed::BSplineControlPoint {
        index: n + 2,
        velocity: Vec3::z() * 0.7,
    });
    accel.push(SurfaceSeed::BSplineControlPoint {
        index: n + 2,
        velocity: Vec3::z() * -0.4,
    });
    if multi {
        for (along_u, d, a) in [(true, 0.2, 0.08), (false, -0.16, 0.12)] {
            speed.push(SurfaceSeed::BSplineKnot {
                along_u,
                index: 4,
                rate: d,
            });
            accel.push(SurfaceSeed::BSplineKnot {
                along_u,
                index: 4,
                rate: a,
            });
        }
    }
    let k = |x| {
        if multi {
            vec![0., 0., 0., 0., x, 1., 1., 1., 1.]
        } else {
            vec![0., 0., 0., 0., 1., 1., 1., 1.]
        }
    };
    let surface = NurbsSurface::new(pts, n, n, k(0.41), k(0.62), 3, 3);
    if std::env::args().nth(2).as_deref() == Some("adaptive") {
        adaptive(&surface);
        return;
    }
    if std::env::args().nth(2).as_deref() == Some("grid") {
        grid(&surface);
        return;
    }
    let DualSurface2::BSpline(f) = lift_surface_second(&surface, &speed, &accel).unwrap() else {
        panic!()
    };
    let quadrature = |knots: &[f64]| {
        let mut samples = vec![];
        for span in knots.windows(2).filter(|s| s[0] < s[1]) {
            let h = 0.5 * (span[1] - span[0]);
            for row in rule.chunks_exact(2) {
                samples.push((span[0] + h * (1. + row[0]), h * row[1]));
            }
        }
        samples
    };
    let u = quadrature(&surface.knots_u);
    let v = quadrature(&surface.knots_v);
    let mut result = [[0.; 3]; 2];
    for &(x, wx) in &u {
        for &(y, wy) in &v {
            let (p, du, dv, ..) = f.eval_derivs(x, y);
            let normal = du.cross(dv);
            // The other five faces make zero contribution to the flux
            // of (0, 0, z). Area refers to the roof alone.
            for (dst, q) in result.iter_mut().zip([p.z * normal.z, normal.norm()]) {
                for (slot, d) in dst.iter_mut().zip([q.real.real, q.real.dual, q.dual.dual]) {
                    *slot += wx * wy * d;
                }
            }
        }
    }
    println!("{result:?}");
}

fn grid(s: &NurbsSurface) {
    use std::io::Write;
    use vcad_kernel::vcad_kernel_primitives::make_cube;
    use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
    let mut body = make_cube(12., 10., 8.);
    body.geometry.surfaces[1] = Box::new(s.clone());
    let arg = |i| {
        let x: f64 = std::env::args().nth(i).unwrap().parse().unwrap();
        (x > 0.).then_some(x)
    };
    let params = TessellationParams::from_tolerances(arg(3), arg(4));
    let plan = capture_plan(&body, &params).unwrap();
    let mut stream = std::io::BufWriter::new(std::io::stdout().lock());
    for (index, tri) in plan.triangles.iter().enumerate() {
        let corners = plan.attr_triangles[index].map(|c| c as usize);
        if plan.patch_uv.get(corners[0]).copied().flatten().is_none() {
            continue;
        }
        for (k, &i) in tri.iter().enumerate() {
            let uv = plan.patch_uv[corners[k]].unwrap();
            assert_eq!(i, plan.corners[corners[k]].0);
            let p = plan.base_positions[i as usize];
            for x in [uv.x, uv.y, p.x, p.y, p.z] {
                stream.write_all(&x.to_le_bytes()).unwrap();
            }
        }
    }
    stream.flush().unwrap();
}

fn adaptive(s: &NurbsSurface) {
    use vcad_kernel::vcad_kernel_primitives::make_cube;
    use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
    let mut body = make_cube(12., 10., 8.);
    body.geometry.surfaces[1] = Box::new(s.clone());
    let chords = if let Some(arg) = std::env::args().nth(3) {
        vec![arg.parse().unwrap()]
    } else {
        vec![0.2, 0.05, 0.01, 0.002]
    };
    for chord in chords {
        let params = TessellationParams::from_tolerances(Some(chord), None);
        let plan = capture_plan(&body, &params).unwrap();
        let mut edges = std::collections::BTreeMap::new();
        let mut peak = 0_f64;
        let mut flipped = 0;
        let mut samples = 0;
        for &[i, j, k] in &plan.triangles {
            for (x, y) in [(i, j), (j, k), (k, i)] {
                edges.entry((x.min(y), x.max(y))).or_insert([0, 0])[usize::from(x > y)] += 1;
            }
            let [a, b, c] = [i, j, k].map(|index| plan.base_positions[index as usize]);
            if a.z.min(b.z).min(c.z) < 8. - 1e-8 {
                continue;
            }
            if (b - a).cross(c - a).z <= 0. {
                flipped += 1
            }
            // Vertical error at triangle centroids and edge midpoints.
            for (f, g) in [(1. / 3., 1. / 3.), (0.5, 0.5), (0., 0.5), (0.5, 0.)] {
                let p = a + (b - a) * f + (c - a) * g;
                let (mut u, mut v) = (p.x / 12., p.y / 10.);
                for _ in 0..20 {
                    let (q, du, dv, ..) = s.eval_derivs(u, v);
                    let (dx, dy) = (p.x - q.x, p.y - q.y);
                    if dx.abs().max(dy.abs()) < 1e-12 {
                        break;
                    }
                    let det = du.x * dv.y - du.y * dv.x;
                    u = (u + (dx * dv.y - dy * dv.x) / det).clamp(0., 1.);
                    v = (v + (dy * du.x - dx * du.y) / det).clamp(0., 1.);
                }
                let q = s.eval(u, v);
                assert!((q.x - p.x).abs().max((q.y - p.y).abs()) < 1e-6);
                peak = peak.max((q.z - p.z).abs());
                samples += 1;
            }
        }
        let bad = edges.values().filter(|e| **e != [1, 1]).count();
        let open = edges.values().filter(|e| e[0] + e[1] == 1).count();
        println!("chord={chord} nodes={} bad={bad} open={open} flipped={flipped} samples={samples} peak={peak}",plan.nodes.len());
    }
}
