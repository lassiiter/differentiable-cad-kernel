//! Mesh volume and its derivative at a trial interior weight. No targets.
use vcad_kernel::vcad_kernel_math::Point3;
use vcad_kernel::vcad_kernel_primitives::make_cube;
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
use vcad_kernel_diff::{
    evaluate_with_sensitivity, volume_with_derivative, ParamSeeding, SurfaceSeed,
};
use vcad_kernel_nurbs::{NurbsSurface, WeightedPoint};

fn main() {
    let mut arg = std::env::args().skip(1);
    let n = if arg.next().unwrap() == "multi" { 5 } else { 4 };
    let chord = arg.next().unwrap().parse().unwrap();
    let a: f64 = arg.next().unwrap().parse().unwrap();
    let mut pts = vec![];
    for j in 0..n {
        for i in 0..n {
            let z = if i == 0 || j == 0 || i == n - 1 || j == n - 1 {
                8.
            } else {
                8. + (i + j) as f64 * 0.4
            };
            let weight = match (i, j) {
                (1, 1) => a,
                (1, 2) => 0.6,
                (2, 1) => 1.3,
                _ => 1.,
            };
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
    let k = |x| {
        if n == 5 {
            vec![0., 0., 0., 0., x, 1., 1., 1., 1.]
        } else {
            vec![0., 0., 0., 0., 1., 1., 1., 1.]
        }
    };
    let mut body = make_cube(12., 10., 8.);
    let surface = NurbsSurface::new(pts, n, n, k(0.41), k(0.62), 3, 3);
    let (mut u, mut v) = (2. / 12., 2. / 10.);
    for _ in 0..24 {
        let (p, du, dv, ..) = surface.eval_derivs(u, v);
        let (dx, dy) = (2. - p.x, 2. - p.y);
        if dx.abs().max(dy.abs()) < 1e-13 {
            break;
        }
        let det = du.x * dv.y - dv.x * du.y;
        assert!(det > 0.);
        u = (u + (dx * dv.y - dy * dv.x) / det).clamp(0., 1.);
        v = (v + (dy * du.x - dx * du.y) / det).clamp(0., 1.);
    }
    let p = surface.eval(u, v);
    assert!((p.x - 2.).abs().max((p.y - 2.).abs()) < 1e-10);
    let row = vcad_kernel_diff::constraint_row(
        &surface,
        &[SurfaceSeed::NurbsWeight {
            index: n + 1,
            rate: 1.,
        }],
        &p,
    )
    .unwrap();
    let dz = row.rhs / row.gradient.z;
    if chord == 0. {
        use std::io::Read;
        use vcad_kernel_diff::{lift_surface_second, DualSurface2};
        let mut input = String::new();
        std::io::stdin().read_to_string(&mut input).unwrap();
        let rule: Vec<f64> = input
            .split_whitespace()
            .map(|q| q.parse().unwrap())
            .collect();
        assert!(rule.len() >= 2 && rule.len() % 2 == 0);
        let DualSurface2::BSpline(f) = lift_surface_second(
            &surface,
            &[SurfaceSeed::NurbsWeight {
                index: n + 1,
                rate: 1.,
            }],
            &[],
        )
        .unwrap() else {
            panic!()
        };
        let nodes = |knots: &[f64]| {
            let mut nodes = Vec::new();
            for span in knots.windows(2).filter(|s| s[0] < s[1]) {
                let h = (span[1] - span[0]) * 0.5;
                for x in rule.chunks_exact(2) {
                    nodes.push((span[0] + h * (1. + x[0]), h * x[1]));
                }
            }
            nodes
        };
        let us = nodes(&surface.knots_u);
        let vs = nodes(&surface.knots_v);
        let (mut v, mut d) = (0., 0.);
        for &(u, wu) in &us {
            for &(w, wv) in &vs {
                let (q, du, dv, ..) = f.eval_derivs(u, w);
                let flux = q.z * du.cross(dv).z;
                v += wu * wv * flux.real.real;
                d += wu * wv * flux.real.dual;
            }
        }
        println!("[{v},{d},0,{},{dz}]", p.z);
        return;
    }
    body.geometry.surfaces[1] = Box::new(surface);
    let params = TessellationParams::from_tolerances(Some(chord), None);
    let plan = capture_plan(&body, &params).unwrap();
    let mut seed = ParamSeeding::new();
    seed.seed(
        1,
        SurfaceSeed::NurbsWeight {
            index: n + 1,
            rate: 1.,
        },
    );
    let m = evaluate_with_sensitivity(&body, &plan, &seed).unwrap();
    let (v, d) = volume_with_derivative(&m);
    println!("[{v},{d},{},{},{dz}]", plan.nodes.len(), p.z);
}
