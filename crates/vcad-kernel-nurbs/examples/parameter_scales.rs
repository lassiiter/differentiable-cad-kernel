//! Batch endpoint for scripts/validate_spline_scales.py. The nonplanar
//! control net stays fixed while the independent U and V domains change.
use std::io::{self, BufRead};
use vcad_kernel_geom::Surface;
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_nurbs::{BSplineSurface, NurbsSurface, WeightedPoint};

fn main() {
    for line in io::stdin().lock().lines() {
        let [a, b, u, v, w, tilt]: [f64; 6] = line
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let poles = vec![
            Point3::origin(),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
            Point3::new(tilt, 1., 1.),
        ];
        let ku = vec![0., 0., a, a];
        let kv = vec![0., 0., b, b];
        let uv = Point2::new(a * u, b * v);
        let (q, n, (p, du, dv, duu, duv, dvv)) = if w == 1. {
            let s = BSplineSurface::new(poles, 2, 2, ku, kv, 1, 1);
            (s.evaluate(uv), s.normal(uv), s.eval_derivs(uv.x, uv.y))
        } else {
            let weighted = poles
                .into_iter()
                .zip([1., w, 1., w])
                .map(|(p, t)| WeightedPoint::new(p, t))
                .collect();
            let s = NurbsSurface::new(weighted, 2, 2, ku, kv, 1, 1);
            (s.evaluate(uv), s.normal(uv), s.eval_derivs(uv.x, uv.y))
        };
        for r in [
            q.coords(),
            p.coords(),
            *n.as_ref(),
            du * a,
            dv * b,
            duu * (a * a),
            duv * (a * b),
            dvv * (b * b),
        ] {
            print!("{} {} {} ", r.x, r.y, r.z);
        }
        println!();
    }
}
