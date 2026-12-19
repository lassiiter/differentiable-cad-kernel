//! Measure median costs on a fixed bicubic graph. Initial batch is a warmup.
use std::{hint::black_box, time::Instant};
use vcad_kernel_geom::{invert_surface_point, Surface};
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_nurbs::{BSplineSurface, NurbsSurface, WeightedPoint};

fn batch<T>(count: usize, f: impl Fn(Point2) -> T) -> Vec<f64> {
    (0..8)
        .map(|_| {
            let t = Instant::now();
            for i in 0..count {
                let uv = Point2::new((i % 64) as f64 / 63., (i / 64 % 64) as f64 / 63.);
                black_box(f(black_box(uv)));
            }
            t.elapsed().as_nanos() as f64 / count as f64
        })
        .collect()
}

fn main() {
    let k = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let points: Vec<_> = (0..16)
        .map(|i| {
            let x = (i % 4) as f64;
            let y = (i / 4) as f64;
            Point3::new(x, y, x * y / 3.)
        })
        .collect();
    let weighted = points
        .iter()
        .map(|&p| WeightedPoint::new(p, 1. + p.z / 3.))
        .collect();
    let bs = BSplineSurface::new(points, 4, 4, k.clone(), k.clone(), 3, 3);
    let nr = NurbsSurface::new(weighted, 4, 4, k.clone(), k, 3, 3);
    for (name, s) in [("polynomial", &bs as &dyn Surface), ("rational", &nr)] {
        let eval = batch(65536, |uv| s.evaluate(uv));
        let normal = batch(16384, |uv| s.normal(uv));
        let invert = batch(1024, |uv| {
            let x = s.evaluate(uv);
            invert_surface_point(s, s.domain(), &x, Some(Point2::new(0.5, 0.5)), &[], 1e-12)
        });
        println!(
            r#"{{"type":"{name}","point_ns":{eval:?},"normal_ns":{normal:?},"point_and_inverse_ns":{invert:?}}}"#
        );
    }
}
