//! Fixed XY heights and sensitivities of a trial rational bicubic.
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_diff::{constraint_row, SurfaceSeed};
use vcad_kernel_nurbs::{NurbsSurface, WeightedPoint};

fn main() {
    let mut args = std::env::args().skip(1);
    let [a, b, dz]: [f64; 3] = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
    let mut net = vec![];
    for j in 0..4 {
        for i in 0..4 {
            let edge = i == 0 || i == 3 || j == 0 || j == 3;
            let z = if edge { 0. } else { (i + j) as f64 * 0.4 };
            let extra = if (i, j) == (2, 1) { dz } else { 0. };
            let w = match (i, j) {
                (1, 1) => a,
                (1, 2) => b,
                (2, 1) => 1.3,
                _ => 1.,
            };
            net.push(WeightedPoint::new(
                Point3::new(i as f64 * 4., j as f64 * 10. / 3., 8. + z + extra),
                w,
            ));
        }
    }
    let k = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let s = NurbsSurface::new(net, 4, 4, k.clone(), k, 3, 3);
    let seeds = [
        SurfaceSeed::NurbsWeight { index: 5, rate: 1. },
        SurfaceSeed::NurbsWeight { index: 9, rate: 1. },
        SurfaceSeed::BSplineControlPoint {
            index: 6,
            velocity: Vec3::z(),
        },
    ];
    let mut rows = vec![];
    while let Some(x) = args.next() {
        let x: f64 = x.parse().unwrap();
        let y: f64 = args.next().unwrap().parse().unwrap();
        // Rational weights couple both coordinates. Solve the 2x2 system
        // for the current trial independently of the measured height.
        let (mut u, mut v) = (x / 12., y / 10.);
        for _ in 0..24 {
            let (p, du, dv, ..) = s.eval_derivs(u, v);
            let (dx, dy) = (x - p.x, y - p.y);
            if dx.abs().max(dy.abs()) < 1e-13 {
                break;
            }
            let det = du.x * dv.y - du.y * dv.x;
            assert!(det > 0.);
            u = (u + (dx * dv.y - dy * dv.x) / det).clamp(0., 1.);
            v = (v + (dy * du.x - dx * du.y) / det).clamp(0., 1.);
        }
        let p = s.eval(u, v);
        assert!((p.x - x).abs().max((p.y - y).abs()) < 1e-11);
        let [da, db, dh] = seeds.map(|seed| {
            let row = constraint_row(&s, &[seed], &p).unwrap();
            row.rhs / row.gradient.z
        });
        rows.push([p.z, da, db, dh]);
    }
    println!("{rows:?}");
}
