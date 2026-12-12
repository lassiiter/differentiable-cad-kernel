//! Intersect vertical measurement lines with the trial bicubic roof.
use vcad_kernel::vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel::vcad_kernel_primitives::make_cube;
use vcad_kernel::Solid;
use vcad_kernel_diff::{constraint_row, SurfaceSeed};
use vcad_kernel_nurbs::BSplineSurface;

fn main() {
    let mut args = std::env::args().skip(1);
    let [ku, kv, dz]: [f64; 3] = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
    let mut net = vec![];
    for j in 0..5 {
        for i in 0..5 {
            let z = if i == 0 || j == 0 || i == 4 || j == 4 {
                0.
            } else {
                (i + j) as f64 * 0.4
            };
            let extra = if i == 2 && j == 1 { dz } else { 0. };
            net.push(Point3::new(i as f64 * 3., j as f64 * 2.5, 8. + z + extra));
        }
    }
    let k = |q| vec![0., 0., 0., 0., q, 1., 1., 1., 1.];
    let b = BSplineSurface::new(net, 5, 5, k(ku), k(kv), 3, 3);
    let seeds = [
        SurfaceSeed::BSplineKnot {
            along_u: true,
            index: 4,
            rate: 1.,
        },
        SurfaceSeed::BSplineKnot {
            along_u: false,
            index: 4,
            rate: 1.,
        },
        SurfaceSeed::BSplineControlPoint {
            index: 7,
            velocity: Vec3::z(),
        },
    ];
    let bisect = |x: f64, along_u: bool| {
        let (mut lo, mut hi) = (0., 1.);
        for _ in 0..55 {
            let mid = (lo + hi) * 0.5;
            let q = if along_u {
                b.eval(mid, 0.).x
            } else {
                b.eval(0., mid).y
            };
            if q < x {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (lo + hi) * 0.5
    };
    let mut rows = vec![];
    let step = args.next().unwrap();
    while let Some(x) = args.next() {
        let x: f64 = x.parse().unwrap();
        let y: f64 = args.next().unwrap().parse().unwrap();
        let uv = Point2::new(bisect(x, true), bisect(y, false));
        let p = b.eval(uv.x, uv.y);
        assert!((p.x - x).abs() < 1e-10 && (p.y - y).abs() < 1e-10);
        let [a, c, d] = seeds.map(|seed| {
            let row = constraint_row(&b, &[seed], &p).unwrap();
            row.rhs / row.gradient.z
        });
        rows.push([p.z, a, c, d]);
    }
    println!("{rows:?}");
    if step != "-" {
        let mut body = make_cube(12., 10., 8.);
        body.geometry.surfaces[1] = Box::new(b);
        Solid::from_brep(body).to_step(&step).unwrap();
    }
}
