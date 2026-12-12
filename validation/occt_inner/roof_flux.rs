//! Smooth integral check for the 12 x 10 height-field fixture.
//! The quadrature sees the rebuilt B-rep, fixed stock frame and seeds.
//! Differentiate by swept volume at the moving roof and inner wall.
#[allow(dead_code)]
mod roof_bore;
use std::f64::consts::TAU;
use vcad_kernel::vcad_kernel_math::{Point2, Point3};
use vcad_kernel::vcad_kernel_primitives::BRepSolid;
use vcad_kernel_diff::lift_surface;

// Ten-point Gauss-Legendre rule on [0,1], exact through degree 19.
fn nodes() -> impl Iterator<Item = (f64, f64)> + Clone {
    [
        (0.14887433898163122, 0.29552422471475287),
        (0.4333953941292472, 0.26926671930999635),
        (0.6794095682990244, 0.21908636251598204),
        (0.8650633666889845, 0.1494513491505806),
        (0.9739065285171717, 0.06667134430868814),
    ]
    .into_iter()
    .flat_map(|(x, w)| [((1. - x) / 2., w / 2.), ((1. + x) / 2., w / 2.)])
}

fn field(p: Point3) -> [f64; 7] {
    let [x, y, z] = [p.x - 8., p.y - 2., p.z - 5.];
    [1., x, y, z, x * x, y * y, z * z]
}

fn column(p: Point3) -> [f64; 7] {
    let mut f = field(p);
    let h = p.z - 1.;
    for value in &mut f {
        *value *= h;
    }
    let z = p.z - 5.;
    f[3] = (z * z - 16.) / 2.;
    f[6] = (z * z * z + 64.) / 3.;
    f
}

fn add(out: &mut [f64; 7], x: [f64; 7], w: f64) {
    for (a, b) in out.iter_mut().zip(x) {
        *a += w * b;
    }
}

fn integrate(body: &BRepSolid, n: usize) {
    assert!(n > 18);
    let roof = body.geometry.surfaces[1].as_ref();
    let wall = body.geometry.surfaces[6].as_ref();
    let seeds = [0, 1, 2, 3].map(|k| roof_bore::seed(0., k));
    let dz = lift_surface(roof, seeds[0].get(1)).unwrap();
    let dw = [1, 2, 3].map(|k| lift_surface(wall, seeds[k].get(6)).unwrap());
    let mut values = [0.; 7];
    let mut derivatives = [[0.; 7]; 4];
    let mut sample = |uv, w| {
        let (p, v) = dz.evaluate_with_velocity(uv);
        add(&mut values, column(p), w);
        add(&mut derivatives[0], field(p), w * v.z);
        p
    };
    for (u, wu) in nodes() {
        for (v, wv) in nodes() {
            sample(Point2::new(u, v), 120. * wu * wv);
        }
    }
    let edge = |theta| wall.evaluate(Point2::new(theta, 0.));
    let c = edge(0.) + (edge(TAU / 2.) - edge(0.)) * 0.5;
    let uv = |p: Point3| Point2::new((p.x - 2.) / 12., (p.y + 3.) / 10.);
    let mut bore = [[0.; 7]; 3];
    for i in 0..n {
        let theta = TAU * (i as f64 + 0.25) / n as f64;
        let radial = edge(theta) - c;
        let da = TAU / n as f64;
        for (r, w) in nodes() {
            sample(uv(c + radial * r), -da * radial.norm_squared() * r * w);
        }
        // The stock's outward normal on this boundary points into the
        // hole. The radial vector already includes the radius factor.
        let top = roof.evaluate(uv(c + radial));
        for (j, lift) in dw.iter().enumerate() {
            let (_, v) = lift.evaluate_with_velocity(Point2::new(theta, 0.));
            add(&mut bore[j], column(top), -da * radial.dot(v));
        }
    }
    derivatives[1..].copy_from_slice(&bore);
    println!("[{values:?},{derivatives:?}]");
}

fn main() {
    let mut args = std::env::args().skip(1);
    let n = args.next().unwrap().parse().unwrap();
    let p = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
    integrate(&roof_bore::build(p, 0.), n);
}
