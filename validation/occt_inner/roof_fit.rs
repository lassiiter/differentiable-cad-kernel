//! Integrated mass moments and their derivatives for a trial opening.
//! Input contains only the trial parameters and mesh density.
#[allow(dead_code)]
mod roof_bore;
#[allow(dead_code)]
mod roof_cut;
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
use vcad_kernel_diff::evaluate_with_sensitivity;

fn main() {
    let mut args = std::env::args().skip(1);
    let first = args.next().unwrap();
    if first == "bore" {
        let n = args.next().unwrap().parse().unwrap();
        let p = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
        moments::<4>(roof_bore::build(p, 0.), n, roof_bore::seed);
    } else {
        let p = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
        moments::<5>(
            roof_cut::build(p, 0.),
            first.parse().unwrap(),
            roof_cut::seed,
        );
    }
}

fn moments<const N: usize>(
    b: vcad_kernel::vcad_kernel_primitives::BRepSolid,
    n: u32,
    seed: fn(f64, usize) -> vcad_kernel_diff::ParamSeeding,
) {
    let plan = capture_plan(&b, &TessellationParams::from_segments(n)).unwrap();
    if N == 4 {
        assert_eq!(plan.ring_rays().count(), 4 * n as usize);
    }
    let center = Point3::new(8., 2., 5.);
    let mut moments = [0.; 7];
    let mut columns = [[0.; 7]; N];
    for (k, col) in columns.iter_mut().enumerate() {
        let m = evaluate_with_sensitivity(&b, &plan, &seed(0., k)).unwrap();
        for t in &plan.triangles {
            let [a, b, c] = t.map(|i| m.positions[i as usize] - center);
            let [da, db, dc] = t.map(|i| m.velocities[i as usize]);
            let v = a.dot(b.cross(c)) / 6.;
            let dv = (da.dot(b.cross(c)) + db.dot(c.cross(a)) + dc.dot(a.cross(b))) / 6.;
            if k == 0 {
                moments[0] += v;
            }
            col[0] += dv;
            for (i, axis) in [Vec3::x(), Vec3::y(), Vec3::z()].iter().enumerate() {
                let [x, y, z, u, w, r] = [a, b, c, da, db, dc].map(|v| v.dot(*axis));
                let s = x + y + z;
                let d = u + w + r;
                let q = s * s + x * x + y * y + z * z;
                if k == 0 {
                    moments[1 + i] += v * s / 4.;
                    moments[4 + i] += v * q / 20.;
                }
                col[1 + i] += (dv * s + v * d) / 4.;
                col[4 + i] += (dv * q + 2. * v * (s * d + x * u + y * w + z * r)) / 20.;
            }
        }
    }
    println!("[{moments:?},{columns:?}]");
}
