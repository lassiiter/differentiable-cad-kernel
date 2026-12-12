//! Volume and centered y-moment for a trial roof. No target input.
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_primitives::make_cube;
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
use vcad_kernel_diff::{evaluate_with_pullback, ParamSeeding, SurfaceSeed};
use vcad_kernel_nurbs::BSplineSurface;

fn main() {
    let mut args = std::env::args().skip(1);
    let n = args.next().unwrap().parse().unwrap();
    let lifts: Vec<f64> = args.map(|x| x.parse().unwrap()).collect();
    assert_eq!(lifts.len(), 2);
    let mut b = make_cube(12., 10., 8.);
    let mut cp = vec![];
    for j in 0..4 {
        for i in 0..4 {
            let dz = if (1..3).contains(&i) && (1..3).contains(&j) {
                lifts[j - 1]
            } else {
                0.
            };
            cp.push(Point3::new(i as f64 * 4., j as f64 * 10. / 3., 8. + dz));
        }
    }
    let k = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    b.geometry.surfaces[1] = Box::new(BSplineSurface::new(cp, 4, 4, k.clone(), k, 3, 3));
    let plan = capture_plan(&b, &TessellationParams::from_segments(n)).unwrap();
    let mut f = [0.; 2];
    let mut g = [0, 1].map(|_| vec![Vec3::new(0., 0., 0.); plan.nodes.len()]);
    for tri in &plan.triangles {
        let p = tri.map(|i| plan.base_positions[i as usize].coords());
        let volume = p[0].dot(p[1].cross(p[2])) / 6.;
        let cy = (p[0].y + p[1].y + p[2].y) / 4. - 5.;
        f[0] += volume;
        f[1] += volume * cy;
        for i in 0..3 {
            let dv = p[(i + 1) % 3].cross(p[(i + 2) % 3]) / 6.;
            let j = tri[i] as usize;
            g[0][j] += dv;
            g[1][j] += dv * cy + Vec3::y() * (volume / 4.);
        }
    }
    let jac = g.map(|weights| {
        let pb = evaluate_with_pullback(&b, &plan, &weights).unwrap();
        [5, 9].map(|start| {
            let mut seed = ParamSeeding::new();
            for index in start..start + 2 {
                seed.seed(
                    1,
                    SurfaceSeed::BSplineControlPoint {
                        index,
                        velocity: Vec3::z(),
                    },
                );
            }
            pb.contract_checked(&seed).unwrap()
        })
    });
    println!("[{f:?},{jac:?}]");
}
