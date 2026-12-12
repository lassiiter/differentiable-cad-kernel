//! Check synthesis when poles are fixed but an internal knot moves.
use vcad_kernel::vcad_kernel_math::{Point2, Point3};
use vcad_kernel::vcad_kernel_primitives::{make_cube, BRepSolid};
use vcad_kernel_diff::{lift_surface, prepare_synthesis, synthesize_from_builds};
use vcad_kernel_nurbs::BSplineSurface;

fn part(knot: f64, lift: f64) -> BRepSolid {
    let mut b = make_cube(12., 10., 8.);
    let mut net = vec![];
    for j in 0..3 {
        for (i, x) in [0., 3., 9., 12.].into_iter().enumerate() {
            let extra = match (i, j) {
                (1, 1) => lift,
                (2, 1) => 0.4,
                _ => 0.,
            };
            net.push(Point3::new(x, j as f64 * 5., 8. + extra));
        }
    }
    let u = vec![0., 0., 0., knot, 1., 1., 1.];
    let v = vec![0., 0., 0., 1., 1., 1.];
    b.geometry.surfaces[1] = Box::new(BSplineSurface::new(net, 4, 3, u, v, 2, 2));
    b
}

fn main() {
    let base = part(0.5, 2.);
    let prepared = prepare_synthesis(&base).unwrap();
    let s = base.geometry.surfaces[1].as_ref();
    for (dk, dz) in [(1., 0.), (0., 1.), (1., 1.)] {
        for h in [1e-5, 5e-6] {
            let [l, r] = [-h, h].map(|t| part(0.5 + t * dk, 2. + t * dz));
            let seeds = synthesize_from_builds(&prepared, &r, &l, h);
            for u in [0.26, 0.71] {
                let uv = Point2::new(u, 0.42);
                let n = s.normal(uv);
                let fd = (r.geometry.surfaces[1].evaluate(uv)
                    - l.geometry.surfaces[1].evaluate(uv))
                    / (2. * h);
                let normal = n.as_ref().dot(fd);
                let result = seeds.as_ref().map(|seeds| {
                    let surface = lift_surface(s, seeds.get(1)).unwrap();
                    n.as_ref().dot(surface.evaluate_with_velocity(uv).1)
                });
                println!("dk={dk} dz={dz} h={h} u={u} fd={normal} result={result:?}");
            }
        }
    }
}
