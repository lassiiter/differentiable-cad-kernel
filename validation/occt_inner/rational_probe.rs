//! Quarter cylinder, knots deliberately outside the unit square.
use vcad_kernel::vcad_kernel_geom::{Curve3d, Surface};
use vcad_kernel::vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_diff::{lift_surface, lift_surface_second, SurfaceSeed};
use vcad_kernel_nurbs::{BSplineCurve, NurbsCurve, NurbsSurface, WeightedPoint};
fn cylinder(scale: f64) -> NurbsSurface {
    let mut net = vec![];
    for z in [0., 12.] {
        for (x, y, w) in [(7., 0., 1.), (7., 7., 0.5_f64.sqrt()), (0., 7., 1.)] {
            net.push(WeightedPoint::new(Point3::new(x, y, z), w * scale));
        }
    }
    NurbsSurface::new(
        net,
        3,
        2,
        vec![-2., -2., -2., 3., 3., 3.],
        vec![1., 1., 4., 4.],
        2,
        1,
    )
}
fn main() {
    for scale in [1., 1e-40, 1e40] {
        let s = cylinder(scale);
        let pts = s.control_points[..3].to_vec();
        let arc = NurbsCurve::new(pts.clone(), s.knots_u.clone(), 2);
        let poly = BSplineCurve::new(pts.iter().map(|p| p.point).collect(), s.knots_u.clone(), 2);
        let inserted = arc.insert_knot(0.75);
        for u in [-2., -1.2, 0.5, 0.75, 2.9, 3.] {
            let a = arc.eval(u);
            let b = arc.tangent(u);
            let c = poly.tangent(u);
            let d = inserted.eval(u);
            println!(
                "scale={scale} t={u} arc={:?} tangent={:?} polynomial={:?} inserted={:?}",
                [a.x, a.y, a.z],
                [b.x, b.y, b.z],
                [c.x, c.y, c.z],
                [d.x, d.y, d.z]
            );
        }
        let seed = [SurfaceSeed::BSplineControlPoint {
            index: 1,
            velocity: Vec3::z(),
        }];
        let f = lift_surface(&s, &seed);
        let a = lift_surface_second(&s, &seed, &[]);
        println!(
            "scale={scale} first={:?} second={:?}",
            f.as_ref().map(|_| true),
            a.as_ref().map(|_| true)
        );
        for (u, v) in [(-2., 1.), (-1.2, 3.7), (0.5, 2.5), (2.9, 1.1), (3., 4.)] {
            let uv = Point2::new(u, v);
            let p = s.evaluate(uv);
            let du = s.d_du(uv);
            let dv = s.d_dv(uv);
            let n = s.normal(uv);
            println!(
                "scale={scale} uv={:?} point={:?} du={:?} dv={:?} normal={:?}",
                [u, v],
                [p.x, p.y, p.z],
                [du.x, du.y, du.z],
                [dv.x, dv.y, dv.z],
                [n.as_ref().x, n.as_ref().y, n.as_ref().z]
            );
        }
    }
}
