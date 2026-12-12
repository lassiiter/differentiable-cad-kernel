//! Second derivatives on moving parametric surfaces. The material
//! coordinates, control points and trimming planes all change together.
use vcad_kernel_diff::{constraint_row, constraint_row_2, solve_vertex_velocity, SurfaceSeed};
use vcad_kernel_geom::{BilinearSurface, Plane, Surface};
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_nurbs::BSplineSurface;

fn patch(spline: bool, t: f64) -> (Box<dyn Surface>, Vec<SurfaceSeed>, Vec<SurfaceSeed>) {
    let mut points = Vec::new();
    let mut vel = Vec::new();
    let mut acc = Vec::new();
    let (nu, nv) = if spline { (6, 4) } else { (2, 2) };
    for j in 0..nv {
        for i in 0..nu {
            let k = j * nu + i;
            let x = i as f64;
            let y = j as f64;
            let z = 0.3 * x * y + 0.15 * x * x - 0.4 * y * y;
            let p = Point3::new(2. * x + 0.2 * y, 1.7 * y - 0.1 * x, z);
            let d = Vec3::new(0.04 * y * y, -0.12 * x, 0.13 * x * y + 0.23);
            let a = Vec3::new(0.07 * x, 0.03 * y * y, -0.2 * y + 0.1 * x);
            let seed = |velocity| {
                if spline {
                    SurfaceSeed::BSplineControlPoint { index: k, velocity }
                } else {
                    SurfaceSeed::BilinearCorner {
                        corner: k as u8,
                        velocity,
                    }
                }
            };
            vel.push(seed(d));
            acc.push(seed(a));
            points.push(p + d * t + a * (0.5 * t * t));
        }
    }
    let surface: Box<dyn Surface> = if spline {
        Box::new(BSplineSurface::new(
            points,
            nu,
            nv,
            vec![-2., -2., -2., -2., -0.6, 1.2, 3., 3., 3., 3.],
            vec![0.25, 0.25, 0.25, 1.25, 2.75, 2.75, 2.75],
            3,
            2,
        ))
    } else {
        Box::new(BilinearSurface::new(
            points[0], points[1], points[2], points[3],
        ))
    };
    (surface, vel, acc)
}

fn check(spline: bool) {
    let (s, vel, acc) = patch(spline, 0.);
    let ((u0, u1), (v0, v1)) = s.domain();
    for (u, v) in [(0.12, 0.24), (0.37, 0.72), (0.74, 0.32), (0.89, 0.93)] {
        let at = |t: f64| {
            Point2::new(
                u0 + (u1 - u0) * (u + 0.18 * t + 0.07 * t * t),
                v0 + (v1 - v0) * (v - 0.23 * t + 0.06 * t * t),
            )
        };
        let uv = at(0.);
        let x = s.evaluate(uv);
        let (w, h) = ((u1 - u0) * 0.18, (v1 - v0) * -0.23);
        let surf_v = vcad_kernel_diff::lift_surface(s.as_ref(), &vel)
            .unwrap()
            .evaluate_with_velocity(uv)
            .1;
        let dx = surf_v + s.d_du(uv) * w + s.d_dv(uv) * h;
        let row = constraint_row(s.as_ref(), &vel, &x).unwrap();
        assert!((row.gradient.dot(dx) - row.rhs).abs() < 1e-10);
        let second = constraint_row_2(s.as_ref(), &vel, &acc, &x, &dx).unwrap();
        assert!((second.gradient - row.gradient).norm() < 1e-12);
        let xy = [
            Plane::new(x, Vec3::y(), Vec3::z()),
            Plane::new(x, Vec3::z(), Vec3::x()),
        ];
        for step in [0.0005, 0.00025] {
            let [a, b] = [-step, step].map(|t| patch(spline, t).0.evaluate(at(t)));
            let vfd = (b - a) / (2. * step);
            let afd = ((b - x) + (a - x)) / (step * step);
            let cut = xy.each_ref().map(|plane| {
                constraint_row_2(
                    plane,
                    &[],
                    &[SurfaceSeed::Translate { velocity: afd }],
                    &x,
                    &dx,
                )
                .unwrap()
            });
            let solved = solve_vertex_velocity(&[second, cut[0], cut[1]]).unwrap();
            let error = [(dx - vfd).norm(), (solved - afd).norm()];
            println!("spline={spline} uv={:?} step={step} xyz={:?} velocity={:?} gradient={:?} rhs={} solved={:?} error={error:?}",[uv.x,uv.y],[x.x,x.y,x.z],[dx.x,dx.y,dx.z],[row.gradient.x,row.gradient.y,row.gradient.z],second.rhs,[solved.x,solved.y,solved.z]);
            assert!(error[0] < 3e-6 && error[1] < 3e-6);
        }
    }
}

#[test]
fn moving_bilinear() {
    check(false);
}

#[test]
fn moving_nonuniform_bspline() {
    check(true);
}

// At the simple interior knot the quadratic has a common tangent.
// One boundary is flat on both sides, the other changes curvature.
#[test]
fn knot_crossing_requires_matching_limits() {
    for jump in [false, true] {
        let mut cp = Vec::new();
        for j in 0..2 {
            for (i, x) in [0., 0.25, 0.75, 1.].into_iter().enumerate() {
                cp.push(Point3::new(
                    x,
                    j as f64,
                    if jump && i == 3 { 0.5 } else { 0. },
                ));
            }
        }
        let s = BSplineSurface::new(
            cp,
            4,
            2,
            vec![0., 0., 0., 0.5, 1., 1., 1.],
            vec![0., 0., 1., 1.],
            2,
            1,
        );
        let x = s.evaluate(Point2::new(0.5, 0.3));
        let crossing = constraint_row_2(&s, &[], &[], &x, &Vec3::x());
        if jump {
            assert!(crossing.unwrap_err().to_string().contains("knot"));
        } else {
            assert!(crossing.unwrap().rhs.abs() < 1e-12);
        }
        assert!(
            constraint_row_2(&s, &[], &[], &x, &Vec3::y())
                .unwrap()
                .rhs
                .abs()
                < 1e-12
        );
    }
}

#[test]
fn rank_deficient_patch_and_bad_seeds_are_errors() {
    let p = Point3::origin();
    let singular = BilinearSurface::new(p, p, p, p);
    assert!(constraint_row_2(&singular, &[], &[], &p, &Vec3::zeros()).is_err());
    for spline in [false, true] {
        let s = patch(spline, 0.).0;
        let x = s.evaluate(Point2::new(0.5, 0.5));
        let bad = [SurfaceSeed::BSplineControlPoint {
            index: 999,
            velocity: Vec3::z(),
        }];
        for (v, a) in [(&bad[..], &[][..]), (&[][..], &bad[..])] {
            assert!(matches!(
                constraint_row_2(s.as_ref(), v, a, &x, &Vec3::zeros()),
                Err(vcad_kernel_diff::DiffError::UnsupportedSeed { .. })
            ));
        }
    }
}
