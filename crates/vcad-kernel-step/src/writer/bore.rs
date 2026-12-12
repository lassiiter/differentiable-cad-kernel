//! Parameter curves for the common trim of a polynomial height field
//! and a cylinder. Preserve the rational 3D curve as the master.
use super::{BSplineSurface, CylinderSurface, Point3};
use std::f64::consts::{PI, TAU};
use vcad_kernel_geom::Curve3d;
use vcad_kernel_nurbs::{NurbsCurve, WeightedPoint};

/// Project the homogeneous poles into the affine chart of a clamped
/// Bezier graph. Only the two in-plane coordinates must be affine.
fn chart(s: &BSplineSurface, c: &NurbsCurve) -> Option<Vec<[f64; 2]>> {
    let (p, q) = (s.degree_u, s.degree_v);
    if p == 0
        || q == 0
        || (s.n_u, s.n_v) != (p + 1, q + 1)
        || c.degree != 2 * (p + q)
        || c.control_points.len() != c.degree + 1
        || c.parameter_domain() != (0., 1.)
    {
        return None;
    }
    let ((ua, ub), (va, vb)) = s.parameter_domain();
    let clamped = |k: &[f64], d: usize, a: f64, b: f64| {
        a < b
            && k.iter()
                .enumerate()
                .all(|(i, &x)| x == if i <= d { a } else { b })
    };
    if !clamped(&s.knots_u, p, ua, ub)
        || !clamped(&s.knots_v, q, va, vb)
        || !clamped(&c.knots, c.degree, 0., 1.)
    {
        return None;
    }
    let poles = &s.control_points;
    let o = poles[0];
    let u = poles[p] - o;
    let v = poles[q * s.n_u] - o;
    let n = u.cross(v);
    let n2 = n.dot(n);
    if !n2.is_finite() || n2 < 1e-20 {
        return None;
    }
    let project = |x: Point3| {
        let r = x - o;
        [r.cross(v).dot(n) / n2, u.cross(r).dot(n) / n2]
    };
    for (i, &x) in poles.iter().enumerate() {
        let [a, b] = project(x);
        if (a - (i % s.n_u) as f64 / p as f64).abs() > 1e-11
            || (b - (i / s.n_u) as f64 / q as f64).abs() > 1e-11
        {
            return None;
        }
    }
    for j in 0..=2 * c.degree {
        let x = c.eval(j as f64 / (2 * c.degree) as f64);
        let [a, b] = project(x);
        if !(0. ..=1.).contains(&a)
            || !(0. ..=1.).contains(&b)
            || (s.eval(ua + (ub - ua) * a, va + (vb - va) * b) - x).norm() > 1e-8
        {
            return None;
        }
    }
    Some(
        c.control_points
            .iter()
            .map(|pole| {
                let [a, b] = project(pole.point);
                [ua + (ub - ua) * a, va + (vb - va) * b]
            })
            .collect(),
    )
}

/// A quintic with given endpoint positions, derivatives and values at
/// 1/3 and 2/3. The two interior Bernstein columns at those fractions
/// are (80,40)/243 and (40,80)/243.
fn controls(a: f64, b: f64, da: f64, db: f64, x: f64, y: f64) -> [f64; 6] {
    let c = da / 5.;
    let d = b - a - db / 5.;
    let e = b - a;
    let f = (243. * (x - a) - 80. * c - 10. * d - e) / 40.;
    let g = (243. * (y - a) - 10. * c - 80. * d - 32. * e) / 40.;
    [
        a,
        a + c,
        a + (2. * f - g) / 3.,
        a + (2. * g - f) / 3.,
        a + d,
        b,
    ]
}

fn wall(s: &CylinderSurface, c: &NurbsCurve) -> Option<NurbsCurve> {
    let axis = *s.axis.as_ref();
    let u = *s.ref_dir.as_ref();
    let v = axis.cross(u);
    let angle = |p: Point3| {
        let d = p - s.center;
        d.dot(v).atan2(d.dot(u))
    };
    // Lift a quarter arc around its midpoint, including one ending
    // at the seam from below. Avoid a 2pi jump at its endpoint.
    let mid = angle(c.eval(0.5)).rem_euclid(TAU);
    let at = |t: f64| {
        let p = c.eval(t);
        let r = p - s.center;
        let tangent = c.tangent(t);
        let a = mid + ((angle(p) - mid + PI).rem_euclid(TAU) - PI);
        let z = r.dot(axis);
        let da = axis.dot(r.cross(tangent)) / (s.radius * s.radius);
        ([a, z], [da, tangent.dot(axis)])
    };
    let mut count = 4;
    while count <= 256 {
        let h = 1. / count as f64;
        let mut poles = Vec::with_capacity(5 * count + 1);
        let mut knots = vec![0.; 6];
        for j in 0..count {
            let t = h * j as f64;
            let (a, da) = at(t);
            let (b, db) = at(t + h);
            let x = at(t + h / 3.).0;
            let y = at(t + 2. * h / 3.).0;
            let [angles, heights] =
                [0, 1].map(|k| controls(a[k], b[k], da[k] * h, db[k] * h, x[k], y[k]));
            for k in usize::from(j != 0)..6 {
                poles.push(WeightedPoint::new(
                    Point3::new(angles[k], heights[k], 0.),
                    1.,
                ));
            }
            knots.extend([t + h; 5]);
        }
        knots.push(1.);
        let pc = NurbsCurve::new(poles, knots, 5);
        // Test in model units, independently of the collocation nodes.
        if (0..=count * 11).all(|j| {
            let t = j as f64 / (count * 11) as f64;
            let q = pc.eval(t);
            let (sin, cos) = q.x.sin_cos();
            let p = s.center + (u * cos + v * sin) * s.radius + axis * q.y;
            (p - c.eval(t)).norm() < 1e-10
        }) {
            return Some(pc);
        }
        count *= 2;
    }
    None
}

pub(super) fn pair(
    roof: &BSplineSurface,
    cylinder: &CylinderSurface,
    curve: &NurbsCurve,
) -> Option<(Vec<[f64; 2]>, NurbsCurve)> {
    Some((chart(roof, curve)?, wall(cylinder, curve)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cylinder_trim_keeps_the_continuous_side_of_the_seam() {
        let s = CylinderSurface::new(3.9);
        for sign in [-1., 1.] {
            let c = NurbsCurve::new(
                vec![
                    WeightedPoint::new(Point3::new(3.9, 0., 1.), 1.),
                    WeightedPoint::new(
                        Point3::new(3.9, sign * 3.9, 3.),
                        std::f64::consts::FRAC_1_SQRT_2,
                    ),
                    WeightedPoint::new(Point3::new(0., sign * 3.9, 2.), 1.),
                ],
                vec![0., 0., 0., 1., 1., 1.],
                2,
            );
            let pc = wall(&s, &c).unwrap();
            let start = if sign < 0. { TAU } else { 0. };
            for j in 0..=1009 {
                let t = j as f64 / 1009.;
                let uv = pc.eval(t);
                assert!((-1e-12..=PI / 2. + 1e-12).contains(&((uv.x - start) * sign)));
                let p = Point3::new(3.9 * uv.x.cos(), 3.9 * uv.x.sin(), uv.y);
                assert!((p - c.eval(t)).norm() < 1.1e-10);
            }
            assert!(wall(&CylinderSurface::new(4.), &c).is_none());
        }
    }
}
