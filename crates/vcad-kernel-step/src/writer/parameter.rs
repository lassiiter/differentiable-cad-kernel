//! Keep the surface knot vectors and their two-dimensional trim curves
//! in the same units when exporting unusually scaled spline domains.
use super::compress_knots;

// A reader using absolute UV tolerances can lose a whole face on a tiny
// domain. A power of two changes only the exponent of normal f64 knots.
// Keep conventional units within sqrt(epsilon) of the unit range in
// either direction. Preserve the original if any knot would lose bits.
fn factor(knots: &[f64], degree: usize) -> f64 {
    let span = knots[knots.len() - 1 - degree] - knots[degree];
    let limit = f64::EPSILON.sqrt();
    if !span.is_normal() || span <= 0. || (limit..=1. / limit).contains(&span) {
        return 1.;
    }
    let scale = 2_f64.powi(-(span.log2().floor() as i32));
    if knots.iter().all(|&x| (x * scale) / scale == x) {
        scale
    } else {
        1.
    }
}

pub(super) fn surface_knots(knots: &[f64], degree: usize) -> (Vec<f64>, Vec<usize>) {
    let scale = factor(knots, degree);
    let (mut distinct, multiplicities) = compress_knots(knots);
    for x in &mut distinct {
        *x *= scale;
    }
    (distinct, multiplicities)
}

pub(super) fn trim(s: &super::BSplineSurface, points: &mut [[f64; 2]]) {
    let a = factor(&s.knots_u, s.degree_u);
    let b = factor(&s.knots_v, s.degree_v);
    for [u, v] in points {
        *u *= a;
        *v *= b;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Point3;
    use vcad_kernel_nurbs::BSplineSurface;

    #[test]
    fn scaled_trim_lies_on_the_same_patch() {
        let poles = vec![
            Point3::origin(),
            Point3::new(3., 0., 0.),
            Point3::new(0., 4., 0.),
            Point3::new(3., 4., 1.),
        ];
        let k = |a| vec![0., 0., a, a];
        let s = BSplineSurface::new(poles.clone(), 2, 2, k(1e-40), k(1e40), 1, 1);
        let u = surface_knots(&s.knots_u, 1).0[1];
        let v = surface_knots(&s.knots_v, 1).0[1];
        assert!((1. ..2.).contains(&u) && (1. ..2.).contains(&v));
        let exported = BSplineSurface::new(poles, 2, 2, k(u), k(v), 1, 1);
        let mut points = [[2e-41, 7e39]];
        let expected = s.eval(points[0][0], points[0][1]);
        trim(&s, &mut points);
        assert!((expected - exported.eval(points[0][0], points[0][1])).norm() < 1e-14);
    }
}
