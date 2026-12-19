//! For parallel sections, every intermediate loop lies on a distinct
//! plane. Test the entire linear motion of its vertices before sewing.
use super::{LoftError, SketchProfile, Vec3};

// Degree-two Bernstein coefficients. The convex hull bounds the polynomial
// over the full interval, including a double root with no sign change.
#[derive(Clone, Copy, Default)]
struct Quadratic([f64; 3]);

impl Quadratic {
    fn product(a: [Vec3; 2], b: [Vec3; 2], f: impl Fn(Vec3, Vec3) -> f64) -> Self {
        Self([
            f(a[0], b[0]),
            (f(a[0], b[1]) + f(a[1], b[0])) * 0.5,
            f(a[1], b[1]),
        ])
    }

    fn minimum(self) -> f64 {
        let [a, b, c] = self.0;
        if b < a && b < c {
            let t = (a - b) / ((a - b) + (c - b));
            (1. - t) * ((1. - t) * a + t * b) + t * ((1. - t) * b + t * c)
        } else {
            a.min(c)
        }
    }

    fn split(self) -> [Self; 2] {
        let [a, b, c] = self.0;
        let l = (a + b) * 0.5;
        let r = (b + c) * 0.5;
        let m = (l + r) * 0.5;
        [Self([a, l, m]), Self([m, r, c])]
    }
}

// A vertex P touches AB iff orient(A,B,P) vanishes while
// (P-A)·(P-B) <= 0. Bound both on the SAME time interval. This handles
// permanently collinear trajectories and tangential contacts as well.
// Treat an unresolved interval at binary64 resolution as unsafe.
fn contact(side: Quadratic, between: Quadratic, tol: f64, depth: u32) -> bool {
    if side.0.iter().all(|&v| v > tol)
        || side.0.iter().all(|&v| v < -tol)
        || between.0.iter().all(|&v| v > tol)
    {
        return false;
    }
    if depth == 0 || (side.0[0].abs() <= tol && between.0[0] <= tol) {
        return true;
    }
    let [a, b] = side.split();
    let [c, d] = between.split();
    contact(a, c, tol, depth - 1) || contact(b, d, tol, depth - 1)
}

fn difference(a: [Vec3; 2], b: [Vec3; 2]) -> [Vec3; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

pub(super) fn validate(
    lower: &SketchProfile,
    upper: &SketchProfile,
    index: usize,
) -> Result<(), LoftError> {
    let axis = *lower.normal.as_ref();
    if axis.cross(*upper.normal.as_ref()).norm() > 128. * f64::EPSILON {
        return Ok(());
    }
    let bottom = lower.vertices_3d();
    let top = upper.vertices_3d();
    let n = bottom.len();
    let fail = |message: &str| {
        LoftError::InvalidProfile(
            index,
            format!("ruled loft from profile {}: {message}", index - 1),
        )
    };
    if n < 3 {
        return Err(fail("fewer than three section vertices"));
    }
    // Subtract a moving origin, so neither translation nor the distance
    // between sections determines the in-plane tolerance.
    let p: Vec<_> = (0..n)
        .map(|i| [bottom[i] - bottom[0], top[i] - top[0]])
        .collect();
    let size2 = p.iter().flatten().map(|v| v.dot(*v)).fold(0., f64::max);
    let tol = 128. * f64::EPSILON * size2;
    let cross = |a: Vec3, b: Vec3| axis.dot(a.cross(b));
    let mut area = Quadratic::default();
    for i in 1..n - 1 {
        let term = Quadratic::product(p[i], p[i + 1], cross);
        for (sum, value) in area.0.iter_mut().zip(term.0) {
            *sum += value;
        }
    }
    let sign = area.0[0].signum();
    if !area.0.iter().all(|v| v.is_finite())
        || Quadratic(area.0.map(|v| sign * v)).minimum() <= tol * n as f64
    {
        return Err(fail(
            "section collapses or reverses winding between profiles",
        ));
    }

    // A loop with strictly positive turns and turning number one is
    // convex. The number cannot change while all turns remain strict.
    // Count one crossing of a fixed ray in the initial edge directions.
    let edges: Vec<_> = (0..n).map(|i| difference(p[(i + 1) % n], p[i])).collect();
    let turn = |a, b| sign * cross(a, b);
    let up = |v: Vec3| v.dot(*lower.y_dir.as_ref()) > 0.;
    let mut crossings = 0;
    let mut convex = true;
    for i in 0..n {
        let (a, b) = (edges[i], edges[(i + 1) % n]);
        crossings += usize::from(!up(a[0]) && up(b[0]));
        convex &= Quadratic::product(a, b, turn).minimum() > tol;
    }
    if convex && crossings == 1 {
        return Ok(());
    }

    // A simple loop may become concave without losing validity. Check
    // proper crossings at the start and every possible first contact.
    for i in 0..n {
        let j = (i + 1) % n;
        for k in 0..n {
            if k == i || k == j {
                continue;
            }
            let a = difference(p[k], p[i]);
            let b = difference(p[k], p[j]);
            let side = Quadratic::product(edges[i], a, cross);
            if contact(side, Quadratic::product(a, b, |x, y| x.dot(y)), tol, 52) {
                return Err(fail("nonincident vertex and edge meet in a section"));
            }
            let l = (k + 1) % n;
            if i < k && l != i {
                let across = |u: f64, v: f64| (u < 0. && v > 0.) || (u > 0. && v < 0.);
                if across(side.0[0], cross(edges[i][0], p[l][0] - p[i][0]))
                    && across(cross(edges[k][0], -a[0]), cross(edges[k][0], -b[0]))
                {
                    return Err(fail("self-intersecting initial section"));
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{loft, LoftOptions};
    use vcad_kernel_math::{Point2, Point3};
    use vcad_kernel_sketch::SketchSegment;

    fn section(z: f64, points: &[(f64, f64)]) -> SketchProfile {
        let p = |i: usize| {
            let (x, y) = points[i % points.len()];
            Point2::new(x, y)
        };
        SketchProfile::new(
            Point3::new(0., 0., z),
            Vec3::x(),
            Vec3::y(),
            (0..points.len())
                .map(|i| SketchSegment::Line {
                    start: p(i),
                    end: p(i + 1),
                })
                .collect(),
        )
        .unwrap()
    }

    #[test]
    fn positive_area_can_hide_a_crossing() {
        // Convex endpoints, but sides 0 and 2 intersect at half height.
        let bottom = section(0., &[(-2., -2.), (2., -2.), (2., 2.), (-2., 2.)]);
        let top = section(8., &[(4., 3.), (-4., 0.), (0., -4.), (3., 1.)]);
        let err = loft(&[bottom, top], LoftOptions::default()).unwrap_err();
        assert!(err.to_string().contains("nonincident"));
    }

    #[test]
    fn regular_concave_and_collinear_loops_remain_supported() {
        let points = [(0., 0.), (2., 0.), (4., 0.), (4., 4.), (2., 1.), (0., 4.)];
        let lower = section(0., &points);
        let upper = section(4., &points.map(|(x, y)| (2. * x + 1., 3. * y - 1.)));
        let solid = loft(&[lower, upper], LoftOptions::default()).unwrap();
        assert!(solid.topology.half_edges.values().all(|h| h.twin.is_some()));
    }

    #[test]
    fn double_root_in_later_interval_is_rejected() {
        let square = [(0., 0.), (2., 0.), (2., 2.), (0., 2.)];
        let lower = section(0., &square);
        let middle = section(3., &square);
        let top = section(10., &square.map(|(x, y)| (5. - 3. * x, 9. - 3. * y)));
        assert!(matches!(
            loft(&[lower, middle, top], LoftOptions::default()),
            Err(LoftError::InvalidProfile(2, _))
        ));
    }

    #[test]
    fn nonparallel_input_keeps_its_original_edge_correspondence() {
        let lower = SketchProfile::rectangle(Point3::origin(), Vec3::x(), Vec3::y(), 2., 2.);
        let upper = SketchProfile::rectangle(
            Point3::new(0., 0., 4.),
            Vec3::x(),
            Vec3::new(0., 1., 0.2),
            2.,
            2.,
        );
        let solid = loft(&[lower, upper], LoftOptions::default()).unwrap();
        assert_eq!(solid.topology.edges.len(), 12);
    }

    #[test]
    fn translated_loft_pairs_all_edges() {
        let ring =
            |z| SketchProfile::rectangle(Point3::new(1e10, 1e10, z), Vec3::y(), Vec3::x(), 2., 2.);
        let solid = loft(&[ring(0.), ring(8.)], LoftOptions::default()).unwrap();
        assert_eq!(solid.topology.edges.len(), 12);
        assert!(solid.topology.half_edges.values().all(|h| h.twin.is_some()));
        let face = solid.topology.faces.values().last().unwrap();
        let end = solid.geometry.surfaces[face.surface_index].normal(Point2::new(0., 0.));
        assert!(end.z > 0.9999);
    }
}
