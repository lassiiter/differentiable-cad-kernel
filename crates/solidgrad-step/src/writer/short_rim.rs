//! Recover the two supports of short chord runs left without twins by sewing.
use super::{Dir3, FaceId, HashMap, Point3, StepWriter, VertexId};

#[derive(Default)]
pub(super) struct OrphanFaces(HashMap<(VertexId, VertexId), Uses>);

enum Uses {
    One(FaceId),
    Two(FaceId, FaceId),
    Ambiguous,
}

impl OrphanFaces {
    // A reversed wall and its cap can traverse an edge in the same
    // direction. Match exact vertex IDs independently of loop order.
    pub(super) fn insert(&mut self, a: VertexId, b: VertexId, face: FaceId) {
        self.0
            .entry((a.min(b), a.max(b)))
            .and_modify(|uses| {
                *uses = match *uses {
                    Uses::One(other) if other != face => {
                        Uses::Two(other.min(face), other.max(face))
                    }
                    _ => Uses::Ambiguous,
                };
            })
            .or_insert(Uses::One(face));
    }

    fn pair(&self, a: VertexId, b: VertexId) -> Option<(FaceId, FaceId)> {
        match *self.0.get(&(a.min(b), a.max(b)))? {
            Uses::Two(f, g) => Some((f, g)),
            _ => None,
        }
    }
}

impl StepWriter<'_> {
    /// One to three chords are insufficient to distinguish an arc from a
    /// sparse polygon by point fitting. Require the same cap and cylinder
    /// along the whole run and a monotone turn through at most a quadrant.
    pub(super) fn short_rim(
        &self,
        vertices: &[VertexId],
        points: &[Point3],
    ) -> Option<(Point3, f64, Dir3)> {
        if !(2..=4).contains(&vertices.len()) || vertices.len() != points.len() {
            return None;
        }
        let pair = self.orphan_faces.pair(vertices[0], vertices[1])?;
        let arc = self.cap_arc(pair, points[0], *points.last()?)?;
        if vertices.len() > 2 {
            for (v, p) in vertices.windows(2).zip(points.windows(2)) {
                if self.orphan_faces.pair(v[0], v[1])? != pair {
                    return None;
                }
                let (_, _, normal) = self.cap_arc(pair, p[0], p[1])?;
                if normal.as_ref().dot(*arc.2.as_ref()) <= 0. {
                    return None;
                }
            }
        }
        Some(arc)
    }
}

/// A single marked span has no interior points to fit. Its two supports
/// determine the circle even below the ordinary world-space fit tolerance.
/// Recover only the short, transverse boundary of the four-edge strip.
pub(super) fn single_span(
    plane: &super::Plane,
    cyl: &super::CylinderSurface,
    p: Point3,
    q: Point3,
) -> Option<(Point3, f64, Dir3)> {
    let axis = *cyl.axis.as_ref();
    let r = cyl.radius;
    let scale = [p, q, cyl.center, plane.origin]
        .into_iter()
        .map(|x| (x - Point3::origin()).norm())
        .fold(r, f64::max);
    let error = 8. * f64::EPSILON * scale;
    if error > 1e-7 || error > 1e-6 * r || r <= 1e-6 || (q - p).norm() > 1e-6 {
        return None;
    }

    let center = cyl.center + axis * (p - cyl.center).dot(axis);
    let u = p - center;
    let v = q - center;
    let tilt = axis.cross(*plane.normal_dir.as_ref()).norm();
    if tilt > 64. * f64::EPSILON
        || plane.signed_distance(&center).abs() + r * tilt > error
        || [u, v]
            .iter()
            .any(|d| d.dot(axis).abs() > error || (d.norm() - r).abs() > error)
    {
        return None;
    }
    // Bound the uncertainty at both ends. OCCT resolves 1e-7 mm and
    // 1e-9 rad. The STEP reader treats <= 1e-10 rad as a full turn.
    let turn = u.cross(v).dot(axis);
    let min_width = 1e-7_f64.max(2e-9 * r) + 2. * error;
    (u.dot(v) > 0. && turn.abs() > min_width * r)
        .then(|| (center, r, Dir3::new_normalize(axis * turn.signum())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidgrad_geom::{CylinderSurface, Plane};
    use solidgrad_math::Vec3;

    #[test]
    fn one_step_rim_requires_two_resolved_points_on_both_supports() {
        let plane = Plane::xy();
        let cyl = CylinderSurface::new(1.);
        let p = Point3::new(1., 0., 0.);
        let t = 5e-7_f64;
        let q = Point3::new(t.cos(), t.sin(), 0.);
        for (a, b, sign) in [(p, q, 1.), (q, p, -1.)] {
            let (center, r, n) = single_span(&plane, &cyl, a, b).unwrap();
            assert_eq!(center, Point3::origin());
            assert_eq!(r, 1.);
            assert_eq!(n.as_ref().z, sign);
        }
        for bad in [p, q + Vec3::x() * 1e-10, q + Vec3::z() * 1e-10] {
            assert!(single_span(&plane, &cyl, p, bad).is_none());
        }
        let tilted = Plane::from_normal(p, Vec3::new(1e-8, 0., 1.));
        assert!(single_span(&tilted, &cyl, p, q).is_none());
    }

    #[test]
    fn one_step_rim_preserves_the_narrow_chart_at_tiny_angles() {
        let r = 1000.;
        let cyl = CylinderSurface::new(r);
        let p = Point3::new(r, 0., 0.);
        for t in [0.9e-10_f64, 1e-10, 1.1e-10, 5e-10, 1e-9] {
            let q = Point3::new(r * t.cos(), r * t.sin(), 0.);
            assert!(single_span(&Plane::xy(), &cyl, p, q).is_none());
        }
    }
}
