//! Recover the direction of a straight intersection when subtracting two
//! distant STEP endpoints would lose angular accuracy.

use super::*;

impl StepWriter<'_> {
    pub(super) fn plane_intersection_direction(
        &self,
        edge: EdgeId,
        start: Point3,
        end: Point3,
    ) -> Option<Dir3> {
        let scale = start.x.abs().max(start.y.abs()).max(start.z.abs());
        if f64::EPSILON * scale <= 1e-7 {
            return None;
        }
        let topo = &self.solid.topology;
        let plane = |face: FaceId| {
            self.solid.geometry.surfaces[topo.faces[face].surface_index]
                .as_any()
                .downcast_ref::<Plane>()
        };
        let (a, b) = topo.edge_faces(edge);
        recover(plane(a?)?, plane(b?)?, start, end, scale)
    }
}

fn recover(a: &Plane, b: &Plane, start: Point3, end: Point3, scale: f64) -> Option<Dir3> {
    let delta = end - start;
    let along = a.normal_dir.as_ref().cross(*b.normal_dir.as_ref());
    let len = delta.norm();
    if len <= 1e-9 || along.norm() < 1e-6 {
        return None;
    }
    // Bound disagreement in mm along the whole segment. The direction
    // correction is also limited to one microradian, even for short edges.
    let tol = (8. * f64::EPSILON * scale).min(1e-5).min(len * 1e-6);
    let axis = along.normalize();
    if delta.cross(axis).norm() > tol {
        return None;
    }
    for plane in [a, b] {
        for p in [start, end] {
            if (p - plane.origin).dot(*plane.normal_dir.as_ref()).abs() > tol {
                return None;
            }
        }
    }
    Some(Dir3::new_normalize(if delta.dot(axis) > 0. {
        along
    } else {
        -along
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recover_intersection_only_for_resolved_supports_and_consistent_endpoints() {
        let start = Point3::new(1e9, 2e9, -3e9);
        let end = start + Vec3::new(8., 7e-7, -3e-7);
        let a = Plane::from_normal(start, Vec3::y());
        let b = Plane::from_normal(start, Vec3::z());
        assert_eq!(
            *recover(&a, &b, start, end, 3e9).unwrap().as_ref(),
            Vec3::x()
        );
        assert_eq!(
            *recover(&b, &a, end, start, 3e9).unwrap().as_ref(),
            -Vec3::x()
        );
        let other = Plane::from_normal(start + Vec3::z() * 0.001, Vec3::z());
        let near = Plane::from_normal(start, Vec3::y() + Vec3::z() * 1e-9);
        assert!(recover(&a, &other, start, end, 3e9).is_none());
        assert!(recover(&a, &near, start, end, 3e9).is_none());
        assert!(recover(&a, &b, start, start, 3e9).is_none());
        assert!(recover(&a, &b, start, end + Vec3::y() * 1e-4, 3e9).is_none());
    }
}
