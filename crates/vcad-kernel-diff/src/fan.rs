//! Differentiate the projected mean of the rim of a narrow cylindrical face.
use crate::{
    lift_surface, lift_surface_second, DiffError, DualSurface, DualSurface2, SurfaceCotangent,
    SurfaceSeed,
};
use tang::Dual;
use vcad_kernel_geom::{CylinderSurface, Surface};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::frozen::{cylinder_fan_point, CanonicalIndex, FrozenError};

pub(crate) fn support<'a>(
    brep: &'a BRepSolid,
    ci: &CanonicalIndex,
    slot: u32,
) -> Result<(usize, &'a dyn Surface), DiffError> {
    let id = *ci
        .faces
        .get(slot as usize)
        .ok_or(FrozenError::RecipeOutOfRange)?;
    let idx = brep.topology.faces[id].surface_index;
    Ok((idx, brep.geometry.surfaces[idx].as_ref()))
}

pub(crate) fn first(
    wall: &dyn Surface,
    seeds: &[SurfaceSeed],
    p: Point3,
    v: Vec3,
) -> Result<(Point3, Vec3), DiffError> {
    let DualSurface::Cylinder(c) = lift_surface(wall, seeds)? else {
        return Err(FrozenError::RecipeOutOfRange.into());
    };
    let mean = tang::Point3::new(
        Dual::new(p.x, v.x),
        Dual::new(p.y, v.y),
        Dual::new(p.z, v.z),
    );
    let q = cylinder_fan_point(&c, mean)?;
    Ok((
        Point3::new(q.x.real, q.y.real, q.z.real),
        Vec3::new(q.x.dual, q.y.dual, q.z.dual),
    ))
}

pub(crate) fn second(
    wall: &dyn Surface,
    seeds: [&[SurfaceSeed]; 2],
    p: Point3,
    v: Vec3,
    a: Vec3,
) -> Result<(Point3, Vec3, Vec3), DiffError> {
    let DualSurface2::Cylinder(c) = lift_surface_second(wall, seeds[0], seeds[1])? else {
        return Err(FrozenError::RecipeOutOfRange.into());
    };
    let pack = |x, v, a| Dual::new(Dual::new(x, v), Dual::new(v, a));
    let mean = tang::Point3::new(
        pack(p.x, v.x, a.x),
        pack(p.y, v.y, a.y),
        pack(p.z, v.z, a.z),
    );
    let q = cylinder_fan_point(&c, mean)?;
    Ok((
        Point3::new(q.x.real.real, q.y.real.real, q.z.real.real),
        Vec3::new(q.x.real.dual, q.y.real.dual, q.z.real.dual),
        Vec3::new(q.x.dual.dual, q.y.dual.dual, q.z.dual.dual),
    ))
}

// With the wall fixed the axial component passes through unchanged,
// the radial component vanishes, and the tangent scales by R/r.
// Under a joint rigid motion the output follows the same motion.
// Subtract the mean's contribution to get the wall-only pullback.
pub(crate) fn pullback(
    surface: &dyn Surface,
    mean: Point3,
    w: Vec3,
    cot: &mut SurfaceCotangent,
) -> Result<Vec3, DiffError> {
    let wall = surface
        .as_any()
        .downcast_ref::<CylinderSurface>()
        .ok_or(FrozenError::RecipeOutOfRange)?;
    let q = cylinder_fan_point(wall, mean)?;
    let z = *wall.axis.as_ref();
    let d = mean - wall.center;
    let radial = d - z * z.dot(d);
    let r = radial.norm();
    let n = radial / r;
    let t = z.cross(n);
    let g = z * z.dot(w) + t * (t.dot(w) * wall.radius / r);
    cot.radius += n.dot(w);
    cot.translate += w - g;
    cot.rotate += (q - wall.center).cross(w) - d.cross(g);
    Ok(g)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inclined_fan_transposes_all_wall_and_mean_seeds() {
        let wall =
            CylinderSurface::with_axis(Point3::new(4., -3., 1.), Vec3::new(1., 2., -3.), 2.5);
        let p = wall.center + *wall.axis.as_ref() * 7. + *wall.ref_dir.as_ref() * 2.47;
        let w = Vec3::new(0.27, -0.9, 0.45);
        let mut cot = SurfaceCotangent::default();
        let g = pullback(&wall, p, w, &mut cot).unwrap();
        let check = |seeds: &[SurfaceSeed], v: Vec3, expected: f64| {
            let (_, dp) = first(&wall, seeds, p, v).unwrap();
            assert!((w.dot(dp) - expected).abs() < 1e-12);
        };
        for e in [Vec3::x(), Vec3::y(), Vec3::z()] {
            check(&[], e, g.dot(e));
            check(
                &[SurfaceSeed::Translate { velocity: e }],
                Vec3::zeros(),
                cot.translate.dot(e),
            );
            check(
                &[SurfaceSeed::Rotate {
                    angular_velocity: e,
                }],
                Vec3::zeros(),
                cot.rotate.dot(e),
            );
        }
        check(
            &[SurfaceSeed::CylinderRadius { rate: 1. }],
            Vec3::zeros(),
            cot.radius,
        );
        assert!(cylinder_fan_point(&wall, wall.center).is_err());
    }

    #[test]
    fn projected_mean_has_angular_acceleration() {
        // The mean travels on a straight tangent line. Projecting it
        // onto the wall introduces centripetal acceleration.
        let wall = CylinderSurface::new(3.);
        let mean = Point3::new(2.9, 0., 4.);
        let speed = Vec3::new(0., 2., -0.3);
        let (p, v, a) = second(&wall, [&[], &[]], mean, speed, Vec3::zeros()).unwrap();
        assert!((p - Point3::new(3., 0., 4.)).norm() < 1e-12);
        assert!((v - Vec3::new(0., 6. / 2.9, -0.3)).norm() < 1e-12);
        assert!((a - Vec3::new(-12. / 2.9_f64.powi(2), 0., 0.)).norm() < 1e-12);
    }
}
