//! Transport uniform angular samples with both trim endpoints. Differentiate
//! the same signed-angle interpolation used for replay, including wall tilt.
use crate::{
    lift_surface, lift_surface_second, DiffError, DualSurface, DualSurface2, SurfaceCotangent,
    SurfaceSeed,
};
use tang::Dual;
use vcad_kernel_geom::Surface;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::frozen::{CanonicalIndex, FrozenError, RimSample};

pub(crate) fn support<'a>(
    brep: &'a BRepSolid,
    ci: &CanonicalIndex,
    s: RimSample,
) -> Result<(usize, &'a dyn Surface), DiffError> {
    let id = *ci
        .faces
        .get(s.wall as usize)
        .ok_or(FrozenError::RecipeOutOfRange)?;
    let index = brep.topology.faces[id].surface_index;
    Ok((index, brep.geometry.surfaces[index].as_ref()))
}

pub(crate) fn first(
    s: RimSample,
    wall: &dyn Surface,
    seeds: &[SurfaceSeed],
    p: [Point3; 2],
    v: [Vec3; 2],
) -> Result<(Point3, Vec3), DiffError> {
    let DualSurface::Cylinder(c) = lift_surface(wall, seeds)? else {
        return Err(FrozenError::RecipeOutOfRange.into());
    };
    let ends = [0, 1].map(|i| {
        tang::Point3::new(
            Dual::new(p[i].x, v[i].x),
            Dual::new(p[i].y, v[i].y),
            Dual::new(p[i].z, v[i].z),
        )
    });
    let q = s.point(&c, ends);
    Ok((
        Point3::new(q.x.real, q.y.real, q.z.real),
        Vec3::new(q.x.dual, q.y.dual, q.z.dual),
    ))
}

pub(crate) fn second(
    s: RimSample,
    wall: &dyn Surface,
    seeds: [&[SurfaceSeed]; 2],
    ends: [(Point3, Vec3, Vec3); 2],
) -> Result<(Point3, Vec3, Vec3), DiffError> {
    let DualSurface2::Cylinder(c) = lift_surface_second(wall, seeds[0], seeds[1])? else {
        return Err(FrozenError::RecipeOutOfRange.into());
    };
    let pack = |x, v, a| Dual::new(Dual::new(x, v), Dual::new(v, a));
    let q = s.point(
        &c,
        ends.map(|(p, v, a)| {
            tang::Point3::new(
                pack(p.x, v.x, a.x),
                pack(p.y, v.y, a.y),
                pack(p.z, v.z, a.z),
            )
        }),
    );
    Ok((
        Point3::new(q.x.real.real, q.y.real.real, q.z.real.real),
        Vec3::new(q.x.real.dual, q.y.real.dual, q.z.real.dual),
        Vec3::new(q.x.dual.dual, q.y.dual.dual, q.z.dual.dual),
    ))
}

// Transpose the local Jacobian by exact dual basis evaluation. Radius
// enters through the endpoints. Only the axis line enters directly.
pub(crate) fn scatter(
    s: RimSample,
    wall: &dyn Surface,
    p: [Point3; 2],
    weights: &mut [Vec3],
    cot: &mut SurfaceCotangent,
) -> Result<(), DiffError> {
    let w = weights[s.node];
    weights[s.node] = Vec3::zeros();
    let z = Vec3::zeros();
    for e in [Vec3::x(), Vec3::y(), Vec3::z()] {
        let pull =
            |seeds: &[SurfaceSeed], v| Ok::<_, DiffError>(w.dot(first(s, wall, seeds, p, v)?.1));
        weights[s.ends[0]] += e * pull(&[], [e, z])?;
        weights[s.ends[1]] += e * pull(&[], [z, e])?;
        cot.translate += e * pull(&[SurfaceSeed::Translate { velocity: e }], [z, z])?;
        cot.rotate += e * pull(
            &[SurfaceSeed::Rotate {
                angular_velocity: e,
            }],
            [z, z],
        )?;
    }
    Ok(())
}
