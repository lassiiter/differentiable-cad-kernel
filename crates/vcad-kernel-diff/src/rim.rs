//! Transport angular samples with both trim endpoints. Differentiate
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

// Transpose ConeRay::point. All dependence on cap scale, translation
// and orientation enters through the three cap anchors.
pub(crate) fn scatter_cone(
    s: vcad_kernel_tessellate::frozen::ConeRay,
    positions: &[Point3],
    weights: &mut [Vec3],
) {
    let [l, r, b, p] = s.inputs.map(|i| positions[i]);
    let y = (r - l) * 0.5;
    let center = l + y;
    let x = center - b;
    let v = p - center;
    let (a, d) = (v.dot(x), v.dot(y));
    let (sin, cos) = (s.weight * d.atan2(a) + s.offset).sin_cos();
    let w = weights[s.node];
    let m = s.weight * w.dot(y * cos - x * sin) / (a * a + d * d);
    let (da, dd) = (-m * d, m * a);
    let dx = w * cos + v * da;
    let dy = w * sin + v * dd;
    let dv = x * da + y * dd;
    let dc = w + dx - dv;
    let [left, right, back, station] = s.inputs;
    weights[s.node] = Vec3::zeros();
    weights[left] += (dc - dy) * 0.5;
    weights[right] += (dc + dy) * 0.5;
    weights[back] -= dx;
    weights[station] += dv;
}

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

// Transpose the local Jacobian. For ordinary rim samples use dual bases. Radius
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
    if s.helical {
        let cylinder = wall
            .as_any()
            .downcast_ref::<vcad_kernel_geom::CylinderSurface>()
            .ok_or(FrozenError::RecipeOutOfRange)?;
        return scatter_helical(s, cylinder, p, w, weights, cot);
    }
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

// A helical station inherits its radius from a. Its azimuth and height
// are affine in both endpoint coordinates. Pull these three scalars back
// directly, avoiding twelve lifted evaluations per interior station.
fn scatter_helical(
    s: RimSample,
    wall: &vcad_kernel_geom::CylinderSurface,
    p: [Point3; 2],
    w: Vec3,
    weights: &mut [Vec3],
    cot: &mut SurfaceCotangent,
) -> Result<(), DiffError> {
    let axis = *wall.axis.as_ref();
    let [a, b] = p.map(|x| x - wall.center);
    let q = s.point(wall, p) - wall.center;
    let radial = |v: Vec3| v - axis * v.dot(axis);
    let (u, v) = (radial(a), radial(b));
    let (uu, vv) = (u.dot(u), v.dot(v));
    if !(uu > 0. && vv > 0.) {
        return Err(FrozenError::RecipeOutOfRange.into());
    }
    let angular = w.dot(axis.cross(q));
    let axial = axis * w.dot(axis);
    let f = s.fraction;
    let da = u * (w.dot(radial(q)) / uu) + (axis.cross(u) * (angular / uu) + axial) * (1. - f);
    let db = (axis.cross(v) * (angular / vv) + axial) * f;
    weights[s.ends[0]] += da;
    weights[s.ends[1]] += db;

    // Translating or rotating the wall and both endpoints together
    // carries q rigidly. SurfaceSeed::Rotate fixes the cylinder center.
    cot.translate += w - da - db;
    cot.rotate += q.cross(w) - a.cross(da) - b.cross(db);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_geom::CylinderSurface;

    #[test]
    fn helical_transpose_matches_all_dual_bases() {
        let wall =
            CylinderSurface::with_axis(Point3::new(1., -2., 4.), Vec3::new(3., -4., 1.), 2.5);
        let z = *wall.axis.as_ref();
        let u = *wall.ref_dir.as_ref();
        let point = |angle: f64, height: f64| {
            wall.center + z * height + (u * angle.cos() + z.cross(u) * angle.sin()) * wall.radius
        };
        let w = Vec3::new(0.6, -0.2, 0.9);
        for turn in [-2.9, -0.2, 0., 1e-8, 0.4, 2.7] {
            let p = [point(3., -1.), point(3. + turn, 7.)];
            for fraction in [0.2, 0.5, 2. / 3.] {
                let s = RimSample {
                    node: 2,
                    ends: [0, 1],
                    wall: 0,
                    fraction,
                    sweep_sign: 0,
                    pair: None,
                    helical: true,
                };
                let zero = Vec3::zeros();
                let mut weights = [zero, zero, w];
                let mut cot = SurfaceCotangent::default();
                scatter(s, &wall, p, &mut weights, &mut cot).unwrap();
                assert_eq!(weights[2], zero);
                for e in [Vec3::x(), Vec3::y(), Vec3::z()] {
                    let check = |seeds: &[SurfaceSeed], v, got: Vec3| {
                        let expected = w.dot(first(s, &wall, seeds, p, v).unwrap().1);
                        assert!((expected - e.dot(got)).abs() < 1e-12);
                    };
                    check(&[], [e, zero], weights[0]);
                    check(&[], [zero, e], weights[1]);
                    check(
                        &[SurfaceSeed::Translate { velocity: e }],
                        [zero, zero],
                        cot.translate,
                    );
                    check(
                        &[SurfaceSeed::Rotate {
                            angular_velocity: e,
                        }],
                        [zero, zero],
                        cot.rotate,
                    );
                }
            }
        }
    }
}
