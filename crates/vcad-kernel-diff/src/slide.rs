//! Motion of spline grid samples tied to two vertices of the hole.
//! At a rim station x = S(q, theta), solve J q' = x' - S_theta.
//! Interior coordinates interpolate these rates, not world positions.
use crate::{DiffError, DualSurface, DualSurface2, SurfaceCotangent};
use vcad_kernel_geom::Surface;
use vcad_kernel_math::{Point2, Vec2, Vec3};
use vcad_kernel_tessellate::frozen::{FrozenError, FrozenPlan, RingRay};

fn inverse(s: &dyn Surface, uv: Point2) -> Result<[Vec3; 2], DiffError> {
    let (u, v) = (s.d_du(uv), s.d_dv(uv));
    let n = u.cross(v);
    let d = n.norm_squared();
    if !d.is_finite() || d < 1e-24 {
        return Err(DiffError::UnsupportedConstraint(s.surface_type()));
    }
    Ok([v.cross(n) / d, n.cross(u) / d])
}

fn solve([u, v]: [Vec3; 2], rhs: Vec3) -> Vec2 {
    Vec2::new(u.dot(rhs), v.dot(rhs))
}

pub(crate) fn first(
    ray: &RingRay,
    plan: &FrozenPlan,
    s: &dyn Surface,
    lift: &DualSurface,
    vel: &mut [Vec3],
) -> Result<(), DiffError> {
    let mut rate = [Vec2::new(0., 0.); 2];
    for (i, &uv) in ray.uv.iter().enumerate() {
        let (_, v) = lift.evaluate_with_velocity(uv);
        rate[i] = solve(inverse(s, uv)?, vel[ray.ends[i]] - v);
    }
    for sample in ray.samples(plan) {
        let (node, uv, w) = sample?;
        let q = ray.motion(rate, w);
        vel[node] += s.d_du(uv) * q.x + s.d_dv(uv) * q.y;
    }
    Ok(())
}

pub(crate) fn second(
    ray: &RingRay,
    plan: &FrozenPlan,
    s: &dyn Surface,
    lift: &DualSurface2,
    vel: &mut [Vec3],
    acc: &mut [Vec3],
) -> Result<(), DiffError> {
    let DualSurface2::BSpline(patch) = lift else {
        return Err(FrozenError::RecipeOutOfRange.into());
    };
    let mut rate = [Vec2::new(0., 0.); 2];
    let mut curvature = rate;
    for (i, &uv) in ray.uv.iter().enumerate() {
        let (_, v, a) = lift.evaluate_with_acceleration(uv);
        let inv = inverse(s, uv)?;
        let q = solve(inv, vel[ray.ends[i]] - v);
        let [_, _, total] = crate::implicit::sliding_partials(patch, uv.x, uv.y, q.x, q.y, a);
        rate[i] = q;
        curvature[i] = solve(inv, acc[ray.ends[i]] - total);
    }
    for sample in ray.samples(plan) {
        let (node, uv, w) = sample?;
        let q = ray.motion(rate, w);
        let r = ray.motion(curvature, w);
        let [u, v, total] =
            crate::implicit::sliding_partials(patch, uv.x, uv.y, q.x, q.y, acc[node]);
        vel[node] += u * q.x + v * q.y;
        acc[node] = total + u * r.x + v * r.y;
    }
    Ok(())
}

pub(crate) fn reverse(
    ray: &RingRay,
    plan: &FrozenPlan,
    s: &dyn Surface,
    weights: &mut [Vec3],
    cot: &mut SurfaceCotangent,
) -> Result<(), DiffError> {
    let mut sum = Vec2::new(0., 0.);
    for sample in ray.samples(plan) {
        let (node, uv, w) = sample?;
        let g = weights[node];
        sum.x += s.d_du(uv).dot(g) * w[0];
        sum.y += s.d_dv(uv).dot(g) * w[1];
    }
    for (i, &uv) in ray.uv.iter().enumerate() {
        let [u, v] = inverse(s, uv)?;
        let g = (u * sum.x + v * sum.y) * [1. - ray.fraction, ray.fraction][i];
        // The same world motion on both sides of x - S must cancel.
        weights[ray.ends[i]] += g;
        cot.translate -= g;
        crate::adjoint::accumulate_parametric_uv(s, uv.x, uv.y, -g, cot)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        evaluate_with_pullback, evaluate_with_second_derivative, ParamSeeding, SecondOrderSeeding,
        SurfaceSeed,
    };
    use vcad_kernel::Solid;
    use vcad_kernel_math::Point3;
    use vcad_kernel_nurbs::BSplineSurface;
    use vcad_kernel_primitives::{make_cube, BRepSolid};
    use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

    fn cut(t: f64) -> BRepSolid {
        let mut stock = make_cube(12., 10., 8.);
        let mut net = Vec::new();
        for j in 0..3 {
            for i in 0..3 {
                let rise = if i == 1 && j == 1 { 4. + t } else { 0. };
                net.push(Point3::new(i as f64 * 6., j as f64 * 5., 8. + rise));
            }
        }
        let u = vec![-2., -2., -2., 3., 3., 3.];
        let v = vec![1., 1., 1., 4., 4., 4.];
        stock.geometry.surfaces[1] = Box::new(BSplineSurface::new(net, 3, 3, u, v, 2, 2));
        let tool = Solid::cylinder(2. + t, 18., 64).translate(2.1 + t, 7.9, -1.);
        let body = Solid::from_brep(stock).difference(&tool);
        assert_eq!(body.why_not_brep(), None);
        body.as_brep().unwrap().clone()
    }

    #[test]
    fn near_corner_rays_follow_combined_motion() {
        let b = cut(0.);
        let params = TessellationParams::from_segments(24);
        let plan = capture_plan(&b, &params).unwrap();
        assert_eq!(plan.ring_rays().count(), 96);
        let mut seed = ParamSeeding::new();
        seed.seed(
            1,
            SurfaceSeed::BSplineControlPoint {
                index: 4,
                velocity: Vec3::z(),
            },
        );
        seed.seed(6, SurfaceSeed::CylinderRadius { rate: 1. });
        seed.seed(
            6,
            SurfaceSeed::Translate {
                velocity: Vec3::x(),
            },
        );
        let jet = SecondOrderSeeding::linear(seed);
        let mesh = evaluate_with_second_derivative(&b, &plan, &jet).unwrap();
        let h = 0.0005;
        let [lo, hi] = [-h, h].map(|t| {
            let fresh = capture_plan(&cut(t), &params).unwrap();
            assert_eq!(plan.triangles, fresh.triangles);
            fresh.base_positions
        });
        let weights: Vec<_> = (0..lo.len())
            .map(|i| {
                let t = i as f64;
                Vec3::new(t.sin(), t.cos(), (t * 2.).sin())
            })
            .collect();
        let pull = evaluate_with_pullback(&b, &plan, &weights).unwrap();
        let mut projected = 0.;
        for (i, &p) in plan.base_positions.iter().enumerate() {
            let vel = (hi[i] - lo[i]) / (2. * h);
            let acc = ((hi[i] - p) + (lo[i] - p)) / (h * h);
            assert!((vel - mesh.velocities[i]).norm() < 1e-7);
            assert!((acc - mesh.accelerations[i]).norm() < 1e-6);
            projected += weights[i].dot(vel);
        }
        assert!((projected - pull.contract_checked(&jet.velocity).unwrap()).abs() < 1e-6);
    }
}
