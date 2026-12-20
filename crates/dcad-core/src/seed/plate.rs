//! Integrate a certified through-drilled plate in its material frame.
//! The Boolean and rim builders certify intact stock and independent voids.
//! The checks below restrict the stock further to a rectangular extrusion,
//! optionally with four identical quarter circles along the drill direction.
use super::{
    seeding_to_derivs, BRepSolid, ConeSurface, CoreError, CylinderSurface, DVec3, ParamSeeding,
    Plane, SurfDeriv, TorusSurface, Vec3, D,
};
use std::f64::consts::PI;

const EPS: f64 = 1e-10;
fn scalar(x: f64) -> D {
    D::new(x, 0.)
}

pub(crate) fn moments(b: &BRepSolid, seed: Option<&ParamSeeding>) -> Result<[D; 4], CoreError> {
    let rates = seed.map(|s| seeding_to_derivs(b, s));
    integrate(b, rates.as_deref())
        .filter(|v| v[0].real > 0. && v.iter().all(|x| x.real.is_finite() && x.dual.is_finite()))
        .ok_or_else(|| CoreError::InvalidSpec(
            "plate_moments requires a certified rectangular or vertically rounded plate with one or two independent through bores and at most one supported rim finish per bore".into(),
        ))
}

fn integrate(b: &BRepSolid, rates: Option<&[SurfDeriv]>) -> Option<[D; 4]> {
    let t = &b.topology;
    let first = t.rounded_bore.or_else(|| t.bore_finish.map(|f| f[1]))?;
    let walls = || std::iter::once(first).chain(t.additional_rounded_bores.iter().copied());
    let surface = |i: usize| b.geometry.surfaces[i].as_any();
    let cylinder = |i| surface(i).downcast_ref::<CylinderSurface>();
    let zero = SurfDeriv::default();
    let rate = |i: usize| rates.map_or(&zero, |ds| &ds[i]);
    let drill = cylinder(first)?;
    let z = *drill.axis.as_ref();
    let mut planes = Vec::new();
    let mut corners = Vec::new();
    for face in t.faces.values() {
        let i = face.surface_index;
        if walls().any(|j| i == j) || t.bore_finishes().any(|f| i == f[2]) {
            continue;
        }
        if let Some(p) = surface(i).downcast_ref::<Plane>() {
            planes.push((p, rate(i)));
        } else {
            corners.push((cylinder(i)?, rate(i)));
        }
    }
    if planes.len() != 6 || !matches!(corners.len(), 0 | 4) || walls().count() > 2 {
        return None;
    }
    let x = planes
        .iter()
        .map(|(p, _)| *p.normal_dir.as_ref())
        .find(|n| n.dot(z).abs() < EPS)?;
    let y = z.cross(x).normalize();
    let axes = [x, y, z];
    // Measure opposite supports relative to a nearby point. Their midplanes
    // intersect at C. At C the normal velocity is insensitive to tangential
    // shifts of the plane origins, including in a rotating assembly.
    let origin = drill.center;
    let mut center = origin;
    let mut pairs = Vec::new();
    for (i, n) in axes.into_iter().enumerate() {
        let mut sides = planes
            .iter()
            .filter(|(p, _)| p.normal_dir.as_ref().cross(n).norm() < EPS);
        let mut a = sides.next()?;
        let mut b = sides.next()?;
        if i == 2
            && [a, b]
                .iter()
                .any(|(_, d)| (d.omega - rate(first).omega).cross(z).norm() > EPS)
        {
            return None;
        }
        if (b.0.origin - a.0.origin).dot(n) < 0. {
            std::mem::swap(&mut a, &mut b);
        }
        center = center + n * (0.5 * ((a.0.origin - origin) + (b.0.origin - origin)).dot(n));
        pairs.push((a, b));
    }
    let mut velocity = Vec3::default();
    let mut extents = [scalar(0.); 3];
    for (i, (lo, hi)) in pairs.into_iter().enumerate() {
        let n = axes[i];
        let speed = |p: &Plane, d: &SurfDeriv| (d.vel + d.omega.cross(center - p.origin)).dot(n);
        let a = speed(lo.0, lo.1);
        let b = speed(hi.0, hi.1);
        velocity += n * ((a + b) * 0.5);
        extents[i] = D::new((hi.0.origin - lo.0.origin).dot(n), b - a);
    }
    let [width, depth, height] = extents;
    let mut corner = scalar(0.);
    let mut seen = 0;
    for (c, d) in corners {
        let p = c.center - center;
        let (u, v) = (p.dot(x), p.dot(y));
        let quadrant = 1 << (2 * usize::from(u > 0.) + usize::from(v > 0.));
        if seen & quadrant != 0
            || c.axis.as_ref().cross(z).norm() > EPS
            || (seen != 0
                && ((corner.real - c.radius).abs() > EPS || (corner.dual - d.cyl_r).abs() > EPS))
            || (width.real * 0.5 - u.abs() - c.radius).abs() > 1e-8
            || (depth.real * 0.5 - v.abs() - c.radius).abs() > 1e-8
        {
            return None;
        }
        seen |= quadrant;
        corner = D::new(c.radius, d.cyl_r);
    }
    let mut volume = height * (width * depth - scalar(4. - PI) * corner * corner);
    let mut offset = DVec3::from_arr([scalar(0.); 3]);
    for i in walls() {
        let c = cylinder(i)?;
        let d = rate(i);
        let axis = *c.axis.as_ref();
        if axis.cross(z).norm() > EPS || (d.omega - rate(first).omega).cross(z).norm() > EPS {
            return None;
        }
        // P is the intersection of the moving drill line and stock midplane.
        let p = c.center + axis * (center - c.center).dot(axis);
        let on_line = d.vel + d.omega.cross(p - c.center);
        let dp = on_line + axis * (velocity + d.omega.cross(p - center) - on_line).dot(axis);
        let r = D::new(c.radius, d.cyl_r);
        let mut removed = scalar(PI) * r * r * height;
        if let Some([_, _, band]) = t.bore_finishes().find(|f| f[1] == i) {
            let db = rate(band);
            let (n, size, round) = if let Some(torus) = surface(band).downcast_ref::<TorusSurface>()
            {
                (
                    *torus.axis.as_ref(),
                    D::new(torus.minor_radius, db.torus_min),
                    true,
                )
            } else {
                let cone = surface(band).downcast_ref::<ConeSurface>()?;
                let n = *cone.axis.as_ref();
                let rise = D::new((p - cone.apex).dot(n), (dp - db.vel).dot(n));
                (n, rise + height * scalar(0.5) - r, false)
            };
            if n.cross(z).norm() > EPS || size.real <= 0. || size.real >= height.real {
                return None;
            }
            let (extra, inward) = annulus(r, size, round);
            let normal = DVec3::from_real_dual(n, db.omega.cross(n));
            offset = offset.add(normal.scale(inward - height * scalar(0.5) * extra));
            removed = removed + extra;
        }
        volume = volume - removed;
        offset = offset.add(DVec3::from_real_dual(center - p, velocity - dp).scale(removed));
    }
    let m = DVec3::from_real_dual(center.coords(), velocity)
        .scale(volume)
        .add(offset);
    Some([volume, m.x, m.y, m.z])
}

/// Excess void beyond the cylindrical stem and its first depth moment
/// measured inward from the finished cap. For depth c*u the added width
/// is c*w, where w = 1-u or 1-sqrt(1-(1-u)^2). Integrate w, w², u*w, u*w².
fn annulus(r: D, c: D, round: bool) -> (D, D) {
    let [a, b, f, g] = if round {
        [
            1. - PI / 4.,
            5. / 3. - PI / 2.,
            5. / 6. - PI / 4.,
            19. / 12. - PI / 2.,
        ]
    } else {
        [0.5, 1. / 3., 1. / 6., 1. / 12.]
    };
    let area = scalar(PI) * c * c;
    (
        area * (scalar(2. * a) * r + scalar(b) * c),
        area * c * (scalar(2. * f) * r + scalar(g) * c),
    )
}
