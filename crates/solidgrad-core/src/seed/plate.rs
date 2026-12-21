//! Integrate a certified drilled plate in its material frame.
//! The Boolean and rim builders certify intact stock and independent voids.
//! The checks below restrict the stock further to a rectangular extrusion,
//! optionally with four identical quarter circles along the drill direction.
pub(crate) mod drilled_inertia;
pub(crate) mod trimmed;

use super::{
    seeding_to_derivs, BRepSolid, ConeSurface, CoreError, CylinderSurface, DVec3, ParamSeeding,
    Plane, SurfDeriv, TorusSurface, Vec3, D,
};
use std::f64::consts::PI;

const EPS: f64 = 1e-10;
fn scalar(x: f64) -> D {
    D::new(x, 0.)
}

pub(crate) fn moments(
    b: &BRepSolid,
    seed: Option<&ParamSeeding>,
    trimmed: Option<trimmed::Trim>,
) -> Result<[D; 4], CoreError> {
    let rates = seed.map(|s| seeding_to_derivs(b, s));
    let value = if let Some(trim) = trimmed {
        trimmed::integrate(b, rates.as_deref(), trim)
    } else {
        integrate(b, rates.as_deref())
    };
    value
        .filter(|v| v[0].real > 0. && v.iter().all(|x| x.real.is_finite() && x.dual.is_finite()))
        .ok_or_else(|| {
            let message = match trimmed {
                Some(trimmed::Trim::Prism) => "plate_moments requires a convex perpendicular sketch prism with compatible surface motion",
                Some(trimmed::Trim::Retained) => "plate_moments requires a closed, consistently oriented through arc intersection with compatible surface motion",
                _ => "plate_moments requires a certified rectangular or vertically rounded plate with supported independent through bores, complete cylindrical cavities or a supported through arc cut",
            };
            CoreError::InvalidSpec(message.into())
        })
}

pub(crate) fn is_certified_drilled(b: &BRepSolid) -> bool {
    drilled_inertia::is_certified(b)
}

pub(crate) fn inertia(
    b: &BRepSolid,
    seed: Option<&ParamSeeding>,
    trimmed: Option<trimmed::Trim>,
) -> Result<[D; 6], CoreError> {
    let rates = seed.map(|s| seeding_to_derivs(b, s));
    let value = match trimmed {
        Some(trim) => trimmed::inertia::integrate(b, rates.as_deref(), trim),
        None => drilled_inertia::integrate(b, rates.as_deref()),
    };
    value.ok_or_else(|| {
        CoreError::InvalidSpec(
            "plate_inertia requires a certified perpendicular line and arc section or certified drilled plate with compatible motion".into(),
        )
    })
}

fn integrate(b: &BRepSolid, rates: Option<&[SurfDeriv]>) -> Option<[D; 4]> {
    let t = &b.topology;
    let first = t
        .plate_segments
        .first()
        .map(|s| s[0])
        .or(t.rounded_bore)
        .or_else(|| t.bore_finish.map(|f| f[1]))?;
    let walls = || {
        t.plate_segments
            .iter()
            .map(|&[i, lo, hi]| (i, Some([lo, hi])))
            .chain(
                std::iter::once(first)
                    .chain(t.additional_rounded_bores.iter().copied())
                    .filter(|_| t.plate_segments.is_empty())
                    .map(|i| (i, None)),
            )
    };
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
        if t.drilled_chain
            .is_some_and(|q| i >= q.base && i < q.base + 8)
            || t.exterior_blend.is_some_and(|f| f[2] == i)
            || (!t.plate_segments.is_empty()
                && face.orientation == solidgrad_topo::Orientation::Reversed)
            || walls().any(|(j, _)| i == j)
            || t.bore_finishes().any(|f| i == f[2])
        {
            continue;
        }
        if let Some(p) = surface(i).downcast_ref::<Plane>() {
            planes.push((p, rate(i)));
        } else {
            corners.push((cylinder(i)?, rate(i)));
        }
    }
    if planes.len() != 6 || !matches!(corners.len(), 0 | 4) {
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
    let treatment = t
        .exterior_blend
        .or_else(|| t.drilled_chain.map(|q| [q.cap, q.sides[0], q.base]));
    if let Some([a, b, strip]) = treatment {
        // Each cross-section is a right triangle or a square minus
        // a quarter disk. Its centroid moves inward along both normals.
        let normal = |i| {
            let n = *surface(i).downcast_ref::<Plane>()?.normal_dir.as_ref();
            Some(DVec3::from_real_dual(n, rate(i).omega.cross(n)))
        };
        let (na, nb) = (normal(a)?, normal(b)?);
        let j = axes.iter().position(|&n| nb.real().cross(n).norm() < EPS)?;
        if j > 1 || na.real().cross(z).norm() > EPS {
            return None;
        }
        let length = extents[1 - j];
        let edge = na
            .scale(height)
            .add(nb.scale(extents[j]))
            .scale(scalar(0.5));
        let bisector = na.add(nb);
        let ds = rate(strip);
        let (c, area, moment) = if let Some(cyl) = cylinder(strip) {
            (
                D::new(cyl.radius, ds.cyl_r),
                1. - PI / 4.,
                5. / 6. - PI / 4.,
            )
        } else {
            let bevel = surface(strip).downcast_ref::<Plane>()?;
            let from_plane = DVec3::from_real_dual(center - bevel.origin, velocity - ds.vel);
            (bisector.dot(edge.add(from_plane)), 0.5, 1. / 6.)
        };
        if c.real <= 0. {
            return None;
        }
        if t.drilled_chain.is_some() {
            // Insetting all eight runs by t removes P*t - pi*t² of
            // cross-sectional area, until a corner reaches zero radius.
            if c.real >= corner.real {
                return None;
            }
            let perimeter = scalar(2.) * (width + depth - scalar(4. - PI) * corner);
            let (removed, inward) =
                section_integrals(perimeter, scalar(-PI), c, cylinder(strip).is_some());
            offset = na.scale(inward - height * scalar(0.5) * removed);
            volume = volume - removed;
        } else {
            let removed = length * c * c * scalar(area);
            let inward = length * c * c * c * scalar(moment);
            offset = bisector.scale(inward).sub(edge.scale(removed));
            volume = volume - removed;
        }
    }
    for (i, span) in walls() {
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
        // Relative to P, both endpoints slide along the same rotating
        // line. Use the plane speed at P, not at its arbitrary origin.
        let mut relative = DVec3::from_real_dual(center - p, velocity - dp);
        let length = if let Some([lo, hi]) = span {
            let end = |j| {
                let plane = surface(j).downcast_ref::<Plane>()?;
                let side = rate(j);
                if (side.omega - d.omega).cross(z).norm() > EPS {
                    return None;
                }
                let speed = side.vel + side.omega.cross(p - plane.origin);
                Some(D::new((plane.origin - p).dot(z), (speed - dp).dot(z)))
            };
            let (a, b) = (end(lo)?, end(hi)?);
            if b.real <= a.real {
                return None;
            }
            let normal = DVec3::from_real_dual(z, d.omega.cross(z));
            relative = relative.sub(normal.scale((a + b) * scalar(0.5)));
            b - a
        } else {
            height
        };
        let mut removed = scalar(PI) * r * r * length;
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
        offset = offset.add(relative.scale(removed));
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
    section_integrals(scalar(2. * PI) * r, scalar(PI), c, round)
}

// Integrals of linear*t + quadratic*t² and its first depth moment.
fn section_integrals(linear: D, quadratic: D, c: D, round: bool) -> (D, D) {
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
    (
        c * c * (scalar(a) * linear + scalar(b) * quadratic * c),
        c * c * c * (scalar(f) * linear + scalar(g) * quadratic * c),
    )
}

/// Move one edge strip using its two support planes. The cylinder's
/// axial midpoint also follows the two end walls.
pub(super) fn edge_rates(
    source: &BRepSolid,
    result: &BRepSolid,
    previous: Option<&[SurfDeriv]>,
    size: D,
) -> Option<Vec<SurfDeriv>> {
    let base = source.geometry.surfaces.len();
    let mut out = previous.map_or_else(|| vec![SurfDeriv::default(); base], |d| d.to_vec());
    if let Some(chain) = result.topology.drilled_chain {
        if chain.base != base {
            return None;
        }
        let cap = source.geometry.surfaces[chain.cap]
            .as_any()
            .downcast_ref::<Plane>()?;
        let n = *cap.normal_dir.as_ref();
        for (j, side) in chain.sides.into_iter().enumerate() {
            let i = base + j;
            let seed = if j % 2 == 0 {
                straight(source, result, &out, size, [chain.cap, side, i])?
            } else {
                let corner = source.geometry.surfaces[side]
                    .as_any()
                    .downcast_ref::<CylinderSurface>()?;
                let s = &out[side];
                let p = &out[chain.cap];
                let omega = out[i - 1].omega;
                // Intersection of the original corner axis with the cap.
                let center = corner.center + n * (cap.origin - corner.center).dot(n);
                let line = s.vel + s.omega.cross(center - corner.center);
                let face = p.vel + p.omega.cross(center - cap.origin);
                let velocity = line + n * (face - line).dot(n);
                let round = result.geometry.surfaces[i].as_any().is::<TorusSurface>();
                let rise = if round {
                    scalar(0.) - size
                } else {
                    D::new(corner.radius, s.cyl_r) - size
                };
                SurfDeriv {
                    vel: velocity + n * rise.dual + omega.cross(n) * rise.real,
                    omega,
                    torus_maj: if round { s.cyl_r - size.dual } else { 0. },
                    torus_min: if round { size.dual } else { 0. },
                    ..Default::default()
                }
            };
            out.push(seed);
        }
    } else {
        let edge = result.topology.exterior_blend?;
        if edge[2] != base {
            return None;
        }
        out.push(straight(source, result, &out, size, edge)?);
    }
    Some(out)
}

fn straight(
    source: &BRepSolid,
    result: &BRepSolid,
    out: &[SurfDeriv],
    size: D,
    [a, b, strip]: [usize; 3],
) -> Option<SurfDeriv> {
    let surfaces = &source.geometry.surfaces;
    let support = |i: usize| surfaces[i].as_any().downcast_ref::<Plane>();
    let plane = |i| support(i).map(|p| *p.normal_dir.as_ref());
    let (u, v) = (plane(a)?, plane(b)?);
    let axis = u.cross(v);
    let du = out[a].omega.cross(u);
    let dv = out[b].omega.cross(v);
    let dn = du.cross(v) + u.cross(dv);
    let omega = (u.cross(du) + v.cross(dv) + axis.cross(dn)) * 0.5;
    let patch = result.geometry.surfaces[strip].as_any();
    let cylinder = patch.downcast_ref::<CylinderSurface>();
    let p = match cylinder {
        Some(c) => c.center,
        None => patch.downcast_ref::<Plane>()?.origin,
    };
    let velocity = |i: usize, plane: &Plane| out[i].vel + out[i].omega.cross(p - plane.origin);
    let sa = u.dot(velocity(a, support(a)?));
    let sb = v.dot(velocity(b, support(b)?));
    let mut rate = SurfDeriv {
        omega,
        ..Default::default()
    };
    if cylinder.is_some() {
        rate.cyl_r = size.dual;
        rate.vel = u * (sa - size.dual) + v * (sb - size.dual);
        let mut ends = 0;
        for i in 0..surfaces.len() {
            if let Some(wall) = support(i) {
                if wall.normal_dir.as_ref().cross(axis).norm() < EPS {
                    rate.vel += axis * (0.5 * velocity(i, wall).dot(axis));
                    ends += 1;
                }
            }
        }
        if ends != 2 {
            return None;
        }
    } else {
        // The bevel satisfies u·(P-A) + v·(P-B) + size = 0.
        rate.vel = (u + v) * (0.5 * (sa + sb - size.dual));
    }
    Some(rate)
}
