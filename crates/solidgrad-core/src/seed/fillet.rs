//! Box roundovers have six wall frames and centered cylinder strips.
//! Only all-edge fillets add spherical corner frames.

use super::{BRepSolid, CylinderSurface, Plane, SphereSurface, SurfDeriv, Vec3, D};

pub(super) fn derivatives(
    stock: &BRepSolid,
    result: &BRepSolid,
    previous: Option<&[SurfDeriv]>,
    radius: D,
    cylinders: usize,
) -> Option<Vec<SurfDeriv>> {
    let input = &stock.geometry.surfaces;
    let output = &result.geometry.surfaces;
    let corners = if cylinders == 12 { 8 } else { 0 };
    if !result.topology.rounded_box || input.len() != 6 || output.len() != 6 + cylinders + corners {
        return None;
    }
    let default = SurfDeriv::default();
    let omega = match previous {
        Some(ds) => ds.first()?.omega,
        None => default.omega,
    };
    let mut seen = [false; 64];
    let mut counts = [0; 4];
    let mut seeds = Vec::with_capacity(26);
    for surface in output {
        let mut seed = SurfDeriv {
            omega,
            ..Default::default()
        };
        let s = surface.as_any();
        let (p, normal, axis, count) = if let Some(w) = s.downcast_ref::<Plane>() {
            (w.origin, Some(*w.normal_dir.as_ref()), None, 1)
        } else if let Some(c) = s.downcast_ref::<CylinderSurface>() {
            if (c.radius - radius.real).abs() > 1e-10 {
                return None;
            }
            seed.cyl_r = radius.dual;
            (c.center, None, Some(*c.axis.as_ref()), 2)
        } else {
            let c = s.downcast_ref::<SphereSurface>()?;
            if (c.radius - radius.real).abs() > 1e-10 {
                return None;
            }
            seed.sph_r = radius.dual;
            (c.center, None, None, 3)
        };
        let mut mask = 0usize;
        let mut caps = 0;
        let mut axial = Vec3::zeros();
        let tol = 1e-10 * (1. + radius.real);
        for (i, parent) in input.iter().enumerate() {
            #[cfg(feature = "architecture-trace")]
            crate::trace::FILLET_WALL_TESTS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let wall = parent.as_any().downcast_ref::<Plane>()?;
            let d = match previous {
                Some(ds) => ds.get(i)?,
                None => &default,
            };
            if (d.omega - omega).norm() > 1e-10 {
                return None;
            }
            let n = *wall.normal_dir.as_ref();
            let delta = p - wall.origin;
            let speed = n.dot(d.vel + d.omega.cross(delta));
            let distance = n.dot(delta);
            if let Some(a) = axis {
                if n.dot(a).abs() > 1. - 1e-10 {
                    // The axial midpoint follows half of each end wall's
                    // velocity. Equal setbacks cancel in this direction.
                    seed.vel += n * (0.5 * speed);
                    axial += n * distance;
                    caps += 1;
                    continue;
                }
                if n.dot(a).abs() > 1e-10 {
                    return None;
                }
            }
            if let Some(target) = normal {
                if (n - target).norm() > 1e-10 || distance.abs() > tol {
                    continue;
                }
                seed.vel = n * speed;
            } else {
                // A sphere or cylinder axis stays one radius inward
                // from each of its tangent support planes.
                if (distance + radius.real).abs() > tol {
                    continue;
                }
                seed.vel += n * (speed - radius.dual);
            }
            mask |= 1 << i;
        }
        if mask.count_ones() as usize != count
            || seen[mask]
            || (axis.is_some() && (caps != 2 || axial.norm() > tol))
        {
            return None;
        }
        seen[mask] = true;
        counts[count] += 1;
        seeds.push(seed);
    }
    (counts == [0, 6, cylinders, corners]).then_some(seeds)
}
