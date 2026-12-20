//! First variation of the transition between a bore and its end plane.
use super::{BRepSolid, ConeSurface, CylinderSurface, Plane, SurfDeriv, TorusSurface, D};

pub(super) fn derivatives(
    stock: &BRepSolid,
    result: &BRepSolid,
    previous: Option<&[SurfDeriv]>,
    size: D,
) -> Option<Vec<SurfDeriv>> {
    let [cap, wall, band] = result.topology.bore_finish?;
    let input = &stock.geometry.surfaces;
    if band != input.len()
        || result.topology.bore_finishes().ne(
            stock.topology.bore_finishes().chain(result.topology.bore_finish),
        )
        || stock.topology.bore_finishes().any(|f| f[1] == wall)
        || !(stock.topology.rounded_bore == Some(wall)
            || stock.topology.additional_rounded_bores.contains(&wall))
    {
        return None;
    }
    let plane = input[cap].as_any().downcast_ref::<Plane>()?;
    let cylinder = input[wall].as_any().downcast_ref::<CylinderSurface>()?;
    let surface = result.geometry.surfaces[band].as_any();
    let (axis, round) = if let Some(t) = surface.downcast_ref::<TorusSurface>() {
        (*t.axis.as_ref(), true)
    } else {
        (*surface.downcast_ref::<ConeSurface>()?.axis.as_ref(), false)
    };
    let mut out = previous.map_or_else(|| vec![SurfDeriv::default(); band], |d| d.to_vec());
    let p = out.get(cap)?;
    let c = out.get(wall)?;
    if (p.omega - c.omega).cross(axis).norm() > 1e-10 {
        return None;
    }
    // The center slides on the cylinder axis while staying on the cap.
    let center = cylinder.center + axis * (plane.origin - cylinder.center).dot(axis);
    let on_axis = c.vel + c.omega.cross(center - cylinder.center);
    let on_plane = p.vel + p.omega.cross(center - plane.origin);
    let velocity = on_axis + axis * (on_plane - on_axis).dot(axis);
    // Cone apex is one expanded radius below the cap. Torus center
    // lies just one setback below it and both its radii can change.
    let (offset, rate) = if round {
        (size.real, size.dual)
    } else {
        (size.real + cylinder.radius, size.dual + c.cyl_r)
    };
    out.push(SurfDeriv {
        vel: velocity - axis * rate - c.omega.cross(axis) * offset,
        omega: c.omega,
        torus_maj: if round { c.cyl_r + size.dual } else { 0. },
        torus_min: if round { size.dual } else { 0. },
        ..Default::default()
    });
    Some(out)
}
