//! Surface provenance for the polynomial through cuts in booleans::roof.

use super::{
    surfaces_identical, BRepSolid, CoreError, CylinderSurface, DVec3, Plane, SurfDeriv, SurfaceKind,
};
use vcad_kernel_math::Vec3;
use vcad_kernel_nurbs::BSplineSurface;

/// A circular trim is sampled in the roof frame. The cylinder's reference
/// seam does not choose any of the angles, including on the bottom rim.
pub(super) fn bore_walls(solid: &BRepSolid) -> Vec<usize> {
    let t = &solid.topology;
    let holes = match t.faces.len() {
        7 => 1,
        // A square plus a bore has eleven faces, as do five
        // independent cylinders. Only the square has linear stations.
        11 if t.trimmed_patch.is_some() && !t.trim_stations.is_empty() => 2,
        n if n >= 8 && t.trimmed_patch.is_some() && t.trim_stations.is_empty() => n - 6,
        _ => return Vec::new(),
    };
    let Some(roof) = t.faces.values().find(|f| {
        f.inner_loops.len() == holes
            && solid.geometry.surfaces[f.surface_index]
                .as_any()
                .is::<BSplineSurface>()
    }) else {
        return Vec::new();
    };
    // Each bore has an independent axial phase in the stock frame.
    // Follow its own twin rather than assuming a particular cut order.
    roof.inner_loops
        .iter()
        .filter_map(|&id| {
            let edge = t.loop_half_edges(id).next()?;
            let twin = t.half_edges[edge].twin?;
            let wall = t.loops[t.half_edges[twin].loop_id?].face?;
            let index = t.faces[wall].surface_index;
            (solid.geometry.surfaces[index].surface_type() == SurfaceKind::Cylinder)
                .then_some(index)
        })
        .collect()
}

/// Angular velocity of the affine XY frame, even when its side lengths
/// change. Only the corners of the control net define these axes.
fn frame_rate(b: &BSplineSurface, d: &SurfDeriv) -> Option<Vec3> {
    let point = |i: usize| {
        let v = d
            .bspline_cps
            .iter()
            .find(|(j, _)| *j == i)
            .map_or_else(Vec3::zeros, |(_, v)| *v);
        DVec3::from_real_dual(b.control_points[i].coords(), v)
    };
    let x = point(b.n_u - 1).sub(point(0)).normalize()?;
    let y = point(b.n_u * (b.n_v - 1)).sub(point(0));
    let z = x.cross(y).normalize()?;
    let n = z.real();
    Some(n.cross(z.dual()) + n * n.dot(x.real().cross(x.dual())))
}

/// The roof builder clones the entire stock, then appends either four
/// newly framed planes or the original bore support. Require that exact
/// layout and a unique tool parent. Other operations keep the checked
/// general path, including ambiguous coplanar matches.
pub(super) fn derivatives(
    stock: &BRepSolid,
    tool: &BRepSolid,
    result: &BRepSolid,
    stock_rates: Option<&[SurfDeriv]>,
    tool_rates: Option<&[SurfDeriv]>,
    k: usize,
) -> Option<Result<Vec<SurfDeriv>, CoreError>> {
    let base = &stock.geometry.surfaces;
    let surfaces = &result.geometry.surfaces;
    let t = &result.topology;
    if stock.topology.faces.len() != base.len() || t.faces.len() != surfaces.len() {
        return None;
    }
    // Each through cut appends its walls after all previous
    // supports. Preserve the first tool's rates by index, even if
    // two of the tool planes have the same geometric support.
    let previous_bores = bore_walls(stock);
    let (bore, holes) = match (base.len(), surfaces.len(), tool.topology.faces.len()) {
        (6, 7, 3) if bore_walls(result) == [6] => (true, 1),
        (prev, next, 3)
            if prev >= 7
                && next == prev + 1
                && t.trim_stations.is_empty()
                && previous_bores.iter().copied().eq(6..prev)
                && bore_walls(result).into_iter().eq(6..next) =>
        {
            (true, next - 6)
        }
        (6, 10, 6) if !t.trim_stations.is_empty() => (false, 1),
        (10, 14, 6)
            if !stock.topology.trim_stations.is_empty()
                && t.trim_stations.len() == 2 * stock.topology.trim_stations.len() =>
        {
            (false, 2)
        }
        (10, 11, 3)
            if bore_walls(result) == [10]
                && !t.trim_stations.is_empty()
                && t.trim_stations == stock.topology.trim_stations =>
        {
            (true, 2)
        }
        (7, 11, 6)
            if previous_bores == [6]
                && bore_walls(result) == [6]
                && !t.trim_stations.is_empty() =>
        {
            (false, 2)
        }
        _ => return None,
    };
    if holes >= 2
        && (t.trimmed_patch.is_none()
            || t.trimmed_patch != stock.topology.trimmed_patch
            || !stock
                .topology
                .trim_stations
                .iter()
                .all(|(v, station)| t.trim_stations.get(v) == Some(station)))
    {
        return None;
    }
    let mut out =
        stock_rates.map_or_else(|| vec![SurfDeriv::default(); base.len()], |d| d.to_vec());
    let mut frame = None;
    for (index, src) in base.iter().enumerate() {
        let dst = surfaces[index].as_ref();
        if let Some(b) = src.as_any().downcast_ref::<BSplineSurface>() {
            let copy = dst.as_any().downcast_ref::<BSplineSurface>()?;
            if frame.is_some()
                || b.control_points != copy.control_points
                || b.knots_u != copy.knots_u
                || b.knots_v != copy.knots_v
                || (b.n_u, b.n_v, b.degree_u, b.degree_v)
                    != (copy.n_u, copy.n_v, copy.degree_u, copy.degree_v)
                || !t
                    .faces
                    .values()
                    .any(|f| f.surface_index == index && f.inner_loops.len() == holes)
            {
                return None;
            }
            frame = Some(frame_rate(b, &out[index])?);
        } else if (src.surface_type() != SurfaceKind::Plane && !previous_bores.contains(&index))
            || !surfaces_identical(src.as_ref(), dst)
        {
            return None;
        }
    }
    let omega = frame?;
    for dst in &surfaces[base.len()..] {
        let plane = dst.as_any().downcast_ref::<Plane>();
        let mut parents = tool
            .geometry
            .surfaces
            .iter()
            .enumerate()
            .filter(|(_, src)| {
                if bore {
                    return surfaces_identical(src.as_ref(), dst.as_ref());
                }
                let (Some(p), Some(q)) = (src.as_any().downcast_ref::<Plane>(), plane) else {
                    return false;
                };
                (*p.normal_dir.as_ref() + *q.normal_dir.as_ref()).norm() < 1e-10
                    && p.signed_distance(&q.origin).abs() < 1e-8
            });
        let (index, parent) = parents.next()?;
        if parents.next().is_some() {
            return None;
        }
        let mut d = tool_rates.map_or_else(SurfDeriv::default, |rates| rates[index].clone());
        let relative = d.omega - omega;
        let drift = if bore {
            relative.cross(
                *dst.as_any()
                    .downcast_ref::<CylinderSurface>()?
                    .axis
                    .as_ref(),
            )
        } else {
            // Each opposing pair must remain parallel to its stock axis.
            relative.cross(*plane?.normal_dir.as_ref())
        };
        if drift.norm() > 1e-11 * (1. + d.omega.norm() + omega.norm()) {
            return Some(Err(CoreError::Diff(format!(
                "parameter {k} breaks alignment of the tool with the spline roof"
            ))));
        }
        if let Some(q) = plane {
            let p = parent.as_any().downcast_ref::<Plane>()?;
            d.vel += d.omega.cross(q.origin - p.origin);
        }
        // Independent axial spin of a circular cutter does not move the
        // stations. Downstream rotations still move the entire grid.
        d.omega = omega;
        out.push(d);
    }
    Some(Ok(out))
}

#[cfg(test)]
mod tests {
    use crate::{Capture, Expr, NodeOp, Program, ProgramSpec};
    use std::sync::Arc;

    #[test]
    fn through_cut_does_not_probe_past_control_hull_clearance() {
        let p = Expr::param;
        let c = Expr::constant;
        let width = || Expr::Mul {
            a: c(2.).into(),
            b: p(2).into(),
        };
        for bore in [false, true] {
            let placement = |center| {
                if bore {
                    c(center)
                } else {
                    Expr::Sub {
                        a: c(center).into(),
                        b: p(2).into(),
                    }
                }
            };
            // The largest probe would move a pole above the cutter.
            let height = c(15.00002);
            let tool = if bore {
                NodeOp::Cylinder {
                    radius: p(2),
                    height,
                    segments: 32,
                }
            } else {
                NodeOp::Cube {
                    sx: width(),
                    sy: width(),
                    sz: height,
                }
            };
            let program = Arc::new(
                Program::from_spec(ProgramSpec {
                    num_params: 3,
                    param_names: ["height", "lift", "radius"].map(String::from).to_vec(),
                    nodes: vec![
                        NodeOp::BicubicBlock {
                            sx: c(12.),
                            sy: c(10.),
                            sz: p(0),
                            offsets: [p(1), p(1), p(1), p(1)],
                        },
                        tool,
                        NodeOp::Translate {
                            target: 1,
                            x: placement(6.),
                            y: placement(5.),
                            z: c(-5.),
                        },
                        NodeOp::Difference { a: 0, b: 2 },
                    ],
                    output: 3,
                })
                .unwrap(),
            );
            for segments in [24, 48] {
                let cap =
                    Capture::new(program.clone(), vec![8., 2., 2.], segments, 2, None).unwrap();
                for step in [1e-4, 1e-6, 1e-8] {
                    let stats = cap.analytical_seeding_stats(step).unwrap();
                    assert_eq!(stats.local_probe_steps, 0);
                    assert_eq!(stats.full_fallback_params, 0);
                    assert_eq!(stats.boolean_provenance_steps, 3);
                }
            }
        }
    }
}
