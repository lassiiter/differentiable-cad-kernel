//! Recover the material frames of an intact rounded box after successive
//! transverse drills. This only classifies the result of a successful cut.

use std::collections::BTreeSet;
use vcad_kernel_geom::{CylinderSurface, Plane, SphereSurface, Surface, SurfaceKind};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{Orientation, Topology, VertexId};

fn same_frame(a: &dyn Surface, b: &dyn Surface) -> bool {
    // Original supports must have been copied, including their in-surface
    // coordinates. A different parameterization of the same sphere or
    // cylinder is not sufficient to transfer a material frame.
    let a = a.as_any();
    let b = b.as_any();
    if let (Some(p), Some(q)) = (a.downcast_ref::<Plane>(), b.downcast_ref::<Plane>()) {
        return p.origin == q.origin
            && p.x_dir == q.x_dir
            && p.y_dir == q.y_dir
            && p.normal_dir == q.normal_dir;
    }
    macro_rules! equal_round {
        ($kind:ty) => {
            if let (Some(p), Some(q)) = (a.downcast_ref::<$kind>(), b.downcast_ref::<$kind>()) {
                return p.center == q.center
                    && p.radius == q.radius
                    && p.axis == q.axis
                    && p.ref_dir == q.ref_dir;
            }
        };
    }
    equal_round!(CylinderSurface);
    equal_round!(SphereSurface);
    false
}

fn same_ring(a: &Topology, x: &[VertexId], b: &Topology, y: &[VertexId]) -> bool {
    // A loop may start at a different half-edge after sewing.
    x.len() == y.len()
        && (0..y.len()).any(|j| {
            x.iter().enumerate().all(|(i, &id)| {
                (a.vertices[id].point - b.vertices[y[(i + j) % y.len()]].point).norm() < 1e-9
            })
        })
}

/// Match the existing supports and require exactly one new inner cylinder.
/// All bores must remain independent, with one rail on each common cap.
pub(crate) fn rebind(source: &BRepSolid, result: &BRepSolid) -> Option<(usize, Vec<usize>)> {
    let a = &source.topology;
    let b = &result.topology;
    if !(a.rounded_box || a.rounded_bore.is_some())
        || b.faces.len() != a.faces.len() + 1
        || b.solids.len() != 1
        || !b.solids[result.solid_id].void_shells.is_empty()
        || b.faces.len() != result.geometry.surfaces.len()
    {
        return None;
    }
    let n = 1 + usize::from(a.rounded_bore.is_some()) + a.additional_rounded_bores.len();
    let mut seen = BTreeSet::new();
    let mut indices = BTreeSet::new();
    let mut caps = Vec::new();
    let mut tools = Vec::new();
    for f in b.faces.values() {
        let s = &result.geometry.surfaces[f.surface_index];
        if !indices.insert(f.surface_index) {
            return None;
        }
        if f.orientation == Orientation::Reversed && s.surface_type() == SurfaceKind::Cylinder {
            if !f.inner_loops.is_empty() {
                return None;
            }
            tools.push(f);
            continue;
        }
        let boundary = b.loop_vertices(f.outer_loop);
        let (old, _) = a.faces.iter().find(|(_, face)| {
            f.orientation == face.orientation
                && same_frame(
                    source.geometry.surfaces[face.surface_index].as_ref(),
                    s.as_ref(),
                )
                && same_ring(a, &a.loop_vertices(face.outer_loop), b, &boundary)
        })?;
        if !seen.insert(old) {
            return None;
        }
        if !f.inner_loops.is_empty() {
            if f.inner_loops.len() != n {
                return None;
            }
            caps.push((s.as_any().downcast_ref::<Plane>()?, &f.inner_loops));
        }
    }
    if tools.len() != n
        || seen.len() + n != b.faces.len()
        || caps.len() != 2
        || (*caps[0].0.normal_dir.as_ref() + *caps[1].0.normal_dir.as_ref()).norm() > 1e-10
    {
        return None;
    }

    for tool in &tools {
        let cylinder = result.geometry.surfaces[tool.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        let axis = *cylinder.axis.as_ref();
        let mut count = 0;
        for &(plane, rings) in &caps {
            if axis.cross(*plane.normal_dir.as_ref()).norm() > 1e-10 {
                return None;
            }
            let mut matches = rings.iter().copied().filter(|&ring| {
                b.loop_half_edges(ring)
                    .next()
                    .and_then(|edge| b.half_edges[edge].twin)
                    .and_then(|twin| b.half_edges[twin].loop_id)
                    == Some(tool.outer_loop)
            });
            let ring = matches.next()?;
            if matches.next().is_some() || b.loop_len(ring) < 3 {
                return None;
            }
            for edge in b.loop_half_edges(ring) {
                let e = &b.half_edges[edge];
                let p = b.vertices[e.origin].point;
                if b.half_edges[e.twin?].loop_id != Some(tool.outer_loop)
                    || (p - plane.origin).dot(axis).abs() > 1e-8
                    || ((p - cylinder.center).cross(axis).norm() - cylinder.radius).abs() > 1e-8
                {
                    return None;
                }
                count += 1;
            }
        }
        // Two circular rails and the seam traversed in both directions.
        if b.loop_len(tool.outer_loop) != count + 2 {
            return None;
        }
    }

    // Keep tool identity across sewing even if surface indices change.
    let mut order = Vec::with_capacity(n);
    for old in a.rounded_bore.iter().chain(&a.additional_rounded_bores) {
        let i = tools.iter().position(|tool| {
            same_frame(
                source.geometry.surfaces[*old].as_ref(),
                result.geometry.surfaces[tool.surface_index].as_ref(),
            )
        })?;
        order.push(tools.swap_remove(i).surface_index);
    }
    order.push(tools.pop()?.surface_index);
    Some((order.remove(0), order))
}
