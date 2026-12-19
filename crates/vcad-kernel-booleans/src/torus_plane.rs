//! Recognize an axial half-space intersection only when all other planes
//! strictly contain the complete torus and the tool is a convex polyhedron.

use crate::{bbox::torus_extent, BooleanOp};
use vcad_kernel_geom::{Plane, TorusSurface};
use vcad_kernel_primitives::{AxialTorus, BRepSolid};
use vcad_kernel_topo::Orientation;

pub(super) fn apply(a: &BRepSolid, b: &BRepSolid, op: BooleanOp) -> Option<BRepSolid> {
    if op != BooleanOp::Intersection {
        return None;
    }
    let (ring, block) = match (a.topology.faces.len(), b.topology.faces.len()) {
        (1, 6) => (a, b),
        (6, 1) => (b, a),
        _ => return None,
    };
    let t = &ring.topology;
    let f = t.faces.values().next()?;
    if t.shells.len() != 1
        || t.solids.len() != 1
        || t.vertices.len() != 1
        || t.edges.len() != 2
        || t.loop_len(f.outer_loop) != 4
        || f.orientation != Orientation::Forward
        || !f.inner_loops.is_empty()
    {
        return None;
    }
    let wall = ring.geometry.surfaces[f.surface_index]
        .as_any()
        .downcast_ref::<TorusSurface>()?;
    let t = &block.topology;
    if t.shells.len() != 1 || t.solids.len() != 1 || t.vertices.len() != 8 || t.edges.len() != 12 {
        return None;
    }
    let mut section = None;
    for face in t.faces.values() {
        if face.orientation != Orientation::Forward
            || !face.inner_loops.is_empty()
            || t.loop_len(face.outer_loop) != 4
        {
            return None;
        }
        let plane = block.geometry.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let tol = 1e-9 * wall.major_radius.max(1.);
        if !t
            .vertices
            .values()
            .all(|v| plane.signed_distance(&v.point) <= tol)
        {
            return None;
        }
        if !t
            .loop_vertices(face.outer_loop)
            .iter()
            .all(|&id| plane.signed_distance(&t.vertices[id].point).abs() <= tol)
        {
            return None;
        }
        let reach = torus_extent(wall, *plane.normal_dir.as_ref());
        if plane.signed_distance(&wall.center) + reach < -tol {
            continue;
        }
        if section.is_some() {
            return None;
        }
        section = Some(AxialTorus::new(wall, plane)?);
    }
    Some(section?.build())
}
