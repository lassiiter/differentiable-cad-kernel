//! Recognize one active axial plane or coaxial cylinder on an intact torus.

use crate::{bbox::torus_extent, BooleanOp};
use vcad_kernel_geom::{CylinderSurface, Plane, TorusSurface};
use vcad_kernel_primitives::{AxialTorus, BRepSolid, TorusBand};
use vcad_kernel_topo::Orientation;

pub(super) fn apply(a: &BRepSolid, b: &BRepSolid, op: BooleanOp) -> Option<BRepSolid> {
    let (ring, block) = match (op, a.topology.faces.len(), b.topology.faces.len()) {
        (BooleanOp::Intersection | BooleanOp::Difference, 1, 6) => (a, b),
        (BooleanOp::Intersection, 6, 1) => (b, a),
        (BooleanOp::Intersection | BooleanOp::Difference, 1, 3) => (a, b),
        (BooleanOp::Intersection, 3, 1) => (b, a),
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
    if block.topology.faces.len() == 3 {
        return cylinder_trim(wall, block, op);
    }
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
    let section = section?;
    // Only after verifying the other five half-spaces can we complement
    // the one active half-space without retaining extra parts of the torus.
    if op == BooleanOp::Difference {
        Some(AxialTorus::new(wall, &section.opposite_cap())?.build())
    } else {
        Some(section.build())
    }
}

fn cylinder_trim(wall: &TorusSurface, tool: &BRepSolid, op: BooleanOp) -> Option<BRepSolid> {
    let t = &tool.topology;
    if t.shells.len() != 1 || t.solids.len() != 1 || t.vertices.len() != 2 || t.edges.len() != 3 {
        return None;
    }
    let axis = *wall.axis.as_ref();
    let mut ends = [false; 2];
    let mut side = None;
    for face in t.faces.values() {
        if face.orientation != Orientation::Forward || !face.inner_loops.is_empty() {
            return None;
        }
        let surface = tool.geometry.surfaces[face.surface_index].as_any();
        match t.loop_len(face.outer_loop) {
            4 if side.is_none() => side = Some(surface.downcast_ref::<CylinderSurface>()?),
            1 => {
                let plane = surface.downcast_ref::<Plane>()?;
                let n = *plane.normal_dir.as_ref();
                if axis.cross(n).norm() > 64. * f64::EPSILON
                    || plane.signed_distance(&wall.center) + torus_extent(wall, n)
                        >= -1e-9 * wall.major_radius.max(1.)
                {
                    return None;
                }
                ends[usize::from(axis.dot(n) > 0.)] = true;
            }
            _ => return None,
        }
    }
    if !ends[0] || !ends[1] {
        return None;
    }
    if op == BooleanOp::Difference {
        TorusBand::outside_cylinder(wall, side?)
    } else {
        TorusBand::inside_cylinder(wall, side?)
    }
}
