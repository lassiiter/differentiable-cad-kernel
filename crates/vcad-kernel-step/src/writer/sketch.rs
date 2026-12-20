//! Rejoin two strips of one original cylinder for STEP. The extra
//! generator locates minimum stock thickness during tessellation.

use super::{BRepSolid, CylinderSurface};

pub(super) fn original_arc(solid: &BRepSolid) -> Option<BRepSolid> {
    let t = &solid.topology;
    if !t.split_arc_opening
        || t.faces
            .values()
            .filter(|f| f.inner_loops.len() == 1)
            .count()
            != 2
    {
        return None;
    }
    // Only the internal generator has a marked cylinder on both
    // sides with the very same support index. Preserve true sketch
    // junctions even when their two surfaces happen to coincide.
    let mut seam = None;
    for (id, edge) in &t.edges {
        let a = edge.half_edge;
        let b = t.half_edges[a].twin?;
        let left = t.half_edges[a].loop_id?;
        let right = t.half_edges[b].loop_id?;
        let x = t.loops[left].face?;
        let y = t.loops[right].face?;
        let f = &t.faces[x];
        let g = &t.faces[y];
        if f.surface_index != g.surface_index
            || f.sketch_arc_steps.is_none()
            || g.sketch_arc_steps.is_none()
        {
            continue;
        }
        if x == y
            || f.orientation != g.orientation
            || f.shell != g.shell
            || !f.inner_loops.is_empty()
            || !g.inner_loops.is_empty()
            || !solid.geometry.surfaces[f.surface_index]
                .as_any()
                .is::<CylinderSurface>()
            || seam.replace((id, a, b, left, right, x, y)).is_some()
        {
            return None;
        }
    }
    let (id, a, b, left, right, x, y) = seam?;
    // Splice the two outer loops in an export-only copy. Keep the cap
    // edges and their twins so ordinary circular reconstruction applies.
    let mut export = solid.clone();
    let out = &mut export.topology;
    for h in t.loop_half_edges(right) {
        out.half_edges[h].loop_id = Some(left);
    }
    for (from, to) in [(a, b), (b, a)] {
        let prev = t.half_edges[from].prev?;
        let next = t.half_edges[to].next?;
        out.half_edges[prev].next = Some(next);
        out.half_edges[next].prev = Some(prev);
        out.vertices[t.half_edges[from].origin].half_edge = Some(next);
        out.half_edges.remove(from)?;
    }
    out.loops[left].half_edge = t.half_edges[a].next?;
    out.loops.remove(right)?;
    out.edges.remove(id)?;
    out.faces[x].sketch_arc_steps = None;
    let shell = out.faces.remove(y)?.shell?;
    out.shells[shell].faces.retain(|&f| f != y);
    out.split_arc_opening = false;
    Some(export)
}

/// A very short arc followed by a nearly coincident straight edge can
/// be converted into a line by OCCT's FixNotchedEdges. Use the equivalent
/// plane with opposite axis and face sense to put the straight edge first
/// in the support's positive traversal. Keep the oriented wire intact.
pub(super) fn reverse_cap(solid: &BRepSolid) -> Option<usize> {
    use super::{HalfEdgeId, Orientation, Plane};

    let t = &solid.topology;
    if !t.split_arc_opening {
        return None;
    }
    let adjacent = |h: HalfEdgeId| {
        let twin = t.half_edges[h].twin?;
        t.faces.get(t.loops[t.half_edges[twin].loop_id?].face?)
    };
    let point = |h| t.vertices[t.half_edges[h].origin].point;
    let mut candidate = None;
    for face in t.faces.values() {
        if face.orientation != Orientation::Forward || !face.inner_loops.is_empty() {
            continue;
        }
        let index = face.surface_index;
        let plane = solid.geometry.surfaces[index]
            .as_any()
            .downcast_ref::<Plane>()?;
        for h in t.loop_half_edges(face.outer_loop) {
            let band = adjacent(h)?;
            if band.sketch_arc_steps != Some(1) {
                continue;
            }
            let cyl = solid.geometry.surfaces[band.surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            if cyl.axis.as_ref().cross(*plane.normal_dir.as_ref()).norm() > 1e-10 {
                continue;
            }
            let line = t.half_edges[h].next?;
            let wall = adjacent(line)?;
            if wall.orientation != Orientation::Forward {
                continue;
            }
            // The other endpoint of the arc projects inside the wall
            // segment within the reader's linear confusion tolerance.
            let chord = point(h) - point(line);
            let side = point(t.half_edges[line].next?) - point(line);
            let along = chord.dot(side);
            if along > 0.
                && along < side.dot(side)
                && chord.cross(side).norm() <= 1e-7 * side.norm()
            {
                // Two competing notches can require opposite directions.
                if candidate.replace(index).is_some() {
                    return None;
                }
            }
        }
    }
    let index = candidate?;
    (t.faces
        .values()
        .filter(|f| f.surface_index == index)
        .count()
        == 1)
        .then_some(index)
}
