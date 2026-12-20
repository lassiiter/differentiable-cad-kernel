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
