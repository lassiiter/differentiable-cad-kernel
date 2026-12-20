//! A full bore can have two distinct, reciprocal rim vertices closer
//! than the generic replay tolerance. Only the wall's axial seam and
//! its directly adjacent grid point qualify for this exception.

use super::{CanonicalIndex, MATCH_TOL};
use solidgrad_geom::CylinderSurface;
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::HalfEdgeId;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct End {
    wall: usize,
    cap: usize,
    // Keep the traversal direction. Crossing a grid point exchanges the
    // short edge's side even when the vertex count stays unchanged.
    before: u32,
    seam: u32,
    after: u32,
    on_meridian: bool,
    neighbor: Option<u32>,
}

impl End {
    pub(super) fn partner(&self, vertex: u32) -> Option<u32> {
        let neighbor = self.neighbor?;
        if vertex == self.seam {
            Some(neighbor)
        } else if vertex == neighbor {
            Some(self.seam)
        } else {
            None
        }
    }
}

// The existing independent-bore certificate requires a full cylinder,
// paired cap holes and one axial edge. Recheck the local incidence used
// for replay. No claim is made for partial walls or finished rims.
pub(super) fn layout(body: &BRepSolid, ci: &CanonicalIndex) -> Option<Vec<End>> {
    let t = &body.topology;
    let mut ends = Vec::new();
    let Some(first) = t.rounded_bore else {
        return Some(ends);
    };
    for &wall in std::iter::once(&first).chain(&t.additional_rounded_bores) {
        let cylinder = body
            .geometry
            .surfaces
            .get(wall)?
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        let face = ci
            .faces
            .iter()
            .find(|&&f| t.faces[f].surface_index == wall)?;
        let ring = t.faces[*face].outer_loop;
        let mut axial = t.loop_half_edges(ring).filter(|&h| {
            t.half_edges[h]
                .twin
                .is_some_and(|other| t.half_edges[other].loop_id == Some(ring))
        });
        let a = axial.next()?;
        let b = axial.next()?;
        if axial.next().is_some()
            || t.half_edges[a].twin != Some(b)
            || t.half_edges[b].twin != Some(a)
        {
            return None;
        }
        let cap_of = |h: HalfEdgeId| {
            let mate = &t.half_edges[t.half_edges[h].twin?];
            let hole = mate.loop_id?;
            let cap = &t.faces[t.loops[hole].face?];
            (mate.twin == Some(h) && cap.inner_loops.contains(&hole)).then_some(cap.surface_index)
        };
        for (out, incoming) in [(a, b), (b, a)] {
            let v = t.half_edges[out].origin;
            let left = t.half_edges[out].prev?;
            let right = t.half_edges[incoming].next?;
            let cap = cap_of(left)?;
            if t.half_edge_dest(incoming) != v || cap_of(right)? != cap {
                return None;
            }
            let prev = t.half_edges[left].origin;
            let next = t.half_edge_dest(right);
            let p = t.vertices[v].point;
            let arm = cylinder.axis.as_ref().cross(p - cylinder.center);
            let on_meridian =
                (arm - cylinder.radius * cylinder.y_dir()).norm() <= 1e-9 * cylinder.radius;
            let close = |id| (p - t.vertices[id].point).norm() < MATCH_TOL;
            let neighbor = match (on_meridian, close(prev), close(next)) {
                (true, true, false) => Some(ci.vertex_position(prev)?),
                (true, false, true) => Some(ci.vertex_position(next)?),
                _ => None,
            };
            ends.push(End {
                wall,
                cap,
                before: ci.vertex_position(prev)?,
                seam: ci.vertex_position(v)?,
                after: ci.vertex_position(next)?,
                on_meridian,
                neighbor,
            });
        }
    }
    Some(ends)
}
