//! Match a short seam interval before coarse gap repair welds it away.
//! A whole cylindrical wall carries the canonical grid plus its own
//! meridian. Each cap carries the grid, possibly already split at that
//! meridian. Use the two common neighbors to identify the precise chord.

use super::pair_cut_rims;
use crate::repair::SEAM_WELD_TOL;
use solidgrad_geom::{CylinderSurface, GeometryStore, Plane};
use solidgrad_topo::{FaceId, HalfEdgeId, Orientation, Topology};

pub(super) fn close(
    t: &Topology,
    geom: &GeometryStore,
    wall: FaceId,
    tolerance: f64,
) -> Option<Topology> {
    let face = &t.faces[wall];
    let c = geom.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    if face.orientation != Orientation::Reversed || !face.inner_loops.is_empty() {
        return None;
    }
    let ring = face.outer_loop;
    let mut sides = t.loop_half_edges(ring).filter(|&h| {
        t.half_edges[h]
            .twin
            .is_some_and(|other| t.half_edges[other].loop_id == Some(ring))
    });
    let a = sides.next()?;
    let b = sides.next()?;
    if sides.next().is_some() || t.half_edges[a].twin != Some(b) || t.half_edges[b].twin != Some(a)
    {
        return None;
    }
    let neighbors = |out: HalfEdgeId, incoming: HalfEdgeId| {
        let v = t.half_edges[out].origin;
        if t.half_edge_dest(incoming) != v {
            return None;
        }
        let prev = t.half_edges[t.half_edges[out].prev?].origin;
        let next = t.half_edge_dest(t.half_edges[incoming].next?);
        let p = t.vertices[v].point;
        let distance = (t.vertices[prev].point - p)
            .norm()
            .min((t.vertices[next].point - p).norm());
        let chord = t.vertices[next].point - t.vertices[prev].point;
        let along = (p - t.vertices[prev].point).dot(chord);
        if !(distance > tolerance
            && distance <= SEAM_WELD_TOL
            && along > 0.
            && along < chord.norm_squared())
        {
            return None;
        }
        let axis = *c.axis.as_ref();
        if (axis.cross(p - c.center) - c.y_dir() * c.radius).norm() > 1e-9 * c.radius {
            return None;
        }
        Some((prev, v, next))
    };
    let ends = [neighbors(a, b)?, neighbors(b, a)?];
    let mut candidate = t.clone();
    for (prev, v, next) in ends {
        // Before reorientation, both loops run in the same direction.
        let mut matches = t.half_edges.iter().filter(|(_, e)| {
            e.origin == prev
                && e.twin.is_none()
                && e.next.is_some_and(|h| {
                    let end = t.half_edges[h].origin;
                    end == next || (end == v && t.half_edge_dest(h) == next)
                })
                && e.loop_id.is_some_and(|l| l != ring)
        });
        let (h, edge) = matches.next()?;
        let cap_loop = edge.loop_id?;
        let cap = &t.faces[t.loops[cap_loop].face?];
        let plane = geom.surfaces[cap.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let axis = *c.axis.as_ref();
        if matches.next().is_some()
            || !cap.inner_loops.contains(&cap_loop)
            || axis.cross(*plane.normal_dir.as_ref()).norm() > 1e-10
        {
            return None;
        }
        for id in [prev, v, next] {
            let p = t.vertices[id].point;
            if (p - plane.origin).dot(plane.normal_dir.as_ref()).abs() > 1e-8
                || ((p - c.center).cross(axis).norm() - c.radius).abs() > 1e-8
            {
                return None;
            }
        }
        if t.half_edge_dest(h) == next {
            let after = edge.next?;
            let inserted = candidate.add_half_edge(v);
            candidate.half_edges[inserted].loop_id = Some(cap_loop);
            candidate.half_edges[inserted].prev = Some(h);
            candidate.half_edges[inserted].next = Some(after);
            candidate.half_edges[h].next = Some(inserted);
            candidate.half_edges[after].prev = Some(inserted);
        }
    }
    // Require the existing whole-component proof before accepting any
    // edits. Leave ordinary gap repair untouched on failure.
    pair_cut_rims(&mut candidate, geom);
    crate::validate::paired_topology(&candidate).then_some(candidate)
}
