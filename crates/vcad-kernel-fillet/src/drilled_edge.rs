//! Replace one long exterior edge without rebuilding either drilled cap.
//! The six original planar supports and all bore coedges stay in place.

use crate::{BlendKey, EdgeQuery, ResolvedEdge};
use vcad_kernel_geom::{CylinderSurface, Plane};
use vcad_kernel_math::Dir3;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{HalfEdgeId, Orientation, Topology, VertexId};

pub(super) fn try_build(
    body: &BRepSolid,
    query: &EdgeQuery,
    keys: &[BlendKey],
    selected: &[ResolvedEdge],
) -> Option<Result<BRepSolid, &'static str>> {
    let (EdgeQuery::Near { point }, [key], [edge]) = (query, keys, selected) else {
        return None;
    };
    let old = &body.topology;
    let first = old.rounded_bore.or_else(|| old.bore_finish.map(|f| f[1]))?;
    if old.bore_finish.is_some()
        && (old.prior_bore_finish.is_some() || !old.additional_rounded_bores.is_empty())
    {
        return Some(Err("mixed edge finishes require one independent bore"));
    }
    let d = key.section.size;
    let round = key.section.shape == 1.;
    if !round && key.section.shape != 0. {
        return None;
    }
    let h = old.edges[edge.edge_id].half_edge;
    let k = old.half_edges[h].twin?;
    let owner = |he| old.loops[old.half_edges[he].loop_id?].face;
    let (mut a, mut b) = (owner(h)?, owner(k)?);
    let (mut h, mut k) = (h, k);
    // Use the drilled cap's coedge direction irrespective of the twin
    // chosen as the edge representative during Boolean sewing.
    if old.faces[a].inner_loops.is_empty() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut h, &mut k);
    }
    if old.faces[a].inner_loops.is_empty() || !old.faces[b].inner_loops.is_empty() {
        return None;
    }
    let surfaces = &body.geometry.surfaces;
    let cap = old.faces[a].surface_index;
    let side = old.faces[b].surface_index;
    let plane = |i: usize| surfaces[i].as_any().downcast_ref::<Plane>();
    let (na, nb) = (
        *plane(cap)?.normal_dir.as_ref(),
        *plane(side)?.normal_dir.as_ref(),
    );
    let walls = || std::iter::once(first).chain(old.additional_rounded_bores.iter().copied());
    if old.loop_len(old.faces[a].outer_loop) == 8 {
        return Some(crate::drilled_chain::build(body, a, d, round));
    }
    if old.faces.len() != 6 + walls().count() + old.bore_finishes().count()
        || old.faces.values().any(|face| {
            !old.bore_finishes().any(|f| f[2] == face.surface_index)
                && !walls().any(|i| i == face.surface_index)
                && (plane(face.surface_index).is_none()
                    || face.orientation != Orientation::Forward
                    || old.loop_len(face.outer_loop) != 4)
        })
    {
        return Some(Err("exterior blend needs untreated rectangular or vertically rounded drilled stock"));
    }
    if !(d.is_finite() && d > 1e-8) || na.dot(nb).abs() > 1e-10 {
        return Some(Err(
            "exterior blend requires perpendicular walls and a positive setback",
        ));
    }
    let u = old.half_edges[h].origin;
    let v = old.half_edges[k].origin;
    let start = old.vertices[u].point;
    let end = old.vertices[v].point;
    let axis = (start - end).normalize();
    if (axis - nb.cross(na)).norm() > 1e-9 {
        return Some(Err("inconsistent exterior edge orientation"));
    }
    let gap = |he| {
        let p = old.vertices[old.half_edges[he].origin].point;
        let delta = old.vertices[old.half_edge_dest(he)].point - p;
        let t = ((*point - p).dot(delta) / delta.norm_squared()).clamp(0., 1.);
        (*point - p - delta * t).norm()
    };
    for face in old
        .faces
        .values()
        .filter(|f| plane(f.surface_index).is_some())
    {
        for he in old.loop_half_edges(face.outer_loop) {
            if he != h && he != k && gap(he) <= gap(h) + 1e-9 {
                return Some(Err("ambiguous near selection at a plate edge"));
            }
        }
    }
    for rail in [h, k] {
        for adj in [old.half_edges[rail].prev?, old.half_edges[rail].next?] {
            let x = old.vertices[old.half_edges[adj].origin].point;
            let y = old.vertices[old.half_edge_dest(adj)].point;
            if (x - y).norm() <= d + 1e-8 {
                return Some(Err("exterior blend consumes a transverse stock edge"));
            }
        }
    }
    for wall in walls() {
        let c = surfaces[wall].as_any().downcast_ref::<CylinderSurface>()?;
        let radius = opening_radius(body, wall, c)?;
        if c.axis.as_ref().cross(na).norm() > 1e-10
            || (start - c.center).dot(nb) <= radius + d + 1e-8
        {
            return Some(Err("exterior blend reaches a drilled opening"));
        }
    }
    // The face at u traverses the new boundary from B to A and
    // the one at v from A to B. Require ordinary trivalent corners.
    let end_pair = |rail| {
        let before = old.half_edges[old.half_edges[old.half_edges[rail].twin?].next?].twin?;
        let after = old.half_edges[old.half_edges[rail].prev?].twin?;
        (old.half_edges[before].next == Some(after)).then_some((before, after))
    };
    let (Some(at_u), Some(at_v)) = (end_pair(h), end_pair(k)) else {
        return Some(Err("exterior blend requires trivalent stock corners"));
    };
    let mut result = body.clone();
    let t = &mut result.topology;
    let n = na + nb;
    let surface = if round {
        result.geometry.add_surface(Box::new(CylinderSurface {
            center: start + (end - start) * 0.5 - n * d,
            axis: Dir3::new_normalize(axis),
            ref_dir: Dir3::new_normalize(na),
            radius: d,
        }))
    } else {
        result
            .geometry
            .add_surface(Box::new(Plane::new(end - nb * d, axis, n.cross(axis))))
    };
    // Existing vertices remain on cap A. Split off a new vertex at
    // each end for side B and close the two short transverse runs.
    t.vertices[u].point = start - nb * d;
    t.vertices[v].point = end - nb * d;
    let bu = t.add_vertex(start - na * d);
    let bv = t.add_vertex(end - na * d);
    let kn = t.half_edges[k].next?;
    t.half_edges[kn].origin = bu;
    t.half_edges[k].origin = bv;
    t.half_edges[at_v.1].origin = bv;
    t.vertices[u].half_edge = Some(h);
    t.vertices[v].half_edge = t.half_edges[h].next;
    let left = insert(t, at_u, bu);
    let right = insert(t, at_v, v);
    let band = [u, bu, bv, v].map(|id| t.add_half_edge(id));
    t.edges.remove(edge.edge_id)?;
    for (outside, inside) in [left, k, right, h].into_iter().zip(band) {
        t.add_edge(outside, inside);
    }
    let boundary = t.add_loop(&band);
    let face = t.add_face(boundary, surface, Orientation::Forward);
    let shell = t.solids[result.solid_id].outer_shell;
    t.faces[face].shell = Some(shell);
    t.shells[shell].faces.push(face);
    t.rounded_bore = old.rounded_bore;
    t.bore_finish = old.bore_finish;
    t.additional_rounded_bores
        .clone_from(&old.additional_rounded_bores);
    t.exterior_blend = Some([cap, side, surface]);
    Some(Ok(result))
}

/// Bound the entire bore, including its expanded lip, by the largest
/// radial extent of its certified circular rails. Both supported
/// profiles are monotone between their two rails.
pub(super) fn opening_radius(body: &BRepSolid, wall: usize, c: &CylinderSurface) -> Option<f64> {
    let t = &body.topology;
    let Some([_, _, band]) = t.bore_finishes().find(|f| f[1] == wall) else {
        return Some(c.radius);
    };
    let face = t.faces.values().find(|f| f.surface_index == band)?;
    let axis = *c.axis.as_ref();
    let radius = t.loop_vertices(face.outer_loop).into_iter()
        .map(|v| (t.vertices[v].point - c.center).cross(axis).norm())
        .reduce(f64::max)?;
    (radius > c.radius).then_some(radius)
}

fn insert(
    t: &mut Topology,
    (before, after): (HalfEdgeId, HalfEdgeId),
    from: VertexId,
) -> HalfEdgeId {
    let he = t.add_half_edge(from);
    t.half_edges[he].prev = Some(before);
    t.half_edges[he].next = Some(after);
    t.half_edges[he].loop_id = t.half_edges[before].loop_id;
    t.half_edges[before].next = Some(he);
    t.half_edges[after].prev = Some(he);
    he
}
