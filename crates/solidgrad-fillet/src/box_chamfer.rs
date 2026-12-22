//! Constant setbacks on a rectangular prism. Cut every selected edge
//! simultaneously, so adjacent setbacks compete for the same stock edge.
//! Corner identity is topological. No coordinate weld or sampling is needed.

use crate::topology::{extract_edges, EdgeInfo};
use crate::scalar::{value, value_vec, Blend, BlendSurface, Stock};
use crate::{BlendKey, EdgeQuery, ResolvedEdge};
use std::collections::{BTreeMap, BTreeSet};
use solidgrad_geom::{Circle3d, CylinderSurface, GeometryStore, Line3d, Plane};
use solidgrad_math::Scalar;
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{FaceId, Orientation, ShellType, Topology, VertexId};

struct Wall {
    vertices: Vec<VertexId>,
}

/// Accept only convex, outward-wound rectangular faces on a single box.
/// Use local differences for the right-angle and plane checks.
fn walls(body: &BRepSolid) -> Option<BTreeMap<FaceId, Wall>> {
    let t = &body.topology;
    if t.vertices.len() != 8
        || t.edges.len() != 12
        || t.faces.len() != 6
        || t.half_edges.len() != 24
        || !t.solids[body.solid_id].void_shells.is_empty()
    {
        return None;
    }
    let mut result = BTreeMap::new();
    for id in t.solid_faces(body.solid_id) {
        let face = &t.faces[id];
        let plane = body.geometry.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let vertices = t.loop_vertices(face.outer_loop);
        if face.orientation != Orientation::Forward
            || !face.inner_loops.is_empty()
            || vertices.len() != 4
        {
            return None;
        }
        let normal = *plane.normal_dir.as_ref();
        for i in 0..4 {
            let p = t.vertices[vertices[i]].point;
            let a = t.vertices[vertices[(i + 1) % 4]].point - p;
            let b = t.vertices[vertices[(i + 3) % 4]].point - p;
            if !(a.norm() > 0.
                && b.norm() > 0.
                && (a.normalize().cross(b.normalize()) - normal).norm() < 1e-10
                && a.normalize().dot(b.normalize()).abs() < 1e-10
                && (p - plane.origin).dot(normal).abs() < 1e-10 * a.norm().max(b.norm()))
            {
                return None;
            }
        }
        if t.vertices
            .values()
            .any(|v| (v.point - plane.origin).dot(normal) > 1e-9)
        {
            return None;
        }
        result.insert(id, Wall { vertices });
    }
    (result.len() == 6).then_some(result)
}

/// The three incident edges measure actual stock dimensions, including
/// after rotation. At 2d == length, an entire row of stations coalesces.
/// Only verified rectangular prisms provide a length witness.
pub(super) fn inset_dimensions(
    body: &BRepSolid,
    edges: &[EdgeInfo],
    d: f64,
) -> Result<Option<[f64; 3]>, crate::BlendRefusal> {
    let Some(_) = walls(body) else {
        return Ok(None);
    };
    let invalid = crate::BlendRefusal::RadiusTooLargeForFeature;
    if !d.is_finite() || d <= 0. || edges.len() != 12 {
        return Err(invalid);
    }
    let t = &body.topology;
    let corner = edges[0].v_start;
    let mut lengths = Vec::with_capacity(3);
    for edge in edges {
        let a = t.vertices[edge.v_start].point;
        let b = t.vertices[edge.v_end].point;
        let length = (a - b).norm();
        let scale = a.coords().norm().max(b.coords().norm()).max(length);
        if length - 2. * d <= 64. * f64::EPSILON * scale {
            return Err(invalid);
        }
        if edge.v_start == corner || edge.v_end == corner {
            lengths.push(length);
        }
    }
    let &[x, y, z] = lengths.as_slice() else {
        return Err(invalid);
    };
    Ok(Some([x, y, z]))
}

pub(super) fn all_volume(
    body: &BRepSolid,
    edges: &[EdgeInfo],
    d: f64,
) -> Result<Option<f64>, crate::BlendRefusal> {
    let Some([x, y, z]) = inset_dimensions(body, edges, d)? else {
        return Ok(None);
    };
    // Six inset faces, twelve edge bevels and eight triangular corners.
    let volume = x * y * z - 2. * d * d * (x + y + z) + 16. * d * d * d / 3.;
    Ok(Some(volume))
}

/// Detect quantization collisions, inverted loops or a wall cutting
/// through the opposite side of the stock before returning a raw box.
pub(super) fn all_supported(body: &BRepSolid) -> bool {
    let t = &body.topology;
    if (t.vertices.len(), t.edges.len(), t.faces.len()) != (24, 48, 26)
        || t.half_edges.len() != 96
        || t.half_edges.values().any(|h| h.twin.is_none())
    {
        return false;
    }
    t.faces.values().all(|face| {
        let Some(plane) = body.geometry.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<Plane>()
        else {
            return false;
        };
        let n = *plane.normal_dir.as_ref();
        let vertices = t.loop_vertices(face.outer_loop);
        let len = vertices.len();
        let tol = 1e-10 * (1. + plane.origin.coords().norm());
        matches!(len, 3 | 4)
            && (0..len).all(|i| {
                let a = t.vertices[vertices[i]].point;
                let b = t.vertices[vertices[(i + 1) % len]].point;
                let c = t.vertices[vertices[(i + 2) % len]].point;
                (b - a).cross(c - b).dot(n) > 0. && (a - plane.origin).dot(n).abs() <= tol
            })
            && t.vertices
                .values()
                .all(|v| (v.point - plane.origin).dot(n) <= tol)
    })
}

// Near an angular selection boundary, even nominally parallel
// families can be split by roundoff. Never infer the axes from count.
fn parallel_selection(body: &BRepSolid, resolved: &[ResolvedEdge]) -> bool {
    if !matches!(resolved.len(), 1 | 4) {
        return false;
    }
    let t = &body.topology;
    let mut reference = None;
    for edge in resolved {
        let Some(e) = t.edges.get(edge.edge_id) else {
            return false;
        };
        let a = t.half_edges[e.half_edge].origin;
        let b = t.half_edge_dest(e.half_edge);
        let axis = (t.vertices[b].point - t.vertices[a].point).normalize();
        if axis.cross(*reference.get_or_insert(axis)).norm() > 1e-10 {
            return false;
        }
    }
    true
}

/// Use the checked box builder for a single edge or a complete
/// parallel family. Multi-axis queries retain the chain machinery.
pub fn uses_box_fillet(body: &BRepSolid, resolved: &[ResolvedEdge]) -> bool {
    parallel_selection(body, resolved) && walls(body).is_some()
}

pub(super) fn try_build(
    body: &BRepSolid,
    query: &EdgeQuery,
    keys: &[BlendKey],
    resolved: &[ResolvedEdge],
) -> Option<Result<BRepSolid, &'static str>> {
    let round = keys.len() == 1 && keys[0].section.shape == 1.;
    if keys.len() != 1
        || (keys[0].section.shape != 0. && !(round && parallel_selection(body, resolved)))
        || resolved.is_empty()
        || matches!(query, EdgeQuery::All)
    {
        return None;
    }
    let walls = walls(body)?;
    Some(selected_build(body, body, &walls, resolved, keys[0].section.size, round).map(|b| b.body))
}

/// The constant-radius box branch of an edge query in the scalar of its
/// stock. `None` when [`uses_box_fillet`] rejects the selection. Dual
/// numbers carry the rate of every output surface through the build.
pub fn fillet_box_edges_of<S: Scalar>(
    body: &BRepSolid,
    stock: &impl Stock<S>,
    resolved: &[ResolvedEdge],
    radius: S,
) -> Option<Result<Blend<S>, &'static str>> {
    if !parallel_selection(body, resolved) {
        return None;
    }
    let walls = walls(body)?;
    Some(selected_build(body, stock, &walls, resolved, radius, true))
}

fn selected_build<S: Scalar>(
    body: &BRepSolid,
    stock: &impl Stock<S>,
    walls: &BTreeMap<FaceId, Wall>,
    resolved: &[ResolvedEdge],
    d: S,
    round: bool,
) -> Result<Blend<S>, &'static str> {
    let ids: BTreeSet<_> = resolved.iter().map(|e| e.edge_id).collect();
    // Use material edge order. The query's world-coordinate ordering
    // changes as the stock rotates through an axis-aligned pose.
    let edges = extract_edges(body);
    let selected: Vec<_> = edges.iter().filter(|e| ids.contains(&e.edge_id)).collect();
    if edges.len() != 12 || selected.len() != resolved.len() {
        return Err("incomplete box blend edge incidence");
    }
    build(body, stock, walls, &edges, &selected, d, round)
}

fn build<S: Scalar>(
    body: &BRepSolid,
    stock: &impl Stock<S>,
    walls: &BTreeMap<FaceId, Wall>,
    edges: &[EdgeInfo],
    selected: &[&EdgeInfo],
    d: S,
    round: bool,
) -> Result<Blend<S>, &'static str> {
    let old = &body.topology;
    let mut planes = BTreeMap::new();
    for &id in walls.keys() {
        let plane = stock.plane(old.faces[id].surface_index);
        planes.insert(id, plane.ok_or("box blend requires planar walls")?);
    }
    let mut cut = BTreeMap::new();
    for e in selected {
        for v in [e.v_start, e.v_end] {
            if cut.insert(v, [e.face_a, e.face_b]).is_some() {
                return Err("selected box blends share a corner");
            }
        }
    }
    let size = d.to_f64();
    if !size.is_finite() || size <= 0. {
        return Err("box blend requires a positive finite setback");
    }
    for e in edges {
        if selected.iter().any(|s| s.edge_id == e.edge_id) {
            continue;
        }
        let k = [e.v_start, e.v_end]
            .iter()
            .filter(|v| cut.contains_key(v))
            .count();
        let a = old.vertices[e.v_start].point;
        let b = old.vertices[e.v_end].point;
        let length = (b - a).norm();
        let scale = length.max(a.coords().norm()).max(b.coords().norm());
        if length - k as f64 * size <= 64. * f64::EPSILON * scale {
            return Err("blend setbacks consume a transverse box edge");
        }
    }

    let mut t = Topology::new();
    let mut g = GeometryStore::new();
    let mut surfaces: Vec<BlendSurface<S>> = Vec::new();
    let mut intact = BTreeMap::new();
    let mut station = BTreeMap::new();
    for v in old.vertices.keys() {
        let point = stock.point(v);
        if let Some(&[a, b]) = cut.get(&v) {
            // A station on A retreats from wall B by d and vice versa.
            for (owner, other) in [(a, b), (b, a)] {
                let n = *planes[&other].normal_dir.as_ref();
                station.insert((v, owner), t.add_vertex(value(point - n * d)));
            }
        } else {
            intact.insert(v, t.add_vertex(value(point)));
        }
    }
    let mut polygons = Vec::new();
    for (&id, wall) in walls {
        surfaces.push(BlendSurface::Plane(planes[&id].clone()));
        let mut polygon = Vec::new();
        for (i, &v) in wall.vertices.iter().enumerate() {
            if let Some(&u) = intact.get(&v) {
                polygon.push(u);
            } else if let Some(&u) = station.get(&(v, id)) {
                polygon.push(u);
            } else {
                // End cap: emit the incoming then the outgoing station.
                let [a, b] = cut[&v];
                let prev = wall.vertices[(i + 3) % 4];
                let pair = if walls[&a].vertices.contains(&prev) {
                    [a, b]
                } else {
                    [b, a]
                };
                polygon.extend(pair.map(|side| station[&(v, side)]));
            }
        }
        polygons.push(polygon);
    }
    let mut arcs = BTreeMap::new();
    for e in selected {
        let (u, v) = (e.v_start, e.v_end);
        let (a, b) = (e.face_a, e.face_b);
        // Face A traverses u -> v. The bevel traverses its twin.
        let mut row = vec![
            station[&(v, a)],
            station[&(u, a)],
            station[&(u, b)],
            station[&(v, b)],
        ];
        let axis = stock.point(u) - stock.point(v);
        let na = *planes[&a].normal_dir.as_ref();
        let nb = *planes[&b].normal_dir.as_ref();
        let n = na + nb;
        if round {
            // Both end arcs share their stations with the cap. Keep the
            // cylinder origin on the midsection for material axial motion.
            let center = |id| stock.point(id) - n * d;
            surfaces.push(BlendSurface::Cylinder(CylinderSurface {
                center: center(v) + axis * S::HALF,
                axis: tang::Dir3::new_normalize(axis),
                ref_dir: tang::Dir3::new_normalize(na),
                radius: d,
            }));
            // Store in the cap half-edge direction (first in the shell).
            arcs.insert(
                (row[2], row[1]),
                Circle3d::with_normal(value(center(u)), size, value_vec(nb.cross(na))),
            );
            arcs.insert(
                (row[0], row[3]),
                Circle3d::with_normal(value(center(v)), size, value_vec(na.cross(nb))),
            );
        } else {
            let origin = stock.point(v) - nb * d;
            surfaces.push(BlendSurface::Plane(Plane::new(origin, axis, n.cross(axis))));
        }
        // Start on an arc so each sampled rail forms a complete run.
        if round {
            row.rotate_left(1);
        }
        polygons.push(row);
    }
    let mut faces = Vec::new();
    let mut pending = BTreeMap::new();
    for (surface, polygon) in polygons.iter().enumerate() {
        let mut ring = Vec::new();
        for (i, &a) in polygon.iter().enumerate() {
            let b = polygon[(i + 1) % polygon.len()];
            let he = t.add_half_edge(a);
            if let Some(twin) = pending.remove(&(b, a)) {
                t.add_edge(twin, he);
                if let Some(arc) = arcs.remove(&(b, a)) {
                    g.add_curve_3d(Box::new(arc));
                } else {
                    g.add_curve_3d(Box::new(Line3d::from_points(
                        t.vertices[b].point,
                        t.vertices[a].point,
                    )));
                }
            } else if pending.insert((a, b), he).is_some() {
                return Err("duplicated directed box edge");
            }
            ring.push(he);
        }
        let boundary = t.add_loop(&ring);
        faces.push(t.add_face(boundary, surface, Orientation::Forward));
    }
    if !arcs.is_empty()
        || !pending.is_empty()
        || t.vertices.len() + faces.len() != t.edges.len() + 2
    {
        return Err("incomplete box blend shell");
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    t.rounded_box = round;
    for s in &surfaces {
        g.add_surface(s.value());
    }
    Ok(Blend {
        body: BRepSolid {
            topology: t,
            geometry: g,
            solid_id,
        },
        surfaces,
    })
}
