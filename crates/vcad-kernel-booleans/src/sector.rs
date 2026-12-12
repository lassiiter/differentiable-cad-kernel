//! Carry material coordinates across sewing when all original sector
//! boundaries are intact. A clipped chart retains stations only.

use std::collections::{BTreeMap, BTreeSet};

use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, PartialTurn, Topology, VertexId};

fn ring(topo: &Topology, face: FaceId) -> Vec<VertexId> {
    topo.loop_half_edges(topo.faces[face].outer_loop)
        .map(|he| topo.half_edges[he].origin)
        .collect()
}

pub(crate) fn rebind(source: &BRepSolid, result: &BRepSolid) -> Option<Box<PartialTurn>> {
    let a = &source.topology;
    let b = &result.topology;
    let chart = a.partial_turn.as_ref()?;
    if chart.strips.is_empty() { return None; }
    let mut faces = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for id in chart.strips.keys().copied().chain(chart.meridians) {
        let boundary = ring(a, id);
        let kind = source.geometry.surfaces[a.faces[id].surface_index].surface_type();
        let mut found = None;
        for (other, face) in &b.faces {
            if result.geometry.surfaces[face.surface_index].surface_type() != kind
                || (!face.inner_loops.is_empty() && kind != SurfaceKind::Plane)
                || b.loop_len(face.outer_loop) != boundary.len()
            {
                continue;
            }
            // Sewing can renumber or rotate the loop. Require one complete
            // cyclic match and the same vertex sharing on adjacent faces.
            let candidates = ring(b, other);
            let same = |u: VertexId, v: VertexId| {
                (a.vertices[u].point - b.vertices[v].point).norm_squared() < 1e-18
            };
            for (start, &v) in candidates.iter().enumerate() {
                if !same(boundary[0], v) {
                    continue;
                }
                let n = boundary.len();
                for step in [1, n - 1] {
                    let sample = |i: usize| candidates[(start + step * i) % n];
                    if boundary.iter().enumerate().all(|(i, &u)| same(u, sample(i))) {
                        if found.is_some() {
                            return None;
                        }
                        found = Some((other, (0..n).map(sample).collect::<Vec<_>>()));
                    }
                }
            }
        }
        let (face, matched) = found?;
        if !seen.insert(face) {
            return None;
        }
        faces.insert(id, face);
        for (u, v) in boundary.into_iter().zip(matched) {
            if vertices.insert(u, v).is_some_and(|prev| prev != v) {
                return None;
            }
        }
    }
    if vertices.values().collect::<BTreeSet<_>>().len() != vertices.len() {
        return None;
    }
    let mut strips = BTreeMap::new();
    for (&id, rails) in &chart.strips {
        let remap = |rail: &[VertexId]| rail.iter().map(|v| vertices.get(v).copied()).collect::<Option<Vec<_>>>();
        strips.insert(faces[&id], [remap(&rails[0])?, remap(&rails[1])?]);
    }
    let mut stations = BTreeMap::new();
    for (&id, &(wall, t)) in &chart.stations {
        stations.insert(*vertices.get(&id)?, (*faces.get(&wall)?, t));
    }
    Some(Box::new(PartialTurn {
        meridians: chart.meridians.map(|id| faces[&id]),
        strips,
        stations,
    }))
}

/// A crossing destroys the original strips but not the angular coordinates
/// of untouched vertices. Recover only exact stations on a surviving copy
/// of their carrier. Intersection vertices must stay free to slide.
pub(crate) fn clipped(source: &BRepSolid, result: &mut BRepSolid) -> Option<Box<PartialTurn>> {
    use vcad_kernel_geom::{CylinderSurface, Plane};
    let old = &source.topology;
    let chart = old.partial_turn.as_ref()?;
    let t = &result.topology;
    let plane = |id: FaceId| {
        let s = source.geometry.surfaces[old.faces[id].surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let mut matched = None;
        for (i, f) in &t.faces {
            let Some(p) = result.geometry.surfaces[f.surface_index]
                .as_any()
                .downcast_ref::<Plane>()
            else {
                continue;
            };
            if p.origin == s.origin && p.normal_dir == s.normal_dir {
                if let Some(prev) = matched {
                    if t.faces[prev].surface_index != f.surface_index {
                        return None;
                    }
                }
                matched = Some(i);
            }
        }
        matched
    };
    let meridians = [plane(chart.meridians[0])?, plane(chart.meridians[1])?];
    if meridians[0] == meridians[1] {
        return None;
    }
    let key = |p: vcad_kernel_math::Point3| [p.x, p.y, p.z].map(|x| (x * 1e8).round() as i64);
    let mut lookup = BTreeMap::new();
    for &v in chart.stations.keys() {
        if lookup.insert(key(old.vertices[v].point), v).is_some() {
            return None;
        }
    }
    let mut stations = BTreeMap::new();
    let mut constrained = BTreeSet::new();
    for (id, f) in &t.faces {
        let surface = &result.geometry.surfaces[f.surface_index];
        if surface.surface_type() == SurfaceKind::Plane {
            continue;
        }
        let c = surface.as_any().downcast_ref::<CylinderSurface>()?;
        for h in t.loop_half_edges(f.outer_loop) {
            let v = t.half_edges[h].origin;
            let p = t.vertices[v].point;
            let Some(&u) = lookup.get(&key(p)) else {
                continue;
            };
            if (old.vertices[u].point - p).norm() > 1e-9 {
                continue;
            }
            let (wall, fraction) = chart.stations[&u];
            let orig = source.geometry.surfaces[old.faces[wall].surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            if c.center == orig.center && c.radius == orig.radius && c.axis == orig.axis {
                stations.insert(v, (id, fraction));
            } else {
                constrained.insert(v);
            }
        }
    }
    stations.retain(|v, _| !constrained.contains(v));
    if stations.is_empty() {
        return None;
    }
    pair_crossings(&mut result.topology);
    join_bands(result, &mut stations);
    Some(Box::new(PartialTurn {
        meridians,
        strips: BTreeMap::new(),
        stations,
    }))
}

/// A blind cut can split an entire stock band at the floor level even
/// where the floor never touches the band. A shared horizontal chain
/// inside the same support is then a sampling artifact. Remove it only
/// if the union is one rectangular strip with every boundary use intact.
fn join_bands(solid: &mut BRepSolid, stations: &mut BTreeMap<VertexId, (FaceId, f64)>) {
    use vcad_kernel_geom::CylinderSurface;
    let t = &mut solid.topology;
    let mut candidates = BTreeSet::new();
    for (a, f) in &t.faces {
        if !solid.geometry.surfaces[f.surface_index]
            .as_any()
            .is::<CylinderSurface>()
        {
            continue;
        }
        for h in t.loop_half_edges(f.outer_loop) {
            let Some(b) = t.half_edges[h]
                .twin
                .and_then(|k| t.half_edges[k].loop_id)
                .and_then(|l| t.loops[l].face)
            else {
                continue;
            };
            if a < b && f.surface_index == t.faces[b].surface_index {
                candidates.insert((a, b));
            }
        }
    }
    for (a, b) in candidates {
        let plan = || {
            let (f, g) = (t.faces.get(a)?, t.faces.get(b)?);
            if f.orientation != g.orientation
                || f.shell != g.shell
                || !f.inner_loops.is_empty()
                || !g.inner_loops.is_empty()
            {
                return None;
            }
            let c = solid.geometry.surfaces[f.surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            let axis = *c.axis.as_ref();
            let z = |v: VertexId| (t.vertices[v].point - c.center).dot(axis);
            let mut inside = Vec::new();
            let mut boundary = BTreeMap::new();
            let mut middle = None;
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for (l, other) in [(f.outer_loop, g.outer_loop), (g.outer_loop, f.outer_loop)] {
                for h in t.loop_half_edges(l) {
                    let e = &t.half_edges[h];
                    let k = e.twin?;
                    let u = e.origin;
                    let v = t.half_edge_dest(h);
                    if t.half_edges[k].twin != Some(h)
                        || t.half_edges[k].origin != v
                        || t.half_edge_dest(k) != u
                    {
                        return None;
                    }
                    if t.half_edges[k].loop_id? == other {
                        let m = *middle.get_or_insert(z(u));
                        if (z(u) - m).abs() > 1e-8 || (z(v) - m).abs() > 1e-8 {
                            return None;
                        }
                        inside.push((h, e.edge?, u));
                    } else {
                        if boundary.insert(u, (h, v)).is_some() {
                            return None;
                        }
                        lo = lo.min(z(u));
                        hi = hi.max(z(u));
                    }
                }
            }
            let m = middle?;
            if m - lo <= 1e-8 || hi - m <= 1e-8 {
                return None;
            }
            let first = *boundary.keys().next()?;
            let mut u = first;
            let mut ring = Vec::new();
            let mut columns: Vec<vcad_kernel_math::Point3> = Vec::new();
            loop {
                let (h, v) = boundary.remove(&u)?;
                let p = t.vertices[u].point;
                let d = t.vertices[v].point - p;
                if d.cross(axis).norm() < 1e-8 {
                    if !columns.iter().any(|&q| (p - q).cross(axis).norm() < 1e-8) {
                        columns.push(p);
                    }
                } else if d.dot(axis).abs() > 1e-8
                    || (z(u) - lo).abs().min((z(u) - hi).abs()) > 1e-8
                {
                    return None;
                }
                ring.push(h);
                u = v;
                if u == first {
                    break;
                }
            }
            if !boundary.is_empty() || columns.len() != 2 {
                return None;
            }
            let mut unused: BTreeSet<_> = inside.iter().map(|q| q.2).collect();
            for &h in &ring {
                unused.remove(&t.half_edges[h].origin);
            }
            if unused.iter().any(|v| stations.contains_key(v)) {
                return None;
            }
            let removed: BTreeSet<_> = inside.iter().map(|q| q.0).collect();
            if t.half_edges
                .iter()
                .any(|(id, e)| unused.contains(&e.origin) && !removed.contains(&id))
            {
                return None;
            }
            Some((ring, inside, unused, f.outer_loop, g.outer_loop, g.shell?))
        };
        let Some((ring, inside, unused, keep, drop_loop, shell)) = plan() else {
            continue;
        };
        for (i, &h) in ring.iter().enumerate() {
            let e = &mut t.half_edges[h];
            e.loop_id = Some(keep);
            e.next = Some(ring[(i + 1) % ring.len()]);
            e.prev = Some(ring[(i + ring.len() - 1) % ring.len()]);
            t.vertices[e.origin].half_edge = Some(h);
        }
        t.loops[keep].half_edge = ring[0];
        for (h, edge, _) in inside {
            t.half_edges.remove(h);
            t.edges.remove(edge);
        }
        for v in unused {
            t.vertices.remove(v);
        }
        t.loops.remove(drop_loop);
        t.faces.remove(b);
        t.shells[shell].faces.retain(|&id| id != b);
        for (id, _) in stations.values_mut() {
            if *id == b {
                *id = a;
            }
        }
    }
}

/// Preserve distinct intersection and stock stations on a partial turn.
/// A blind cut splits a cylinder down to the far cap. Its axial seam can
/// end just inside a cap chord. Insert the missing point only when the
/// adjacent unpaired wall edges on the same cylinder witness both halves.
/// Accept this pass only if the whole boundary closes without coarse welding.
pub(crate) fn close_cut(
    t: &mut Topology,
    geom: &vcad_kernel_geom::GeometryStore,
    tol: f64,
) -> bool {
    crate::repair::repair_topology_fine(t, tol);
    let mut walls = BTreeMap::new();
    let mut caps = Vec::new();
    for (_, f) in &t.faces {
        if !f.inner_loops.is_empty() {
            return false;
        }
        let kind = geom.surfaces[f.surface_index].surface_type();
        for h in t.loop_half_edges(f.outer_loop) {
            if t.half_edges[h].twin.is_some() {
                continue;
            }
            let u = t.half_edges[h].origin;
            let v = t.half_edge_dest(h);
            match kind {
                SurfaceKind::Cylinder => {
                    for (a, b) in [(u, v), (v, u)] {
                        walls
                            .entry(a)
                            .or_insert_with(BTreeSet::new)
                            .insert((f.surface_index, b));
                    }
                }
                SurfaceKind::Plane => {
                    let Some(plane) = geom.surfaces[f.surface_index]
                        .as_any()
                        .downcast_ref::<vcad_kernel_geom::Plane>()
                    else {
                        return false;
                    };
                    caps.push((h, u, v, *plane.normal_dir.as_ref()));
                }
                _ => return false,
            }
        }
    }
    let mut split = false;
    for (h, u, v, normal) in caps {
        let (Some(l), Some(r)) = (walls.get(&u), walls.get(&v)) else {
            continue;
        };
        if l.iter().any(|&(_, w)| w == v) {
            continue;
        }
        let a = t.vertices[u].point;
        let d = t.vertices[v].point - a;
        let len = d.norm();
        if len <= 2. * tol {
            continue;
        }
        let mut hits = l.intersection(r).filter(|&&(_, w)| {
            let p = t.vertices[w].point - a;
            let along = p.dot(d) / len;
            p.dot(normal).abs() < tol
                && along > tol
                && along < len - tol
                && (p - d * (along / len)).norm() < 1.5e-3
        });
        let Some(&(_, w)) = hits.next() else { continue };
        if hits.next().is_some() {
            return false;
        }
        let Some(next) = t.half_edges[h].next else {
            return false;
        };
        let k = t.add_half_edge(w);
        t.half_edges[k].loop_id = t.half_edges[h].loop_id;
        t.half_edges[k].prev = Some(h);
        t.half_edges[k].next = Some(next);
        t.half_edges[h].next = Some(k);
        t.half_edges[next].prev = Some(k);
        split = true;
    }
    if split {
        crate::repair::repair_topology_fine(t, tol);
    }
    pair_crossings(t);
    t.half_edges
        .values()
        .all(|h| h.loop_id.is_none() || h.twin.is_some())
}

/// Split cylinders can have several patches, including an inward stock
/// wall and a cutter joined along a vertical edge. Flip a connected group
/// only when all free uses match a fixed forward boundary one-to-one.
fn pair_crossings(t: &mut Topology) {
    use vcad_kernel_topo::Orientation;
    if t.faces.values().any(|f| !f.inner_loops.is_empty()) {
        return;
    }
    let mut uses = BTreeMap::new();
    for (id, face) in &t.faces {
        for h in t.loop_half_edges(face.outer_loop) {
            let u = t.half_edges[h].origin;
            let v = t.half_edge_dest(h);
            if u == v {
                return;
            }
            uses.entry((u.min(v), u.max(v)))
                .or_insert_with(Vec::new)
                .push((id, h));
        }
    }
    let mut reverse = BTreeSet::new();
    let mut pairs = Vec::new();
    let mut linked = BTreeMap::new();
    for edges in uses.values() {
        let &[(a, h), (b, k)] = edges.as_slice() else {
            return;
        };
        let (e, o) = (&t.half_edges[h], &t.half_edges[k]);
        if e.twin == Some(k) && o.twin == Some(h) && e.origin != o.origin {
            linked.entry(a).or_insert_with(Vec::new).push(b);
            linked.entry(b).or_insert_with(Vec::new).push(a);
        } else if e.twin.is_none()
            && o.twin.is_none()
            && e.origin == o.origin
            && t.faces[a].orientation != t.faces[b].orientation
        {
            reverse.insert(if t.faces[a].orientation == Orientation::Reversed {
                a
            } else {
                b
            });
            pairs.push((h, k));
        } else {
            return;
        }
    }
    let mut stack: Vec<_> = reverse.iter().copied().collect();
    let mut change = Vec::new();
    while let Some(id) = stack.pop() {
        if t.faces[id].orientation != Orientation::Reversed {
            return;
        }
        for &peer in linked.get(&id).into_iter().flatten() {
            if reverse.insert(peer) {
                stack.push(peer);
            }
        }
        for h in t.loop_half_edges(t.faces[id].outer_loop) {
            change.push((h, t.half_edge_dest(h)));
        }
    }
    for (h, v) in change {
        let e = &mut t.half_edges[h];
        e.origin = v;
        std::mem::swap(&mut e.next, &mut e.prev);
        t.vertices[v].half_edge = Some(h);
    }
    for (h, k) in pairs {
        t.add_edge(h, k);
    }
}
