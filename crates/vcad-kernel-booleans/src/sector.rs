//! Carry material coordinates across sewing when all original sector
//! boundaries are intact. Cutting across a rail invalidates the chart.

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
