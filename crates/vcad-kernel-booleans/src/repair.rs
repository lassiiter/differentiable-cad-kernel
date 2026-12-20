//! Post-boolean topology repair utilities.
//!
//! Repairs are conservative and operate on topology only. The goal is to
//! heal small gaps and inconsistencies caused by tolerance issues:
//! - collapse zero-length half-edges
//! - remove local A-B-A spikes in loops
//! - pair orphan half-edges into edges when endpoints match

use std::collections::HashMap;

use vcad_kernel_geom::{GeometryStore, Plane};
use vcad_kernel_math::Point3;
use vcad_kernel_topo::{HalfEdgeId, Topology, VertexId};

/// Repair common topology issues in-place.
pub fn repair_topology(topo: &mut Topology, tolerance: f64) {
    repair_topology_fine(topo, tolerance);
    repair_boundary_gaps(topo, tolerance, None);
}

/// Repair without the coarse seam-snap round. Used before classification,
/// where the split solids are almost entirely unpaired — the coarse round's
/// unpaired-only guard is vacuous there and snapping through the vertices
/// of tangent-but-distinct features fuses them.
pub fn repair_topology_fine(topo: &mut Topology, tolerance: f64) {
    collapse_degenerate_half_edges(topo, tolerance);
    cleanup_loop_spikes(topo, tolerance);
    collapse_degenerate_half_edges(topo, tolerance);
    split_edges_at_interior_vertices(topo, tolerance);
    pair_half_edges(topo, tolerance);
}

/// Second pass for unmatched boundaries after fine repair. A reversed
/// tool can have an exactly matching opening that needs reorientation
/// before these edges can be distinguished from genuine gaps.
pub(crate) fn repair_boundary_gaps(
    topo: &mut Topology,
    tolerance: f64,
    geom: Option<&GeometryStore>,
) {
    // Coarse split-only round: split-curve discretization can leave one
    // face's seam vertex up to chord-sag off its neighbor's edge (a
    // line×polyline crossing on the cap vs the line×circle point on the
    // wall). Snapping the edge THROUGH the existing vertex (splitting at
    // it) makes both loops share the vertex, so the pieces pair by id.
    // Only still-unpaired half-edges are touched; the distortion is
    // bounded by the tolerance, i.e. tessellation-error scale.
    const SEAM_SNAP_TOL: f64 = 1.5e-3;
    // Vertex WELDING eats features at the weld radius, unlike edge splits
    // (which distort by at most the vertex-to-edge distance). Keep it just
    // above the grazing chord-vs-circle offset at SAG=1e-3 grids.
    const SEAM_WELD_TOL: f64 = 1.5e-3;
    if tolerance < SEAM_SNAP_TOL && std::env::var("VCAD_NO_WELD").is_err() {
        split_edges_at_interior_vertices_boundary(topo, SEAM_SNAP_TOL);
        pair_half_edges(topo, tolerance);
        // Endpoint-vs-endpoint mismatches (e.g. the wall splitter's exact
        // line×circle corner vs the cap splitter's line×chord crossing)
        // can't be fixed by splitting — weld nearby vertices, but ONLY
        // those on still-unpaired (boundary) half-edges, so interior
        // geometry is never disturbed.
        if std::env::var("VCAD_NO_WELD2").is_err() {
            weld_boundary_vertices(topo, SEAM_WELD_TOL, geom);
        }
        collapse_degenerate_half_edges(topo, tolerance);
        cleanup_loop_spikes(topo, tolerance);
        split_edges_at_interior_vertices(topo, tolerance);
        pair_half_edges(topo, tolerance);
    }
}

/// Weld vertices of unpaired half-edges that lie within `tolerance` of each
/// other: all references are rewritten to one survivor per cluster.
fn weld_boundary_vertices(topo: &mut Topology, tolerance: f64, geom: Option<&GeometryStore>) {
    // Vertices on unpaired loop half-edges (either endpoint).
    let mut boundary: Vec<(VertexId, Point3)> = Vec::new();
    {
        let mut seen = std::collections::HashSet::new();
        for (he_id, he) in &topo.half_edges {
            if he.twin.is_some() || he.loop_id.is_none() {
                continue;
            }
            let dest = topo.half_edge_dest(he_id);
            for v in [he.origin, dest] {
                if seen.insert(v) {
                    boundary.push((v, topo.vertices[v].point));
                }
            }
        }
    }
    let mut merge_map: HashMap<VertexId, VertexId> = HashMap::new();
    for i in 0..boundary.len() {
        if merge_map.contains_key(&boundary[i].0) {
            continue;
        }
        for j in (i + 1)..boundary.len() {
            if merge_map.contains_key(&boundary[j].0) {
                continue;
            }
            if are_close(&boundary[i].1, &boundary[j].1, tolerance) {
                merge_map.insert(boundary[j].0, boundary[i].0);
            }
        }
    }
    if merge_map.is_empty() {
        return;
    }
    // Two adjacent samples of the same open rim can fall in a weld
    // cluster. Prefer the junction of two supports over a subdivision
    // of a single support, and a paired endpoint over an intermediate
    // sample in pairs. Check triples separately when geometry is available.
    // Neither rule changes cluster membership.
    preserve_rim_junctions(topo, &mut merge_map);
    if let Some(geom) = geom {
        preserve_planar_corners(topo, geom, &mut merge_map, tolerance);
    }
    let he_ids: Vec<_> = topo.half_edges.keys().collect();
    for he_id in he_ids {
        let origin = topo.half_edges[he_id].origin;
        if let Some(&target) = merge_map.get(&origin) {
            topo.half_edges[he_id].origin = target;
        }
    }
    // Sorted, not `merge_map` order: a slotmap recycles freed slots LIFO,
    // so the removal order decides the keys later vertices receive — and
    // `HashMap` order is seeded per process. See the same fix (and the
    // measured stator numbers) in `sew::merge_nearby_vertices`.
    let mut merged: Vec<_> = merge_map.keys().copied().collect();
    merged.sort_unstable();
    for v_id in merged {
        topo.vertices.remove(v_id);
    }
}

/// At a clipped planar corner, a cap and the cutter wall can each end
/// in a short unpaired edge. Their common endpoint may be the only
/// member of a weld cluster on all three planes. Keep that vertex,
/// without changing cluster membership or moving any point.
fn preserve_planar_corners(
    topo: &Topology,
    geom: &GeometryStore,
    merges: &mut HashMap<VertexId, VertexId>,
    tolerance: f64,
) {
    #[derive(Default)]
    struct Cluster {
        sources: usize,
        supports: Vec<usize>,
        links: Vec<(VertexId, VertexId, usize)>,
    }

    let mut groups = HashMap::<VertexId, Cluster>::new();
    for &target in merges.values() {
        groups.entry(target).or_default().sources += 1;
    }
    groups.retain(|_, group| group.sources == 2);
    if groups.is_empty() {
        return;
    }

    let root = |v: VertexId| merges.get(&v).copied().unwrap_or(v);
    for (h, e) in &topo.half_edges {
        let u = e.origin;
        let target = root(u);
        let Some(group) = groups.get_mut(&target) else {
            continue;
        };
        let Some(ring) = e.loop_id else { continue };
        let Some(face) = topo.loops[ring].face else {
            continue;
        };
        let surface = topo.faces[face].surface_index;
        group.supports.push(surface);
        if e.twin.is_none() {
            let v = topo.half_edge_dest(h);
            if v != u && root(v) == target {
                group.links.push((u, v, surface));
            }
        }
    }

    let plane = |i: usize| geom.surfaces.get(i)?.as_any().downcast_ref::<Plane>();
    for (target, mut group) in groups {
        let &[(a, b, p), (c, d, q)] = group.links.as_slice() else {
            continue;
        };
        if p == q {
            continue;
        }
        let (corner, other) = match (a == c || a == d, b == c || b == d) {
            (true, false) => (a, b),
            (false, true) => (b, a),
            _ => continue,
        };
        if corner == target {
            continue;
        }
        group.supports.sort_unstable();
        group.supports.dedup();
        let &[i, j, k] = group.supports.as_slice() else {
            continue;
        };
        let (Some(x), Some(y), Some(z)) = (plane(i), plane(j), plane(k)) else {
            continue;
        };
        let [nx, ny, nz] = [x, y, z].map(|s| *s.normal_dir.as_ref());
        if nx.dot(ny.cross(nz)).abs() <= 1e-6 {
            continue;
        }
        let on_all = |v| {
            [x, y, z].iter().all(|s| {
                (topo.vertices[v].point - s.origin)
                    .dot(*s.normal_dir.as_ref())
                    .abs()
                    < 1e-8
            })
        };
        let last = if corner == c { d } else { c };
        let point = topo.vertices[corner].point;
        if on_all(corner)
            && [other, last]
                .iter()
                .all(|&v| !on_all(v) && (topo.vertices[v].point - point).norm() <= tolerance)
        {
            merges.remove(&corner);
            merges.insert(other, corner);
            merges.insert(last, corner);
        }
    }
}

fn preserve_rim_junctions(
    topo: &Topology,
    merges: &mut HashMap<vcad_kernel_topo::VertexId, vcad_kernel_topo::VertexId>,
) {
    use std::collections::HashSet;
    let mut targets = HashSet::new();
    let mut multiple = HashSet::new();
    for &target in merges.values() {
        if !targets.insert(target) {
            multiple.insert(target);
        }
    }
    // A planar cap can be split at a chord crossing. Both endpoints
    // then touch paired edges, but only the wall corner joins distinct
    // supports. An edge with no face information cannot break a tie.
    let support = |id: HalfEdgeId| {
        let face = topo.loops.get(topo.half_edges.get(id)?.loop_id?)?.face?;
        Some((face, topo.faces.get(face)?.surface_index))
    };
    let mut junctions = HashSet::new();
    let mut corners = HashSet::new();
    let mut subdivisions = HashSet::new();
    let mut adjacent = HashSet::new();
    for (h, e) in &topo.half_edges {
        if let Some(twin) = e.twin {
            if !targets.contains(&e.origin) && !merges.contains_key(&e.origin) {
                continue;
            }
            if topo
                .half_edges
                .get(twin)
                .is_some_and(|mate| mate.twin == Some(h))
            {
                junctions.insert(e.origin);
                if let (Some((a, sa)), Some((b, sb))) = (support(h), support(twin)) {
                    if sa != sb {
                        corners.insert(e.origin);
                    } else if a != b {
                        subdivisions.insert(e.origin);
                    }
                }
            }
        } else if let Some(v) = topo.half_edge_dest_opt(h) {
            let u = e.origin;
            if merges.get(&u) == Some(&v) {
                adjacent.insert((u, v));
            } else if merges.get(&v) == Some(&u) {
                adjacent.insert((v, u));
            }
        }
    }
    for (sample, target) in adjacent {
        if !multiple.contains(&target)
            && junctions.contains(&sample)
            && (!junctions.contains(&target)
                || (corners.contains(&sample)
                    && subdivisions.contains(&target)
                    && !corners.contains(&target)))
        {
            merges.remove(&sample);
            merges.insert(target, sample);
        }
    }
}

/// Make loops conforming: split unpaired half-edges at existing vertices
/// that lie in their interior.
///
/// Trimming splits one operand's face boundary at intersection points, but
/// the neighboring face that shares the untrimmed edge keeps it whole — a
/// T-junction. The whole edge can never pair with the two halves, so the
/// sewn shell reports open edges, tessellation inherits seam cracks, and
/// downstream booleans on the result degrade or blow up. Splitting the
/// whole edge at the interior vertex (reusing the existing `VertexId`, so
/// `pair_half_edges` can pair the pieces by id) restores a conforming,
/// closed shell.
fn split_edges_at_interior_vertices(topo: &mut Topology, tolerance: f64) {
    split_edges_at_interior_vertices_impl(topo, tolerance, false)
}

/// Like `split_edges_at_interior_vertices`, but only considers vertices
/// that touch an unpaired half-edge (see `boundary_only` below).
fn split_edges_at_interior_vertices_boundary(topo: &mut Topology, tolerance: f64) {
    split_edges_at_interior_vertices_impl(topo, tolerance, true)
}

fn split_edges_at_interior_vertices_impl(topo: &mut Topology, tolerance: f64, boundary_only: bool) {
    // Snapshot loop vertices (id + position). Only vertices that appear in
    // loops matter; isolated vertices can't be a neighbor's endpoint. In
    // `boundary_only` mode (the coarse seam-snap round) only vertices that
    // touch an UNPAIRED half-edge qualify: a genuine crack is open on BOTH
    // sides, whereas the vertices of an already-paired boundary that merely
    // passes nearby (a face tangent to a cylinder wall) must not attract
    // splits — snapping through them fuses distinct features.
    let mut verts: Vec<(vcad_kernel_topo::VertexId, Point3)> = Vec::new();
    {
        let mut boundary_verts = std::collections::HashSet::new();
        if boundary_only {
            for (he_id, he) in &topo.half_edges {
                if he.loop_id.is_some() && he.twin.is_none() {
                    boundary_verts.insert(he.origin);
                    boundary_verts.insert(topo.half_edge_dest(he_id));
                }
            }
        }
        let mut seen = std::collections::HashSet::new();
        for (_, he) in &topo.half_edges {
            if he.loop_id.is_none() {
                continue;
            }
            if boundary_only && !boundary_verts.contains(&he.origin) {
                continue;
            }
            if seen.insert(he.origin) {
                verts.push((he.origin, topo.vertices[he.origin].point));
            }
        }
    }

    // Spatial prefilter. The hit test below accepts a vertex only when it
    // lies within `tolerance` of a point ON the segment, so every hit sits
    // inside the segment's AABB grown by `tolerance` — yet the scan below
    // walked ALL of `verts` for every half-edge, i.e. O(E·V). That is the
    // single dominant cost of a boolean once a solid carries a few dozen
    // features (a 30-hole plate spent half its wall clock right here), and
    // it is what makes a chain of cuts against one growing subject cost
    // quadratically more than one batched cut.
    //
    // Sorting the vertex INDICES by x lets each segment binary-search its
    // own x-slab; re-sorting the surviving candidates by index restores
    // their original `verts` order, so the hit list — and hence the emitted
    // half-edge chain — is identical to what the linear scan produced.
    let mut by_x: Vec<u32> = (0..verts.len() as u32).collect();
    by_x.sort_by(|&i, &j| {
        verts[i as usize]
            .1
            .x
            .partial_cmp(&verts[j as usize].1.x)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let xs: Vec<f64> = by_x.iter().map(|&i| verts[i as usize].1.x).collect();

    let he_ids: Vec<_> = topo.half_edges.keys().collect();
    let mut cand: Vec<u32> = Vec::new();
    for he_id in he_ids {
        // Only unpaired half-edges: a paired edge already conforms with its
        // twin, and splitting it would need a synchronized twin split.
        if topo.half_edges[he_id].twin.is_some() || topo.half_edges[he_id].loop_id.is_none() {
            continue;
        }
        let next = match topo.half_edges[he_id].next {
            Some(n) => n,
            None => continue,
        };
        if next == he_id {
            continue; // single-edge loop (closed curve)
        }
        let v0 = topo.half_edges[he_id].origin;
        let v1 = topo.half_edges[next].origin;
        let a = topo.vertices[v0].point;
        let b = topo.vertices[v1].point;
        let ab = b - a;
        let len2 = ab.dot(ab);
        if len2 <= tolerance * tolerance {
            continue;
        }
        let len = len2.sqrt();

        // Candidates: vertices in the segment's tolerance-grown AABB.
        let (lo, hi) = (
            Point3::new(
                a.x.min(b.x) - tolerance,
                a.y.min(b.y) - tolerance,
                a.z.min(b.z) - tolerance,
            ),
            Point3::new(
                a.x.max(b.x) + tolerance,
                a.y.max(b.y) + tolerance,
                a.z.max(b.z) + tolerance,
            ),
        );
        let slab_start = xs.partition_point(|&x| x < lo.x);
        let slab_end = xs.partition_point(|&x| x <= hi.x);
        cand.clear();
        cand.extend(by_x[slab_start..slab_end].iter().copied().filter(|&i| {
            let p = verts[i as usize].1;
            p.y >= lo.y && p.y <= hi.y && p.z >= lo.z && p.z <= hi.z
        }));
        cand.sort_unstable();

        // Interior vertices within `tolerance` of segment ab, ordered by t.
        let mut hits: Vec<(f64, vcad_kernel_topo::VertexId)> = Vec::new();
        for &(vid, p) in cand.iter().map(|&i| &verts[i as usize]) {
            if vid == v0 || vid == v1 {
                continue;
            }
            let t = (p - a).dot(ab) / len2;
            // Strict interior: at least `tolerance` away from both endpoints.
            let margin = tolerance / len;
            if t <= margin || t >= 1.0 - margin {
                continue;
            }
            let foot = a + ab * t;
            if are_close(&p, &foot, tolerance) {
                hits.push((t, vid));
            }
        }
        if hits.is_empty() {
            continue;
        }
        hits.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
        hits.dedup_by_key(|h| h.1);

        // Rechain: he keeps the first sub-segment (origin v0); each hit
        // starts a new half-edge, the last one ending at the original dest.
        let loop_id = topo.half_edges[he_id].loop_id;
        let mut prev = he_id;
        for &(_, vid) in &hits {
            let he_new = topo.add_half_edge(vid);
            topo.half_edges[he_new].loop_id = loop_id;
            topo.half_edges[he_new].prev = Some(prev);
            topo.half_edges[he_new].next = Some(next);
            topo.half_edges[prev].next = Some(he_new);
            topo.half_edges[next].prev = Some(he_new);
            prev = he_new;
        }
    }
}

fn collapse_degenerate_half_edges(topo: &mut Topology, tolerance: f64) {
    let he_ids: Vec<_> = topo.half_edges.keys().collect();
    for he_id in he_ids {
        let loop_id = topo.half_edges[he_id].loop_id;
        if loop_id.is_none() {
            continue;
        }
        let next = match topo.half_edges[he_id].next {
            Some(next) => next,
            None => continue,
        };

        // Don't collapse half-edges that form a single-edge loop (valid closed curves like circles)
        if next == he_id {
            continue;
        }

        // Don't collapse half-edges that have a twin - they're part of a valid edge pair
        // (even if origin == dest, they might represent closed curves like circles)
        if topo.half_edges[he_id].twin.is_some() {
            continue;
        }

        let origin = topo.half_edges[he_id].origin;
        let dest = topo.half_edges[next].origin;
        let origin_point = topo.vertices[origin].point;
        let dest_point = topo.vertices[dest].point;
        if are_close(&origin_point, &dest_point, tolerance) {
            unlink_half_edge(topo, he_id);
        }
    }
}

fn cleanup_loop_spikes(topo: &mut Topology, tolerance: f64) {
    let loop_ids: Vec<_> = topo.loops.keys().collect();
    for loop_id in loop_ids {
        let mut changed = true;
        while changed {
            changed = false;
            let hes: Vec<_> = topo.loop_half_edges(loop_id).collect();
            if hes.len() < 3 {
                break;
            }
            for i in 0..hes.len() {
                let he_prev = hes[(i + hes.len() - 1) % hes.len()];
                let he_mid = hes[i];
                let he_next = hes[(i + 1) % hes.len()];

                // Don't remove half-edges that have a twin - they're part of a valid edge pair
                if topo.half_edges[he_mid].twin.is_some() {
                    continue;
                }

                let v_prev = topo.half_edges[he_prev].origin;
                let v_next = topo.half_edges[he_next].origin;
                let p_prev = topo.vertices[v_prev].point;
                let p_next = topo.vertices[v_next].point;
                if are_close(&p_prev, &p_next, tolerance) {
                    topo.half_edges[he_next].origin = v_prev;
                    unlink_half_edge(topo, he_mid);
                    changed = true;
                    break;
                }
            }
        }
    }
}

fn pair_half_edges(topo: &mut Topology, tolerance: f64) {
    // Use vertex IDs directly for matching (after vertex merging, IDs are canonical)
    // Also use position-based fallback with coarser tolerance for robustness
    use vcad_kernel_topo::VertexId;

    // First pass: match by vertex IDs (fast and exact)
    let mut id_candidates: HashMap<(VertexId, VertexId), HalfEdgeId> = HashMap::new();
    let he_ids: Vec<_> = topo.half_edges.keys().collect();

    for he_id in &he_ids {
        if topo.half_edges[*he_id].twin.is_some() {
            continue;
        }
        if topo.half_edges[*he_id].loop_id.is_none() {
            continue;
        }
        let next = match topo.half_edges[*he_id].next {
            Some(next) => next,
            None => continue,
        };
        let origin = topo.half_edges[*he_id].origin;
        let dest = topo.half_edges[next].origin;

        // Look for twin going dest -> origin
        if let Some(&twin_he) = id_candidates.get(&(dest, origin)) {
            if topo.half_edges[twin_he].twin.is_none() {
                topo.add_edge(*he_id, twin_he);
                id_candidates.remove(&(dest, origin));
                continue;
            }
        }
        // Store for later matching
        id_candidates.insert((origin, dest), *he_id);
    }

    // Second pass: match remaining by position (for cases where vertex IDs differ but positions match)
    let mut pos_candidates: HashMap<EdgeKey, HalfEdgeInfo> = HashMap::new();

    for he_id in he_ids {
        if topo.half_edges[he_id].twin.is_some() {
            continue;
        }
        if topo.half_edges[he_id].loop_id.is_none() {
            continue;
        }
        let next = match topo.half_edges[he_id].next {
            Some(next) => next,
            None => continue,
        };
        let origin = topo.half_edges[he_id].origin;
        let dest = topo.half_edges[next].origin;
        // Use coarser tolerance (2x) for position matching to handle floating point issues
        let origin_key = VertexKey::from_point(&topo.vertices[origin].point, tolerance * 2.0);
        let dest_key = VertexKey::from_point(&topo.vertices[dest].point, tolerance * 2.0);
        let edge_key = EdgeKey::new(origin_key, dest_key);

        if let Some(existing) = pos_candidates.remove(&edge_key) {
            let opposite = existing.origin_key == dest_key && existing.dest_key == origin_key;
            if opposite
                && topo.half_edges[existing.half_edge].twin.is_none()
                && topo.half_edges[he_id].twin.is_none()
            {
                topo.add_edge(existing.half_edge, he_id);
            } else {
                pos_candidates.insert(edge_key, existing);
            }
        } else {
            pos_candidates.insert(
                edge_key,
                HalfEdgeInfo {
                    half_edge: he_id,
                    origin_key,
                    dest_key,
                },
            );
        }
    }
}

fn unlink_half_edge(topo: &mut Topology, he_id: HalfEdgeId) {
    let loop_id = match topo.half_edges[he_id].loop_id {
        Some(loop_id) => loop_id,
        None => return,
    };
    let prev = match topo.half_edges[he_id].prev {
        Some(prev) => prev,
        None => return,
    };
    let next = match topo.half_edges[he_id].next {
        Some(next) => next,
        None => return,
    };
    if prev == he_id || next == he_id {
        return;
    }

    topo.half_edges[prev].next = Some(next);
    topo.half_edges[next].prev = Some(prev);
    if topo.loops[loop_id].half_edge == he_id {
        topo.loops[loop_id].half_edge = next;
    }

    let origin = topo.half_edges[he_id].origin;
    if topo.vertices[origin].half_edge == Some(he_id) {
        topo.vertices[origin].half_edge = Some(next);
    }

    if let Some(twin) = topo.half_edges[he_id].twin {
        topo.half_edges[twin].twin = None;
        topo.half_edges[twin].edge = None;
    }
    if let Some(edge_id) = topo.half_edges[he_id].edge {
        topo.edges.remove(edge_id);
    }

    topo.half_edges[he_id].twin = None;
    topo.half_edges[he_id].edge = None;
    topo.half_edges[he_id].loop_id = None;
    topo.half_edges[he_id].next = None;
    topo.half_edges[he_id].prev = None;
}

fn are_close(a: &Point3, b: &Point3, tolerance: f64) -> bool {
    (a - b).norm_squared() <= tolerance * tolerance
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct VertexKey {
    x: i64,
    y: i64,
    z: i64,
}

impl VertexKey {
    fn from_point(p: &Point3, tolerance: f64) -> Self {
        let scale = if tolerance > 0.0 {
            1.0 / tolerance
        } else {
            1.0e6
        };
        Self {
            x: (p.x * scale).round() as i64,
            y: (p.y * scale).round() as i64,
            z: (p.z * scale).round() as i64,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct EdgeKey {
    a: VertexKey,
    b: VertexKey,
}

impl EdgeKey {
    fn new(a: VertexKey, b: VertexKey) -> Self {
        if vertex_key_less(a, b) {
            Self { a, b }
        } else {
            Self { a: b, b: a }
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct HalfEdgeInfo {
    half_edge: HalfEdgeId,
    origin_key: VertexKey,
    dest_key: VertexKey,
}

fn vertex_key_less(a: VertexKey, b: VertexKey) -> bool {
    (a.x, a.y, a.z) < (b.x, b.y, b.z)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_collapse_degenerate_half_edge() {
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Point3::new(0.0, 0.0, 0.0));
        let v1 = topo.add_vertex(Point3::new(1.0, 0.0, 0.0));

        let he0 = topo.add_half_edge(v0);
        let he1 = topo.add_half_edge(v1);
        let he2 = topo.add_half_edge(v1);

        let loop_id = topo.add_loop(&[he0, he1, he2]);
        topo.add_face(loop_id, 0, vcad_kernel_topo::Orientation::Forward);

        repair_topology(&mut topo, 1e-6);

        assert!(topo.half_edges[he1].loop_id.is_none());
        assert_eq!(topo.half_edges[he0].next, Some(he2));
        assert_eq!(topo.half_edges[he2].prev, Some(he0));
    }

    #[test]
    fn test_pair_half_edges() {
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Point3::new(0.0, 0.0, 0.0));
        let v1 = topo.add_vertex(Point3::new(1.0, 0.0, 0.0));

        let he0 = topo.add_half_edge(v0);
        let he1 = topo.add_half_edge(v1);
        let loop_a = topo.add_loop(&[he0, he1]);
        topo.add_face(loop_a, 0, vcad_kernel_topo::Orientation::Forward);

        let he2 = topo.add_half_edge(v1);
        let he3 = topo.add_half_edge(v0);
        let loop_b = topo.add_loop(&[he2, he3]);
        topo.add_face(loop_b, 1, vcad_kernel_topo::Orientation::Forward);

        repair_topology(&mut topo, 1e-6);

        let twin = topo.half_edges[he0].twin.expect("expected paired twin");
        let dest = topo.half_edge_dest(he0);
        let twin_dest = topo.half_edge_dest(twin);
        assert_eq!(topo.half_edges[twin].origin, dest);
        assert_eq!(twin_dest, topo.half_edges[he0].origin);
    }

    #[test]
    fn weld_tie_break_requires_a_unique_adjacent_corner() {
        // Each endpoint has a paired edge. Only one is shared by faces
        // with different support IDs unless we request a true tie.
        for (tie, adjacent, third) in [
            (false, true, false),
            (true, true, false),
            (false, false, false),
            (false, true, true),
        ] {
            let mut t = Topology::new();
            let corner = t.add_vertex(Point3::new(0., 0., 0.));
            let chord = t.add_vertex(Point3::new(0.001, 0., 0.));
            let extra = t.add_vertex(Point3::new(0., 0.001, 0.));
            for (v, surface) in [(corner, 1), (chord, usize::from(tie))] {
                let other = t.add_vertex(Point3::new(0., 1., 0.));
                let a = t.add_half_edge(v);
                let b = t.add_half_edge(other);
                for (h, end, s) in [(a, other, 0), (b, v, surface)] {
                    let tail = t.add_half_edge(end);
                    let ring = t.add_loop(&[h, tail]);
                    t.add_face(ring, s, vcad_kernel_topo::Orientation::Forward);
                }
                t.add_edge(a, b);
            }
            if adjacent {
                let edge = [corner, chord, extra].map(|v| t.add_half_edge(v));
                let ring = t.add_loop(&edge);
                t.add_face(ring, 2, vcad_kernel_topo::Orientation::Forward);
            }
            let mut merges = HashMap::from([(corner, chord)]);
            if third {
                merges.insert(extra, chord);
            }
            let original = merges.clone();
            preserve_rim_junctions(&t, &mut merges);
            if !tie && adjacent && !third {
                assert_eq!(merges, HashMap::from([(chord, corner)]));
            } else {
                assert_eq!(merges, original);
            }
        }
    }

    #[test]
    fn triple_weld_requires_a_unique_planar_corner() {
        use vcad_kernel_math::Vec3;

        let mut t = Topology::new();
        let origin = Point3::new(0., 0., 0.);
        let corner = t.add_vertex(origin);
        let wall = t.add_vertex(Point3::new(0., 0.0002, 0.));
        let chord = t.add_vertex(Point3::new(0.0001, 0., 0.));
        let x = t.add_vertex(Point3::new(1., 0., 0.));
        let y = t.add_vertex(Point3::new(0., 1., 0.));
        let z = t.add_vertex(Point3::new(0., 0., 1.));
        let mut geom = GeometryStore::new();
        for (vertices, normal) in [
            ([wall, corner, x], Vec3::z()),
            ([corner, chord, z], Vec3::y()),
            ([wall, y, z], Vec3::x()),
        ] {
            let surface = geom.add_surface(Box::new(Plane::from_normal(origin, normal)));
            let edges = vertices.map(|v| t.add_half_edge(v));
            let ring = t.add_loop(&edges);
            t.add_face(ring, surface, vcad_kernel_topo::Orientation::Forward);
        }

        let expected = HashMap::from([(wall, corner), (chord, corner)]);
        for target in [wall, corner, chord] {
            let mut merges = HashMap::new();
            for v in [corner, wall, chord] {
                if v != target {
                    merges.insert(v, target);
                }
            }
            preserve_planar_corners(&t, &geom, &mut merges, 1e-3);
            assert_eq!(merges, expected);
        }

        let original = HashMap::from([(corner, wall), (chord, wall)]);
        let mut larger = original.clone();
        larger.insert(y, wall);
        let mut merges = larger.clone();
        preserve_planar_corners(&t, &geom, &mut merges, 1e-3);
        assert_eq!(merges, larger);

        // Both an off-plane corner and a second feasible point are ambiguous.
        for (v, point) in [(wall, origin), (corner, Point3::new(0., 0., 1e-5))] {
            let saved = t.vertices[v].point;
            t.vertices[v].point = point;
            let mut merges = original.clone();
            preserve_planar_corners(&t, &geom, &mut merges, 1e-3);
            assert_eq!(merges, original);
            t.vertices[v].point = saved;
        }
    }
}
