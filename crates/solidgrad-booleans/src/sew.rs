//! Topology reconstruction — sew selected faces into a result solid.
//!
//! After classification, we have sets of faces from both solids to keep.
//! This module copies those faces into a new BRepSolid, merging vertices
//! within tolerance and building proper shell/solid topology.
//!
//! # Important Implementation Note: Face Orientation Reversal
//!
//! When performing a boolean difference (A - B), faces from B that are kept
//! need their normals flipped to point into the resulting solid (they become
//! interior walls of holes/cavities).
//!
//! ## The Bug That Was Fixed
//!
//! There are two ways to flip a face's effective normal:
//! 1. Flip the `orientation` field (Forward ↔ Reversed)
//! 2. Reverse the loop vertex order (changes winding, which changes computed normal)
//!
//! The old code did BOTH when `reverse_b=true`:
//! - `copy_loop` reversed vertex order → normal flipped
//! - `copy_faces` flipped orientation → normal flipped again
//!
//! Two flips cancel out! The faces ended up with their original normal direction,
//! pointing OUTWARD from the hole instead of INWARD. This caused:
//! - Hole walls to contribute POSITIVE volume instead of negative
//! - Result volume was 29088 instead of expected 27936
//! - Visual artifacts (faces rendering incorrectly)
//!
//! ## The Fix
//!
//! Only flip the orientation field, NOT the loop vertex order. The orientation
//! field is the proper B-rep mechanism for controlling face normal direction
//! relative to the underlying surface.
//!
//! ```text
//! // WRONG (double flip = no flip):
//! copy_loop(..., reverse=true)  // flips winding
//! orientation = !orientation    // flips again → back to original
//!
//! // CORRECT (single flip):
//! copy_loop(..., reverse=false) // preserve winding
//! orientation = !orientation    // flips once → correct direction
//! ```

use solidgrad_geom::{GeometryStore, SurfaceKind};
use solidgrad_math::{Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{FaceId, HalfEdgeId, Orientation, ShellType, Topology, VertexId};

use std::collections::HashMap;

use crate::repair;

mod through_cut;

/// A shell's inward cap keeps its trim order but reverses its surface
/// orientation. When a tool crosses it, one planar rim may therefore
/// run in the same direction as every edge of the new wall. Reverse
/// just that entire, completely unpaired ring. Never disturb a twin or
/// choose between coincident edges at an ambiguous junction.
fn pair_free_planar_rims(t: &mut Topology, geom: &GeometryStore) {
    if !t.half_edges.values().any(|h| h.twin.is_none()) {
        return;
    }
    let mut uses = HashMap::new();
    for (h, e) in &t.half_edges {
        if e.loop_id.is_some() && e.next.is_some() {
            let (u, v) = (e.origin, t.half_edge_dest(h));
            if u != v {
                uses.entry((u.min(v), u.max(v)))
                    .or_insert_with(Vec::new)
                    .push(h);
            }
        }
    }
    if uses.is_empty() {
        return;
    }
    let mut edits = Vec::new();
    for (id, f) in &t.faces {
        if geom.surfaces[f.surface_index].surface_type() != SurfaceKind::Plane {
            continue;
        }
        for ring in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            let pairs: Option<Vec<_>> = t
                .loop_half_edges(ring)
                .map(|h| {
                    let e = &t.half_edges[h];
                    let (u, v) = (e.origin, t.half_edge_dest(h));
                    let &[a, b] = uses.get(&(u.min(v), u.max(v)))?.as_slice() else {
                        return None;
                    };
                    let peer = if a == h {
                        b
                    } else if b == h {
                        a
                    } else {
                        return None;
                    };
                    let other = &t.half_edges[peer];
                    if e.twin.is_some()
                        || other.twin.is_some()
                        || other.origin != u
                        || t.half_edge_dest(peer) != v
                        || t.loops[other.loop_id?].face? == id
                    {
                        return None;
                    }
                    Some((h, peer, v))
                })
                .collect();
            if let Some(pairs) = pairs.filter(|v| v.len() >= 3) {
                edits.push(pairs);
            }
        }
    }
    for ring in edits {
        if ring
            .iter()
            .any(|&(h, p, _)| t.half_edges[h].twin.is_some() || t.half_edges[p].twin.is_some())
        {
            continue;
        }
        for (h, peer, v) in ring {
            let edge = &mut t.half_edges[h];
            edge.origin = v;
            std::mem::swap(&mut edge.next, &mut edge.prev);
            t.vertices[v].half_edge = Some(h);
            t.add_edge(h, peer);
        }
    }
}

/// Pair complete cut openings. The cutter's surface
/// orientation is reversed at copy time but its rims can still run in
/// the same direction as the stock's. Change traversal only when the
/// entire wall consists of paired sides and two unambiguous end rings.
/// Include all connected walls and floors to preserve existing twins.
fn pair_cut_rims(t: &mut Topology, geom: &GeometryStore) {
    use std::collections::HashSet;
    use solidgrad_geom::CylinderSurface;
    let uses = edge_uses(t);
    let mut edits = Vec::new();
    // For a polygon the axial sides belong to neighboring faces. Collect
    // the complete rings before reversing any wall, so no existing twin
    // is ever reversed on just one side.
    let planar = t
        .faces
        .values()
        .all(|f| geom.surfaces[f.surface_index].surface_type() == SurfaceKind::Plane);
    if planar {
        let caps: Vec<_> = t
            .faces
            .values()
            .filter(|f| !f.inner_loops.is_empty())
            .collect();
        let [a, b] = caps.as_slice() else { return };
        let normal = |i: usize| {
            *geom.surfaces[i]
                .normal(solidgrad_math::Point2::new(0., 0.))
                .as_ref()
        };
        let axis = normal(a.surface_index);
        if a.orientation != Orientation::Forward
            || b.orientation != Orientation::Forward
            || (axis + normal(b.surface_index)).norm() > 1e-10
            || a.inner_loops.len() != b.inner_loops.len()
        {
            return;
        }
        let mut reverse = Vec::new();
        let mut pairs = Vec::new();
        let mut changed = HashSet::new();
        let mut linked = HashSet::new();
        for ring in a.inner_loops.iter().chain(&b.inner_loops) {
            for h in t.loop_half_edges(*ring) {
                let e = &t.half_edges[h];
                if e.twin.is_some() {
                    continue;
                }
                let (u, v) = (e.origin, t.half_edge_dest(h));
                let Some(&[j, k]) = uses.get(&(u.min(v), u.max(v))).map(Vec::as_slice) else {
                    return;
                };
                let partner = if h == j { k } else { j };
                let o = &t.half_edges[partner];
                if u == v || o.twin.is_some() || o.origin != u || t.half_edge_dest(partner) != v {
                    return;
                }
                let Some(id) = o.loop_id.and_then(|l| t.loops[l].face) else {
                    return;
                };
                let f = &t.faces[id];
                if f.orientation != Orientation::Reversed
                    || t.loop_len(f.outer_loop) != 4
                    || normal(f.surface_index).dot(axis).abs() > 1e-10
                {
                    return;
                }
                changed.insert(id);
                pairs.push((partner, h));
                linked.insert(partner);
            }
        }
        for (id, f) in &t.faces {
            if !changed.contains(&id) {
                continue;
            }
            let mut count = 0;
            for h in t.loop_half_edges(f.outer_loop) {
                let e = &t.half_edges[h];
                let v = t.half_edge_dest(h);
                reverse.push((h, v));
                if linked.contains(&h) {
                    count += 1;
                    continue;
                }
                let Some(twin) = e.twin else { return };
                let other = &t.half_edges[twin];
                let Some(peer) = other.loop_id.and_then(|l| t.loops[l].face) else {
                    return;
                };
                let delta = t.vertices[v].point - t.vertices[e.origin].point;
                if !changed.contains(&peer)
                    || other.twin != Some(h)
                    || other.origin != v
                    || t.half_edge_dest(twin) != e.origin
                    || delta.norm() <= 1e-10
                    || delta.cross(axis).norm() > 1e-8
                {
                    return;
                }
            }
            if count != 2 {
                return;
            }
        }
        edits.push((reverse, pairs));
    }
    // Follow already paired rims from wall to floor and back. A stepped
    // bore can have several bands, even a band with no exposed opening.
    // Plan the reversal for the entire connected cut before editing.
    let plan = |start: FaceId| {
        let mut pending = vec![start];
        let mut walls = HashSet::new();
        let mut floors = HashSet::new();
        let mut reverse = Vec::new();
        let mut pairs = Vec::new();
        while let Some(id) = pending.pop() {
            if !walls.insert(id) {
                continue;
            }
            let f = &t.faces[id];
            if f.orientation != Orientation::Reversed || !f.inner_loops.is_empty() {
                return None;
            }
            let cylinder = geom.surfaces[f.surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            let mut caps = HashSet::new();
            let mut seam = 0;
            for h in t.loop_half_edges(f.outer_loop) {
                let e = &t.half_edges[h];
                let (u, v) = (e.origin, t.half_edge_dest(h));
                let &[a, b] = uses.get(&(u.min(v), u.max(v)))?.as_slice() else {
                    return None;
                };
                let other = if a == h { b } else { a };
                let o = &t.half_edges[other];
                if u == v {
                    return None;
                }
                reverse.push((h, v));
                let paired = e.twin == Some(other)
                    && o.twin == Some(h)
                    && o.origin == v
                    && t.half_edge_dest(other) == u;
                let ring = o.loop_id?;
                if paired && ring == f.outer_loop {
                    seam += 1;
                    continue;
                }
                let peer = t.loops[ring].face?;
                let cap = &t.faces[peer];
                let surface = &geom.surfaces[cap.surface_index];
                if surface.surface_type() != SurfaceKind::Plane
                    || surface
                        .normal(solidgrad_math::Point2::new(0., 0.))
                        .as_ref()
                        .cross(*cylinder.axis.as_ref())
                        .norm()
                        > 1e-10
                {
                    return None;
                }
                if paired && cap.orientation == Orientation::Reversed {
                    if floors.insert(peer) {
                        // Each complete floor ring must belong to one wall.
                        // The wall visit checks reciprocal twins and directions.
                        for l in
                            std::iter::once(cap.outer_loop).chain(cap.inner_loops.iter().copied())
                        {
                            let mut neighbor = None;
                            for edge in t.loop_half_edges(l) {
                                let twin = t.half_edges[edge].twin?;
                                if t.half_edges[twin].twin != Some(edge) {
                                    return None;
                                }
                                let loop_id = t.half_edges[twin].loop_id?;
                                let wall = t.loops[loop_id].face?;
                                if t.faces[wall].outer_loop != loop_id
                                    || neighbor.replace(wall).is_some_and(|w| w != wall)
                                {
                                    return None;
                                }
                                reverse.push((edge, t.half_edge_dest(edge)));
                            }
                            pending.push(neighbor?);
                        }
                    }
                } else if e.twin.is_none()
                    && o.twin.is_none()
                    && o.origin == u
                    && t.half_edge_dest(other) == v
                    && cap.inner_loops.contains(&ring)
                {
                    // Drilling a pilot after a blind recess opens an
                    // already oriented floor. Leave that floor fixed.
                    if cap.orientation == Orientation::Reversed
                        && !caps.contains(&ring)
                        && t.loop_half_edges(cap.outer_loop)
                            .any(|edge| t.half_edges[edge].twin.is_none())
                    {
                        return None;
                    }
                    pairs.push((h, other));
                } else {
                    return None;
                }
                caps.insert(ring);
            }
            let perimeter: usize = caps.iter().map(|&ring| t.loop_len(ring)).sum();
            if seam != 2 || caps.len() != 2 || t.loop_len(f.outer_loop) != perimeter + seam {
                return None;
            }
        }
        Some((walls, reverse, pairs))
    };
    let mut processed = HashSet::new();
    for (id, f) in &t.faces {
        if f.orientation != Orientation::Reversed || processed.contains(&id) {
            continue;
        }
        if let Some((walls, reverse, pairs)) = plan(id) {
            processed.extend(walls);
            if !pairs.is_empty() {
                edits.push((reverse, pairs));
            }
        }
    }
    for (reverse, pairs) in edits {
        for (h, dest) in reverse {
            let e = &mut t.half_edges[h];
            e.origin = dest;
            std::mem::swap(&mut e.next, &mut e.prev);
            t.vertices[dest].half_edge = Some(h);
        }
        for (h, other) in pairs {
            t.add_edge(h, other);
        }
    }
    if !planar {
        pair_side_opening(t, geom, &uses);
    }
}

/// A slot reaching a cylindrical side or a bore crossing a planar
/// side can leave only *part* of each
/// cutter loop unpaired. Follow existing twins through all the cut
/// patches (including the cavity of a hollow blank). Reverse traversal
/// together, keeping the surface normals and paired edge IDs intact.
/// Require a unique same-direction mate across the entire opening.
fn pair_side_opening(
    t: &mut Topology,
    geom: &GeometryStore,
    uses: &HashMap<(VertexId, VertexId), Vec<HalfEdgeId>>,
) {
    use std::collections::HashSet;
    let face = |h: HalfEdgeId| t.half_edges[h].loop_id.and_then(|l| t.loops[l].face);
    let mut pending = Vec::new();
    let mut pairs = Vec::new();
    let mut side = false;
    let mut starts = HashSet::new();
    let mut ends = HashSet::new();
    for (h, e) in &t.half_edges {
        if e.twin.is_some() {
            continue;
        }
        let Some(id) = face(h) else { return };
        if t.faces[id].orientation != Orientation::Reversed {
            continue;
        }
        if e.next.is_none() {
            return;
        }
        match geom.surfaces[t.faces[id].surface_index].surface_type() {
            SurfaceKind::Plane => {}
            SurfaceKind::Cylinder => side = true,
            _ => return,
        }
        let (u, v) = (e.origin, t.half_edge_dest(h));
        let Some(&[a, b]) = uses.get(&(u.min(v), u.max(v))).map(Vec::as_slice) else {
            return;
        };
        let peer = if a == h { b } else { a };
        let other = &t.half_edges[peer];
        let Some(stock) = face(peer) else {
            return;
        };
        if u == v
            || other.twin.is_some()
            || other.origin != u
            || t.half_edge_dest(peer) != v
            || t.faces[stock].orientation != Orientation::Forward
        {
            return;
        }
        match geom.surfaces[t.faces[stock].surface_index].surface_type() {
            SurfaceKind::Plane => {}
            SurfaceKind::Cylinder => side = true,
            _ => return,
        }
        // A side window has no stock cap on its boundary. Prove
        // closure directly instead: each boundary vertex must have
        // exactly one incoming and one outgoing unpaired cutter edge.
        // Reject a branching or touching rim before changing any loop.
        if !starts.insert(u) || !ends.insert(v) {
            return;
        }
        pending.push(id);
        pairs.push((h, peer));
    }
    if !side || starts != ends {
        return;
    }
    let mut seen = HashSet::new();
    let mut reverse = Vec::new();
    while let Some(id) = pending.pop() {
        if !seen.insert(id) {
            continue;
        }
        let f = &t.faces[id];
        if f.orientation != Orientation::Reversed
            || !matches!(
                geom.surfaces[f.surface_index].surface_type(),
                SurfaceKind::Plane | SurfaceKind::Cylinder
            )
        {
            return;
        }
        for ring in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            for h in t.loop_half_edges(ring) {
                let e = &t.half_edges[h];
                let v = t.half_edge_dest(h);
                reverse.push((h, v));
                if let Some(peer) = e.twin {
                    let other = &t.half_edges[peer];
                    if other.twin != Some(h)
                        || other.origin != v
                        || t.half_edge_dest(peer) != e.origin
                        || other.edge != e.edge
                    {
                        return;
                    }
                    let Some(next) = face(peer) else {
                        return;
                    };
                    pending.push(next);
                }
            }
        }
    }
    // Reverse the array of loop vertices as a unit. Its old last
    // vertex becomes its new first, so the same undirected edge
    // still closes the loop. In particular a generator separating
    // two cylinder rails must not migrate into one of the rails.
    for id in seen {
        let f = &t.faces[id];
        for ring in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            let first = t.loops[ring].half_edge;
            let last = t.half_edges[first].prev.unwrap();
            t.loops[ring].half_edge = t.half_edges[last].prev.unwrap();
        }
    }
    for (h, v) in reverse {
        let e = &mut t.half_edges[h];
        e.origin = v;
        std::mem::swap(&mut e.next, &mut e.prev);
        t.vertices[v].half_edge = Some(h);
    }
    for (h, peer) in pairs {
        t.add_edge(h, peer);
    }
}

/// Represents a plane equation: normal · point = d
#[derive(Debug, Clone)]
struct PlaneEq {
    normal: Vec3,
    d: f64,
}

impl PlaneEq {
    /// Create a plane equation from a point and normal.
    fn from_point_normal(point: &Point3, normal: &Vec3) -> Self {
        let d = normal.x * point.x + normal.y * point.y + normal.z * point.z;
        Self { normal: *normal, d }
    }

    /// Check if another plane is coplanar with this one (same plane, possibly opposite normal).
    /// Returns Some(true) if same normal direction, Some(false) if opposite, None if not coplanar.
    fn coplanar_with(&self, other: &PlaneEq, tol: f64) -> Option<bool> {
        // Check if normals are parallel (same or opposite direction)
        let dot = self.normal.dot(other.normal);
        let same_dir = dot > 1.0 - tol;
        let opp_dir = dot < -1.0 + tol;

        if !same_dir && !opp_dir {
            return None; // Not parallel
        }

        // Check if planes coincide (same distance from origin, accounting for sign)
        let d_diff = if same_dir {
            (self.d - other.d).abs()
        } else {
            (self.d + other.d).abs()
        };

        if d_diff > tol {
            return None; // Parallel but not coplanar
        }

        Some(same_dir)
    }
}

/// Sew selected faces from two solids into a new result solid.
///
/// - `faces_a`: Face IDs to keep from solid A (in A's topology)
/// - `faces_b`: Face IDs to keep from solid B (in B's topology)
/// - `reverse_b`: If true, flip the orientation of B's faces (for difference)
/// - `tolerance`: Vertex merge distance
pub fn sew_faces(
    a: &BRepSolid,
    faces_a: &[FaceId],
    b: &BRepSolid,
    faces_b: &[FaceId],
    reverse_b: bool,
    tolerance: f64,
) -> BRepSolid {
    sew_split_faces(a, faces_a, b, faces_b, reverse_b, tolerance, RimRepair::General, None)
}

/// The caller knows how the original rims were sampled, even
/// after splitting invalidates the input chart.
pub(crate) enum RimRepair {
    General,
    Sector,
    TransverseDrill,
}

fn edge_uses(t: &Topology) -> HashMap<(VertexId, VertexId), Vec<HalfEdgeId>> {
    let mut uses = HashMap::new();
    for (h, e) in &t.half_edges {
        if e.loop_id.is_some() && e.next.is_some() {
            let (u, v) = (e.origin, t.half_edge_dest(h));
            uses.entry((u.min(v), u.max(v)))
                .or_insert_with(Vec::new)
                .push(h);
        }
    }
    uses
}

// When drilling an already partitioned cylinder, the general splitter
// can leave two identical curves with the *same* winding. Coarse
// welding would merge distinct material stations near the tool seam.
// Require a cylinder on every open use and equal counts on each side.
// pair_side_opening validates the entire reversed component and its
// unique mates before editing, so a mismatch leaves gap repair intact.
fn close_cylinder_opening(t: &mut Topology, geom: &GeometryStore) -> bool {
    let mut forward = 0;
    let mut reversed = 0;
    for edge in t.half_edges.values().filter(|e| e.twin.is_none()) {
        let Some(id) = edge.loop_id.and_then(|l| t.loops[l].face) else {
            return false;
        };
        let face = &t.faces[id];
        if geom.surfaces[face.surface_index].surface_type() != SurfaceKind::Cylinder {
            return false;
        }
        match face.orientation {
            Orientation::Forward => forward += 1,
            Orientation::Reversed => reversed += 1,
        }
    }
    if forward == 0 || forward != reversed {
        return false;
    }
    let uses = edge_uses(t);
    pair_side_opening(t, geom, &uses);
    t.half_edges.values().all(|e| e.twin.is_some())
}

#[cfg(feature = "debug-boolean")]
fn trace_copies(
    operand: &str,
    reversed: bool,
    copies: &HashMap<FaceId, FaceId>,
    topo: &Topology,
) {
    let mut entries: Vec<_> = copies.iter().collect();
    entries.sort_unstable_by_key(|(src, _)| **src);
    for (src, dst) in entries {
        let surface = topo.faces[*dst].surface_index;
        eprintln!("copy {operand} {src:?} -> {dst:?} surface={surface} reversed={reversed}");
    }
}

pub(crate) fn sew_split_faces(
    a: &BRepSolid,
    faces_a: &[FaceId],
    b: &BRepSolid,
    faces_b: &[FaceId],
    reverse_b: bool,
    tolerance: f64,
    repair_mode: RimRepair,
    mut history: Option<&mut crate::history::Draft>,
) -> BRepSolid {
    let mut topo = Topology::new();
    let mut geom = GeometryStore::new();

    // Copy faces from A
    let _a_face_map = copy_faces_recorded(
        a,
        faces_a,
        false,
        &mut topo,
        &mut geom,
        history.as_deref_mut().map(|draft| &mut draft.stock),
    );
    #[cfg(feature = "debug-boolean")]
    trace_copies("A", false, &_a_face_map, &topo);
    if let Some(draft) = history.as_deref_mut() {
        draft.stock.copy(&_a_face_map, false, &topo);
    }

    let mut single_wall = None;
    // For difference operations, B faces that are coplanar with A faces should NOT
    // be reversed. These are typically end caps (like cylinder caps) that lie on
    // A's boundary and should face the same direction as the A faces they're adjacent to.
    //
    // Split B faces into two groups: coplanar faces (not reversed) and regular faces (reversed).
    if reverse_b {
        // Collect plane equations for all planar A faces
        let a_planes: Vec<PlaneEq> = faces_a
            .iter()
            .filter_map(|&face_id| {
                let face = &a.topology.faces[face_id];
                let surface = &a.geometry.surfaces[face.surface_index];
                if surface.surface_type() != SurfaceKind::Plane {
                    return None;
                }

                // Get a point on the face and its normal
                let plane = surface.as_any().downcast_ref::<solidgrad_geom::Plane>()?;
                let normal = plane.normal_dir.as_ref();
                // Account for face orientation
                let effective_normal = match face.orientation {
                    Orientation::Forward => *normal,
                    Orientation::Reversed => -*normal,
                };
                let plane_eq = PlaneEq::from_point_normal(&plane.origin, &effective_normal);
                Some(plane_eq)
            })
            .collect();

        // Separate B faces into coplanar-same-direction (don't reverse) and others (reverse)
        let mut b_faces_no_reverse: Vec<FaceId> = Vec::new();
        let mut b_faces_reverse: Vec<FaceId> = Vec::new();

        for &face_id in faces_b {
            let face = &b.topology.faces[face_id];
            let surface = &b.geometry.surfaces[face.surface_index];

            if surface.surface_type() == SurfaceKind::Plane {
                if let Some(plane) = surface.as_any().downcast_ref::<solidgrad_geom::Plane>() {
                    let b_normal = plane.normal_dir.as_ref();
                    let effective_normal = match face.orientation {
                        Orientation::Forward => *b_normal,
                        Orientation::Reversed => -*b_normal,
                    };
                    let b_plane = PlaneEq::from_point_normal(&plane.origin, &effective_normal);

                    // Check if this B face is coplanar with any A face
                    let mut is_coplanar_same = false;
                    for a_plane in &a_planes {
                        if let Some(same_dir) = a_plane.coplanar_with(&b_plane, 1e-6) {
                            if same_dir {
                                // Coplanar with same normal direction - don't reverse
                                is_coplanar_same = true;
                                break;
                            }
                        }
                    }

                    if is_coplanar_same {
                        b_faces_no_reverse.push(face_id);
                    } else {
                        b_faces_reverse.push(face_id);
                    }
                } else {
                    b_faces_reverse.push(face_id);
                }
            } else {
                // Non-planar faces (like cylinder walls) always get reversed
                b_faces_reverse.push(face_id);
            }
        }

        // Copy B faces: coplanar ones without reversal, others with reversal
        let _b_face_map_no_rev = copy_faces(b, &b_faces_no_reverse, false, &mut topo, &mut geom);
        #[cfg(feature = "debug-boolean")]
        trace_copies("B", false, &_b_face_map_no_rev, &topo);
        if let Some(draft) = history.as_deref_mut() {
            draft.tool.copy(&_b_face_map_no_rev, false, &topo);
        }
        let _b_face_map_rev = copy_faces(b, &b_faces_reverse, true, &mut topo, &mut geom);
        if let [id] = faces_b {
            single_wall = _b_face_map_rev.get(id).copied();
        }
        #[cfg(feature = "debug-boolean")]
        trace_copies("B", true, &_b_face_map_rev, &topo);
        if let Some(draft) = history.as_deref_mut() {
            draft.tool.copy(&_b_face_map_rev, true, &topo);
        }
    } else {
        // No reversal needed - copy all B faces normally
        let _b_face_map = copy_faces(b, faces_b, false, &mut topo, &mut geom);
        #[cfg(feature = "debug-boolean")]
        trace_copies("B", false, &_b_face_map, &topo);
        if let Some(draft) = history.as_deref_mut() {
            draft.tool.copy(&_b_face_map, false, &topo);
        }
    }

    if let Some(draft) = history {
        draft.stock.cuts.weld_tolerance = tolerance;
        draft.stock.check_partition(&a.topology, faces_a);
        draft.tool.check_partition(&b.topology, faces_b);
    }
    // Merge vertices within tolerance
    merge_nearby_vertices(&mut topo, tolerance);

    let mut paired = false;
    if matches!(repair_mode, RimRepair::TransverseDrill) {
        // Both sides use identical intersection samples. The reversed
        // drill still traverses each rim in the same direction as
        // the stock until pair_cut_rims reorients it. Coarse welding
        // of those temporarily open edges can erase distinct stations.
        repair::repair_topology_fine(&mut topo, tolerance);
    } else if reverse_b && matches!(repair_mode, RimRepair::Sector) {
        let mut candidate = topo.clone();
        if crate::sector::close_cut(&mut candidate, &geom, tolerance) {
            topo = candidate;
        } else {
            repair::repair_topology(&mut topo, tolerance);
        }
    } else {
        repair::repair_topology_fine(&mut topo, tolerance);
        paired = reverse_b && close_cylinder_opening(&mut topo, &geom);
        if let Some(closed) = single_wall
            .filter(|_| !paired)
            .and_then(|wall| through_cut::close(&topo, &geom, wall, tolerance))
        {
            topo = closed;
            paired = true;
        }
        if !paired {
            repair::repair_boundary_gaps(&mut topo, tolerance, Some(&geom));
        }
    }
    if reverse_b && !paired {
        pair_cut_rims(&mut topo, &geom);
    }
    pair_free_planar_rims(&mut topo, &geom);

    // Build shell from all faces
    let all_faces: Vec<FaceId> = topo.faces.keys().collect();
    if all_faces.is_empty() {
        let shell = topo.add_shell(Vec::new(), ShellType::Outer);
        let solid = topo.add_solid(shell);
        return BRepSolid {
            topology: topo,
            geometry: geom,
            solid_id: solid,
        };
    }

    let shell = topo.add_shell(all_faces, ShellType::Outer);
    let solid = topo.add_solid(shell);

    BRepSolid {
        topology: topo,
        geometry: geom,
        solid_id: solid,
    }
}

/// Copy selected faces from a source BRep into the target topology/geometry.
///
/// Returns a mapping from source FaceId to new FaceId.
pub(super) fn copy_faces(
    source: &BRepSolid,
    face_ids: &[FaceId],
    reverse_orientation: bool,
    target_topo: &mut Topology,
    target_geom: &mut GeometryStore,
) -> HashMap<FaceId, FaceId> {
    copy_faces_recorded(
        source,
        face_ids,
        reverse_orientation,
        target_topo,
        target_geom,
        None,
    )
}

fn copy_faces_recorded(
    source: &BRepSolid,
    face_ids: &[FaceId],
    reverse_orientation: bool,
    target_topo: &mut Topology,
    target_geom: &mut GeometryStore,
    history: Option<&mut crate::history::Parts>,
) -> HashMap<FaceId, FaceId> {
    use solidgrad_topo::HalfEdgeId;

    let mut face_map = HashMap::new();
    // Map from source VertexId position hash → target VertexId
    // We use positions since VertexIds from different topologies aren't comparable
    let mut vertex_map: HashMap<VertexPosKey, solidgrad_topo::VertexId> = HashMap::new();
    // Map from source surface index → target surface index
    let mut surface_map: HashMap<usize, usize> = HashMap::new();
    // Map from source HalfEdgeId → target HalfEdgeId (to preserve twin relationships)
    let mut he_map: HashMap<HalfEdgeId, HalfEdgeId> = HashMap::new();

    for &src_face_id in face_ids {
        let src_face = &source.topology.faces[src_face_id];
        let src_surface_idx = src_face.surface_index;

        // Copy surface if not already copied
        let tgt_surface_idx = *surface_map.entry(src_surface_idx).or_insert_with(|| {
            let surface = source.geometry.surfaces[src_surface_idx].clone();
            target_geom.add_surface(surface)
        });

        // Copy outer loop vertices and half-edges.
        //
        // CRITICAL: We do NOT reverse the loop vertices here, even when reverse_orientation=true.
        // The orientation field flip alone is sufficient to reverse the face normal.
        // If we also reversed the loop vertices, we'd double-flip and end up with the
        // original normal direction (see module docs for detailed explanation).
        //
        // This was a bug that caused boolean difference to produce wrong results:
        // hole walls pointed outward instead of inward, adding volume instead of subtracting.
        let tgt_outer_loop = copy_loop_with_he_map(
            source,
            src_face.outer_loop,
            false, // NEVER reverse loop - orientation flip handles normal reversal
            target_topo,
            &mut vertex_map,
            &mut he_map,
        );

        // Determine orientation
        let orientation = if reverse_orientation {
            match src_face.orientation {
                Orientation::Forward => Orientation::Reversed,
                Orientation::Reversed => Orientation::Forward,
            }
        } else {
            src_face.orientation
        };

        let tgt_face = target_topo.add_face(tgt_outer_loop, tgt_surface_idx, orientation);
        target_topo.faces[tgt_face].sketch_arc_steps = src_face.sketch_arc_steps;
        // The loop still follows the original patch sides, even on a cavity.
        // Its grid also identifies the exact curves on adjacent cap edges.
        target_topo.faces[tgt_face].bezier_grid = src_face.bezier_grid;
        target_topo.faces[tgt_face].helical_panel = src_face.helical_panel;

        // Copy inner loops
        for &inner_loop in &src_face.inner_loops {
            let tgt_inner = copy_loop_with_he_map(
                source,
                inner_loop,
                false, // Never reverse loop for orientation flip
                target_topo,
                &mut vertex_map,
                &mut he_map,
            );
            target_topo.add_inner_loop(tgt_face, tgt_inner);
        }

        face_map.insert(src_face_id, tgt_face);
    }

    // Now link twins for half-edges that were twins in the source
    // This preserves topology for edges that are fully within the copied faces
    // Sorted: twin linking is first-come-wins (the guards below skip a
    // half-edge that already has a twin), so HashMap order would decide
    // which pairing survives — and with it the whole sewn result.
    let mut he_pairs: Vec<_> = he_map.iter().collect();
    he_pairs.sort_by_key(|(he, _)| **he);
    for (src_he, tgt_he) in he_pairs {
        // Skip if already has twin (might have been set by repair)
        if target_topo.half_edges[*tgt_he].twin.is_some() {
            continue;
        }

        // Check if source had a twin
        if let Some(src_twin) = source.topology.half_edges[*src_he].twin {
            // Check if the twin was also copied
            if let Some(&tgt_twin) = he_map.get(&src_twin) {
                // Only link if target twin also doesn't have a twin yet
                if target_topo.half_edges[tgt_twin].twin.is_none() {
                    target_topo.add_edge(*tgt_he, tgt_twin);
                }
            }
        }
    }

    if let Some(parts) = history {
        parts.cuts.copy_grid(&he_map);
    }
    face_map
}

/// Copy a loop from source to target topology, tracking half-edge mapping.
///
/// Returns the new LoopId in the target topology.
fn copy_loop_with_he_map(
    source: &BRepSolid,
    src_loop: solidgrad_topo::LoopId,
    reverse: bool,
    target: &mut Topology,
    vertex_map: &mut HashMap<VertexPosKey, solidgrad_topo::VertexId>,
    he_map: &mut HashMap<solidgrad_topo::HalfEdgeId, solidgrad_topo::HalfEdgeId>,
) -> solidgrad_topo::LoopId {
    let src_topo = &source.topology;

    // Collect half-edges in order
    let src_hes: Vec<_> = src_topo.loop_half_edges(src_loop).collect();

    // Get vertices in order
    let mut vert_ids: Vec<solidgrad_topo::VertexId> = src_hes
        .iter()
        .map(|&he| {
            let src_v = src_topo.half_edges[he].origin;
            let pos = src_topo.vertices[src_v].point;
            let key = VertexPosKey::from_point(&pos);

            *vertex_map
                .entry(key)
                .or_insert_with(|| target.add_vertex(pos))
        })
        .collect();

    if reverse {
        vert_ids.reverse();
    }

    // Create half-edges and track mapping
    let hes: Vec<_> = vert_ids.iter().map(|&v| target.add_half_edge(v)).collect();

    // Record the half-edge mapping (source → target)
    if reverse {
        // When reversed, the correspondence is reversed too
        for (i, &src_he) in src_hes.iter().enumerate() {
            let tgt_idx = src_hes.len() - 1 - i;
            he_map.insert(src_he, hes[tgt_idx]);
        }
    } else {
        for (src_he, &tgt_he) in src_hes.iter().zip(hes.iter()) {
            he_map.insert(*src_he, tgt_he);
        }
    }

    // Create loop
    target.add_loop(&hes)
}

/// Key for vertex position hashing (for deduplication).
///
/// Uses quantized coordinates to handle floating-point imprecision.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct VertexPosKey {
    x: i64,
    y: i64,
    z: i64,
}

impl VertexPosKey {
    fn from_point(p: &Point3) -> Self {
        // Quantize to ~1e-8 resolution
        let scale = 1e8;
        Self {
            x: (p.x * scale).round() as i64,
            y: (p.y * scale).round() as i64,
            z: (p.z * scale).round() as i64,
        }
    }
}

/// Merge vertices that are within tolerance of each other.
///
/// After merging, half-edges pointing to the merged-away vertex
/// are updated to point to the surviving vertex.
fn merge_nearby_vertices(topo: &mut Topology, tolerance: f64) {
    let tol2 = tolerance * tolerance;

    // Collect all vertex IDs and positions
    let verts: Vec<(solidgrad_topo::VertexId, Point3)> =
        topo.vertices.iter().map(|(id, v)| (id, v.point)).collect();

    // Build merge map: vertex_to_remove → vertex_to_keep
    let mut merge_map: HashMap<solidgrad_topo::VertexId, solidgrad_topo::VertexId> =
        HashMap::new();
    if tolerance.is_nan() || tolerance <= 0.0 {
        // Nothing is closer than a non-positive tolerance.
        return;
    }

    // Every vertex `j > i` closer than `tolerance` to vertex `i` merges into
    // `i`, unless one of them was already merged — the all-pairs scan this
    // replaced, decision for decision. Bucketing on a grid only narrows
    // which `j` are looked at: with cells twice the tolerance, anything
    // within `tolerance` of `i` lies in one of the 27 cells around it, with
    // margin to spare for rounding in the division. The scan was quadratic
    // in the vertex count, and a long union chain sews its whole accumulated
    // solid once per union (a 415-dot grille spent minutes here).
    let cell_size = 2.0 * tolerance;
    let cell = |p: &Point3| [p.x, p.y, p.z].map(|c| (c / cell_size).floor() as i64);
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (k, (_, p)) in verts.iter().enumerate() {
        grid.entry(cell(p)).or_default().push(k);
    }
    let mut near: Vec<usize> = Vec::new();
    for i in 0..verts.len() {
        if merge_map.contains_key(&verts[i].0) {
            continue;
        }
        let [cx, cy, cz] = cell(&verts[i].1);
        near.clear();
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let key = [
                        cx.saturating_add(dx),
                        cy.saturating_add(dy),
                        cz.saturating_add(dz),
                    ];
                    if let Some(ks) = grid.get(&key) {
                        near.extend(ks.iter().copied().filter(|&j| j > i));
                    }
                }
            }
        }
        // Saturated (huge or non-finite) coordinates can land two cells on
        // one key; visit each candidate once.
        near.sort_unstable();
        near.dedup();
        for &j in &near {
            if merge_map.contains_key(&verts[j].0) {
                continue;
            }
            let dist2 = (verts[i].1 - verts[j].1).norm_squared();
            if dist2 < tol2 {
                merge_map.insert(verts[j].0, verts[i].0);
            }
        }
    }

    if merge_map.is_empty() {
        return;
    }

    // Update all half-edges to use the surviving vertex
    let he_ids: Vec<_> = topo.half_edges.keys().collect();
    for he_id in he_ids {
        let origin = topo.half_edges[he_id].origin;
        if let Some(&target) = merge_map.get(&origin) {
            topo.half_edges[he_id].origin = target;
        }
    }

    // Remove merged vertices — in SORTED id order, not `merge_map` order.
    // A slotmap recycles freed slots LIFO, so the removal order decides
    // which keys the next `add_vertex` calls hand out, and with them the
    // order `topology.vertices` iterates in and every later tie-break that
    // compares ids. `HashMap` iteration order is seeded per process, so
    // this one line made the same document tessellate to a different
    // (equally valid) mesh on every run: measured on the rana-60 stator,
    // the same 378-face union came back with 4067, 4075 or 4083 triangles
    // depending on the run, and the mesh fallback downstream then returned
    // 8118.6 mm³ or 8150.6 mm³ from what should have been one input.
    let mut merged: Vec<_> = merge_map.keys().copied().collect();
    merged.sort_unstable();
    for v_id in merged {
        topo.vertices.remove(v_id);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidgrad_primitives::make_cube;

    /// The grid-bucketed merge must make exactly the decisions of the
    /// all-pairs scan it replaced, including chains (a–b and b–c within
    /// tolerance, a–c not) where first-come order decides the survivor.
    #[test]
    fn grid_merge_matches_all_pairs_scan() {
        let tol = 1e-3;
        let mut topo = Topology::new();
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut rand = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..400 {
            // Clustered on a coarse lattice so plenty of pairs, chains and
            // cell-boundary straddles fall within tolerance.
            let p = |r: f64| (r * 6.0).floor() * 1e-2 + (r * 1e4).fract() * 1.6e-3;
            topo.add_vertex(Point3::new(p(rand()), p(rand()), p(rand())));
        }
        let verts: Vec<_> = topo.vertices.iter().map(|(id, v)| (id, v.point)).collect();
        let mut expected = HashMap::new();
        for i in 0..verts.len() {
            if expected.contains_key(&verts[i].0) {
                continue;
            }
            for j in (i + 1)..verts.len() {
                if !expected.contains_key(&verts[j].0)
                    && (verts[i].1 - verts[j].1).norm_squared() < tol * tol
                {
                    expected.insert(verts[j].0, verts[i].0);
                }
            }
        }
        assert!(
            expected.len() > 20,
            "test geometry too sparse: {}",
            expected.len()
        );
        merge_nearby_vertices(&mut topo, tol);
        let survivors: std::collections::HashSet<_> = topo.vertices.keys().collect();
        for (id, _) in &verts {
            assert_eq!(
                survivors.contains(id),
                !expected.contains_key(id),
                "vertex {id:?} merged differently"
            );
        }
    }

    #[test]
    fn copied_prism_panels_keep_their_boundary_controls() {
        use solidgrad_math::Vec3;
        use solidgrad_sketch::{extrude, SketchProfile};

        let stock = make_cube(40., 40., 40.);
        let circle = SketchProfile::circle(Point3::new(16., 16., 10.), Vec3::z(), 4., 2);
        let tool = extrude(&circle, Vec3::new(3., 2., 8.)).unwrap();
        let faces: Vec<_> = tool.topology.faces.keys().collect();
        let panels = tool
            .topology
            .faces
            .values()
            .filter(|f| f.bezier_grid.is_some())
            .count();
        assert!(panels > 0);
        let outer: Vec<_> = stock.topology.faces.keys().collect();
        let result = sew_faces(&stock, &outer, &tool, &faces, true, 1e-6);
        let topo = &result.topology;
        let mut copied = 0;
        for (id, face) in &topo.faces {
            if face.bezier_grid.is_some() {
                copied += 1;
                assert_eq!(face.orientation, Orientation::Reversed);
                for (side, he) in topo.loop_half_edges(face.outer_loop).enumerate() {
                    assert_eq!(topo.bezier_side(he), Some((id, side, false)));
                }
            }
        }
        assert_eq!(copied, panels);
    }

    #[test]
    fn test_sew_non_overlapping() {
        // Two separate cubes — union should have all 12 faces
        let a = make_cube(10.0, 10.0, 10.0);
        let mut b = make_cube(10.0, 10.0, 10.0);
        for (_, v) in &mut b.topology.vertices {
            v.point.x += 100.0;
        }

        let faces_a: Vec<FaceId> = a.topology.faces.keys().collect();
        let faces_b: Vec<FaceId> = b.topology.faces.keys().collect();

        let result = sew_faces(&a, &faces_a, &b, &faces_b, false, 1e-6);
        assert_eq!(result.topology.faces.len(), 12); // 6 + 6
    }

    #[test]
    fn test_sew_with_reverse() {
        let a = make_cube(10.0, 10.0, 10.0);
        let faces_a: Vec<FaceId> = a.topology.faces.keys().collect();

        // Sew A's faces with reversed B (empty B)
        let result = sew_faces(&a, &faces_a, &a, &[], true, 1e-6);
        assert_eq!(result.topology.faces.len(), 6);
    }

    #[test]
    fn test_vertex_merge() {
        let mut topo = Topology::new();

        // Two vertices at nearly the same position
        let v1 = topo.add_vertex(Point3::new(1.0, 2.0, 3.0));
        let v2 = topo.add_vertex(Point3::new(1.0 + 1e-8, 2.0, 3.0));
        let v3 = topo.add_vertex(Point3::new(10.0, 20.0, 30.0));

        // Create half-edges so we can verify the merge
        let he1 = topo.add_half_edge(v1);
        let he2 = topo.add_half_edge(v2);
        let he3 = topo.add_half_edge(v3);

        merge_nearby_vertices(&mut topo, 1e-6);

        // v1 and v2 should have been merged
        assert_eq!(topo.vertices.len(), 2);

        // he1 and he2 should now point to the same vertex
        assert_eq!(topo.half_edges[he1].origin, topo.half_edges[he2].origin);

        // he3 should still point to v3
        assert_eq!(topo.half_edges[he3].origin, v3);
    }

    #[test]
    fn test_sew_empty() {
        let a = make_cube(10.0, 10.0, 10.0);
        let result = sew_faces(&a, &[], &a, &[], false, 1e-6);
        assert_eq!(result.topology.faces.len(), 0);
    }

    #[test]
    fn test_sew_preserves_edges() {
        // Two separate cubes — all half-edges should have parent edges after sewing
        let a = make_cube(10.0, 10.0, 10.0);
        let mut b = make_cube(10.0, 10.0, 10.0);
        for (_, v) in &mut b.topology.vertices {
            v.point.x += 100.0;
        }

        let faces_a: Vec<FaceId> = a.topology.faces.keys().collect();
        let faces_b: Vec<FaceId> = b.topology.faces.keys().collect();

        let result = sew_faces(&a, &faces_a, &b, &faces_b, false, 1e-6);

        // Count half-edges without parent edges
        let mut orphan_count = 0;
        for (he_id, he) in &result.topology.half_edges {
            if he.loop_id.is_some() && he.edge.is_none() {
                eprintln!(
                    "Orphan half-edge {:?}: origin={:?}, next={:?}, prev={:?}, twin={:?}",
                    he_id, he.origin, he.next, he.prev, he.twin
                );
                orphan_count += 1;
            }
        }

        assert_eq!(
            orphan_count, 0,
            "Found {} half-edges without parent edges",
            orphan_count
        );
    }

    #[test]
    fn test_sew_cylinders_preserves_edges() {
        use solidgrad_primitives::make_cylinder;

        // Two separate cylinders — all half-edges should have parent edges after sewing
        let a = make_cylinder(3.0, 10.0, 32);
        let mut b = make_cylinder(3.0, 10.0, 32);
        for (_, v) in &mut b.topology.vertices {
            v.point.x += 100.0;
        }

        let faces_a: Vec<FaceId> = a.topology.faces.keys().collect();
        let faces_b: Vec<FaceId> = b.topology.faces.keys().collect();

        eprintln!(
            "Cylinder A: {} faces, {} half-edges",
            a.topology.faces.len(),
            a.topology.half_edges.len()
        );
        eprintln!(
            "Cylinder B: {} faces, {} half-edges",
            b.topology.faces.len(),
            b.topology.half_edges.len()
        );

        let result = sew_faces(&a, &faces_a, &b, &faces_b, false, 1e-6);

        eprintln!(
            "Result: {} faces, {} half-edges, {} edges",
            result.topology.faces.len(),
            result.topology.half_edges.len(),
            result.topology.edges.len()
        );

        // Count half-edges without parent edges
        let mut orphan_count = 0;
        for (he_id, he) in &result.topology.half_edges {
            if he.loop_id.is_some() && he.edge.is_none() {
                let origin_pos = result.topology.vertices[he.origin].point;
                eprintln!(
                    "Orphan half-edge {:?}: origin={:?} pos=({:.2},{:.2},{:.2}), twin={:?}",
                    he_id, he.origin, origin_pos.x, origin_pos.y, origin_pos.z, he.twin
                );
                orphan_count += 1;
            }
        }

        assert_eq!(
            orphan_count, 0,
            "Found {} half-edges without parent edges",
            orphan_count
        );
    }
}
