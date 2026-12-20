//! A later cut rebuilds the cap loops. The opposite edges on previously
//! drilled walls survive splitting, so follow those through the sew map.

use super::{FaceRef, Fragment, Space};
use solidgrad_topo::{FaceId, HalfEdgeId, Topology};
use std::collections::{BTreeMap, BTreeSet, HashMap};

#[derive(Debug, Default, Clone)]
pub(super) struct WallCopies {
    edges: BTreeMap<HalfEdgeId, (FaceId, Option<HalfEdgeId>)>,
}

impl WallCopies {
    pub(super) fn track(t: &Topology) -> Self {
        let mut copies = Self::default();
        if t.rounded_bore.is_some() {
            for (id, face) in &t.faces {
                if Some(face.surface_index) == t.rounded_bore
                    || t.additional_rounded_bores.contains(&face.surface_index)
                {
                    for h in t.loop_half_edges(face.outer_loop) {
                        copies.edges.insert(h, (id, None));
                    }
                }
            }
        }
        copies
    }

    pub(super) fn copy(&mut self, map: &HashMap<HalfEdgeId, HalfEdgeId>) {
        for (h, (_, dest)) in &mut self.edges {
            *dest = map.get(h).copied();
        }
    }

    pub(super) fn get(&self, wall: FaceRef, h: HalfEdgeId) -> Option<HalfEdgeId> {
        let &(owner, dest) = self.edges.get(&h)?;
        (owner == wall.key()).then_some(dest)?
    }

    // The entire wall cycle must have survived repair, including the seam.
    // A cap twin can have a new key but must still belong to the mapped cap.
    pub(super) fn verify(&self, src: &Topology, dst: &Topology, parts: &[Fragment]) -> Option<()> {
        if self.edges.is_empty() {
            return Some(());
        }
        let faces: BTreeMap<_, _> = parts
            .iter()
            .filter(|f| f.source.space() == Space::Stock)
            .filter_map(|f| Some((f.source.key(), f.output?.key())))
            .collect();
        let mut seen = BTreeSet::new();
        for (&h, &(wall, mapped)) in &self.edges {
            let k = mapped?;
            let old = src.half_edges.get(h)?;
            let new = dst.half_edges.get(k)?;
            let twin = new.twin?;
            let mate = dst.half_edges.get(twin)?;
            let old_twin = old.twin?;
            let prior_mate = src.half_edges.get(old_twin)?;
            let neighbor = src.loops.get(prior_mate.loop_id?)?.face?;
            let mapped_neighbor = *faces.get(&neighbor)?;
            let ring = mate.loop_id?;
            if !seen.insert(k)
                || new.loop_id? != dst.faces[*faces.get(&wall)?].outer_loop
                || new.next? != self.edges.get(&old.next?)?.1?
                || src.vertices[old.origin].point != dst.vertices[new.origin].point
                || mate.twin? != k
                || mate.origin != dst.half_edge_dest_opt(k)?
                || dst.half_edge_dest_opt(twin)? != new.origin
                || dst.loops.get(ring)?.face? != mapped_neighbor
            {
                return None;
            }
            if neighbor == wall {
                if twin != self.edges.get(&old_twin)?.1? {
                    return None;
                }
            } else {
                // A different pairing on the cap could leave the wall cycle
                // intact. Check the cap traversal independently via its twins.
                let next = src.half_edges.get(prior_mate.next?)?.twin?;
                if !dst.faces[mapped_neighbor].inner_loops.contains(&ring)
                    || dst.half_edges.get(mate.next?)?.twin? != self.edges.get(&next)?.1?
                {
                    return None;
                }
            }
        }
        Some(())
    }
}
