//! Enclosed tangent openings reuse stock support slots and append one
//! support per tool wall. The profile walk reverses each wall and then
//! reverses the wall order. Neither face iteration order nor geometric
//! equality identifies the parent of a split arc.

use super::{BooleanReport, FaceRef, HistoryError, Space};
use solidgrad_brep::{BRepSolid, BuildScope};
use solidgrad_math::Vec3;
use solidgrad_topo::{FaceId, LoopId, Topology};
use std::collections::{BTreeMap, BTreeSet};

/// One surviving face. Reversal changes boundary orientation only.
/// The support retains the source parameterization in both arenas.
#[derive(Clone, Copy, Debug)]
pub struct SlotFace {
    /// Stock face or generating wall of the tool.
    pub source: FaceRef,
    /// Corresponding face of the assembled solid.
    pub output: FaceRef,
}

/// Complete face correspondence of an enclosed line-and-arc opening.
/// The tool end caps lie outside the stock and have no descendants.
#[derive(Clone, Debug)]
pub struct SlotHistory {
    faces: Vec<SlotFace>,
    caps: [FaceRef; 2],
}

/// Optional slot ancestry, independent of construction success.
pub type SlotRecord = Result<SlotHistory, HistoryError>;

impl SlotHistory {
    /// Every live output face exactly once.
    pub fn faces(&self) -> &[SlotFace] {
        &self.faces
    }

    /// Trimmed stock caps in increasing axial order along the tool.
    pub fn caps(&self) -> [FaceRef; 2] {
        self.caps
    }

    /// Keys from a different build or operand cannot resolve here.
    pub fn origin(&self, output: FaceRef) -> Option<FaceRef> {
        self.faces
            .iter()
            .find(|f| f.output == output)
            .map(|f| f.source)
    }
}

pub(crate) struct SlotDraft {
    pub walls: Vec<(FaceId, usize)>,
    pub caps: [usize; 2],
    pub lower: Vec3,
    pub lift: Vec3,
}

impl SlotDraft {
    pub(super) fn finish(
        self,
        stock: &BRepSolid,
        tool: &BRepSolid,
        output: &BRepSolid,
        report: &BooleanReport,
    ) -> SlotRecord {
        if report.degraded_p()
            || report.missed_cut
            || report.open_edges != 0
            || report.overused_edges != 0
            || !output.topology.split_arc_opening
        {
            return Err(HistoryError::InvalidResult);
        }
        self.verify(stock, tool, output)
            .ok_or(HistoryError::IncompleteLineage)
    }

    fn verify(
        &self,
        stock: &BRepSolid,
        tool: &BRepSolid,
        output: &BRepSolid,
    ) -> Option<SlotHistory> {
        let scope = BuildScope::new()?;
        let t = &output.topology;
        let mut live = BTreeMap::new();
        for (key, f) in &t.faces {
            live.insert(f.surface_index, key).is_none().then_some(())?;
        }
        let [lo, hi] = self.caps;
        let caps = [*live.get(&lo)?, *live.get(&hi)?];
        let [a, b] = caps.map(|key| t.faces[key].inner_loops.as_slice());
        let ([a], [b]) = (a, b) else { return None };
        if a == b || self.walls.len() + 2 != tool.topology.faces.len() {
            return None;
        }
        let mut faces = Vec::with_capacity(live.len());
        let mut used = BTreeSet::new();
        let mut steps = 0;
        let stock_keys = stock
            .topology
            .faces
            .iter()
            .map(|(k, f)| (Space::Stock, k, f.surface_index));
        let tool_keys = self.walls.iter().map(|&(k, s)| (Space::Tool, k, s));
        for (space, key, dst) in stock_keys.chain(tool_keys) {
            let wall = space == Space::Tool;
            let input = if wall { tool } else { stock };
            let source = input.topology.faces.get(key)?;
            let out = live.remove(&dst)?;
            let face = &t.faces[out];
            if (source.orientation != face.orientation) != wall
                || face.sketch_arc_steps != source.sketch_arc_steps
                || (!caps.contains(&out) && !face.inner_loops.is_empty())
                || !crate::rounded_bore::same_frame(
                    input.geometry.surfaces.get(source.surface_index)?.as_ref(),
                    output.geometry.surfaces.get(dst)?.as_ref(),
                )
            {
                return None;
            }
            if wall {
                if !used.insert(key) || dst < stock.geometry.surfaces.len() {
                    return None;
                }
                steps += self.verify_rails(&tool.topology, key, t, out, [*a, *b])?;
            }
            faces.push(SlotFace {
                source: scope.face(space, key),
                output: scope.face(Space::Output, out),
            });
        }
        if !live.is_empty()
            || [*a, *b]
                .iter()
                .any(|&l| t.loop_half_edges(l).count() != steps)
        {
            return None;
        }
        Some(SlotHistory {
            faces,
            caps: caps.map(|id| scope.face(Space::Output, id)),
        })
    }

    // Lower stations traverse the source backwards. The final point in
    // each run comes from the adjacent wall, including across split arcs.
    // Verify those joins and both cap twins before discarding the draft.
    fn verify_rails(
        &self,
        tool: &Topology,
        key: FaceId,
        t: &Topology,
        out: FaceId,
        caps: [LoopId; 2],
    ) -> Option<usize> {
        let src = &tool.faces[key];
        let n = src.sketch_arc_steps.unwrap_or(1);
        let ring = tool.loop_vertices(src.outer_loop);
        let edges: Vec<_> = t.loop_half_edges(t.faces[out].outer_loop).collect();
        if n == 0 || ring.len() != 2 * (n + 1) || edges.len() != ring.len() {
            return None;
        }
        for j in 0..=n {
            let lower = tool.vertices[ring[n - j]].point + self.lower;
            for (end, i, point) in [(0, j, lower), (1, 2 * n + 1 - j, lower + self.lift)] {
                let edge = &t.half_edges[edges[i]];
                if t.vertices[edge.origin].point != point {
                    return None;
                }
                if (end == 0 && j < n) || (end == 1 && j > 0) {
                    let twin = &t.half_edges[edge.twin?];
                    if twin.loop_id != Some(caps[end]) || twin.twin != Some(edges[i]) {
                        return None;
                    }
                }
            }
        }
        Some(n)
    }
}
