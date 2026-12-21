//! Optional face ancestry and rim correspondence for exact plate differences. A history describes
//! one execution, including discarded fragments. Its local keys cannot serve
//! as persistent selections or as proof that a derivative exists.

mod rim;
mod slot;
pub(crate) use slot::{ArcJoin, NotchDraft, SlotDraft};
pub use slot::{SlotFace, SlotHistory, SlotRecord, SlotTrim};
mod wall;
pub use rim::{Rim, Station, StationKind};
use wall::WallCopies;

use std::collections::{BTreeMap, BTreeSet, HashMap};

use solidgrad_brep::{BRepSolid, BuildScope};
use solidgrad_topo::{FaceId, HalfEdgeId, Topology};

use crate::api::{boolean_op_with_ssi_mode, BooleanError, BooleanOp, BooleanReport, BooleanResult};
use crate::ssi::SsiMode;

/// Each operand has its own arena, including during splitting.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum Space {
    /// Plate before splitting.
    Stock,
    /// Cutter before splitting.
    Tool,
    /// Plate fragments presented to the sewing stage.
    SplitStock,
    /// Cutter fragments presented to the sewing stage.
    SplitTool,
    /// Faces in the returned solid.
    Output,
}

/// Face reference scoped to a recorded Boolean operation and operand arena.
pub type FaceRef = solidgrad_brep::FaceRef<Space>;

/// One terminal fragment, including intact faces and discarded pieces.
#[derive(Clone, Copy, Debug)]
pub struct Fragment {
    /// Original face of the stock or tool.
    pub source: FaceRef,
    /// Surviving leaf of the split tree, before selection.
    pub part: FaceRef,
    /// Final face after sewing, or None when classification discarded it.
    pub output: Option<FaceRef>,
    /// Whether copying flipped the orientation of this fragment.
    pub reversed: bool,
}

/// Verified face and rim history for one independent through-cut.
#[derive(Clone, Debug)]
pub struct ThroughCutHistory {
    fragments: Vec<Fragment>,
    rims: [Rim; 2],
    walls: WallCopies,
}

impl ThroughCutHistory {
    /// The two trims, ordered by increasing cutter axial coordinate.
    pub fn rims(&self) -> &[Rim; 2] {
        &self.rims
    }

    /// Includes all discarded tool caps, outer tool bands and stock disks.
    pub fn fragments(&self) -> &[Fragment] {
        &self.fragments
    }

    /// Follow an edge of an intact bore from this operation's stock into
    /// its output. The caller owns the graph link to the preceding build.
    pub fn copied_wall_edge(&self, stock: FaceRef, edge: HalfEdgeId) -> Option<HalfEdgeId> {
        if stock.space() != Space::Stock || stock.build_id() != self.rims[0].wall.build_id() {
            return None;
        }
        self.walls.get(stock, edge)
    }

    /// Look up a retained output. Reject keys from other executions or stages.
    pub fn origin(&self, output: FaceRef) -> Option<&Fragment> {
        self.fragments.iter().find(|f| f.output == Some(output))
    }
}

/// Why a computed difference has no usable through-cut record.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HistoryError {
    /// This construction path does not provide the requested cut history.
    UnsupportedCut,
    /// A degraded, missed or open result cannot certify ancestry.
    InvalidResult,
    /// A split, copy or final face was missing, ambiguous or changed by repair.
    IncompleteLineage,
    /// Missing, conflicting or ambiguous circle or station correspondence.
    AmbiguousRim,
}

/// Geometry and representation diagnostics remain available if history fails.
#[derive(Clone, Debug)]
pub struct RecordedDifference {
    /// Same solid as the ordinary exact-mode operation.
    pub result: BooleanResult,
    /// Original fidelity and validation diagnostics.
    pub report: BooleanReport,
    /// Ancestry for supported cuts, or a separate refusal.
    pub history: Result<ThroughCutHistory, HistoryError>,
}

/// Execute a difference once, recording face and rim history where supported.
/// Construction errors propagate as in [`crate::boolean_op_reported_exact`].
pub fn difference_exact(
    stock: &BRepSolid,
    tool: &BRepSolid,
    segments: u32,
) -> Result<RecordedDifference, BooleanError> {
    difference_with_slot(stock, tool, segments).map(|(cut, _)| cut)
}

/// Record either construction family in a single evaluation. A slot does
/// not supply the two circular rims required by the original bore API.
pub fn difference_with_slot(
    stock: &BRepSolid,
    tool: &BRepSolid,
    segments: u32,
) -> Result<(RecordedDifference, SlotRecord), BooleanError> {
    let mut draft = Draft {
        slot: None,
        stock: Parts::new(&stock.topology),
        tool: Parts::new(&tool.topology),
    };
    draft.stock.walls = WallCopies::track(&stock.topology);
    let (result, report) = boolean_op_with_ssi_mode(
        stock,
        tool,
        BooleanOp::Difference,
        segments,
        SsiMode::Exact,
        None,
        Some(&mut draft),
    )?;
    let BooleanResult::BRep(output) = &result;
    let slot = match draft.slot.take() {
        Some(record) => record.and_then(|draft| draft.finish(stock, tool, output, &report)),
        None => Err(HistoryError::UnsupportedCut),
    };
    let history = draft.finish(stock, tool, output, &report);
    Ok((RecordedDifference { result, report, history }, slot))
}

pub(crate) struct Draft {
    pub(crate) slot: Option<Result<SlotDraft, HistoryError>>,
    pub(crate) stock: Parts,
    pub(crate) tool: Parts,
}

struct CopyRecord {
    key: FaceId,
    surface: usize,
    reversed: bool,
}

/// The input key stays fixed as its fragments are replaced, including
/// when a second circle splits a band created by the first.
pub(crate) struct Parts {
    roots: BTreeMap<FaceId, FaceId>,
    copies: BTreeMap<FaceId, CopyRecord>,
    ambiguous: bool,
    sewn: bool,
    pub(crate) cuts: rim::Cuts,
    walls: WallCopies,
}

impl Parts {
    fn new(input: &Topology) -> Self {
        Self {
            roots: input.faces.keys().map(|id| (id, id)).collect(),
            copies: BTreeMap::new(),
            ambiguous: false,
            sewn: false,
            cuts: rim::Cuts::default(),
            walls: WallCopies::default(),
        }
    }

    pub(crate) fn split(&mut self, parent: FaceId, children: &[FaceId]) {
        let Some(root) = self.roots.remove(&parent) else {
            self.ambiguous = true;
            return;
        };
        for &child in children {
            if self.roots.insert(child, root).is_some() {
                self.ambiguous = true;
            }
        }
    }

    pub(crate) fn copy_edges(&mut self, edges: &HashMap<HalfEdgeId, HalfEdgeId>) {
        self.cuts.copy_grid(edges);
        self.walls.copy(edges);
    }

    pub(crate) fn copy(
        &mut self,
        map: &HashMap<FaceId, FaceId>,
        reversed: bool,
        target: &Topology,
    ) {
        for (&part, &key) in map {
            let surface = target.faces[key].surface_index;
            let copy = CopyRecord {
                key,
                surface,
                reversed,
            };
            if self.copies.insert(part, copy).is_some() {
                self.ambiguous = true;
            }
        }
    }

    pub(crate) fn check_partition(&mut self, split: &Topology, selected: &[FaceId]) {
        self.ambiguous |= self.sewn
            || self.roots.len() != split.faces.len()
            || self.roots.keys().any(|id| !split.faces.contains_key(*id))
            || self.copies.len() != selected.len()
            || selected.iter().any(|id| !self.copies.contains_key(id));
        self.sewn = true;
    }
}

impl Draft {
    fn finish(
        mut self,
        stock: &BRepSolid,
        tool: &BRepSolid,
        output: &BRepSolid,
        report: &BooleanReport,
    ) -> Result<ThroughCutHistory, HistoryError> {
        use HistoryError::*;
        if report.degraded_p()
            || report.missed_cut
            || report.open_edges != 0
            || report.overused_edges != 0
        {
            return Err(InvalidResult);
        }
        // Reuse the existing independent-bore certificate as a domain guard.
        // The split and copy maps above supply the actual face identities.
        let t = &output.topology;
        let wall = t
            .additional_rounded_bores
            .last()
            .copied()
            .or(t.rounded_bore)
            .ok_or(UnsupportedCut)?;
        let (cylinder, lo, hi, cutter) =
            crate::cyl_cyl::detect_simple_cylinder(tool).ok_or(UnsupportedCut)?;
        if !self.stock.sewn || !self.tool.sewn {
            return Err(UnsupportedCut);
        }
        let scope = BuildScope::new().ok_or(IncompleteLineage)?;
        let face = |space, key| scope.face(space, key);
        let mut fragments = Vec::with_capacity(self.stock.roots.len() + self.tool.roots.len());
        let walls = std::mem::take(&mut self.stock.walls);
        let cuts = std::mem::take(&mut self.stock.cuts);
        let bands = std::mem::take(&mut self.tool.cuts);
        // At a flush tool end only one band split may be present. Report
        // the contact before the missing third fragment masks its cause.
        if cuts.touches_end(&cylinder, [lo, hi]) {
            return Err(AmbiguousRim);
        }
        let mut seen = BTreeSet::new();
        let mut caps = 0;
        for (parts, input, source, split) in [
            (self.stock, stock, Space::Stock, Space::SplitStock),
            (self.tool, tool, Space::Tool, Space::SplitTool),
        ] {
            if parts.ambiguous {
                return Err(IncompleteLineage);
            }
            let mut counts = BTreeMap::new();
            for (part, root) in parts.roots {
                let original = input.topology.faces.get(root).ok_or(IncompleteLineage)?;
                let (pieces, kept) = counts.entry(root).or_insert((0, 0));
                *pieces += 1;
                let copy = parts.copies.get(&part);
                if let Some(c) = copy {
                    *kept += 1;
                    let dst = t.faces.get(c.key).ok_or(IncompleteLineage)?;
                    // Check the directly mapped support. Never search the input
                    // for a geometrically similar substitute.
                    if !seen.insert(c.key)
                        || c.surface != dst.surface_index
                        || c.reversed != (original.orientation != dst.orientation)
                        || c.reversed != (source == Space::Tool)
                        || (source == Space::Tool) != (c.surface == wall)
                        || !crate::rounded_bore::same_frame(
                            input.geometry.surfaces[original.surface_index].as_ref(),
                            output.geometry.surfaces[c.surface].as_ref(),
                        )
                    {
                        return Err(IncompleteLineage);
                    }
                }
                fragments.push(Fragment {
                    source: face(source, root),
                    part: face(split, part),
                    output: copy.map(|c| face(Space::Output, c.key)),
                    reversed: copy.is_some_and(|c| c.reversed),
                });
            }
            for root in input.topology.faces.keys() {
                match (source, counts.get(&root).copied()) {
                    (Space::Stock, Some((1, 1))) => (),
                    (Space::Stock, Some((2, 1))) => caps += 1,
                    (Space::Tool, Some((3, 1))) if root == cutter => (),
                    (Space::Tool, Some((1, 0))) if root != cutter => (),
                    _ => return Err(IncompleteLineage),
                }
            }
        }
        if caps != 2 || seen.len() != t.faces.len() {
            return Err(IncompleteLineage);
        }
        let rims = cuts
            .verify(bands, &fragments, output, &cylinder, [lo, hi])
            .ok_or(AmbiguousRim)?;
        walls
            .verify(&stock.topology, t, &fragments)
            .ok_or(AmbiguousRim)?;
        Ok(ThroughCutHistory {
            fragments,
            rims,
            walls,
        })
    }
}
