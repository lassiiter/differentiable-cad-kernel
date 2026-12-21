//! Operation history for a single, immutable program evaluation.
//! Only a direct DAG edge binds a local input arena to an earlier output.

use super::{rim_motion::BoreRestriction, NodeOp, Program, Solid};
use crate::CoreError;
use solidgrad::solidgrad_booleans::history::{
    HistoryError, Rim, SlotHistory, SlotRecord, Space, Station, ThroughCutHistory,
};
use solidgrad_brep::FaceRef;
use solidgrad_fillet::history as fillet;
use std::collections::BTreeMap;

#[derive(Default)]
pub(super) struct Records {
    pub slots: BTreeMap<usize, SlotRecord>,
    pub cuts: BTreeMap<usize, Result<ThroughCutHistory, HistoryError>>,
    pub fillets: BTreeMap<usize, fillet::Record>,
}

pub(crate) struct CaptureBuild {
    pub solids: Vec<Solid>,
    pub bore_restrictions: Vec<BoreRestriction>,
    pub slot: Option<(usize, SlotRecord)>,
}

// UnsupportedCut also covers candidates that never reached a transverse
// opening (e.g. a disjoint tool). A failed trim proof is different.
pub(crate) fn slot_motion_issue(record: Result<&SlotHistory, HistoryError>) -> Option<&'static str> {
    match record {
        Ok(h) if h.at_support_change() => Some("slot support change at a line and arc junction"),
        Ok(_) | Err(HistoryError::UnsupportedCut) => None,
        Err(_) => Some("uncertified slot trim correspondence"),
    }
}

impl Program {
    pub(crate) fn build_for_capture(
        &self,
        theta: &[f64],
        retained: bool,
    ) -> Result<CaptureBuild, CoreError> {
        let tools = self.spinning_tools();
        // Even a capture without retained operands exposes mesh partials.
        // Check for support changes before releasing its construction data.
        let slot = crate::seed::plate::trimmed::slot_candidate(self);
        if tools.is_empty() && slot.is_none() {
            return Ok(CaptureBuild {
                solids: self.build_all_solids(theta)?,
                bore_restrictions: Vec::new(),
                slot: None,
            });
        }
        let mut build = self.build_with_history(theta)?;
        let restrictions = Self::bore_restrictions(&build, tools, retained);
        let slot = slot.map(|i| {
            (
                i,
                build
                    .records
                    .slots
                    .remove(&i)
                    .unwrap_or(Err(HistoryError::UnsupportedCut)),
            )
        });
        Ok(CaptureBuild {
            solids: build.into_solids(),
            bore_restrictions: restrictions,
            slot: slot.filter(|(_, h)| {
                retained || slot_motion_issue(h.as_ref().map_err(|e| *e)).is_some()
            }),
        })
    }
}

/// Solids and records are inseparable for lookup. A new evaluation never
/// inherits the records of an earlier one, including after a parameter edit.
pub struct RecordedBuild<'p> {
    pub(super) program: &'p Program,
    // Parameter values are part of the evaluation, including values that
    // cannot be recovered from the resulting faces (e.g. canceled angles).
    pub(super) theta: Box<[f64]>,
    pub(super) solids: Vec<Solid>,
    pub(super) records: Records,
}

/// Producer of a verified input face. Rigid placements clone the topology,
/// preserving the face key from the base node to the immediate operand.
#[derive(Debug, PartialEq, Eq)]
pub struct Input {
    pub operand: usize,
    pub base: usize,
    /// Present if the base node is another recorded difference.
    pub previous: Option<FaceRef<Space>>,
}

/// Original intersection and the same stations in a later solid. Station
/// order follows the original cap, even if its loop start has changed.
#[derive(Debug)]
pub struct ResolvedRim<'a> {
    pub created_at: usize,
    pub original: &'a Rim,
    pub cap: FaceRef<Space>,
    pub wall: FaceRef<Space>,
    pub stations: Vec<Station>,
}

impl RecordedBuild<'_> {
    pub fn solids(&self) -> &[Solid] {
        &self.solids
    }

    /// Discard the operation records without copying or rebuilding any solid.
    /// The returned values use the same node indices as Program::build_all_solids.
    pub fn into_solids(self) -> Vec<Solid> {
        self.solids
    }

    /// A skipped node, a different operation or an unverified difference
    /// cannot supply a through-cut history.
    pub fn cut(&self, node: usize) -> Result<&ThroughCutHistory, HistoryError> {
        self.records
            .cuts
            .get(&node)
            .ok_or(HistoryError::UnsupportedCut)?
            .as_ref()
            .map_err(|e| *e)
    }

    /// Through slot assembled from the original tangent profile's generators.
    pub fn slot(&self, node: usize) -> Result<&SlotHistory, HistoryError> {
        self.records
            .slots
            .get(&node)
            .ok_or(HistoryError::UnsupportedCut)?
            .as_ref()
            .map_err(|e| *e)
    }

    /// Local witnesses for an all-edge box fillet. Its input arena is
    /// exactly the solid at the fillet node's target in this evaluation.
    pub fn box_fillet(
        &self,
        node: usize,
    ) -> Result<&fillet::BoxFilletHistory, fillet::HistoryError> {
        self.records
            .fillets
            .get(&node)
            .ok_or(fillet::HistoryError::Unsupported)?
            .as_ref()
            .map_err(|e| *e)
    }

    /// Resolve one source, including sources of discarded fragments. Verify
    /// membership before interpreting any local key in the operand's arena.
    pub fn input(&self, node: usize, source: FaceRef<Space>) -> Result<Input, HistoryError> {
        use HistoryError::*;
        let slot = self.slot(node).ok();
        let present = match slot {
            Some(h) => {
                h.faces().iter().any(|f| f.source == source)
                    || h.discarded_walls().contains(&source)
            }
            None => self
                .cut(node)?
                .fragments()
                .iter()
                .any(|f| f.source == source),
        };
        if !present {
            return Err(IncompleteLineage);
        }
        let NodeOp::Difference { a, b } = self.program.spec.nodes[node] else {
            return Err(UnsupportedCut);
        };
        let operand = match source.space() {
            Space::Stock => a,
            Space::Tool => b,
            _ => return Err(IncompleteLineage),
        };
        let mut base = operand;
        let previous = loop {
            let solid = self.solids[base].as_brep().ok_or(InvalidResult)?;
            if !solid.topology.faces.contains_key(source.key()) {
                return Err(IncompleteLineage);
            }
            match self.program.spec.nodes[base] {
                NodeOp::Translate { target, .. } | NodeOp::Rotate { target, .. } => base = target,
                NodeOp::RotateAxis { target, .. } if slot.is_some() => base = target,
                NodeOp::Extrude { .. } if slot.is_some() => break None,
                NodeOp::Cube { .. } | NodeOp::Cylinder { .. } => break None,
                NodeOp::Difference { .. } => {
                    let parent = self.cut(base)?;
                    break Some(
                        parent
                            .fragments()
                            .iter()
                            .filter_map(|f| f.output)
                            .find(|face| face.key() == source.key())
                            .ok_or(IncompleteLineage)?,
                    );
                }
                _ => return Err(UnsupportedCut),
            }
        };
        Ok(Input {
            operand,
            base,
            previous,
        })
    }

    /// Follow all rims on a cube drilled by a chain of independent cuts.
    /// A rigid transform *between* differences needs a separate point rule.
    /// Refuse it rather than presenting a circle in the wrong frame.
    pub fn rims(&self, node: usize) -> Result<Vec<ResolvedRim<'_>>, HistoryError> {
        let mut chain = Vec::new();
        let mut current = node;
        loop {
            let cut = self.cut(current)?;
            chain.push((current, cut));
            let stock = cut
                .origin(cut.rims()[0].cap)
                .ok_or(HistoryError::IncompleteLineage)?;
            let link = self.input(current, stock.source)?;
            if link.previous.is_none() {
                break;
            }
            if link.base != link.operand {
                return Err(HistoryError::UnsupportedCut);
            }
            current = link.base;
        }
        let mut rims: Vec<ResolvedRim<'_>> = Vec::with_capacity(2 * chain.len());
        for (at, cut) in chain.into_iter().rev() {
            for rim in &mut rims {
                self.advance(rim, at, cut)?;
            }
            rims.extend(cut.rims().iter().map(|r| ResolvedRim {
                created_at: at,
                original: r,
                cap: r.cap,
                wall: r.wall,
                stations: r.stations().to_vec(),
            }));
        }
        Ok(rims)
    }

    fn advance(
        &self,
        rim: &mut ResolvedRim<'_>,
        node: usize,
        cut: &ThroughCutHistory,
    ) -> Result<(), HistoryError> {
        use HistoryError::*;
        let retained = |old: FaceRef<Space>| {
            let f = cut
                .fragments()
                .iter()
                .find(|f| {
                    f.source.space() == Space::Stock
                        && f.source.key() == old.key()
                        && f.output.is_some()
                })
                .ok_or(IncompleteLineage)?;
            if self.input(node, f.source)?.previous != Some(old) {
                return Err(IncompleteLineage);
            }
            Ok((f.source, f.output.ok_or(IncompleteLineage)?))
        };
        let (_, cap) = retained(rim.cap)?;
        let (source, wall) = retained(rim.wall)?;
        let t = &self.solids[node].as_brep().ok_or(InvalidResult)?.topology;
        for point in &mut rim.stations {
            let edge = cut
                .copied_wall_edge(source, point.wall_edge)
                .ok_or(AmbiguousRim)?;
            let twin = t.half_edges[edge].twin.ok_or(AmbiguousRim)?;
            let mate = &t.half_edges[twin];
            if !t.faces[cap.key()]
                .inner_loops
                .contains(&mate.loop_id.ok_or(AmbiguousRim)?)
            {
                return Err(AmbiguousRim);
            }
            point.vertex = mate.origin;
            point.cap_edge = twin;
            point.wall_edge = edge;
        }
        rim.cap = cap;
        rim.wall = wall;
        Ok(())
    }
}
