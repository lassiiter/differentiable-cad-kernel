//! Carry the through-cut motion restriction into ordinary frozen captures.
//! Geometry alone cannot distinguish a welded grid station from a free
//! meridian. Inspect the creating operation before dropping its records.

use super::parameters::axial;
use super::{HistoryError, StationKind};
use crate::program::linear::Linearization;
use crate::{CoreError, Expr, NodeOp, Program};
use solidgrad::Solid;
use std::collections::BTreeSet;

pub(crate) struct BoreRestriction {
    cut: usize,
    params: BTreeSet<usize>,
    reason: &'static str,
}

impl BoreRestriction {
    pub(crate) fn check(&self, parameter: Option<usize>) -> Result<(), CoreError> {
        if parameter.is_some_and(|k| !self.params.contains(&k)) {
            return Ok(());
        }
        Err(CoreError::Diff(format!(
            "bore seam at difference {}: {}",
            self.cut, self.reason
        )))
    }
}

impl Program {
    // Only track a cylindrical tool's own axial rotations. A placement
    // after the difference moves both witnesses together. Follow the
    // stock through later differences and rigid placements.
    fn spinning_tools(&self) -> Vec<(usize, Vec<&Expr>)> {
        let mut tools = Vec::new();
        let mut stock = self.spec().output;
        let nodes = &self.spec().nodes;
        loop {
            match nodes[stock] {
                NodeOp::Translate { target, .. }
                | NodeOp::Rotate { target, .. }
                | NodeOp::RotateAxis { target, .. } => stock = target,
                NodeOp::Difference { a, b } => {
                    let mut tool = b;
                    let mut angles = Vec::new();
                    loop {
                        match &nodes[tool] {
                            NodeOp::Translate { target, .. } => tool = *target,
                            NodeOp::Rotate {
                                target,
                                x_deg,
                                y_deg,
                                z_deg,
                            } if axial(x_deg, y_deg) => {
                                if !matches!(z_deg, Expr::Const { .. }) {
                                    angles.push(z_deg);
                                }
                                tool = *target;
                            }
                            NodeOp::Cylinder { .. } if !angles.is_empty() => {
                                tools.push((stock, angles));
                                break;
                            }
                            _ => break,
                        }
                    }
                    stock = a;
                }
                _ => return tools,
            }
        }
    }

    pub(crate) fn build_for_capture(
        &self,
        theta: &[f64],
        retained: bool,
    ) -> Result<(Vec<Solid>, Vec<BoreRestriction>), CoreError> {
        let tools = self.spinning_tools();
        if tools.is_empty() {
            return Ok((self.build_all_solids(theta)?, Vec::new()));
        }
        let build = self.build_with_history(theta)?;
        let mut restrictions = Vec::new();
        let mut map = Linearization::shared(theta.len());
        for (cut, angles) in tools {
            let reason = match build.cut(cut) {
                Ok(history)
                    if history.rims().iter().any(|rim| {
                        rim.stations()
                            .iter()
                            .any(|s| s.kind == StationKind::GridAndSeam)
                    }) =>
                {
                    "grid and meridian coincide, full spin gradient is undefined"
                }
                // Numerical surface matching cannot recover a free chart's spin.
                Ok(_) if !retained => "spin requires capture with retain_for_grad=true",
                Err(HistoryError::AmbiguousRim) => "ambiguous rim correspondence",
                Err(HistoryError::IncompleteLineage) => "incomplete rim history",
                // Other Boolean families retain their existing derivative rules.
                Ok(_) | Err(HistoryError::UnsupportedCut | HistoryError::InvalidResult) => continue,
            };
            let mut params = BTreeSet::new();
            for angle in angles {
                // Share the recorded graph's structural cancellation rule.
                // A vanishing numerical derivative alone is insufficient.
                if !map.expr(angle, theta).is_some_and(|v| v.slot == 0) {
                    angle.collect_params(&mut params);
                }
            }
            if !params.is_empty() {
                restrictions.push(BoreRestriction {
                    cut,
                    params,
                    reason,
                });
            }
        }
        Ok((build.into_solids(), restrictions))
    }
}
