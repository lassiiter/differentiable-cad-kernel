//! Translation-invariant section frames for continuous centroidal inertia.
//!
//! Centroidal inertia depends only on geometry relative to the solid's own
//! centroid and orientation. When a certified through-slot's stock and tool
//! share a large pre-cut translation (or a large translation precedes a
//! post-cut rotation), rounding the world vertices before cutting or before
//! computing rotation lever arms loses up to half the binary64 mantissa.
//!
//! This module recovers a strictly equivalent section near the origin without
//! altering the world-frame `canonical` B-rep, mesh, `plate_moments`, STEP
//! export, or closure/motion guards. Any topology or provenance mismatch with
//! the world cut declines centering and falls back to the world section.

use solidgrad::solidgrad_booleans::history::{SlotHistory, SlotRecord};
use solidgrad::Solid;
use solidgrad_brep::BRepSolid;
use solidgrad_math::{Dir3, Transform, Vec3};

use crate::expr::eval_vec3;
use crate::seed::plate::trimmed::{closed, Trim};
use crate::{NodeOp, Program};

/// Ratio of translation magnitude to undeformed bounding-box diagonal above
/// which centering activates. Keeps near-origin captures at zero overhead.
const CENTER_TRIGGER_RATIO: f64 = 16.0;

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bv = x - a;
    let av = x - bv;
    let err = (a - av) + (b - bv);
    (x, err)
}

/// Exact rounded sum of finite `f64` terms via Shewchuk expansion arithmetic.
/// Cancels large common translations (e.g. `+1e8` and `-1e8`) without losing
/// low-order relative offsets regardless of term order.
pub(crate) fn exact_sum(terms: impl IntoIterator<Item = f64>) -> f64 {
    let mut exp: Vec<f64> = Vec::new();
    for mut q in terms {
        if !q.is_finite() {
            return q;
        }
        if q == 0.0 {
            continue;
        }
        let mut write = 0;
        for read in 0..exp.len() {
            let (sum, err) = two_sum(q, exp[read]);
            q = sum;
            if err != 0.0 {
                exp[write] = err;
                write += 1;
            }
        }
        exp.truncate(write);
        if q != 0.0 {
            exp.push(q);
        }
    }
    let mut acc = 0.0;
    let mut err_acc = 0.0;
    for &e in &exp {
        let (s, err) = two_sum(acc, e);
        acc = s;
        err_acc += err;
    }
    acc + err_acc
}

/// Bounding-box diagonal and maximum vertex coordinate magnitude of a B-rep.
fn brep_scale(b: &BRepSolid) -> Option<(f64, f64)> {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut mag = 0.0_f64;
    for (_, v) in &b.topology.vertices {
        let p = [v.point.x, v.point.y, v.point.z];
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
            mag = mag.max(p[k].abs());
        }
    }
    if !min[0].is_finite() {
        return None;
    }
    let dx = max[0] - min[0];
    let dy = max[1] - min[1];
    let dz = max[2] - min[2];
    Some(((dx * dx + dy * dy + dz * dz).sqrt(), mag))
}

/// Walk backwards through pure `NodeOp::Translate` nodes, returning the base
/// node index, the visited translate nodes (in topological order), and their
/// evaluated translation vectors.
fn collect_translates(
    nodes: &[NodeOp],
    theta: &[f64],
    mut cur: usize,
) -> Option<(usize, Vec<usize>, Vec<[f64; 3]>)> {
    let mut shift_nodes = Vec::new();
    let mut shifts = Vec::new();
    while let NodeOp::Translate { target, x, y, z } = &nodes[cur] {
        let v = [
            x.eval(theta).ok()?,
            y.eval(theta).ok()?,
            z.eval(theta).ok()?,
        ];
        if !v.iter().all(|c| c.is_finite()) {
            return None;
        }
        shift_nodes.push(cur);
        shifts.push(v);
        cur = *target;
    }
    shift_nodes.reverse();
    shifts.reverse();
    Some((cur, shift_nodes, shifts))
}

/// Strict 1-to-1 topological and provenance verification between a centered
/// cut and the already-certified world-frame cut.
fn same_slot_cut(
    centered: &BRepSolid,
    c_hist: &SlotHistory,
    world: &BRepSolid,
    w_hist: &SlotHistory,
) -> bool {
    if !centered.topology.split_arc_opening
        || !world.topology.split_arc_opening
        || centered.topology.faces.len() != world.topology.faces.len()
        || centered.geometry.surfaces.len() != world.geometry.surfaces.len()
        || c_hist.at_support_change() != w_hist.at_support_change()
        || c_hist.faces().len() != w_hist.faces().len()
        || c_hist.trims().len() != w_hist.trims().len()
        || c_hist.discarded_walls().len() != w_hist.discarded_walls().len()
    {
        return false;
    }
    if c_hist.joined_arcs().map(|p| p.map(|f| (f.space(), f.key())))
        != w_hist.joined_arcs().map(|p| p.map(|f| (f.space(), f.key())))
    {
        return false;
    }
    if centered
        .geometry
        .surfaces
        .iter()
        .zip(&world.geometry.surfaces)
        .any(|(a, b)| a.surface_type() != b.surface_type())
    {
        return false;
    }
    for (cf, wf) in c_hist.faces().iter().zip(w_hist.faces()) {
        if cf.source.space() != wf.source.space() || cf.source.key() != wf.source.key() {
            return false;
        }
        let c_out = &centered.topology.faces[cf.output.key()];
        let w_out = &world.topology.faces[wf.output.key()];
        if c_out.surface_index != w_out.surface_index || c_out.orientation != w_out.orientation {
            return false;
        }
    }
    for (ct, wt) in c_hist.trims().iter().zip(w_hist.trims()) {
        if ct.face.source.space() != wt.face.source.space()
            || ct.face.source.key() != wt.face.source.key()
        {
            return false;
        }
        let c_out = &centered.topology.faces[ct.face.output.key()];
        let w_out = &world.topology.faces[wt.face.output.key()];
        if c_out.surface_index != w_out.surface_index {
            return false;
        }
    }
    true
}

/// Centered section geometry retained for gradient-capable captures when
/// operand-first or pre-rotation translations would otherwise cancel digits.
pub(crate) struct CenteredSection {
    /// Final observation node (before trailing `Translate`s).
    pub(crate) node: usize,
    /// Intrinsic shape node (`Difference` for `Trim::Cut`, `Extrude` for `Trim::Prism`).
    pub(crate) origin: usize,
    /// Centered `Difference` B-rep and verified `SlotHistory` when the cut
    /// itself was re-centered near the origin.
    cut: Option<(BRepSolid, SlotHistory)>,
    /// Centered B-rep snapshots at each post-origin `Rotate` / `RotateAxis`
    /// node in DAG order, ending at `node` whenever post-origin rotations exist.
    steps: Vec<(usize, BRepSolid)>,
    /// Stock `Translate` node indices walked from `a` to `a0` when `cut.is_some()`.
    pub(crate) stock_shifts: Vec<usize>,
}

impl CenteredSection {
    /// Centered B-rep at `self.node` for section integration and seeding.
    pub(crate) fn section(&self) -> &BRepSolid {
        if let Some((_, last)) = self.steps.last() {
            last
        } else {
            &self
                .cut
                .as_ref()
                .expect("CenteredSection has either a centered cut or rotation steps")
                .0
        }
    }

    /// Centered B-rep snapshot for a post-origin rotation node `node_idx`.
    pub(crate) fn step(&self, node_idx: usize) -> Option<&BRepSolid> {
        self.steps
            .iter()
            .find(|(idx, _)| *idx == node_idx)
            .map(|(_, b)| b)
    }

    /// Centered `Difference` output and history, if the cut itself was re-centered.
    pub(crate) fn cut(&self) -> Option<(usize, &BRepSolid, &SlotHistory)> {
        self.cut
            .as_ref()
            .map(|(b, h)| (self.origin, b, h))
    }
}

/// Section selection for `plate_inertia`, `plate_inertia_jacobian` and
/// `plate_inertia_pullback`. Boxed payload keeps `Capture` size unchanged.
pub(super) enum InertiaFrame {
    Output,
    Retained(usize),
    Centered(Box<CenteredSection>),
    Inference(Option<Box<[f64; 6]>>),
}

impl InertiaFrame {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn select(
        program: &Program,
        theta: &[f64],
        solids: &[Solid],
        canonical: &BRepSolid,
        slot: Option<&(usize, SlotRecord)>,
        triangles: &[[u32; 3]],
        trim: Option<Trim>,
        retain: bool,
    ) -> Self {
        let kind = match trim {
            Some(t @ (Trim::Prism | Trim::Cut)) => Some(t),
            None if crate::seed::plate::is_certified_drilled(canonical) => None,
            _ => return Self::Output,
        };
        let spec = program.spec();
        let mut i = spec.output;
        while let NodeOp::Translate { target, .. } = spec.nodes[i] {
            i = target;
        }
        if let Some(centered) = try_center(
            spec.nodes.as_slice(),
            theta,
            solids,
            canonical,
            slot,
            triangles,
            kind,
            i,
        ) {
            return if retain {
                Self::Centered(Box::new(centered))
            } else {
                let value = crate::seed::plate::inertia(centered.section(), None, kind)
                    .ok()
                    .map(|v| Box::new(v.map(|x| x.real)));
                Self::Inference(value)
            };
        }
        if i == spec.output {
            Self::Output
        } else if retain {
            Self::Retained(i)
        } else {
            let value = solids[i].as_brep().and_then(|b| {
                crate::seed::plate::inertia(b, None, kind)
                    .ok()
                    .map(|v| Box::new(v.map(|x| x.real)))
            });
            Self::Inference(value)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn try_center(
    nodes: &[NodeOp],
    theta: &[f64],
    solids: &[Solid],
    canonical: &BRepSolid,
    slot: Option<&(usize, SlotRecord)>,
    triangles: &[[u32; 3]],
    kind: Option<Trim>,
    obs_node: usize,
) -> Option<CenteredSection> {
    if kind == Some(Trim::Cut) && !canonical.topology.split_arc_opening {
        return None;
    }
    // Zero-allocation walk back from `obs_node` through post-origin rigid
    // placements so near-origin captures pay zero heap cost.
    let mut cur = obs_node;
    let mut post_len = 0usize;
    let mut has_post_translate = false;
    let mut has_post_rotate = false;
    loop {
        match nodes[cur] {
            NodeOp::Translate { target, .. } => {
                has_post_translate = true;
                post_len += 1;
                cur = target;
            }
            NodeOp::Rotate { target, .. } | NodeOp::RotateAxis { target, .. } => {
                has_post_rotate = true;
                post_len += 1;
                cur = target;
            }
            _ => break,
        }
    }
    let origin = cur;

    // Fast path: check zero-allocation distance trigger BEFORE closing check,
    // collecting post_ops, or rebuilding anything.
    let (recenter_cut, stock_shifts, base_solid, cut_history_info) = match kind {
        Some(Trim::Cut) => {
            let NodeOp::Difference { a, b } = nodes[origin] else {
                return None;
            };
            let (slot_node, Ok(world_history)) = slot? else {
                return None;
            };
            if *slot_node != origin {
                return None;
            }
            let (a0, stock_nodes, stock_vecs) = collect_translates(nodes, theta, a)?;
            let needs_cut_recenter = if !stock_nodes.is_empty() {
                let (diag, base_mag) = brep_scale(solids[a0].as_brep()?)?;
                let (_, world_mag) = brep_scale(solids[a].as_brep()?)?;
                let ta = Vec3::new(
                    exact_sum(stock_vecs.iter().map(|v| v[0])),
                    exact_sum(stock_vecs.iter().map(|v| v[1])),
                    exact_sum(stock_vecs.iter().map(|v| v[2])),
                );
                ta.norm() > CENTER_TRIGGER_RATIO * diag.max(1e-12) && base_mag < 0.25 * world_mag
            } else {
                false
            };
            let needs_post_recenter = if !needs_cut_recenter && has_post_translate && has_post_rotate {
                let (diag, base_mag) = brep_scale(solids[origin].as_brep()?)?;
                let (_, world_mag) = brep_scale(solids[obs_node].as_brep()?)?;
                world_mag > CENTER_TRIGGER_RATIO * diag.max(1e-12) && base_mag < 0.25 * world_mag
            } else {
                false
            };
            if !needs_cut_recenter && !needs_post_recenter {
                return None;
            }
            if !closed(triangles) {
                return None;
            }
            if needs_cut_recenter {
                let (b0, _, tool_vecs) = collect_translates(nodes, theta, b)?;
                let delta_t = [0, 1, 2].map(|axis| {
                    exact_sum(
                        tool_vecs
                            .iter()
                            .map(|v| v[axis])
                            .chain(stock_vecs.iter().map(|v| -v[axis])),
                    )
                });
                if !delta_t.iter().all(|c| c.is_finite()) {
                    return None;
                }
                let tool_rel = if delta_t == [0.0; 3] {
                    solids[b0].clone()
                } else {
                    solids[b0].translate(delta_t[0], delta_t[1], delta_t[2])
                };
                let mut centered_slot = None;
                let (centered_solid, degraded) = solids[a0]
                    .try_difference_with_slot(&tool_rel, |_, s| {
                        centered_slot = Some(s);
                    })
                    .ok()?;
                if degraded.is_some() || centered_solid.why_not_brep().is_some() {
                    return None;
                }
                let centered_history = centered_slot?.ok()?;
                let centered_brep = centered_solid.as_brep()?;
                let world_cut_brep = solids[origin].as_brep()?;
                if !same_slot_cut(centered_brep, &centered_history, world_cut_brep, world_history) {
                    return None;
                }
                let stored = (centered_brep.clone(), centered_history);
                (true, stock_nodes, centered_solid, Some(stored))
            } else {
                (false, Vec::new(), solids[origin].clone(), None)
            }
        }
        Some(Trim::Prism) => {
            if !matches!(nodes[origin], NodeOp::Extrude { .. })
                || !has_post_translate
                || !has_post_rotate
            {
                return None;
            }
            let (diag, base_mag) = brep_scale(solids[origin].as_brep()?)?;
            let (_, world_mag) = brep_scale(solids[obs_node].as_brep()?)?;
            if world_mag <= CENTER_TRIGGER_RATIO * diag.max(1e-12) || base_mag >= 0.25 * world_mag {
                return None;
            }
            if !closed(triangles) {
                return None;
            }
            (false, Vec::new(), solids[origin].clone(), None)
        }
        None => {
            if !has_post_translate || !has_post_rotate {
                return None;
            }
            let origin_brep = solids[origin].as_brep()?;
            if !crate::seed::plate::is_certified_drilled(origin_brep) {
                return None;
            }
            let (diag, base_mag) = brep_scale(origin_brep)?;
            let (_, world_mag) = brep_scale(solids[obs_node].as_brep()?)?;
            if world_mag <= CENTER_TRIGGER_RATIO * diag.max(1e-12) || base_mag >= 0.25 * world_mag {
                return None;
            }
            if canonical
                .topology
                .half_edges
                .values()
                .any(|he| he.twin.is_none())
            {
                return None;
            }
            (false, Vec::new(), solids[origin].clone(), None)
        }
        Some(Trim::Retained) => return None,
    };

    let mut post_ops = Vec::with_capacity(post_len);
    let mut walk = obs_node;
    while walk != origin {
        post_ops.push(walk);
        walk = match nodes[walk] {
            NodeOp::Translate { target, .. }
            | NodeOp::Rotate { target, .. }
            | NodeOp::RotateAxis { target, .. } => target,
            _ => return None,
        };
    }
    post_ops.reverse();

    // Replay ONLY pure origin-centered rotations along `post_ops`.
    let mut current = base_solid;
    let mut steps = Vec::new();
    for &p in &post_ops {
        match &nodes[p] {
            NodeOp::Translate { .. } => {}
            NodeOp::Rotate {
                x_deg,
                y_deg,
                z_deg,
                ..
            } => {
                let rx = x_deg.eval(theta).ok()?;
                let ry = y_deg.eval(theta).ok()?;
                let rz = z_deg.eval(theta).ok()?;
                if !rx.is_finite() || !ry.is_finite() || !rz.is_finite() {
                    return None;
                }
                current = current.rotate(rx, ry, rz);
                steps.push((p, current.as_brep()?.clone()));
            }
            NodeOp::RotateAxis {
                axis, angle_deg, ..
            } => {
                let av_arr = eval_vec3(axis, theta).ok()?;
                let ang = angle_deg.eval(theta).ok()?.to_radians();
                let av = Vec3::new(av_arr[0], av_arr[1], av_arr[2]);
                if !av.norm().is_finite() || av.norm() < 1e-12 || !ang.is_finite() {
                    return None;
                }
                let dir = Dir3::new_normalize(av);
                let rot = Transform::rotation_about_axis(&dir, ang);
                current = current.apply_transform(&rot);
                steps.push((p, current.as_brep()?.clone()));
            }
            _ => return None,
        }
    }

    if !recenter_cut && steps.is_empty() {
        return None;
    }

    Some(CenteredSection {
        node: obs_node,
        origin,
        cut: cut_history_info,
        steps,
        stock_shifts,
    })
}

#[cfg(test)]
mod tests {
    use super::exact_sum;

    #[test]
    fn exact_sum_cancels_large_shifts_regardless_of_order() {
        let tiny = 1.234_567_890_123_456e-9_f64;
        let offset = 10.000_001_234_567_89_f64;
        let big = 1.25e8_f64;
        for terms in [
            [offset, big, -big],
            [big, offset, -big],
            [big, -big, offset],
            [-big, offset, big],
        ] {
            assert_eq!(exact_sum(terms), offset);
        }
        for terms in [
            [tiny, big, -big],
            [big, tiny, -big],
            [-big, big, tiny],
        ] {
            assert_eq!(exact_sum(terms), tiny);
        }
        assert_eq!(exact_sum([10.0, 0.5, big, -0.25, -big]), 10.25);
    }
}
