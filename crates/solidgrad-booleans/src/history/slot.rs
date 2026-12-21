//! Tangent openings reuse stock support slots and append one
//! support per tool wall. The profile walk reverses each wall and then
//! reverses the wall order. Neither face iteration order nor geometric
//! equality identifies the parent of a split arc.

use super::{BooleanReport, FaceRef, HistoryError, Space};
use solidgrad_brep::{BRepSolid, BuildScope};
use solidgrad_math::Vec3;
use solidgrad_topo::{FaceId, LoopId, Topology};
use std::collections::{BTreeMap, BTreeSet};

/// One surviving face. Reversal changes boundary orientation only.
/// The output retains its primary support frame. A contributing
/// [SlotTrim] can also name the neighboring arc on the same circle.
#[derive(Clone, Copy, Debug)]
pub struct SlotFace {
    /// Stock face or generating wall of the tool.
    pub source: FaceRef,
    /// Corresponding face of the assembled solid.
    pub output: FaceRef,
}

/// Directed interval along a surviving wall of a side opening.
/// Fractions refer to the original sketch traversal on the tool,
/// and the stock perimeter around the positive extrusion axis.
/// A split support can contribute multiple disjoint intervals.
#[derive(Clone, Copy, Debug)]
pub struct SlotTrim {
    /// The generating face and this particular output strip.
    pub face: SlotFace,
    /// Source fractions at the ends of this part of the lower output rail.
    pub interval: [f64; 2],
}

/// Complete face correspondence of a line-and-arc opening.
/// The tool end caps lie outside the stock and have no descendants.
#[derive(Clone, Debug)]
pub struct SlotHistory {
    faces: Vec<SlotFace>,
    caps: [FaceRef; 2],
    trims: Vec<SlotTrim>,
    discarded: Vec<FaceRef>,
    support_change: bool,
    joined: Option<[FaceRef; 2]>,
}

/// Optional slot ancestry, independent of construction success.
pub type SlotRecord = Result<SlotHistory, HistoryError>;

impl SlotHistory {
    /// Two co-circular source walls clipped as one. Their motions
    /// must agree before using the shared circle for derivatives.
    pub fn joined_arcs(&self) -> Option<[FaceRef; 2]> {
        self.joined
    }

    /// Wall intervals in perimeter order for a notch. Two consecutive
    /// entries may describe portions of the same output strip when a
    /// redundant sketch split lies inside it. Enclosed slots
    /// have no partial walls and return an empty slice.
    pub fn trims(&self) -> &[SlotTrim] {
        &self.trims
    }

    /// Tool walls wholly beyond the side plane. Partial walls are
    /// represented by their surviving intervals in [Self::trims].
    /// The two tool caps are excluded in both cases.
    pub fn discarded_walls(&self) -> &[FaceRef] {
        &self.discarded
    }

    /// A transverse crossing is exactly at a line/arc join. Infinitesimal
    /// edits can add or remove a face even when normal flux is continuous.
    pub fn at_support_change(&self) -> bool {
        self.support_change
    }

    /// Every live output face exactly once.
    pub fn faces(&self) -> &[SlotFace] {
        &self.faces
    }

    /// Trimmed stock caps in increasing axial order along the tool.
    pub fn caps(&self) -> [FaceRef; 2] {
        self.caps
    }

    /// Source of the support frame. Consult [Self::trims] for every
    /// contributing interval when a strip spans a sketch junction.
    /// Keys from a different build or operand cannot resolve here.
    pub fn origin(&self, output: FaceRef) -> Option<FaceRef> {
        self.faces
            .iter()
            .find(|f| f.output == output)
            .map(|f| f.source)
    }
}

pub(crate) type ArcJoin = ([usize; 2], f64);

pub(crate) struct NotchDraft {
    pub intervals: Vec<(usize, [f64; 2])>,
    pub discarded: Vec<usize>,
    pub support_change: bool,
    // Surface slots in output traversal order, and the split fraction
    // in the original (opposite) angular direction.
    pub join: Option<ArcJoin>,
}

pub(crate) struct SlotDraft {
    pub walls: Vec<(FaceId, usize)>,
    pub caps: [usize; 2],
    pub intervals: Option<NotchDraft>,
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
        match &self.intervals {
            Some(intervals) => self.notch(stock, tool, output, intervals),
            None => self.verify(stock, tool, output),
        }
        .ok_or(HistoryError::IncompleteLineage)
    }

    // Assembly emits both caps followed by the directed perimeter.
    // Verify that order, the emitting surface and the actual twin on
    // each cap. Two strips can legitimately share the same parent.
    fn notch(
        &self,
        stock: &BRepSolid,
        tool: &BRepSolid,
        output: &BRepSolid,
        draft: &NotchDraft,
    ) -> Option<SlotHistory> {
        let t = &output.topology;
        if !crate::validate::paired_boundary(output)
            || self.walls.len() + 2 != tool.topology.faces.len()
        {
            return None;
        }
        let scope = BuildScope::new()?;
        let mut owners = BTreeMap::new();
        for (key, f) in &stock.topology.faces {
            owners
                .insert(f.surface_index, (Space::Stock, key))
                .is_none()
                .then_some(())?;
        }
        for &(key, dst) in &self.walls {
            owners
                .insert(dst, (Space::Tool, key))
                .is_none()
                .then_some(())?;
        }
        let joined = match draft.join {
            Some(([a, b], s)) if a != b && s > 0. && s < 1. => {
                let source = |dst| {
                    let &(space, key) = owners.get(&dst)?;
                    (space == Space::Tool).then(|| scope.face(space, key))
                };
                Some([source(a)?, source(b)?])
            }
            Some(_) => return None,
            None => None,
        };
        let mut outputs = t.solid_faces(output.solid_id);
        let caps = [outputs.next()?, outputs.next()?];
        let mut faces = Vec::new();
        let mut trims = Vec::new();
        let mut used = BTreeSet::new();
        let mut bind = |id: FaceId, dst: usize| {
            let (space, key) = *owners.get(&dst)?;
            let s = if space == Space::Stock { stock } else { tool };
            let src = &s.topology.faces[key];
            let f = &t.faces[id];
            if f.surface_index != dst
                || !f.inner_loops.is_empty()
                || (f.orientation != src.orientation) != (space == Space::Tool)
                || !crate::rounded_bore::same_frame(
                    s.geometry.surfaces[src.surface_index].as_ref(),
                    output.geometry.surfaces[dst].as_ref(),
                )
            {
                return None;
            }
            used.insert(dst);
            let face = SlotFace {
                source: scope.face(space, key),
                output: scope.face(Space::Output, id),
            };
            faces.push(face);
            Some(face)
        };
        for (id, s) in caps.into_iter().zip(self.caps) {
            bind(id, s)?;
        }
        let loops = caps.map(|id| t.faces[id].outer_loop);
        let mut total = 0;
        for &(dst, interval) in &draft.intervals {
            let id = outputs.next()?;
            let face = bind(id, dst)?;
            let forward = face.source.space() == Space::Stock;
            if interval.iter().any(|x| !(0.0..=1.0).contains(x))
                || interval[0] == interval[1]
                || (interval[1] > interval[0]) != forward
            {
                return None;
            }
            let src = if forward { stock } else { tool };
            let ends = if let (Some(parents), Some((ids, split))) =
                (joined, draft.join.filter(|(ids, _)| ids.contains(&dst)))
            {
                let [hi, lo] = interval;
                if (dst == ids[0] && hi != 1.) || (dst == ids[1] && lo != 0.) {
                    return None;
                }
                // Partition the retained angular interval at the old
                // junction. Do not create a topological edge there.
                let mut first = None;
                let mut last: Option<solidgrad_math::Point3> = None;
                for (source, a, b) in [(parents[0], split, 1.), (parents[1], 0., split)] {
                    let (u, v) = (hi.min(b), lo.max(a));
                    if u <= v {
                        continue;
                    }
                    let interval = [(u - a) / (b - a), (v - a) / (b - a)];
                    let [p, q] = self.trim_points(tool, source, interval)?;
                    if last.is_some_and(|x| {
                        crate::arc_opening::world_coord_excess(x - p, x, p, Vec3::zeros()).norm()
                            > 1e-8
                    }) {
                        return None;
                    }
                    first.get_or_insert(p);
                    last = Some(q);
                    trims.push(SlotTrim {
                        face: SlotFace { source, ..face },
                        interval,
                    });
                }
                [first?, last?]
            } else {
                trims.push(SlotTrim { face, interval });
                self.trim_points(src, face.source, interval)?
            };
            let rail: Vec<_> = t.loop_half_edges(t.faces[id].outer_loop).collect();
            let n = t.faces[id].sketch_arc_steps.unwrap_or(1);
            if rail.len() != 2 * (n + 1) {
                return None;
            }
            for j in 0..=n {
                let a = &t.half_edges[rail[j]];
                let b = &t.half_edges[rail[2 * n + 1 - j]];
                let p = t.vertices[a.origin].point;
                let top_p = t.vertices[b.origin].point;
                if crate::arc_opening::world_coord_excess(
                    top_p - p - self.lift,
                    top_p,
                    p,
                    Vec3::zeros(),
                )
                .norm()
                    > 1e-8
                    || (j == 0
                        && crate::arc_opening::world_coord_excess(
                            p - ends[0],
                            p,
                            ends[0],
                            Vec3::zeros(),
                        )
                        .norm()
                            > 1e-8)
                    || (j == n
                        && crate::arc_opening::world_coord_excess(
                            p - ends[1],
                            p,
                            ends[1],
                            Vec3::zeros(),
                        )
                        .norm()
                            > 1e-8)
                    || (j < n && t.half_edges[a.twin?].loop_id != Some(loops[0]))
                    || (j > 0 && t.half_edges[b.twin?].loop_id != Some(loops[1]))
                {
                    return None;
                }
            }
            total += n;
        }
        // Every support is accounted for. Only explicitly clipped tool
        // walls may be absent. None of those can also have a live strip.
        let mut discarded = Vec::with_capacity(draft.discarded.len());
        for dst in &draft.discarded {
            let &(space, key) = owners.get(dst)?;
            if space != Space::Tool || !used.insert(*dst) {
                return None;
            }
            discarded.push(scope.face(space, key));
        }
        if outputs.next().is_some()
            || used.len() != owners.len()
            || loops.iter().any(|&l| t.loop_half_edges(l).count() != total)
        {
            return None;
        }
        Some(SlotHistory {
            faces,
            trims,
            discarded,
            support_change: draft.support_change,
            joined,
            caps: caps.map(|id| scope.face(Space::Output, id)),
        })
    }

    // Re-evaluate both trim fractions in the original operand frame.
    fn trim_points(
        &self,
        input: &BRepSolid,
        src: FaceRef,
        span: [f64; 2],
    ) -> Option<[solidgrad_math::Point3; 2]> {
        use solidgrad_geom::{CylinderSurface, Plane};
        let t = &input.topology;
        let f = &t.faces[src.key()];
        let vs = t.loop_vertices(f.outer_loop);
        let point = |i: usize| t.vertices[vs[i]].point;
        let s = input.geometry.surfaces[f.surface_index].as_any();
        let z = self.lift.normalize();
        if src.space() == Space::Stock {
            let normal = s.downcast_ref::<Plane>()?.normal_dir;
            let along = z.cross(*normal.as_ref());
            let lower = (0..vs.len())
                .map(point)
                .min_by(|a, b| ((*a - *b).dot(z)).total_cmp(&0.))?;
            let mut min = 0_f64;
            let mut max = 0_f64;
            for v in vs {
                let d = (t.vertices[v].point - lower).dot(along);
                min = min.min(d);
                max = max.max(d);
            }
            Some(span.map(|u| lower + along * (min + (max - min) * u)))
        } else if let Some(n) = f.sketch_arc_steps {
            let c = s.downcast_ref::<CylinderSurface>()?;
            let first = *c.ref_dir.as_ref();
            let radial = |j: usize| (point(j) - c.center) / c.radius;
            let mut step = z
                .dot(first.cross(radial(1)))
                .atan2(first.dot(radial(1)));
            if 16. * (n as f64) * f64::EPSILON * c.center.coords().norm() > 1e-9 * c.radius {
                if let Some(refined) =
                    crate::arc_opening::resolved_arc_step(c, z, n, point, n as f64 * step)
                {
                    step = refined;
                }
            }
            let x = first * c.radius;
            Some(span.map(|u| {
                let (sn, cs) = (u * n as f64 * step).sin_cos();
                c.center + self.lower + x * cs + z.cross(x) * sn
            }))
        } else {
            Some(span.map(|u| point(0) + self.lower + (point(1) - point(0)) * u))
        }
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
            trims: Vec::new(),
            discarded: Vec::new(),
            support_change: false,
            joined: None,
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
