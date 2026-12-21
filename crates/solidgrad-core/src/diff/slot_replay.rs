//! Wider frozen edits of one transverse opening. A small plane offset
//! can move the trim far along the wall. Use recorded material stations
//! only after verifying the same operands, rails and sampling decisions.
//! The ordinary distance guard remains in force for all other plans.

use super::{Capture, SlotHistory};
use crate::{
    expr::eval_vec3, program::history::RecordedBuild, seed::extrude::same_point, NodeOp,
    SegmentSpec,
};
use solidgrad::{solidgrad_booleans::history::Space, Solid};
use solidgrad_brep::BRepSolid;
use solidgrad_geom::CylinderSurface;
use solidgrad_math::{Point3, Vec3};
use solidgrad_tessellate::frozen::{
    canonical_index, capture_plan, FrozenError, FrozenPlan, NodeRecipe,
};
use solidgrad_tessellate::TessellationParams;

#[derive(PartialEq)]
struct Rail {
    source: Space,
    surface: usize,
    steps: Option<usize>,
    // The first and last strips of the cut stock wall are different
    // branches even though the two have identical planar supports.
    stock_ends: [bool; 2],
}

// A candidate, not proof of correspondence. Only operand-local lookups
// need the full edited build. Check traversal and merged supports later,
// if ordinary evaluation actually refuses the edit.
pub(super) struct Rails {
    faces: Vec<Rail>,
    joined: Option<[usize; 2]>,
}

impl Capture {
    // Resolve scoped keys only in their own build. Index across builds
    // by the original cube plane or authored extrusion segment. The
    // program fixes the operand paths, including later rigid poses.
    fn rails(&self, node: usize, solids: &[Solid], history: &SlotHistory) -> Option<Rails> {
        let spec = self.program.spec();
        let NodeOp::Difference { a, b } = spec.nodes[node] else {
            return None;
        };
        let stock = solids[a].as_brep()?;
        let tool = solids[b].as_brep()?;
        let out = solids[spec.output].as_brep()?;
        let tool_index = |f: solidgrad::solidgrad_booleans::history::FaceRef| {
            Some(tool.topology.faces.get(f.key())?.surface_index)
        };
        let joined = match history.joined_arcs() {
            Some([first, second]) => Some([tool_index(first)?, tool_index(second)?]),
            None => None,
        };
        if history.trims().is_empty() || !out.topology.split_arc_opening {
            return None;
        }
        let mut faces = out.topology.solid_faces(out.solid_id);
        let mut result = Vec::with_capacity(history.faces().len());
        for face in history.faces() {
            let id = faces.next()?;
            if id != face.output.key() {
                return None;
            }
            let dst = &out.topology.faces[id];
            let source = face.source.space();
            let (surface, stock_ends) = match source {
                Space::Stock => {
                    let src = stock.topology.faces.get(face.source.key())?;
                    let ends = if history.caps().contains(&face.output) {
                        [true, true]
                    } else {
                        let t = history
                            .trims()
                            .iter()
                            .find(|t| t.face.output == face.output)?;
                        [t.interval[0] == 0., t.interval[1] == 1.]
                    };
                    (src.surface_index, ends)
                }
                Space::Tool => (tool_index(face.source)?, [false, false]),
                _ => return None,
            };
            result.push(Rail {
                source,
                surface,
                steps: dst.sketch_arc_steps,
                stock_ends,
            });
        }
        faces.next().is_none().then_some(Rails {
            faces: result,
            joined,
        })
    }

    pub(super) fn edited_rails(&self, build: &RecordedBuild<'_>) -> Option<Rails> {
        let (node, _) = self.slot.as_ref()?;
        self.rails(*node, build.solids(), build.slot(*node).ok()?)
    }

    fn check_traversal(&self, b: usize, rails: &Rails, theta: &[f64]) -> Option<()> {
        let spec = self.program.spec();
        let mut base = b;
        while let NodeOp::Translate { target, .. }
        | NodeOp::Rotate { target, .. }
        | NodeOp::RotateAxis { target, .. } = spec.nodes[base]
        {
            base = target;
        }
        let NodeOp::Extrude {
            profile, direction, ..
        } = &spec.nodes[base]
        else {
            return None;
        };
        let sketch = profile.build(theta).ok()?;
        let [x, y, z] = eval_vec3(direction, theta).ok()?;
        // Reversed extrusions and loops can change which segment owns
        // a given index. Restrict this proof to the direct traversal.
        if sketch.signed_area() <= 0. || sketch.normal.as_ref().dot(Vec3::new(x, y, z)) <= 0. {
            return None;
        }
        if let Some([i, j]) = rails.joined {
            // A redundant split may enter or leave a surviving strip.
            // The ordered support frames remain the same. Do not share
            // this correspondence between independently authored centers.
            let segments = &profile.segments;
            let SegmentSpec::Arc {
                start,
                center: c,
                ccw: true,
                ..
            } = segments.get(i)?
            else {
                return None;
            };
            let SegmentSpec::Arc {
                end,
                center: d,
                ccw: true,
                ..
            } = segments.get(j)?
            else {
                return None;
            };
            if (j + 1) % segments.len() != i || !same_point(c, d) || !same_point(start, end) {
                return None;
            }
        }
        Some(())
    }

    pub(super) fn replay_slot(
        &self,
        out: &BRepSolid,
        new: &Rails,
        theta: &[f64],
    ) -> Option<Vec<Point3>> {
        let (node, Ok(h)) = self.slot.as_ref()? else {
            return None;
        };
        let NodeOp::Difference { b, .. } = self.program.spec().nodes[*node] else {
            return None;
        };
        let old = self.rails(*node, self.base_solids.as_deref()?, h)?;
        if old.faces != new.faces {
            return None;
        }
        self.check_traversal(b, &old, &self.theta)?;
        self.check_traversal(b, new, theta)?;
        let check = self.recapture_slot(out).ok()?;
        replay(&self.plan, out, &check)
    }

    // A single chord can move less than the distance tolerance yet
    // change the diagonal of the adjacent planar cap. Equal positions
    // and normals alone cannot detect that connectivity change.
    pub(super) fn check_short_slot_layout(&self, out: &BRepSolid) -> Result<(), FrozenError> {
        let t = &out.topology;
        if t.split_arc_opening
            && t.faces.values().any(|f| f.sketch_arc_steps == Some(1))
            && !same_connectivity(&self.plan, &self.recapture_slot(out)?)
        {
            return Err(FrozenError::UnsupportedFace {
                reason: "short slot mesh layout changed, recapture the mesh",
            });
        }
        Ok(())
    }

    fn recapture_slot(&self, out: &BRepSolid) -> Result<FrozenPlan, FrozenError> {
        let (circle_segments, height_segments) = self.tessellation_segments;
        let params = TessellationParams {
            circle_segments,
            height_segments,
            ..Default::default()
        };
        // Connectivity can change even with identical station recipes.
        // A fresh plan is a veto. Evaluate the original recipes below.
        #[cfg(feature = "architecture-trace")]
        crate::trace::SLOT_RECAPTURES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        capture_plan(out, &params)
    }
}

fn same_connectivity(plan: &FrozenPlan, check: &FrozenPlan) -> bool {
    plan.signature == check.signature
        && plan.triangles == check.triangles
        && plan.triangle_faces == check.triangle_faces
        && plan.corners == check.corners
        && plan.attr_triangles == check.attr_triangles
        && plan.nodes.len() == check.nodes.len()
}

fn replay(plan: &FrozenPlan, out: &BRepSolid, check: &FrozenPlan) -> Option<Vec<Point3>> {
    if !same_connectivity(plan, check) {
        return None;
    }
    let ci = canonical_index(out);
    let mut positions = Vec::with_capacity(plan.nodes.len());
    for (&a, &b) in plan.nodes.iter().zip(&check.nodes) {
        let point = match (a, b) {
            (NodeRecipe::TopoVertex { .. }, _) if a == b => Some(a.vertex_sample(out, &ci).ok()?.1),
            (NodeRecipe::Ruling { .. }, _) if a == b => None,
            (
                NodeRecipe::Boundary {
                    face_a: x,
                    face_b: y,
                    ..
                },
                NodeRecipe::Boundary {
                    face_a: u,
                    face_b: v,
                    ..
                },
            ) if (x, y) == (u, v) => None,
            _ => return None,
        };
        positions.push(point);
    }
    let mut other = check.rim_samples();
    for sample in plan.rim_samples() {
        let s = sample.ok()?;
        if s != other.next()?.ok()? || s.helical {
            return None;
        }
        let wall = out.topology.faces.get(*ci.faces.get(s.wall as usize)?)?;
        let cylinder = out.geometry.surfaces[wall.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        let [a, b] = s.ends;
        let q = s.point(cylinder, [positions[a]?, positions[b]?]);
        if s.sweep_sign != 0 {
            // Sketch stations already exist in the rebuilt topology.
            if (positions[s.node]? - q).norm() > 1e-8 {
                return None;
            }
        } else if positions[s.node].replace(q).is_some() {
            return None;
        }
    }
    if other.next().is_some() {
        return None;
    }
    for sample in plan.rulings() {
        let (i, a, b, t) = sample.ok()?;
        positions[i] = Some(positions[a]? + (positions[b]? - positions[a]?) * t);
    }
    let points = positions.into_iter().collect::<Option<Vec<_>>>()?;
    points
        .iter()
        .zip(&check.base_positions)
        .all(|(p, q)| (*p - *q).norm() <= 1e-8)
        .then_some(points)
}
