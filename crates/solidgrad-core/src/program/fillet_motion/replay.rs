//! Verify a fresh trial in the material coordinates of the captured mesh.
//! Each graph owns its own linearization. Replay never transfers one to
//! another build, and neither proximity nor a topology hash assigns IDs.
use super::{FilletError, FilletGraph, Result, Support};
use solidgrad_diff::DiffError;
use solidgrad_math::{Point2, Point3};
use solidgrad_tessellate::frozen::{canonical_index, CanonicalIndex, NodeRecipe};

impl FilletGraph<'_> {
    // Every trim has a unique incident wall, two strips and one corner.
    // Check their ordered source walls (including sign and meridian) and
    // all four loops. This proves which new vertex each slot denotes
    // without comparing a local face or vertex key across builds.
    fn check_generators(&self, edited: &Self) -> Result<CanonicalIndex> {
        let before = canonical_index(self.body);
        let after = canonical_index(edited.body);
        if before.faces.len() != after.faces.len() || before.vertices.len() != after.vertices.len()
        {
            return Err(FilletError::ChangedLayout);
        }
        for (&i, &j) in before.faces.iter().zip(&after.faces) {
            let left = &self.body.topology;
            let right = &edited.body.topology;
            let a = &left.faces[i];
            let b = &right.faces[j];
            let source = self.patches[a.surface_index].walls().iter().map(|w| w.side);
            let target = edited.patches[b.surface_index]
                .walls()
                .iter()
                .map(|w| w.side);
            if !source.eq(target) {
                return Err(FilletError::ChangedGenerator);
            }
            let old = left
                .loop_half_edges(a.outer_loop)
                .map(|h| before.vertex_position(left.half_edges[h].origin));
            let new = right
                .loop_half_edges(b.outer_loop)
                .map(|h| after.vertex_position(right.half_edges[h].origin));
            if !old.eq(new) {
                return Err(FilletError::ChangedGenerator);
            }
        }
        Ok(after)
    }

    /// Re-evaluate the original frozen material samples on an independently
    /// bound trial of the same program, node and tessellation settings.
    /// Success certifies correspondence for this edit only. Use the trial
    /// graph's own JVP or VJP for derivatives at the new parameters.
    pub fn replay(&self, edited: &Self) -> Result<Vec<Point3>> {
        if !std::ptr::eq(self.program, edited.program) || self.output != edited.output {
            return Err(FilletError::ForeignCapture);
        }
        let (a, b) = (&self.params, &edited.params);
        let (old, new) = (&self.plan, &edited.plan);
        if a.circle_segments != b.circle_segments
            || a.height_segments != b.height_segments
            || a.latitude_segments != b.latitude_segments
            || a.chord_tolerance != b.chord_tolerance
            || a.angular_tolerance != b.angular_tolerance
            || old.signature != new.signature
            || old.nodes.len() != new.nodes.len()
            || old.triangles != new.triangles
            || old.corners != new.corners
            || old.attr_triangles != new.attr_triangles
            || old.triangle_faces != new.triangle_faces
        {
            return Err(FilletError::ChangedLayout);
        }
        let slots = self.check_generators(edited)?;
        let topo = &edited.body.topology;
        let mut points = vec![Point3::origin(); old.nodes.len()];
        use NodeRecipe::{Ruling, SurfaceUv, TopoVertex};
        for (i, (&source, &target)) in old.nodes.iter().zip(&new.nodes).enumerate() {
            points[i] = match (source, target) {
                (TopoVertex { vertex: a }, TopoVertex { vertex: b }) if a == b => {
                    topo.vertices[slots.vertices[a as usize]].point
                }
                (
                    SurfaceUv { face, u, v },
                    SurfaceUv {
                        face: f,
                        u: x,
                        v: y,
                    },
                ) if face == f => {
                    let k = topo.faces[slots.faces[face as usize]].surface_index;
                    // Roundoff can wrap a meridian by one whole turn.
                    let angle = (u - x).sin().atan2((u - x).cos());
                    if !matches!(
                        edited.patches[k].support,
                        Support::Strip(_) | Support::Corner(_)
                    ) || !(angle.abs() <= 1e-9 && (v - y).abs() <= 1e-9)
                    {
                        return Err(FilletError::ChangedSample(i));
                    }
                    edited.body.geometry.surfaces[k].evaluate(Point2::new(u, v))
                }
                (Ruling { .. }, Ruling { .. }) if source == target => continue,
                _ => return Err(FilletError::ChangedSample(i)),
            };
        }
        // Ruling endpoints are primary samples and may appear later.
        for row in old.rulings() {
            let (i, a, b, t) = row.map_err(DiffError::from)?;
            points[i] = points[a] + (points[b] - points[a]) * t;
        }
        for (i, (&value, &fresh)) in points.iter().zip(&new.base_positions).enumerate() {
            let error = (value - fresh).norm();
            if !error.is_finite() || error > 1e-9 {
                return Err(FilletError::ChangedSample(i));
            }
        }
        Ok(points)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Program;
    use solidgrad_tessellate::TessellationParams;

    #[test]
    fn equal_connectivity_does_not_certify_the_material_frames() {
        let program =
            Program::from_json(include_str!("../../../tests/fixtures/fillet_all.json")).unwrap();
        let base = program.build_with_history(&[10., 1.5]).unwrap();
        let edited = program.build_with_history(&[10., 1.6]).unwrap();
        let params = TessellationParams {
            circle_segments: 24,
            height_segments: 2,
            ..Default::default()
        };
        let g = base.fillet_graph(1, &params).unwrap();
        let mut trial = edited.fillet_graph(1, &params).unwrap();
        g.replay(&trial).unwrap();
        let corner = trial
            .patches
            .iter()
            .position(|p| matches!(p.support, Support::Corner(_)))
            .unwrap();
        let saved = trial.patches[corner].support;
        if let Support::Corner(w) = &mut trial.patches[corner].support {
            w.swap(1, 2);
        }
        assert!(matches!(
            g.replay(&trial),
            Err(FilletError::ChangedGenerator)
        ));
        trial.patches[corner].support = saved;
        let slot = trial
            .plan
            .nodes
            .iter()
            .position(|n| matches!(n, NodeRecipe::SurfaceUv { .. }))
            .unwrap();
        if let NodeRecipe::SurfaceUv { u, .. } = &mut trial.plan.nodes[slot] {
            *u += std::f64::consts::TAU;
        }
        g.replay(&trial).unwrap();
        if let NodeRecipe::SurfaceUv { u, .. } = &mut trial.plan.nodes[slot] {
            *u += 0.01;
        }
        assert!(matches!(g.replay(&trial),Err(FilletError::ChangedSample(i)) if i==slot));
        assert_eq!(trial.plan.triangles, g.plan.triangles);
    }
}
