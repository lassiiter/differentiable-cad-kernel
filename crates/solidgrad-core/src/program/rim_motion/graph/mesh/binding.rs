//! Bind the eight stock corners by incidence on retained cube faces.
//! A vertex key only identifies a point inside its own evaluation.
use super::*;
use solidgrad::solidgrad_booleans::history::Space;
use solidgrad_geom::Plane;
use solidgrad_topo::{FaceId, VertexId};
use std::collections::HashMap;

fn stock_side(
    build: &RecordedBuild<'_>,
    mut node: usize,
    mut face: FaceId,
) -> Result<Option<usize>> {
    loop {
        let cut = build.cut(node)?;
        let source = cut
            .fragments()
            .iter()
            .find(|f| f.output.is_some_and(|out| out.key() == face))
            .ok_or(HistoryError::IncompleteLineage)?
            .source;
        if source.space() != Space::Stock {
            return Ok(None);
        }
        let link = build.input(node, source)?;
        node = link.base;
        if let Some(prev) = link.previous {
            face = prev.key();
            continue;
        }
        if !matches!(build.program.spec().nodes[node], NodeOp::Cube { .. }) {
            return Err(RimError::UnsupportedNode(node));
        }
        // The input link has already followed key-preserving placements.
        // Use the original primitive's local coordinate frame.
        let cube = build.solids()[node]
            .as_brep()
            .ok_or(HistoryError::InvalidResult)?;
        let index = cube.topology.faces[source.key()].surface_index;
        let plane = cube.geometry.surfaces[index]
            .as_any()
            .downcast_ref::<Plane>()
            .ok_or(HistoryError::IncompleteLineage)?;
        let n = *plane.normal_dir.as_ref();
        for (axis, v) in [Vec3::x(), Vec3::y(), Vec3::z()].into_iter().enumerate() {
            if n == v || n == -v {
                return Ok(Some(2 * axis + usize::from(n == v)));
            }
        }
        return Err(HistoryError::IncompleteLineage.into());
    }
}

pub(super) fn corners(build: &RecordedBuild<'_>, output: usize) -> Result<[VertexId; 8]> {
    let t = &build.solids()[output]
        .as_brep()
        .ok_or(HistoryError::InvalidResult)?
        .topology;
    let mut faces = 0u8;
    let mut masks = HashMap::<VertexId, u8>::new();
    for (id, f) in &t.faces {
        let Some(side) = stock_side(build, output, id)? else {
            continue;
        };
        if faces & (1 << side) != 0 {
            return Err(HistoryError::IncompleteLineage.into());
        }
        faces |= 1 << side;
        for h in t.loop_half_edges(f.outer_loop) {
            let v = t.half_edges[h].origin;
            *masks.entry(v).or_default() |= 1 << side;
        }
    }
    let invalid = RimError::InvalidMesh("stock is missing a unique intersection of three sides");
    if faces != 63 || masks.len() != 8 {
        return Err(invalid);
    }
    let mut keys = [None; 8];
    for (v, mask) in masks {
        let mut code = 0;
        for axis in 0..3 {
            match (mask >> (2 * axis)) & 3 {
                1 => (),
                2 => code |= 1 << axis,
                _ => return Err(invalid),
            }
        }
        if keys[code].replace(v).is_some() {
            return Err(invalid);
        }
    }
    // Eight distinct entries with keys in 0..8 were inserted above.
    Ok(keys.map(Option::unwrap))
}

pub(super) struct Binding {
    pub corners: [usize; 8],
    pub rims: Vec<Vec<usize>>,
    // Aligned with the captured short-arc samples.
    pub owners: Vec<usize>,
}

impl Binding {
    pub fn new(
        build: &RecordedBuild<'_>,
        output: usize,
        rules: &[RimRule<'_>],
        plan: &FrozenPlan,
    ) -> Result<Self> {
        let body = build.solids()[output]
            .as_brep()
            .ok_or(HistoryError::InvalidResult)?;
        let ci = canonical_index(body);
        let invalid = || RimError::InvalidMesh("incomplete or ambiguous frozen node ownership");
        let mut vertices = HashMap::new();
        let mut bound = vec![false; plan.nodes.len()];
        let mut rim_of = vec![None; plan.nodes.len()];
        for (i, node) in plan.nodes.iter().enumerate() {
            if let NodeRecipe::TopoVertex { vertex } = node {
                let id = *ci.vertices.get(*vertex as usize).ok_or_else(invalid)?;
                if !near(body.topology.vertices[id].point, plan.base_positions[i])
                    || vertices.insert(id, i).is_some()
                {
                    return Err(invalid());
                }
                bound[i] = true;
            }
        }
        let mut stock = [0; 8];
        for (slot, key) in stock.iter_mut().zip(corners(build, output)?) {
            *slot = vertices.remove(&key).ok_or_else(invalid)?;
        }
        let mut rims = Vec::new();
        for (index, rule) in rules.iter().enumerate() {
            let mut indices = Vec::new();
            for s in &rule.rim().stations {
                let i = vertices.remove(&s.vertex).ok_or_else(invalid)?;
                rim_of[i] = Some(index);
                indices.push(i);
            }
            rims.push(indices);
        }
        if !vertices.is_empty() {
            return Err(invalid());
        }
        let mut owners = Vec::new();
        for sample in plan.rim_samples() {
            let s = sample.map_err(DiffError::from)?;
            let [a, b] = s.ends;
            let r = rim_of[a].ok_or_else(invalid)?;
            let rim = rules[r].rim();
            let NodeRecipe::Boundary { face_a, face_b, .. } = plan.nodes[s.node] else {
                return Err(invalid());
            };
            if rim_of[b] != Some(r)
                || a == b
                || bound[s.node]
                || s.helical
                || s.pair.is_some()
                || s.sweep_sign != 0
                || !(s.fraction > 0. && s.fraction < 1.)
                || ci.faces.get(s.wall as usize) != Some(&rim.wall.key())
                || ![face_a, face_b]
                    .iter()
                    .any(|&i| ci.faces.get(i as usize) == Some(&rim.cap.key()))
            {
                return Err(invalid());
            }
            owners.push(r);
            bound[s.node] = true;
        }
        for row in plan.rulings() {
            let (i, a, b, _) = row.map_err(DiffError::from)?;
            if !bound[a] || !bound[b] || bound[i] {
                return Err(invalid());
            }
            bound[i] = true;
        }
        if bound.contains(&false) {
            return Err(invalid());
        }
        Ok(Self {
            corners: stock,
            rims,
            owners,
        })
    }
}
