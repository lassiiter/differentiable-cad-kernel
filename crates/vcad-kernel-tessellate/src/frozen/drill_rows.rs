//! Refine the strip between a moving opening and the stock end rings.
//! Work after welding. The edge from an opening tip to a rim vertex
//! belongs to two *different* patches of the same cylinder.

use super::{
    invert_uv, BRepSolid, CanonicalIndex, CylinderSurface, FrozenPlan, HashMap, NodeRecipe,
    RimSample,
};
use vcad_kernel_math::Point3;

pub(super) fn refine(
    plan: &mut FrozenPlan,
    body: &BRepSolid,
    ci: &CanonicalIndex,
    rows: u32,
) -> Option<()> {
    // Keep an even number of interior stations so opposite diagonals
    // come in pairs. The last interval ends in a single triangle.
    let rows = rows.checked_add(1 - rows % 2)?;
    let t = &body.topology;
    let stations = plan.drill_stations.as_ref()?;
    // Locally graded caps already own interior samples.
    if plan.rim_samples.iter().any(|r| r.helical) {
        return None;
    }
    let opening = |node: u32| match plan.nodes[node as usize] {
        NodeRecipe::TopoVertex { vertex } => Some(stations[vertex as usize].is_some()),
        _ => None,
    };
    let mut edges = HashMap::new();
    let mut samples = Vec::new();
    let mut replacements = Vec::new();
    for (i, (&face, &triangle)) in plan.triangle_faces.iter().zip(&plan.triangles).enumerate() {
        let stock = t.faces[ci.faces[face as usize]].surface_index;
        if !t.drill_pairs().any(|[s, _]| s == stock) {
            continue;
        }
        let cyl = body.geometry.surfaces[stock]
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        let flags = triangle.map(opening);
        if flags.iter().any(Option::is_none) {
            continue;
        }
        let Some(k) =
            (0..3).find(|&k| flags[k] == flags[(k + 1) % 3] && flags[k] != flags[(k + 2) % 3])
        else {
            continue;
        };
        let [a, b, c] = [k, (k + 1) % 3, (k + 2) % 3].map(|j| triangle[j]);
        let axis = *cyl.axis.as_ref();
        let radial = |p: Point3| {
            let d = p - cyl.center;
            d - axis * d.dot(axis)
        };
        let pos = |j: u32| plan.base_positions[j as usize];
        // Store one sequence per undirected edge. Adjacent triangles
        // can run from opposite ends, even within the same face.
        let mut station = |x: u32, j: u32| {
            let key = (x.min(c), x.max(c));
            let entry = edges.entry(key).or_insert((samples.len(), x, 0usize));
            if entry.2 == 0 {
                for k in 1..rows {
                    let node = plan.nodes.len() + samples.len();
                    let recipe = RimSample {
                        node,
                        ends: [x as usize, c as usize],
                        wall: face,
                        fraction: k as f64 / rows as f64,
                        sweep_sign: 0,
                        pair: None,
                        helical: true,
                    };
                    let point = recipe.point(cyl, [pos(x), pos(c)]);
                    let uv = invert_uv(cyl, &point).ok()?;
                    samples.push((
                        point,
                        recipe,
                        NodeRecipe::SurfaceUv {
                            face,
                            u: uv.x,
                            v: uv.y,
                        },
                    ));
                }
            }
            if j == 1 {
                entry.2 += 1;
            }
            let k = if x == entry.1 { j } else { rows - j };
            let (p, r, _) = &samples[entry.0 + k as usize - 1];
            Some((u32::try_from(r.node).ok()?, *p))
        };
        let mut tris = Vec::new();
        let mut emit = |(x, p): (u32, Point3), (y, q): (u32, Point3), (z, r): (u32, Point3)| {
            // Preserve the complete original mesh if a split would fold.
            let normal = (q - p).cross(r - p);
            if ![p, q, r]
                .iter()
                .all(|&point| normal.dot(radial(point)) > 0.)
            {
                return None;
            }
            tris.push([x, y, z]);
            Some(())
        };
        let (mut left, mut right) = ((a, pos(a)), (b, pos(b)));
        for j in 1..rows {
            let m = station(a, j)?;
            let n = station(b, j)?;
            // Use only the parent's oriented edge and the station
            // number. Comparing physical lengths here can flip a strip
            // under a radius edit even if all its nodes keep their IDs.
            // Reverse the pattern when the base is on the opening.
            if flags[k]? != (j % 2 == 1) {
                emit(left, right, n)?;
                emit(left, n, m)?;
            } else {
                emit(left, right, m)?;
                emit(m, right, n)?;
            }
            (left, right) = (m, n);
        }
        emit(left, right, (c, pos(c)))?;
        replacements.push((i, face, tris));
    }
    if edges.is_empty() || edges.values().any(|&(_, _, uses)| uses != 2) {
        return None;
    }

    // Every proposed cross edge is paired. Commit the new vertices
    // once per edge and the normal corners once per incident face.
    let first = plan.nodes.len() as u32;
    let mut corners = HashMap::new();
    for (point, recipe, node) in samples {
        plan.base_positions.push(point);
        plan.nodes.push(node);
        plan.rim_samples.push(recipe);
    }
    for (i, face, tris) in replacements {
        let original = plan.triangles[i];
        let ids = plan.attr_triangles[i];
        for (j, tri) in tris.into_iter().enumerate() {
            let attributes = tri.map(|node| {
                if node < first {
                    return ids[original.iter().position(|&x| x == node).unwrap()];
                }
                *corners.entry((node, face)).or_insert_with(|| {
                    let id = plan.corners.len() as u32;
                    plan.corners.push((node, face));
                    id
                })
            });
            if j == 0 {
                plan.triangles[i] = tri;
                plan.attr_triangles[i] = attributes;
            } else {
                plan.triangles.push(tri);
                plan.attr_triangles.push(attributes);
                plan.triangle_faces.push(face);
            }
        }
    }
    Some(())
}
