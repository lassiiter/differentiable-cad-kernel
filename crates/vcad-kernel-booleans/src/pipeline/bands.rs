//! Join two transverse cuts separated by the stock midplane. Splitting
//! each wall independently lets the openings share longitudes without
//! cutting across the first drill's artificial patch boundaries.

use super::{brep_boolean, sew, ssi, BRepSolid, BooleanOp, BooleanResult, FaceId};
use vcad_kernel_geom::{Circle3d, CylinderSurface, DrillFrame, Line3d, Plane};
use vcad_kernel_math::{Dir3, Point3};
use vcad_kernel_primitives::make_cylinder;

// Require two orders of magnitude more room on each side of the
// divider than the vertex weld distance.
const WELD: f64 = 1e-7;

fn cylinder(body: &BRepSolid, i: usize) -> Option<&CylinderSurface> {
    body.geometry.surfaces.get(i)?.as_any().downcast_ref()
}

// Identify the two stock caps by their normals, ignoring a blind floor.
fn caps(body: &BRepSolid, stock: &CylinderSurface) -> Option<[(f64, FaceId); 2]> {
    let z = *stock.axis.as_ref();
    let mut ends = Vec::new();
    for (id, f) in &body.topology.faces {
        if !f.inner_loops.is_empty() {
            return None;
        }
        if let Some(plane) = body.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()
        {
            if plane.normal_dir.as_ref().cross(z).norm() < 1e-12 {
                ends.push(((plane.origin - stock.center).dot(z), id));
            }
        }
    }
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    ends.try_into().ok()
}

pub(super) fn join(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    segments: u32,
    mode: ssi::SsiMode,
) -> Option<BRepSolid> {
    let [wall, first] = a.topology.transverse_drill?;
    if op != BooleanOp::Difference || a.topology.second_drill.is_some() || a.topology.shallow_drill
    {
        return None;
    }
    let stock = cylinder(a, wall)?;
    let z = *stock.axis.as_ref();
    let height = |p: Point3| (p - stock.center).dot(z);
    let ends = caps(a, stock)?;
    let [(lo, _), (hi, _)] = ends;
    let mid = 0.5 * (lo + hi);
    // At any point inside the stock, the component along the
    // projected tool axis is at most R. Project onto the tool's
    // meridian to bound the full overlap, including a blind floor.
    let side = |tool: &CylinderSurface| {
        let frame = DrillFrame::new(stock, tool)?;
        let axis = *tool.axis.as_ref();
        let h = height(frame.origin);
        let span = (tool.radius + stock.radius * axis.dot(z).abs()) / axis.cross(z).norm();
        if !((h - mid).abs() > span + 100. * WELD) {
            return None;
        }
        Some(usize::from(h > mid))
    };
    let first_side = side(cylinder(a, first)?)?;
    let (second, ..) = crate::cyl_cyl::detect_simple_cylinder(b)?;
    if first_side == side(&second)? {
        return None;
    }

    // Reuse the intact analytic supports. The ordinary single-drill
    // pipeline verifies the second opening and its end planes. This
    // cannot recurse again since the primitive has no drill metadata.
    let mut blank = make_cylinder(stock.radius, hi - lo, segments);
    blank.geometry.surfaces[0] = Box::new(stock.clone());
    let seam = ends.map(|(h, _)| stock.center + z * h + *stock.ref_dir.as_ref() * stock.radius);
    for (i, (h, id)) in ends.into_iter().enumerate() {
        blank.geometry.surfaces[i + 1] =
            a.geometry.surfaces[a.topology.faces[id].surface_index].clone();
        blank.topology.vertices.values_mut().nth(i)?.point = seam[i];
        blank.geometry.curves_3d[i] = Box::new(Circle3d {
            center: stock.center + z * h,
            radius: stock.radius,
            normal: stock.axis,
            x_dir: stock.ref_dir,
            y_dir: Dir3::new_normalize(stock.y_dir()),
        });
    }
    blank.geometry.curves_3d[2] = Box::new(Line3d::from_points(seam[0], seam[1]));
    let BooleanResult::BRep(mut other) =
        brep_boolean(&blank, b, op, segments, mode, &mut false).ok()?;
    other.topology.transverse_drill?;
    if other.topology.shallow_drill {
        return None;
    }
    let mut one = a.clone();
    let prepare = |body: &mut BRepSolid, keep: usize| {
        let (_, drop) = caps(body, stock)?[1 - keep];
        let t = &mut body.topology;
        let ring = t.loop_vertices(t.faces[drop].outer_loop);
        for &id in &ring {
            let pt = &mut t.vertices[id].point;
            *pt += z * (mid - height(*pt));
        }
        let faces: Vec<_> = t.faces.keys().filter(|&f| f != drop).collect();
        Some((faces, ring.len()))
    };
    let (fa, n) = prepare(&mut one, first_side)?;
    let (fb, m) = prepare(&mut other, 1 - first_side)?;
    if n != m {
        return None;
    }
    let mut out = sew::sew_split_faces(
        &one,
        &fa,
        &other,
        &fb,
        false,
        WELD,
        sew::RimRepair::TransverseDrill,
    );
    let [(.., bottom), (.., top)] = caps(&out, stock)?;
    let t = &mut out.topology;
    if t.vertices.len() + n != one.topology.vertices.len() + other.topology.vertices.len()
        || t.faces.len() != fa.len() + fb.len()
    {
        return None;
    }
    for (h, edge) in &t.half_edges {
        let twin = edge.twin?;
        let opposite = &t.half_edges[twin];
        if opposite.twin != Some(h)
            || edge.edge.is_none()
            || edge.edge != opposite.edge
            || t.half_edge_dest(h) != opposite.origin
            || t.half_edge_dest(twin) != edge.origin
        {
            return None;
        }
    }
    // sew_split_faces copies surviving supports in first-use order,
    // independently for each half. Keep both stock charts so each
    // tessellation guide follows only its own drill.
    let indices: Vec<_> = t.faces.values().map(|f| f.surface_index).collect();
    let identify = |body: &BRepSolid, faces: &[FaceId], ids: &[usize]| {
        let find = |i| {
            ids.get(
                faces
                    .iter()
                    .position(|&f| body.topology.faces[f].surface_index == i)?,
            )
            .copied()
        };
        let [s, d] = body.topology.transverse_drill?;
        Some([find(s)?, find(d)?])
    };
    let left = identify(&one, &fa, &indices[..fa.len()])?;
    let right = identify(&other, &fb, &indices[fa.len()..])?;
    // Check the actual interface, not just the number of welds. Its
    // only edges must be a full turn joining the two stock charts.
    let mut turn = 0.;
    let center = stock.center + mid * z;
    for (id, e) in &t.edges {
        let (a, b) = t.edge_faces(id);
        let pair = [t.faces[a?].surface_index, t.faces[b?].surface_index];
        if !pair.contains(&left[0]) || !pair.contains(&right[0]) {
            continue;
        }
        let from = t.half_edges[e.half_edge].origin;
        let to = t.half_edge_dest(e.half_edge);
        let [p, q] = [from, to].map(|i| t.vertices[i].point - center);
        for (i, r) in [(from, p), (to, q)] {
            if r.dot(z).abs() > 1e-8 || (r.norm() - stock.radius).abs() > 1e-8 {
                return None;
            }
            t.trim_stations.insert(i, ([bottom, top], 0.5));
        }
        turn += z.dot(p.cross(q)).atan2(p.dot(q)).abs();
    }
    if t.trim_stations.len() != n || (turn - std::f64::consts::TAU).abs() > 1e-8 {
        return None;
    }
    t.transverse_drill = Some(left);
    t.second_drill = Some(right);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Transform;

    fn drill(z: f64, end: f64) -> BRepSolid {
        let mut tool = make_cylinder(1., 7. + end, 48);
        let pose = Transform::translation(0., 0.25, z)
            .then(&Transform::rotation_y(std::f64::consts::FRAC_PI_2))
            .then(&Transform::translation(0., 0., -7.));
        for p in tool.topology.vertices.values_mut() {
            p.point = pose.apply_point(&p.point);
        }
        for s in &mut tool.geometry.surfaces {
            *s = s.transform(&pose);
        }
        tool
    }

    #[test]
    fn only_join_verified_opposite_bands() {
        let stock = make_cylinder(5., 16., 48);
        let op = BooleanOp::Difference;
        let mode = ssi::SsiMode::Exact;
        let BooleanResult::BRep(one) =
            brep_boolean(&stock, &drill(7. - 0.001, 7.), op, 48, mode, &mut false).unwrap();
        for z in [3., 6.999, 8., 8.999, 9., 9.000001, 15., 15.2] {
            assert!(join(&one, &drill(z, 7.), op, 48, mode).is_none(), "{z}");
        }
        for end in [-0.7, 7.] {
            let two = join(&one, &drill(12., end), op, 48, mode).unwrap();
            let mut t = two.topology.clone();
            assert_eq!(t.drill_pairs().count(), 2);
            assert!(t.trim_stations.len() >= 48);
            assert!(join(&two, &drill(3., end), op, 48, mode).is_none());
            let vertex = *t.trim_stations.keys().next().unwrap();
            t.add_half_edge(vertex);
            assert!(t.trim_stations.is_empty());
            assert_eq!(t.drill_pairs().count(), 0);
        }
    }
}
