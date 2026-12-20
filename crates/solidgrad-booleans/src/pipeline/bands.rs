//! Join transverse cuts separated by planes normal to the stock axis. Splitting
//! each wall independently lets the openings share longitudes without
//! cutting across the first drill's artificial patch boundaries.

use super::{brep_boolean, sew, ssi, BRepSolid, BooleanOp, BooleanResult, FaceId};
use solidgrad_geom::{Circle3d, CylinderSurface, DrillFrame, Line3d, Plane};
use solidgrad_math::{Dir3, Point3};
use solidgrad_primitives::make_cylinder;

// Require two orders of magnitude more room on each side of the
// divider than the vertex weld distance.
const WELD: f64 = 1e-7;

fn cylinder(body: &BRepSolid, i: usize) -> Option<&CylinderSurface> {
    body.geometry.surfaces.get(i)?.as_any().downcast_ref()
}

// Identify the two stock caps by their normals, ignoring a blind floor.
pub(super) fn caps(body: &BRepSolid, stock: &CylinderSurface) -> Option<[(f64, FaceId); 2]> {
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

// Choose the coarsest fixed fraction in the open clearance interval.
// Unlike the mean tool height it has no derivative w.r.t. either tool.
fn divider(lo: f64, hi: f64, lower: f64, upper: f64) -> Option<f64> {
    let (a, b) = (lower + 100. * WELD, upper - 100. * WELD);
    if !(lo < hi && a < b && a > lo && b < hi) {
        return None;
    }
    let (mut l, mut r) = (0., 1.);
    for _ in 0..52 {
        let f = (l + r) * 0.5;
        let h = lo + (hi - lo) * f;
        if h <= a {
            l = f;
        } else if h >= b {
            r = f;
        } else {
            return Some(f);
        }
    }
    None
}

// Cut the existing internal join into two boundary loops. Only the
// copy used as input to sew_split_faces is opened. Each side keeps
// its original chart and receives one end of the incoming drill.
fn open_interface(
    body: &mut BRepSolid,
    lower: usize,
    upper: usize,
    stock: &CylinderSurface,
    heights: [f64; 2],
    n: usize,
) -> Option<()> {
    use std::collections::BTreeMap;
    let t = &mut body.topology;
    let z = *stock.axis.as_ref();
    let mut copies = BTreeMap::new();
    let mut unlink = Vec::new();
    for (id, edge) in &t.edges {
        let (a, b) = t.edge_faces(id);
        let pair = [t.faces[a?].surface_index, t.faces[b?].surface_index];
        if !pair.contains(&lower) || !pair.contains(&upper) {
            continue;
        }
        let h = edge.half_edge;
        unlink.push((h, t.half_edges[h].twin?));
        for v in [t.half_edges[h].origin, t.half_edge_dest(h)] {
            t.trim_stations.get(&v)?;
            copies.insert(v, v);
        }
    }
    if unlink.len() != n || copies.len() != n {
        return None;
    }
    for (&v, copy) in &mut copies {
        let p = t.vertices[v].point;
        let base = p - z * (p - stock.center).dot(z);
        t.vertices[v].point = base + z * heights[0];
        *copy = t.add_vertex(base + z * heights[1]);
    }
    for (a, b) in unlink {
        for h in [a, b] {
            t.half_edges[h].twin = None;
            t.half_edges[h].edge = None;
        }
    }
    for edge in t.half_edges.values_mut() {
        if let Some(&v) = copies.get(&edge.origin) {
            let index = t.faces[t.loops[edge.loop_id?].face?].surface_index;
            if index == upper {
                edge.origin = v;
            } else if index != lower {
                return None;
            }
        }
    }
    Some(())
}

/// Reuse cap supports while placing the primitive seam on the given meridian.
pub(super) fn blank(
    a: &BRepSolid,
    stock: &CylinderSurface,
    ends: [(f64, FaceId); 2],
    segments: u32,
) -> Option<BRepSolid> {
    let [(lo, _), (hi, _)] = ends;
    let z = *stock.axis.as_ref();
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
    Some(blank)
}

pub(super) fn join(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    segments: u32,
    mode: ssi::SsiMode,
) -> Option<BRepSolid> {
    let [wall, _] = a.topology.transverse_drill?;
    if op != BooleanOp::Difference || a.topology.shallow_drill || a.topology.crossing_drills().is_some() {
        return None;
    }
    let stock = cylinder(a, wall)?;
    let z = *stock.axis.as_ref();
    let height = |p: Point3| (p - stock.center).dot(z);
    let ends = caps(a, stock)?;
    let [(lo, _), (hi, _)] = ends;
    let pairs: Vec<_> = a.topology.drill_pairs().collect();
    let count = pairs.len();
    // At any point inside the stock, the component along the
    // projected tool axis is at most R. Project onto the tool's
    // meridian to bound the full overlap, including a blind floor.
    let range = |tool: &CylinderSurface| {
        let frame = DrillFrame::new(stock, tool)?;
        let axis = *tool.axis.as_ref();
        let h = height(frame.origin);
        let span = (tool.radius + stock.radius * axis.dot(z).abs()) / axis.cross(z).norm();
        Some((h - span, h + span))
    };
    let (next, ..) = crate::cyl_cyl::detect_simple_cylinder(b)?;
    let mut spans: Vec<_> = pairs
        .iter()
        .map(|&[_, tool]| range(cylinder(a, tool)?))
        .collect::<Option<_>>()?;
    spans.push(range(&next)?);
    // Keep surface provenance in operation order. Only the clearance
    // calculation and the choice of neighbors use axial order.
    let mut order: Vec<_> = (0..=count).collect();
    order.sort_by(|&i, &j| spans[i].0.total_cmp(&spans[j].0));
    let pos = order.iter().position(|&i| i == count)?;
    let fractions: Vec<_> = order
        .windows(2)
        .map(|ij| divider(lo, hi, spans[ij[0]].1, spans[ij[1]].0))
        .collect::<Option<_>>()?;

    // Reuse the intact analytic supports. The ordinary single-drill
    // pipeline verifies the new opening and its end planes. This
    // cannot recurse again since the primitive has no drill metadata.
    let blank = blank(a, stock, ends, segments)?;
    let BooleanResult::BRep(mut other) =
        brep_boolean(&blank, b, op, segments, mode, &mut false, None, None).ok()?;
    other.topology.transverse_drill?;
    if other.topology.shallow_drill {
        return None;
    }
    let mut one = a.clone();
    let mut fa: Vec<_> = a.topology.faces.keys().collect();
    let mut fb: Vec<_> = other.topology.faces.keys().collect();
    let n = a
        .topology
        .loop_vertices(a.topology.faces[ends[0].1].outer_loop)
        .len();
    let move_ring = |body: &mut BRepSolid, faces: &mut Vec<FaceId>, end: usize, h: f64| {
        let (_, drop) = caps(body, stock)?[end];
        let t = &mut body.topology;
        let ring = t.loop_vertices(t.faces[drop].outer_loop);
        if ring.len() != n {
            return None;
        }
        for &id in &ring {
            let pt = &mut t.vertices[id].point;
            *pt += z * (h - height(*pt));
        }
        faces.retain(|&f| f != drop);
        Some(())
    };
    let station = |i: usize| lo + (hi - lo) * fractions[i];
    if pos == 0 {
        move_ring(&mut one, &mut fa, 0, station(0))?;
    } else if pos == count {
        move_ring(&mut one, &mut fa, 1, station(pos - 1))?;
    } else {
        open_interface(
            &mut one,
            pairs[order[pos - 1]][0],
            pairs[order[pos + 1]][0],
            stock,
            [station(pos - 1), station(pos)],
            n,
        )?;
    }
    if pos > 0 {
        move_ring(&mut other, &mut fb, 0, station(pos - 1))?;
    }
    if pos < count {
        // Use the original end indices even if the lower cap just moved.
        move_ring(&mut other, &mut fb, 1, station(pos))?;
    }
    let mut out = sew::sew_split_faces(
        &one,
        &fa,
        &other,
        &fb,
        false,
        WELD,
        sew::RimRepair::TransverseDrill,
        None,
    );
    let [(.., bottom), (.., top)] = caps(&out, stock)?;
    let t = &mut out.topology;
    if t.vertices.len() + (other.topology.faces.len() - fb.len()) * n
        != one.topology.vertices.len() + other.topology.vertices.len()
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
    // independently for each operand. Keep all stock charts so each
    // tessellation guide follows only its own drill.
    let indices: Vec<_> = t.faces.values().map(|f| f.surface_index).collect();
    let identify = |body: &BRepSolid, faces: &[FaceId], ids: &[usize], [s, d]: [usize; 2]| {
        let find = |i| {
            ids.get(
                faces
                    .iter()
                    .position(|&f| body.topology.faces[f].surface_index == i)?,
            )
            .copied()
        };
        Some([find(s)?, find(d)?])
    };
    let mut mapped: Vec<_> = pairs
        .iter()
        .map(|&pair| identify(&one, &fa, &indices[..fa.len()], pair))
        .collect::<Option<_>>()?;
    mapped.push(identify(
        &other,
        &fb,
        &indices[fa.len()..],
        other.topology.transverse_drill?,
    )?);
    // Verify every internal join, including the older ones. A cross
    // chart twin must connect immediate neighbors at their divider.
    let ranks: std::collections::BTreeMap<_, _> = order
        .iter()
        .enumerate()
        .map(|(k, &i)| (mapped[i][0], k))
        .collect();
    if ranks.len() != mapped.len() {
        return None;
    }
    let mut turns = vec![0.; count];
    let mut sizes = vec![0; count];
    for (id, e) in &t.edges {
        let (a, b) = t.edge_faces(id);
        let (Some(&i), Some(&j)) = (
            ranks.get(&t.faces[a?].surface_index),
            ranks.get(&t.faces[b?].surface_index),
        ) else {
            continue;
        };
        if i == j {
            continue;
        }
        if i.abs_diff(j) != 1 {
            return None;
        }
        let k = i.min(j);
        let center = stock.center + station(k) * z;
        sizes[k] += 1;
        let from = t.half_edges[e.half_edge].origin;
        let to = t.half_edge_dest(e.half_edge);
        let [p, q] = [from, to].map(|i| t.vertices[i].point - center);
        for (i, r) in [(from, p), (to, q)] {
            if r.dot(z).abs() > 1e-8 || (r.norm() - stock.radius).abs() > 1e-8 {
                return None;
            }
            t.trim_stations.insert(i, ([bottom, top], fractions[k]));
        }
        turns[k] += z.dot(p.cross(q)).atan2(p.dot(q)).abs();
    }
    if t.trim_stations.len() != n * count
        || sizes.iter().any(|&m| m != n)
        || turns
            .iter()
            .any(|turn| (turn - std::f64::consts::TAU).abs() > 1e-8)
    {
        return None;
    }
    t.transverse_drill = Some(mapped[0]);
    t.second_drill = Some(mapped[1]);
    t.additional_drills = mapped.split_off(2);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidgrad_math::Transform;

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
    fn join_only_clear_verified_bands() {
        let stock = make_cylinder(5., 16., 48);
        let op = BooleanOp::Difference;
        let mode = ssi::SsiMode::Exact;
        let BooleanResult::BRep(one) =
            brep_boolean(&stock, &drill(7. - 0.001, 7.), op, 48, mode, &mut false, None, None).unwrap();
        for z in [6.999, 8., 8.999, 8.999019, 15., 15.2] {
            assert!(join(&one, &drill(z, 7.), op, 48, mode).is_none(), "{z}");
        }
        // Previously excluded by the stock midpoint test. The two
        // narrow gaps admit a station slightly below the midpoint.
        for z in [3., 9., 9.000001] {
            let two = join(&one, &drill(z, 7.), op, 48, mode).unwrap();
            assert!(two.topology.trim_stations.values().all(|&(_, f)| f < 0.5));
        }
        for end in [-0.7, 7.] {
            let two = join(&one, &drill(12., end), op, 48, mode).unwrap();
            let t = &two.topology;
            assert_eq!(t.drill_pairs().count(), 2);
            assert!(t.trim_stations.len() >= 48);
            let three = join(&two, &drill(3., end), op, 48, mode).unwrap();
            let four = join(&three, &drill(9.5, end), op, 48, mode).unwrap();
            assert!(join(&four, &drill(10., end), op, 48, mode).is_none());
            let mut t = four.topology;
            assert_eq!(t.drill_pairs().count(), 4);
            assert_eq!(t.trim_stations.len(), 3 * two.topology.trim_stations.len());
            let vertex = *t.trim_stations.keys().next().unwrap();
            t.add_half_edge(vertex);
            assert!(t.trim_stations.is_empty());
            assert_eq!(t.drill_pairs().count(), 0);
        }
    }
}
