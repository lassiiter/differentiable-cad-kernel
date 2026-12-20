//! Recover the material frames of an intact plain or rounded box after successive
//! transverse drills. Check new tools against certified prior cuts.

pub(crate) mod segments;

use std::collections::BTreeSet;
use vcad_kernel_geom::{
    ConeSurface, CylinderSurface, Plane, SphereSurface, Surface, SurfaceKind, TorusSurface,
};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{Orientation, Topology, VertexId};

fn same_frame(a: &dyn Surface, b: &dyn Surface) -> bool {
    // Original supports must have been copied, including their in-surface
    // coordinates. A different parameterization of the same sphere or
    // cylinder is not sufficient to transfer a material frame.
    let a = a.as_any();
    let b = b.as_any();
    if let (Some(p), Some(q)) = (a.downcast_ref::<Plane>(), b.downcast_ref::<Plane>()) {
        return p.origin == q.origin
            && p.x_dir == q.x_dir
            && p.y_dir == q.y_dir
            && p.normal_dir == q.normal_dir;
    }
    macro_rules! equal_round {
        ($kind:ty) => {
            if let (Some(p), Some(q)) = (a.downcast_ref::<$kind>(), b.downcast_ref::<$kind>()) {
                return p.center == q.center
                    && p.radius == q.radius
                    && p.axis == q.axis
                    && p.ref_dir == q.ref_dir;
            }
        };
    }
    equal_round!(CylinderSurface);
    equal_round!(SphereSurface);
    if let (Some(p), Some(q)) = (
        a.downcast_ref::<ConeSurface>(),
        b.downcast_ref::<ConeSurface>(),
    ) {
        return p.apex == q.apex
            && p.axis == q.axis
            && p.ref_dir == q.ref_dir
            && p.half_angle == q.half_angle;
    }
    if let (Some(p), Some(q)) = (
        a.downcast_ref::<TorusSurface>(),
        b.downcast_ref::<TorusSurface>(),
    ) {
        return p.center == q.center
            && p.axis == q.axis
            && p.ref_dir == q.ref_dir
            && p.major_radius == q.major_radius
            && p.minor_radius == q.minor_radius;
    }
    false
}

fn same_ring(a: &Topology, x: &[VertexId], b: &Topology, y: &[VertexId]) -> bool {
    // A loop may start at a different half-edge after sewing.
    x.len() == y.len()
        && (0..y.len()).any(|j| {
            x.iter().enumerate().all(|(i, &id)| {
                (a.vertices[id].point - b.vertices[y[(i + j) % y.len()]].point).norm() < 1e-9
            })
        })
}

/// A box with zero fillet radius has the same two planar caps. Verify
/// the entire block in a frame taken from its edges before transferring
/// the same independent rim and cap triangulation rules.
fn plain_box(s: &BRepSolid) -> bool {
    let t = &s.topology;
    if t.faces.len() != 6 || t.vertices.len() != 8 {
        return false;
    }
    let Some(face) = t.faces.values().next() else {
        return false;
    };
    let Some(p) = s.geometry.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<Plane>()
    else {
        return false;
    };
    let he = t.loops[face.outer_loop].half_edge;
    let origin = t.vertices[t.half_edges[he].origin].point;
    let edge = t.vertices[t.half_edge_dest(he)].point - origin;
    let z = *p.normal_dir.as_ref();
    let y = z.cross(edge);
    if y.norm() <= 1e-10 {
        return false;
    }
    let y = y.normalize();
    crate::roof::block_bounds(s, origin, [y.cross(z), y, z]).is_some()
}

/// A through-tool touching or crossing a complete inner cylinder can
/// no longer leave two independent cap rings. Do this test before the
/// generic splitter, which suppresses shallow crossings and can leave
/// unmatched edges at deeper intersections. Only consider verified holes
/// spanning both caps. In particular a convex fillet is not a hole.
pub(crate) fn meets_parallel_bore(stock: &BRepSolid, tool: &BRepSolid) -> bool {
    let t = &stock.topology;
    let Some(first) = t.rounded_bore.or_else(|| t.bore_finish.map(|f| f[1])) else {
        return false;
    };
    let Some((cutter, lo, hi, _)) = crate::cyl_cyl::detect_simple_cylinder(tool) else {
        return false;
    };
    let axis = *cutter.axis.as_ref();
    for index in std::iter::once(&first).chain(&t.additional_rounded_bores) {
        let Some(wall) = stock.geometry.surfaces[*index]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        else {
            continue;
        };
        if wall.axis.as_ref().cross(axis).norm() > 1e-10 {
            continue;
        }
        let d = (wall.center - cutter.center).cross(axis).norm();
        let eps = 1e-9 * wall.radius.max(cutter.radius).max(1.);
        // A through tool can touch just the expanded rim and miss
        // the cylindrical stem. Reject the whole interference interval,
        // retaining disjoint tools and cuts wholly inside the void.
        let reach = if let Some([_, _, band]) = t.bore_finishes().find(|f| f[1] == *index) {
            finished_radius(stock, *index, band).unwrap_or(wall.radius)
        } else {
            wall.radius
        };
        if d > reach + cutter.radius + eps
            || d + cutter.radius < wall.radius - eps
            || d + reach < cutter.radius - eps
            || (d == 0. && reach == wall.radius)
        {
            continue;
        }
        let Some(face) = t.faces.values().find(|f| f.surface_index == *index) else {
            continue;
        };
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for he in t.loop_half_edges(face.outer_loop) {
            let p = t.vertices[t.half_edges[he].origin].point;
            let h = (p - cutter.center).dot(axis);
            low = low.min(h);
            high = high.max(h);
        }
        if lo <= low + eps && hi >= high - eps {
            return true;
        }
    }
    false
}

/// Match the existing supports and require exactly one new inner cylinder.
/// All bores must remain independent, with one rail on each common cap.
pub(crate) fn rebind(source: &BRepSolid, result: &BRepSolid) -> Option<(usize, Vec<usize>)> {
    let a = &source.topology;
    let b = &result.topology;
    if !(a.rounded_box || a.rounded_bore.is_some() || plain_box(source))
        || b.faces.len() != a.faces.len() + 1
        || b.solids.len() != 1
        || !b.solids[result.solid_id].void_shells.is_empty()
        || b.faces.len() != result.geometry.surfaces.len()
    {
        return None;
    }
    let n = 1 + usize::from(a.rounded_bore.is_some()) + a.additional_rounded_bores.len();
    let mut seen = BTreeSet::new();
    let mut indices = BTreeSet::new();
    let mut caps = Vec::new();
    let mut tools = Vec::new();
    for f in b.faces.values() {
        let s = &result.geometry.surfaces[f.surface_index];
        if !indices.insert(f.surface_index) {
            return None;
        }
        if f.orientation == Orientation::Reversed && s.surface_type() == SurfaceKind::Cylinder {
            if !f.inner_loops.is_empty() {
                return None;
            }
            tools.push(f);
            continue;
        }
        let boundary = b.loop_vertices(f.outer_loop);
        let (old, _) = a.faces.iter().find(|(_, face)| {
            f.orientation == face.orientation
                && same_frame(
                    source.geometry.surfaces[face.surface_index].as_ref(),
                    s.as_ref(),
                )
                && same_ring(a, &a.loop_vertices(face.outer_loop), b, &boundary)
        })?;
        if !seen.insert(old) {
            return None;
        }
        if !f.inner_loops.is_empty() {
            if f.inner_loops.len() != n {
                return None;
            }
            caps.push((s.as_any().downcast_ref::<Plane>()?, &f.inner_loops));
        }
    }
    if tools.len() != n
        || seen.len() + n != b.faces.len()
        || caps.len() != 2
        || (*caps[0].0.normal_dir.as_ref() + *caps[1].0.normal_dir.as_ref()).norm() > 1e-10
    {
        return None;
    }

    let mut prior: Vec<&CylinderSurface> = Vec::new();
    for tool in &tools {
        let cylinder = result.geometry.surfaces[tool.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        let axis = *cylinder.axis.as_ref();
        // A topologically paired ring need not be disjoint in space.
        // Never grant independent material motion to intersecting tools.
        for other in &prior {
            let separation = (other.center - cylinder.center).cross(axis).norm();
            if separation <= other.radius + cylinder.radius {
                return None;
            }
        }
        prior.push(cylinder);
        let mut count = 0;
        for &(plane, rings) in &caps {
            if axis.cross(*plane.normal_dir.as_ref()).norm() > 1e-10 {
                return None;
            }
            let mut matches = rings.iter().copied().filter(|&ring| {
                b.loop_half_edges(ring)
                    .next()
                    .and_then(|edge| b.half_edges[edge].twin)
                    .and_then(|twin| b.half_edges[twin].loop_id)
                    == Some(tool.outer_loop)
            });
            let ring = matches.next()?;
            if matches.next().is_some() || b.loop_len(ring) < 3 {
                return None;
            }
            for edge in b.loop_half_edges(ring) {
                let e = &b.half_edges[edge];
                let p = b.vertices[e.origin].point;
                if b.half_edges[e.twin?].loop_id != Some(tool.outer_loop)
                    || (p - plane.origin).dot(axis).abs() > 1e-8
                    || ((p - cylinder.center).cross(axis).norm() - cylinder.radius).abs() > 1e-8
                {
                    return None;
                }
                count += 1;
            }
        }
        // Two circular rails and the seam traversed in both directions.
        if b.loop_len(tool.outer_loop) != count + 2 {
            return None;
        }
    }

    // Keep tool identity across sewing even if surface indices change.
    let mut order = Vec::with_capacity(n);
    for old in a.rounded_bore.iter().chain(&a.additional_rounded_bores) {
        let i = tools.iter().position(|tool| {
            same_frame(
                source.geometry.surfaces[*old].as_ref(),
                result.geometry.surfaces[tool.surface_index].as_ref(),
            )
        })?;
        order.push(tools.swap_remove(i).surface_index);
    }
    order.push(tools.pop()?.surface_index);
    Some((order.remove(0), order))
}

/// A sampled cylinder intersection can miss a short arc across the
/// tangent generator of a fillet. Check continuous contact with the
/// generator before the loop is sampled for trimming. The current
/// splitter cannot certify that arc on both incident surfaces.
pub(crate) fn reaches_generator(
    stock: &BRepSolid,
    strip: vcad_kernel_topo::FaceId,
    tool: &BRepSolid,
    wall: vcad_kernel_topo::FaceId,
) -> bool {
    let t = &stock.topology;
    let face = &t.faces[strip];
    if !t.follows_rounded_stock(face.surface_index) {
        return false;
    }
    let Some(blend) = stock.geometry.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()
    else {
        return false;
    };
    let Some((cylinder, lo, hi, id)) = crate::cyl_cyl::detect_simple_cylinder(tool) else {
        return false;
    };
    if wall != id {
        return false;
    }
    let axis = *cylinder.axis.as_ref();
    for h in t.loop_half_edges(face.outer_loop) {
        let p = t.vertices[t.half_edges[h].origin].point;
        let q = t.vertices[t.half_edge_dest(h)].point;
        let d = q - p;
        // The other two edges are quarter circles, not generator lines.
        if d.cross(*blend.axis.as_ref()).norm() > 1e-9 * d.norm() {
            continue;
        }
        let start = p - cylinder.center;
        let scale = 1. + start.norm() + d.norm() + cylinder.radius;
        let eps = 1e-9 * scale;
        let z = start.dot(axis);
        let dz = d.dot(axis);
        // Clip to the finite tool. A blind cut need not reach the
        // opposite cap even if the infinite supports intersect.
        let (a, b) = if dz.abs() <= eps {
            if z.max(z + dz) < lo - eps || z.min(z + dz) > hi + eps {
                continue;
            }
            (0., 1.)
        } else {
            let s = (lo - eps - z) / dz;
            let e = (hi + eps - z) / dz;
            (s.min(e).max(0.), s.max(e).min(1.))
        };
        if a > b {
            continue;
        }
        // Squared distance to the axis is convex on [a, b]. Its maximum
        // is at an endpoint and its minimum is a clamped projection.
        let u = start.cross(axis);
        let v = d.cross(axis);
        let radius = |s: f64| (u + v * s).norm();
        let closest = if v.norm() <= eps {
            a
        } else {
            (-u.dot(v) / v.norm_squared()).clamp(a, b)
        };
        if radius(closest) <= cylinder.radius + eps
            && radius(a).max(radius(b)) >= cylinder.radius - eps
        {
            return true;
        }
    }
    false
}

fn finished_radius(stock: &BRepSolid, wall: usize, band: usize) -> Option<f64> {
    let t = &stock.topology;
    let cyl = stock.geometry.surfaces[wall]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let face = t.faces.values().find(|f| f.surface_index == band)?;
    t.loop_half_edges(face.outer_loop)
        .map(|h| {
            let v = t.vertices[t.half_edges[h].origin].point - cyl.center;
            v.cross(*cyl.axis.as_ref()).norm()
        })
        .max_by(f64::total_cmp)
}

/// A separated drill must preserve every existing rail, the two seams
/// and all analytic supports of the previous finish. Prove that the only
/// change is a new cylindrical opening with one complete ring on each cap.
pub(crate) fn rebind_finish(source: &BRepSolid, result: &BRepSolid) -> Option<([usize; 3], usize)> {
    let a = &source.topology;
    let b = &result.topology;
    let finish = a.bore_finish?;
    if !a.additional_rounded_bores.is_empty()
        || b.faces.len() != a.faces.len() + 1
        || b.solids.len() != 1
        || !b.solids[result.solid_id].void_shells.is_empty()
        || b.faces.len() != result.geometry.surfaces.len()
        || b.half_edges.len() != b.edges.len() * 2
    {
        return None;
    }
    let mut used = BTreeSet::new();
    let mut remap = [usize::MAX; 3];
    let mut fresh = Vec::new();
    for old in a.faces.values() {
        let s = &source.geometry.surfaces[old.surface_index];
        let face = b.faces.values().find(|new| {
            new.orientation == old.orientation
                && same_frame(
                    s.as_ref(),
                    result.geometry.surfaces[new.surface_index].as_ref(),
                )
                && same_ring(
                    a,
                    &a.loop_vertices(old.outer_loop),
                    b,
                    &b.loop_vertices(new.outer_loop),
                )
        })?;
        if !used.insert(face.surface_index) {
            return None;
        }
        if let Some(i) = finish.iter().position(|&index| index == old.surface_index) {
            remap[i] = face.surface_index;
        }
        match (old.inner_loops.as_slice(), face.inner_loops.as_slice()) {
            ([], []) => {}
            ([prior], [left, right]) => {
                let same = |id| same_ring(a, &a.loop_vertices(*prior), b, &b.loop_vertices(id));
                let new = match (same(*left), same(*right)) {
                    (true, false) => *right,
                    (false, true) => *left,
                    _ => return None,
                };
                fresh.push((s.as_any().downcast_ref::<Plane>()?, new));
            }
            _ => return None,
        }
    }
    if remap.contains(&usize::MAX) || fresh.len() != 2 {
        return None;
    }
    let tool = b
        .faces
        .values()
        .find(|f| !used.contains(&f.surface_index))?;
    if tool.orientation != Orientation::Reversed || !tool.inner_loops.is_empty() {
        return None;
    }
    let cyl = result.geometry.surfaces[tool.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let prior = source.geometry.surfaces[finish[1]]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let axis = *cyl.axis.as_ref();
    if (prior.center - cyl.center).cross(axis).norm()
        <= cyl.radius + finished_radius(source, finish[1], finish[2])?
    {
        return None;
    }
    let mut count = 0;
    for (plane, ring) in fresh {
        if axis.cross(*plane.normal_dir.as_ref()).norm() > 1e-10 || b.loop_len(ring) < 3 {
            return None;
        }
        for id in b.loop_half_edges(ring) {
            let h = &b.half_edges[id];
            let p = b.vertices[h.origin].point;
            if b.half_edges[h.twin?].loop_id != Some(tool.outer_loop)
                || (p - plane.origin).dot(axis).abs() > 1e-8
                || ((p - cyl.center).cross(axis).norm() - cyl.radius).abs() > 1e-8
            {
                return None;
            }
            count += 1;
        }
    }
    (b.loop_len(tool.outer_loop) == count + 2).then_some((remap, tool.surface_index))
}

/// A trimmed chamfer or quarter-round lies inside a cylinder bounded by
/// its two rail heights and the larger rail radius. The untrimmed cone or
/// torus can intersect the drill well beyond this region. Bound the
/// distance to the cutter axis over the full axial span, including tilt.
pub(crate) fn finish_misses_cylinder(
    stock: &BRepSolid,
    patch: vcad_kernel_topo::FaceId,
    tool: &BRepSolid,
    side: vcad_kernel_topo::FaceId,
) -> bool {
    let t = &stock.topology;
    let face = &t.faces[patch];
    let Some([_, wall, _]) = t.bore_finishes().find(|f| f[2] == face.surface_index) else {
        return false;
    };
    let Some(bore) = stock.geometry.surfaces[wall]
        .as_any()
        .downcast_ref::<CylinderSurface>()
    else {
        return false;
    };
    let index = tool.topology.faces[side].surface_index;
    let Some(cyl) = tool.geometry.surfaces[index]
        .as_any()
        .downcast_ref::<CylinderSurface>()
    else {
        return false;
    };
    let axis = *cyl.axis.as_ref();
    let delta = bore.center - cyl.center;
    let n = *bore.axis.as_ref();
    let tilt = n.cross(axis).norm();
    let mut radius = 0.0_f64;
    let mut height = 0.0_f64;
    for id in t.loop_half_edges(face.outer_loop) {
        let v = t.vertices[t.half_edges[id].origin].point - bore.center;
        radius = radius.max(v.cross(n).norm());
        height = height.max(v.dot(n).abs());
    }
    let scale = bore.center.coords().norm() + cyl.center.coords().norm() + height + radius;
    let margin = 1e-8 + 64. * f64::EPSILON * scale;
    delta.cross(axis).norm() > radius + cyl.radius + height * tilt + margin
}
