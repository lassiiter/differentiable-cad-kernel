//! Union a transverse polygonal prism with a doubly conical cup.
//! Buried edges terminate inside the wall. The only crossings allowed are
//! radial horizontal segments. Their traces on the wall are circles and
//! the prism caps cut axial hyperbolas. Keep all original support frames.
use crate::BooleanOp;
use std::collections::HashMap;
use vcad_kernel_geom::{ConeSurface, Plane};
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, Orientation, VertexId};

const EPS: f64 = 1e-8;
const CLEAR: f64 = 1e-5;

fn plane(s: &BRepSolid, id: FaceId) -> Option<&Plane> {
    let f = &s.topology.faces[id];
    if f.orientation != Orientation::Forward {
        return None;
    }
    s.geometry.surfaces[f.surface_index]
        .as_any()
        .downcast_ref::<Plane>()
}

struct Cup<'a> {
    base: &'a BRepSolid,
    face: FaceId,
    wall: &'a ConeSurface,
    inner: &'a ConeSurface,
    inner_rim: VertexId,
    floor: f64,
    rim: f64,
}

fn cup(stock: &BRepSolid) -> Option<Cup<'_>> {
    let t = &stock.topology;
    if t.faces.len() != 5
        || t.solids.len() != 1
        || t.shells.len() != 1
        || !t.trim_stations.is_empty()
    {
        return None;
    }
    let mut cones = Vec::new();
    let mut caps = Vec::new();
    for (id, f) in &t.faces {
        if let Some(c) = stock.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<ConeSurface>()
        {
            let vs = t.loop_vertices(f.outer_loop);
            let &[a, b, d, e] = vs.as_slice() else {
                return None;
            };
            if a != b || d != e || a == d || !f.inner_loops.is_empty() || c.half_angle.tan() <= 0. {
                return None;
            }
            cones.push((id, c, f.orientation, [a, d]));
        } else {
            let p = plane(stock, id)?;
            let vs = t.loop_vertices(f.outer_loop);
            let &[v] = vs.as_slice() else {
                return None;
            };
            if f.inner_loops.len() > 1 {
                return None;
            }
            caps.push((p, v, f.inner_loops.first().copied()));
        }
    }
    if cones.len() != 2 || caps.len() != 3 {
        return None;
    }
    if cones[0].2 == Orientation::Reversed {
        cones.reverse();
    }
    let (face, wall, Orientation::Forward, outer) = cones[0] else {
        return None;
    };
    let (_, inner, Orientation::Reversed, cavity) = cones[1] else {
        return None;
    };
    let z = *wall.axis.as_ref();
    let height = |p: Point3| (p - wall.apex).dot(z);
    let axial = |p: Point3| (p - wall.apex - z * height(p)).norm() < EPS;
    if (*inner.axis.as_ref() - z).norm() > 1e-12 || !axial(inner.apex) {
        return None;
    }
    caps.sort_by(|a, b| height(a.0.origin).total_cmp(&height(b.0.origin)));
    let [base, floor, rim] = [0, 1, 2].map(|i| height(caps[i].0.origin));
    if !(base > CLEAR && base + CLEAR < floor && floor + CLEAR < rim) {
        return None;
    }
    for (i, (p, v, hole)) in caps.iter().enumerate() {
        let sign = if i == 0 { -1. } else { 1. };
        if !axial(p.origin)
            || (*p.normal_dir.as_ref() - z * sign).norm() > 1e-12
            || hole.is_some() != (i == 2)
            || (height(t.vertices[*v].point) - height(p.origin)).abs() > EPS
        {
            return None;
        }
    }
    if !outer.contains(&caps[0].1) || !outer.contains(&caps[2].1) || !cavity.contains(&caps[1].1) {
        return None;
    }
    let check = |c: &ConeSurface, v: VertexId| {
        let d = t.vertices[v].point - c.apex;
        let h = d.dot(z);
        h > CLEAR && ((d - z * h).norm() - h * c.half_angle.tan()).abs() < EPS
    };
    if !outer.iter().all(|&v| check(wall, v)) || !cavity.iter().all(|&v| check(inner, v)) {
        return None;
    }
    let ring = t.loop_vertices(caps[2].2?);
    let top = cavity.into_iter().find(|&v| v != caps[1].1)?;
    if !ring.contains(&top)
        || ring
            .iter()
            .any(|&v| !check(inner, v) || (height(t.vertices[v].point) - rim).abs() > EPS)
    {
        return None;
    }
    for h in [floor, rim] {
        if h * wall.half_angle.tan() <= (h - height(inner.apex)) * inner.half_angle.tan() + CLEAR {
            return None;
        }
    }
    Some(Cup {
        base: stock,
        face,
        wall,
        inner,
        inner_rim: top,
        floor,
        rim,
    })
}

// A full revolution represents the annular cap's inner rim by a
// polygon of unpaired samples. Replace it with one circle and pair
// every cap to the adjacent cone so seam vertices get the same motion
// as other rim samples. Preserve support order for derivative seeds.
fn paired_stock(cup: &Cup<'_>) -> Option<(BRepSolid, FaceId)> {
    use vcad_kernel_topo::{ShellType, Topology};
    let old = &cup.base.topology;
    let mut t = Topology::new();
    let mut vertices = HashMap::new();
    let mut edges = HashMap::new();
    let mut faces = Vec::new();
    let mut wall = None;
    for (id, f) in &old.faces {
        let mut rings = vec![old.loop_vertices(f.outer_loop)];
        if !f.inner_loops.is_empty() {
            rings.push(vec![cup.inner_rim]);
        }
        let mut loops = Vec::new();
        for path in rings {
            let mut hes = Vec::new();
            for (&a, &b) in path.iter().zip(path.iter().cycle().skip(1)) {
                let v = *vertices
                    .entry(a)
                    .or_insert_with(|| t.add_vertex(old.vertices[a].point));
                let he = t.add_half_edge(v);
                if let Some(mate) = edges.remove(&(b, a)) {
                    t.add_edge(mate, he);
                } else if edges.insert((a, b), he).is_some() {
                    return None;
                }
                hes.push(he);
            }
            loops.push(t.add_loop(&hes));
        }
        let new = t.add_face(loops[0], f.surface_index, f.orientation);
        if id == cup.face {
            wall = Some(new);
        }
        if let Some(&hole) = loops.get(1) {
            t.add_inner_loop(new, hole);
        }
        faces.push(new);
    }
    if !edges.is_empty() {
        return None;
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    Some((
        BRepSolid {
            topology: t,
            geometry: cup.base.geometry.clone(),
            solid_id,
        },
        wall?,
    ))
}

pub(super) fn apply(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    segments: u32,
) -> Option<BRepSolid> {
    if !matches!(op, BooleanOp::Union) {
        return None;
    }
    let (stock, arm) = if a.topology.faces.len() == 5 {
        (a, b)
    } else {
        (b, a)
    };
    let t = &arm.topology;
    let n = t.faces.len().checked_sub(2)?;
    if n < 8
        || t.vertices.len() != 2 * n
        || t.edges.len() != 3 * n
        || t.solids.len() != 1
        || t.shells.len() != 1
        || t.faces.values().any(|f| !f.inner_loops.is_empty())
    {
        return None;
    }
    let cup = cup(stock)?;
    let ends: Vec<_> = t
        .faces
        .iter()
        .filter(|(_, f)| t.loop_len(f.outer_loop) == n)
        .map(|(id, _)| id)
        .collect();
    let &[a, b] = ends.as_slice() else {
        return None;
    };
    attach(&cup, arm, [a, b], segments).or_else(|| attach(&cup, arm, [b, a], segments))
}
fn attach(cup: &Cup<'_>, arm: &BRepSolid, caps: [FaceId; 2], segments: u32) -> Option<BRepSolid> {
    let t = &arm.topology;
    let z = *cup.wall.axis.as_ref();
    let origin = cup.wall.apex;
    let [front, back] = caps;
    let p = plane(arm, front)?;
    let q = plane(arm, back)?;
    let y = -*p.normal_dir.as_ref();
    let x = y.cross(z);
    if y.dot(z).abs() > 1e-12 || (*q.normal_dir.as_ref() - y).norm() > 1e-12 {
        return None;
    }
    let lo = (p.origin - origin).dot(y);
    let hi = (q.origin - origin).dot(y);
    if !(lo < -CLEAR && hi > CLEAR) {
        return None;
    }
    let far = lo.abs().max(hi);
    let r = |h: f64| h * cup.wall.half_angle.tan();
    let floor = (cup.inner.apex - origin).dot(z);
    let mut profile = Vec::new();
    let mut deep = Vec::new();
    let mut planes = Vec::new();
    let ring = t.faces[front].outer_loop;
    for he in t.loop_half_edges(ring) {
        let edge = &t.half_edges[he];
        let a = t.vertices[edge.origin].point;
        let d = a - origin;
        let u = d.dot(x);
        let h = d.dot(z);
        if (d.dot(y) - lo).abs() > EPS
            || h <= cup.floor + CLEAR
            || h >= cup.rim - CLEAR
            || u <= (h - floor) * cup.inner.half_angle.tan() + CLEAR
        {
            return None;
        }
        let inside = u.hypot(far) < r(h) - CLEAR;
        if !inside && u <= r(h) + CLEAR {
            return None;
        }
        let panel = t.loops[t.half_edges[edge.twin?].loop_id?].face?;
        let surface = plane(arm, panel)?;
        let mut hs: Vec<_> = t.loop_half_edges(t.faces[panel].outer_loop).collect();
        if hs.len() != 4 {
            return None;
        }
        let pos = hs.iter().position(|&e| Some(e) == edge.twin)?;
        hs.rotate_left(pos);
        if t.loops[t.half_edges[t.half_edges[hs[2]].twin?].loop_id?].face? != back {
            return None;
        }
        let [b, a1, c, e] = [0, 1, 2, 3].map(|i| t.vertices[t.half_edges[hs[i]].origin].point);
        let v = y * (hi - lo);
        let normal = y.cross(b - a);
        if (a1 - a).norm() > EPS
            || (a + v - c).norm() > EPS
            || (b + v - e).norm() > EPS
            || normal.norm() < CLEAR
            || (normal.normalize() - *surface.normal_dir.as_ref()).norm() > 1e-10
            || (surface.origin - a).dot(*surface.normal_dir.as_ref()).abs() > EPS
        {
            return None;
        }
        planes.push(surface);
        profile.push(Point2::new(u, h));
        deep.push(inside);
    }
    let n = profile.len();
    planes.extend([p, q]);
    // All-exterior panels are separated by x > r(z), an affine test.
    // The inside corners must come in isolated pairs. Convexity keeps
    // their entire end inside the outer wall and x above the cavity.
    let mut intervals = Vec::new();
    for i in 0..n {
        let j = (i + 1) % n;
        if deep[i] != deep[j] {
            if (profile[i].y - profile[j].y).abs() > EPS
                || planes[i].normal_dir.as_ref().cross(z).norm() > 1e-12
            {
                return None;
            }
        }
        if !deep[i] {
            continue;
        }
        if deep[j] == deep[(i + n - 1) % n] {
            return None;
        }
        if deep[j] {
            let start = profile[j].y;
            let end = profile[i].y;
            if end - start <= CLEAR {
                return None;
            }
            intervals.push((start, end));
        }
    }
    intervals.sort_by(|a, b| a.0.total_cmp(&b.0));
    if intervals.len() < 2 || intervals.windows(2).any(|w| w[0].1 + CLEAR >= w[1].0) {
        return None;
    }
    let (mut body, wall) = paired_stock(cup)?;
    let t = &mut body.topology;
    let g = &mut body.geometry;
    // Locate the full-circle seam opposite the attachment. Only these
    // two periodic vertices change. The inner cone remains untouched.
    let heights: Vec<_> = t
        .loop_vertices(t.faces[wall].outer_loop)
        .into_iter()
        .map(|v| (v, (t.vertices[v].point - origin).dot(z)))
        .collect();
    for (v, h) in heights {
        t.vertices[v].point = origin + z * h - x * r(h);
    }
    let world = |u: f64, v: f64, h: f64| origin + x * u + y * v + z * h;
    let on_wall = |v: f64, h: f64| world(((r(h) - v) * (r(h) + v)).sqrt(), v, h);
    let across = segments.clamp(64, 256) as usize;
    let along = across / 4;
    let mut ends = Vec::new();
    let mut links = Vec::new();
    let mut tracks = Vec::new();
    for i in 0..n {
        let p = profile[i];
        let pt = |y: f64| {
            if deep[i] {
                on_wall(y, p.y)
            } else {
                world(p.x, y, p.y)
            }
        };
        let pair = [lo, hi].map(|y| t.add_vertex(pt(y)));
        ends.push(pair);
        let mut edge = vec![pair[0]];
        if deep[i] {
            for j in 1..across {
                let s = j as f64 / across as f64;
                let v = t.add_vertex(pt(lo + (hi - lo) * s));
                edge.push(v);
                tracks.push((v, [n, n + 1], s));
            }
        }
        edge.push(pair[1]);
        links.push(edge);
    }
    let mut patches = Vec::new();
    let mut large = [Vec::new(), Vec::new()];
    for i in 0..n {
        let j = (i + 1) % n;
        let p = profile[i];
        let q = profile[j];
        for side in 0..2 {
            large[side].push(ends[i][side]);
        }
        if deep[i] && deep[j] {
            for (side, y) in [lo, hi].into_iter().enumerate() {
                for k in 1..along {
                    let s = k as f64 / along as f64;
                    let v = t.add_vertex(on_wall(y, p.y + (q.y - p.y) * s));
                    large[side].push(v);
                    tracks.push((v, [(i + n - 1) % n, j], s));
                }
            }
            continue;
        }
        let path = links[i]
            .iter()
            .chain(links[j].iter().rev())
            .copied()
            .collect();
        patches.push((i, path));
    }
    large[1].reverse();
    for (side, path) in large.into_iter().enumerate() {
        patches.push((n + side, path));
    }
    let mut edges = HashMap::new();
    let mut faces = HashMap::new();
    for (i, path) in patches {
        let mut hes = Vec::new();
        for (&a, &b) in path.iter().zip(path.iter().cycle().skip(1)) {
            let e = t.add_half_edge(a);
            if let Some(mate) = edges.remove(&(b, a)) {
                t.add_edge(e, mate);
            } else {
                if edges.insert((a, b), e).is_some() {
                    return None;
                }
            }
            hes.push(e);
        }
        let l = t.add_loop(&hes);
        let f = t.add_face(
            l,
            g.add_surface(Box::new(planes[i].clone())),
            Orientation::Forward,
        );
        t.shells.values_mut().next()?.faces.push(f);
        faces.insert(i, f);
    }
    let mut next: HashMap<VertexId, _> =
        edges.into_iter().map(|((a, b), he)| (b, (a, he))).collect();
    while let Some(&start) = next.keys().min() {
        let mut v = start;
        let mut path = Vec::new();
        loop {
            let (u, he) = next.remove(&v)?;
            path.push(t.add_half_edge(v));
            t.add_edge(*path.last()?, he);
            v = u;
            if v == start {
                break;
            }
        }
        let l = t.add_loop(&path);
        t.add_inner_loop(wall, l);
    }
    if t.faces[wall].inner_loops.len() != intervals.len() {
        return None;
    }
    for (v, [a, b], s) in tracks {
        t.trim_stations
            .insert(v, ([*faces.get(&a)?, *faces.get(&b)?], s));
    }
    Some(body)
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Vec3;
    use vcad_kernel_sketch::{extrude, revolve, SketchProfile, SketchSegment};
    use vcad_kernel_tessellate::{
        frozen::{capture_plan, evaluate_plan},
        TessellationParams,
    };

    fn polygon(p: &[(f64, f64)], y: f64) -> SketchProfile {
        let line = p
            .iter()
            .zip(p.iter().cycle().skip(1))
            .map(|(&(x, z), &(u, v))| SketchSegment::Line {
                start: Point2::new(x, z),
                end: Point2::new(u, v),
            })
            .collect();
        SketchProfile::new(Point3::new(0., y, 0.), Vec3::x(), Vec3::z(), line).unwrap()
    }

    fn vessel() -> BRepSolid {
        let section = polygon(
            &[
                (0., 0.),
                (20., 0.),
                (25., 50.),
                (22., 50.),
                (17., 3.),
                (0., 3.),
            ],
            0.,
        );
        revolve(&section, Point3::origin(), Vec3::z(), std::f64::consts::TAU).unwrap()
    }

    fn bracket(offset: f64, dy: f64, dz: f64) -> BRepSolid {
        let outline = polygon(
            &[
                (20. + offset, 10.),
                (38., 10. + dz),
                (38., 40.),
                (22.5 + offset, 40.),
                (22.5 + offset, 36.),
                (34., 36.),
                (34., 14.),
                (20. + offset, 14.),
            ],
            2. + dy,
        );
        extrude(&outline, -Vec3::y() * 4.).unwrap()
    }

    #[test]
    fn two_rectangular_stems_sew_to_one_stock() {
        let c = vessel();
        let t = bracket(0., 0.25, 0.);
        for (a, b) in [(&c, &t), (&t, &c)] {
            let r = apply(a, b, BooleanOp::Union, 64).unwrap();
            let f = r
                .topology
                .faces
                .values()
                .find(|f| f.inner_loops.len() == 2)
                .unwrap();
            assert!(r.geometry.surfaces[f.surface_index]
                .as_any()
                .is::<ConeSurface>());
            assert_eq!(r.topology.trim_stations.len(), 312);
            for count in [64, 383, 512] {
                let params = TessellationParams::from_segments(count);
                let plan = capture_plan(&r, &params).unwrap();
                let m = evaluate_plan(&r, &plan).unwrap();
                assert_eq!(m.open_edge_count(), 0);
                // The handle adds one tunnel to a genus-zero vessel.
                assert_eq!(m.triangles.len(), 2 * m.positions.len());
                assert!(m.volume() > 0.);
            }
        }
    }

    #[test]
    fn sliding_inside_one_pair_of_cap_intervals_preserves_wall_diagonals() {
        use vcad_kernel_tessellate::tessellate_brep_by_face;

        let c = vessel();
        let params = TessellationParams::from_segments(320);
        let wall = |dy| {
            let b = bracket(0., dy, 0.);
            let r = apply(&c, &b, BooleanOp::Union, 64).unwrap();
            let (_, _, mesh) = tessellate_brep_by_face(&r, &params)
                .into_iter()
                .find(|(id, _, _)| r.topology.faces[*id].inner_loops.len() == 2)
                .unwrap();
            assert!(!mesh.indices.is_empty());
            mesh.indices
        };
        // The upper cut lies at radius 24. Straddle its old quarter-grid
        // rounding boundaries without crossing either outer cap interval.
        let step = std::f64::consts::TAU / (4. * 320.);
        for i in 13..=18 {
            let dy = 2. - 24. * ((i as f64 + 0.5) * step).sin();
            assert!(wall(dy - 1e-5) == wall(dy + 1e-5), "dy={dy}");
        }
    }

    #[test]
    fn refuse_cavity_breach_and_unsupported_contacts() {
        let c = vessel();
        for b in [
            bracket(-3., 0., 0.),
            bracket(0., 2.5, 0.),
            bracket(0., 0., 0.25),
            bracket(1., 0., 0.),
        ] {
            assert!(apply(&c, &b, BooleanOp::Union, 64).is_none());
        }
        for op in [BooleanOp::Difference, BooleanOp::Intersection] {
            assert!(apply(&c, &bracket(0., 0., 0.), op, 64).is_none());
        }
    }
}
