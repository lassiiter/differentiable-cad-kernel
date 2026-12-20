//! Recover full parallel cavity walls after sewing. A blind cut contributes
//! a disk and a counterbore contributes an annulus. Neither has two stock
//! rims, so these walls must never be advertised as independent through holes.
use super::{plain_box, same_frame, same_ring};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use vcad_kernel_geom::{Circle3d, CylinderSurface, Plane};
use vcad_kernel_math::Vec3;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{LoopId, Orientation};

const EPS: f64 = 1e-8;

fn rail(b: &BRepSolid, ring: LoopId, plane: &Plane, z: Vec3, high: bool) -> Option<usize> {
    let t = &b.topology;
    let twin_loop = |h| t.half_edges[t.half_edges[h].twin?].loop_id;
    let other = twin_loop(t.loops[ring].half_edge)?;
    let face = &t.faces[t.loops[other].face?];
    if face.orientation != Orientation::Reversed || face.outer_loop != other {
        return None;
    }
    let c = b.geometry.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let mut angle = 0.;
    for h in t.loop_half_edges(ring) {
        if twin_loop(h)? != other {
            return None;
        }
        let p = t.vertices[t.half_edges[h].origin].point;
        let q = t.vertices[t.half_edge_dest(h)].point;
        let u = z.cross(p - c.center);
        let v = z.cross(q - c.center);
        if (p - plane.origin).dot(z).abs() > EPS || (u.norm() - c.radius).abs() > EPS {
            return None;
        }
        // Each coedge represents the minor arc. A backtrack or a partial
        // circle with its missing side closed by a generator cannot qualify.
        let a = u.cross(v).dot(z).atan2(u.dot(v));
        if a.abs() >= TAU / 2. || a == 0. || angle * a < 0. {
            return None;
        }
        angle += a;
    }
    ((angle - if high { -TAU } else { TAU }).abs() < EPS).then_some(face.surface_index)
}

pub(crate) fn certify(stock: &BRepSolid, result: &BRepSolid) -> Option<Vec<[usize; 3]>> {
    let a = &stock.topology;
    let t = &result.topology;
    let surface = |i: usize| result.geometry.surfaces[i].as_any();
    let plane = |i| surface(i).downcast_ref::<Plane>();
    let cylinder = |i| surface(i).downcast_ref::<CylinderSurface>();
    let forward = Orientation::Forward;
    if !t
        .faces
        .values()
        .any(|f| f.orientation != forward && plane(f.surface_index).is_some())
        || !(a.rounded_box
            || a.rounded_bore.is_some()
            || !a.plate_segments.is_empty()
            || plain_box(stock))
        || t.solids.len() != 1
        || t.shells.len() != 1
        || !t.solids[result.solid_id].void_shells.is_empty()
        || t.solid_faces(result.solid_id).count() != t.faces.len()
        || !crate::validate::paired_boundary(result)
    {
        return None;
    }
    let first = t.faces.values().find_map(|f| {
        (f.orientation != forward)
            .then(|| cylinder(f.surface_index))
            .flatten()
    })?;
    let z = *first.axis.as_ref();
    let mut planes = Vec::new();
    let mut caps = Vec::new();
    let mut sides = Vec::new();
    let mut used = BTreeSet::new();
    let mut indices = BTreeSet::new();
    let mut walls = Vec::new();
    for (id, face) in &t.faces {
        let i = face.surface_index;
        if !indices.insert(i) {
            return None;
        }
        if face.orientation == forward {
            // Every exterior support and its entire outer wire must survive.
            let boundary = t.loop_vertices(face.outer_loop);
            let (old, _) = a.faces.iter().find(|(_, f)| {
                f.orientation == forward
                    && same_frame(
                        stock.geometry.surfaces[f.surface_index].as_ref(),
                        result.geometry.surfaces[i].as_ref(),
                    )
                    && same_ring(a, &a.loop_vertices(f.outer_loop), t, &boundary)
            })?;
            if !used.insert(old) {
                return None;
            }
            if let Some(p) = plane(i) {
                if p.normal_dir.as_ref().cross(z).norm() < 1e-10 {
                    caps.push(id);
                    planes.push(face);
                    continue;
                }
                if p.normal_dir.as_ref().dot(z).abs() > 1e-10 {
                    return None;
                }
                sides.push(p);
            } else if cylinder(i)?.axis.as_ref().cross(z).norm() > 1e-10 {
                return None;
            }
            if !face.inner_loops.is_empty() {
                return None;
            }
        } else if let Some(p) = plane(i) {
            if p.normal_dir.as_ref().cross(z).norm() > 1e-10 || face.inner_loops.len() > 1 {
                return None;
            }
            planes.push(face);
        } else {
            let c = cylinder(i)?;
            if c.axis.as_ref().cross(z).norm() > 1e-10 || !face.inner_loops.is_empty() {
                return None;
            }
            walls.push(face);
        }
    }
    if caps.len() != 2
        || sides.len() != 4
        || !matches!(used.len(), 6 | 10)
        || used.len()
            != a.faces
                .values()
                .filter(|f| f.orientation == forward)
                .count()
    {
        return None;
    }
    let height = |p: &Plane| (p.origin - first.center).dot(z);
    let mut bounds = [
        height(plane(t.faces[caps[0]].surface_index)?),
        height(plane(t.faces[caps[1]].surface_index)?),
    ];
    bounds.sort_by(f64::total_cmp);
    let mut ends = BTreeMap::new();
    for face in planes {
        let i = face.surface_index;
        let p = plane(i)?;
        let floor = face.orientation != forward;
        if floor && (height(p) <= bounds[0] + EPS || height(p) >= bounds[1] - EPS) {
            return None;
        }
        let mut outer = None;
        for ring in floor
            .then_some(face.outer_loop)
            .into_iter()
            .chain(face.inner_loops.iter().copied())
        {
            let inner = ring != face.outer_loop;
            // On an annular floor the outer wall extends toward the
            // exposed side of the floor, the inner wall away from it.
            let high = (p.normal_dir.as_ref().dot(z) > 0.) == (!floor || !inner);
            let wall = rail(result, ring, p, z, high)?;
            let c = cylinder(wall)?;
            if !inner {
                outer = Some(c);
            } else if let Some(big) = outer {
                if (big.center - c.center).cross(z).norm() + c.radius >= big.radius - EPS {
                    return None;
                }
            }
            let slots = ends.entry(wall).or_insert([None; 2]);
            if slots[usize::from(high)]
                .replace((i, t.loop_len(ring)))
                .is_some()
            {
                return None;
            }
        }
    }
    let mut spans = Vec::new();
    let mut segments = Vec::new();
    for wall in walls {
        let i = wall.surface_index;
        let c = cylinder(i)?;
        let [lo, hi] = ends.remove(&i)?;
        let (low, n) = lo?;
        let (high, m) = hi?;
        let (l, h) = (height(plane(low)?), height(plane(high)?));
        if h - l <= EPS || t.loop_len(wall.outer_loop) != n + m + 2 {
            return None;
        }
        // The two uses left after the verified rings must be twins
        // on the same straight seam joining the two end stations.
        let seam = t.loop_half_edges(wall.outer_loop).find(|&edge| {
            t.half_edges[edge]
                .twin
                .is_some_and(|twin| t.half_edges[twin].loop_id == Some(wall.outer_loop))
        })?;
        let a = t.vertices[t.half_edges[seam].origin].point;
        let b = t.vertices[t.half_edge_dest(seam)].point;
        let delta = b - a;
        if delta.cross(z).norm() > EPS || (delta.dot(z).abs() - (h - l)).abs() > EPS {
            return None;
        }
        let circle = Circle3d::with_normal(c.center, c.radius, z);
        if sides
            .iter()
            .any(|p| (p.origin - c.center).dot(*p.normal_dir.as_ref()) <= c.radius + EPS)
            || (used.len() == 10 && !crate::split::disk_in_rounded_cap(result, caps[0], &circle))
        {
            return None;
        }
        for &(other, a, b) in &spans {
            let other = cylinder(other)?;
            if h > a
                && b > l
                && (other.center - c.center).cross(z).norm() <= other.radius + c.radius + EPS
            {
                return None;
            }
        }
        spans.push((i, l, h));
        segments.push([i, low, high]);
    }
    ends.is_empty().then_some(segments)
}
