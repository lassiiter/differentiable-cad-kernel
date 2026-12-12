//! Constant-radius blends of straight extrusions with straight and circular walls.
//! At a reentrant junction the middle section gains a clockwise tangent
//! arc. Offsetting that section inward by the blend radius defines both
//! cap loops. Revolving each quarter-circle between the two sections
//! then gives matching torus patches, including across the junctions.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{PI, TAU};
use vcad_kernel_geom::{CylinderSurface, GeometryStore, Plane, SphereSurface, TorusSurface};
use vcad_kernel_math::{Dir3, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{Face, FaceId, HalfEdgeId, Orientation, ShellType, Topology, VertexId};

const EPS: f64 = 1e-6;

mod planar;

pub(super) use planar::build as planar_openings;

#[derive(Clone, Copy)]
struct Arc {
    center: Point3,
    radius: f64,
    radial: Vec3,
    sweep: f64,
}

#[derive(Clone, Copy)]
enum Piece {
    Line { start: Point3, normal: Vec3 },
    Curve(Arc),
}

impl Piece {
    fn start(&self) -> Point3 {
        match *self {
            Self::Line { start, .. } => start,
            Self::Curve(a) => a.center + a.radial * a.radius,
        }
    }

    fn normal(&self, p: Point3) -> Vec3 {
        match *self {
            Self::Line { normal, .. } => normal,
            Self::Curve(a) => (p - a.center).normalize(),
        }
    }
}

fn turn(a: Vec3, b: Vec3, axis: Vec3) -> f64 {
    a.cross(b).dot(axis).atan2(a.dot(b))
}

/// Verify an entire circular boundary on both caps. Each inner wall must
/// be a reversed axial cylinder with two rim chains and two axial sides.
/// In particular a blind pocket or a faceted cut is not a through bore.
fn through_bores(
    b: &BRepSolid,
    top: &Face,
    bottom: &Face,
    origin: Point3,
    axis: Vec3,
    h: f64,
    seen: &mut HashSet<FaceId>,
) -> Option<Vec<Arc>> {
    if top.inner_loops.len() != bottom.inner_loops.len() {
        return None;
    }
    let t = &b.topology;
    let mut holes = Vec::new();
    let mut unmatched: HashSet<_> = bottom.inner_loops.iter().copied().collect();
    for &upper in &top.inner_loops {
        let mut lower = None;
        let mut circle: Option<Arc> = None;
        let mut walls = HashSet::new();
        let mut angle = 0.;
        for he in t.loop_half_edges(upper) {
            let e = &t.half_edges[he];
            let wall = t.loops[t.half_edges[e.twin?].loop_id?].face?;
            let f = &t.faces[wall];
            let cyl = b.geometry.surfaces[f.surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            let center = cyl.center + axis * (origin - cyl.center).dot(axis);
            if f.orientation != Orientation::Reversed
                || cyl.radius <= EPS
                || (*cyl.axis.as_ref() - axis).norm() > 1e-10
            {
                return None;
            }
            let a = t.vertices[e.origin].point - center;
            let z = t.vertices[t.half_edge_dest(he)].point - center;
            let delta = turn(a, z, axis);
            if delta >= 0. || delta <= -PI {
                return None;
            }
            angle += delta;
            let arc = circle.get_or_insert_with(|| Arc {
                center: center - axis * h,
                radius: cyl.radius,
                radial: a.normalize(),
                sweep: -TAU,
            });
            if (arc.center + axis * h - center).norm() > 1e-8
                || (arc.radius - cyl.radius).abs() > 1e-8
            {
                return None;
            }
            if !walls.insert(wall) {
                continue;
            }
            if !seen.insert(wall) {
                return None;
            }
            let mut counts = [0usize; 3];
            for edge in t.loop_half_edges(f.outer_loop) {
                let e = &t.half_edges[edge];
                let other = t.half_edges[e.twin?].loop_id?;
                let p = t.vertices[e.origin].point - center;
                let q = t.vertices[t.half_edge_dest(edge)].point - center;
                let height = p.dot(axis);
                if ((p - axis * height).norm() - cyl.radius).abs() > 1e-8 {
                    return None;
                }
                if other == upper && height.abs() < 1e-8 && q.dot(axis).abs() < 1e-8 {
                    counts[0] += 1;
                } else if unmatched.contains(&other)
                    && (height + h).abs() < 1e-8
                    && (q.dot(axis) + h).abs() < 1e-8
                    && *lower.get_or_insert(other) == other
                {
                    counts[1] += 1;
                } else if (q - p).cross(axis).norm() < 1e-8
                    && ((q - p).dot(axis).abs() - h).abs() < 1e-8
                {
                    counts[2] += 1;
                } else {
                    return None;
                }
            }
            if counts[0] < 2 || counts[0] != counts[1] || counts[2] != 2 {
                return None;
            }
        }
        let lower = lower?;
        if !unmatched.remove(&lower)
            || t.loop_len(lower) != t.loop_len(upper)
            || (angle + TAU).abs() > 1e-8
        {
            return None;
        }
        let mut hole = circle?;
        if walls.len() == 1 {
            // A full cylindrical cut has no distinguished first cap
            // vertex. Its trim can start on a different chord after
            // rebuilding. Carry the cutter frame through to the blend
            // so material samples stay fixed under edits and rotation.
            let wall = &t.faces[*walls.iter().next()?];
            let cylinder = b.geometry.surfaces[wall.surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            hole.radial = *cylinder.ref_dir.as_ref();
        }
        holes.push(hole);
    }
    Some(holes)
}

/// A cylindrical recess, optionally continuing through a smaller bore.
/// Both circles are based at the bottom stock plane.
#[derive(Clone, Copy)]
struct Pocket {
    from_top: bool,
    z: f64,
    narrow: Option<Arc>,
}

struct Bore {
    circle: Arc,
    pocket: Option<Pocket>,
}

/// Resolve one shoulder from its actual wall twins. At the stock end
/// Boolean sewing can leave equally directed, unpaired edges. Require
/// exactly the same vertex pairs on the opening as on the wall and a
/// complete revolution on each trim. No edits to the input B-rep.
#[allow(clippy::too_many_arguments)]
fn pocket(
    b: &BRepSolid,
    floor: &Face,
    plane: &Plane,
    top: &Face,
    bottom: &Face,
    origin: Point3,
    axis: Vec3,
    h: f64,
    seen: &mut HashSet<FaceId>,
) -> Option<Bore> {
    let t = &b.topology;
    let z = (plane.origin - origin).dot(axis);
    let sign = -plane.normal_dir.as_ref().dot(axis);
    if z <= EPS || z >= h - EPS || sign.abs() < 1. - 1e-12 || floor.inner_loops.len() > 1 {
        return None;
    }
    let from_top = sign > 0.;
    let (upper, lower) = if from_top {
        (top, bottom)
    } else {
        (bottom, top)
    };
    if upper.inner_loops.len() != 1 || lower.inner_loops.len() != floor.inner_loops.len() {
        return None;
    }
    let mut wall = |base, opening, at_top: bool| -> Option<Arc> {
        let first = t.loops[base].half_edge;
        let twin = t.half_edges[first].twin?;
        let id = t.loops[t.half_edges[twin].loop_id?].face?;
        let face = &t.faces[id];
        let c = b.geometry.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        if !seen.insert(id)
            || face.orientation != Orientation::Reversed
            || !face.inner_loops.is_empty()
            || c.radius <= EPS
            || (*c.axis.as_ref() - axis).norm() > 1e-10
        {
            return None;
        }
        let center = c.center + axis * (origin - c.center).dot(axis);
        let mut expected = HashSet::new();
        // A completely sewn blind pocket winds its floor opposite
        // the opening. Legacy and stepped cuts can retain cutter order.
        let sewn = t.loop_half_edges(opening).all(|h| t.half_edges[h].twin.is_some());
        for (ring, level) in [(opening, if at_top { h } else { 0. }), (base, z)] {
            let mut angle = 0.;
            for he in t.loop_half_edges(ring) {
                let e = &t.half_edges[he];
                let (u, v) = (e.origin, t.half_edge_dest(he));
                let p = t.vertices[u].point - center - axis * level;
                let q = t.vertices[v].point - center - axis * level;
                let clockwise = at_top ^ (sewn && ring == base);
                let delta = turn(p, q, axis) * if clockwise { -1. } else { 1. };
                if p.dot(axis).abs() > 1e-8
                    || (p.norm() - c.radius).abs() > 1e-8
                    || delta <= 0.
                    || delta >= PI
                    || !expected.insert((u.min(v), u.max(v)))
                {
                    return None;
                }
                if ring == base || e.twin.is_some() {
                    let other = &t.half_edges[e.twin?];
                    if other.loop_id != Some(face.outer_loop) || other.twin != Some(he) {
                        return None;
                    }
                }
                angle += delta;
            }
            if (angle - TAU).abs() > 1e-8 {
                return None;
            }
        }
        let mut seams = 0;
        for he in t.loop_half_edges(face.outer_loop) {
            let e = &t.half_edges[he];
            let (u, v) = (e.origin, t.half_edge_dest(he));
            if expected.remove(&(u.min(v), u.max(v))) {
                continue;
            }
            let d = t.vertices[u].point - t.vertices[v].point;
            if t.half_edges[e.twin?].loop_id != Some(face.outer_loop)
                || d.cross(axis).norm() > 1e-8
                || d.norm() <= EPS
            {
                return None;
            }
            seams += 1;
        }
        if !expected.is_empty() || seams != 2 {
            return None;
        }
        Some(Arc {
            center,
            radius: c.radius,
            radial: *c.ref_dir.as_ref(),
            sweep: -TAU,
        })
    };
    let circle = wall(floor.outer_loop, upper.inner_loops[0], from_top)?;
    let narrow = if let Some(&inner) = floor.inner_loops.first() {
        let a = wall(inner, lower.inner_loops[0], !from_top)?;
        if (a.center - circle.center).norm() > 1e-8 || a.radius >= circle.radius {
            return None;
        }
        Some(a)
    } else {
        None
    };
    Some(Bore {
        circle,
        pocket: Some(Pocket {
            from_top,
            z,
            narrow,
        }),
    })
}

/// At each cap the bore expands by r and the convex stock shrinks by r.
/// Check the supporting lines, including the continuous range of normals
/// along each outer arc, and require disjoint expanded circles.
fn clearance(profile: &[Piece], holes: &[Bore], axis: Vec3, height: f64) -> (f64, &'static str) {
    let mut tightest = (height, "between the caps");
    for (i, bore) in holes.iter().enumerate() {
        let hole = bore.circle;
        if let Some(p) = bore.pocket {
            let depth = if p.from_top { height - p.z } else { p.z };
            let span = if p.narrow.is_some() {
                depth.min(height - depth)
            } else {
                depth
            };
            if span < tightest.0 {
                tightest = (span, "along the pocket wall");
            }
            // A disk loses r on each side of its diameter. An annulus
            // loses r at each boundary of its radial width.
            let width = p
                .narrow
                .map_or(2. * hole.radius, |a| hole.radius - a.radius);
            if width < tightest.0 {
                tightest = (width, "at the pocket floor");
            }
        }
        for other in &holes[..i] {
            let other = other.circle;
            let gap = (hole.center - other.center).norm() - hole.radius - other.radius;
            if gap < tightest.0 {
                tightest = (gap, "between circular bores");
            }
        }
        for &piece in profile {
            let distance = match piece {
                Piece::Line { start, normal } => (start - hole.center).dot(normal),
                Piece::Curve(a) => {
                    let d = hole.center - a.center;
                    let angle = turn(a.radial, d, axis).rem_euclid(TAU);
                    let support = if angle <= a.sweep {
                        d.norm()
                    } else {
                        let end = a.radial * a.sweep.cos() + axis.cross(a.radial) * a.sweep.sin();
                        d.dot(a.radial).max(d.dot(end))
                    };
                    a.radius - support
                }
            };
            let gap = distance - hole.radius;
            if gap < tightest.0 {
                tightest = (gap, "between a circular bore and the outer wall");
            }
        }
    }
    tightest
}

/// Refine a refusal only for a recognized convex extrusion. Leave the
/// generic inner-loop diagnostic in place for other profiles.
pub(super) fn bore_conflict(b: &BRepSolid, r: f64) -> Option<super::BlendError> {
    let (pieces, holes, axis, height) = profile(b)?;
    convex(&pieces, axis, r)?;
    let (gap, location) = clearance(&pieces, &holes, axis, height);
    (!holes.is_empty() && gap <= 2. * r + EPS).then(|| {
        super::BlendError::DoesNotFit(format!(
            "fillet radius {r} mm leaves insufficient clearance {location}. \
             The available gap is {gap:.6} mm and must exceed {:.6} mm",
            2. * r + EPS
        ))
    })
}

/// Require two planar caps and one planar or cylindrical
/// wall per segment, each spanning the full extrusion. Traverse the upper
/// cap to recover the profile independently of face allocation order.
fn profile(b: &BRepSolid) -> Option<(Vec<Piece>, Vec<Bore>, Vec3, f64)> {
    let t = &b.topology;
    let solid = &t.solids[b.solid_id];
    if !solid.void_shells.is_empty() {
        return None;
    }
    let faces = &t.shells[solid.outer_shell].faces;
    let mut caps = Vec::new();
    let mut planes = Vec::new();
    let mut floor = None;
    let mut walls = HashMap::new();
    let mut direction = None;
    for &id in faces {
        let f = &t.faces[id];
        let s = b.geometry.surfaces[f.surface_index].as_any();
        if let Some(p) = s.downcast_ref::<Plane>() {
            if f.orientation == Orientation::Reversed {
                if floor.replace((f, p)).is_some() {
                    return None;
                }
                continue;
            }
            planes.push((id, f, p));
        } else {
            if !f.inner_loops.is_empty() {
                return None;
            }
            let cyl = s.downcast_ref::<CylinderSurface>()?;
            let axis = *cyl.axis.as_ref();
            if (axis - *direction.get_or_insert(axis)).norm() > 1e-10 {
                return None;
            }
            walls.insert(id, Some(cyl));
        }
    }
    let axis = direction?;
    for (id, f, p) in planes {
        let dot = p.normal_dir.as_ref().dot(axis).abs();
        if dot < 1e-10 {
            if !f.inner_loops.is_empty() {
                return None;
            }
            walls.insert(id, None);
        } else {
            caps.push((f, p));
        }
    }
    if caps.len() != 2 || walls.len() < 2 {
        return None;
    }
    if caps[0].1.normal_dir.as_ref().dot(axis) < 0. {
        caps.swap(0, 1);
    }
    let [(top, hi), (bottom, lo)] = [caps[0], caps[1]];
    let h = (hi.origin - lo.origin).dot(axis);
    if h <= EPS
        || (*hi.normal_dir.as_ref() - axis).norm() > 1e-10
        || (*lo.normal_dir.as_ref() + axis).norm() > 1e-10
    {
        return None;
    }
    let mut rim = Vec::new();
    for he in t.loop_half_edges(top.outer_loop) {
        let e = &t.half_edges[he];
        let wall = t.loops[t.half_edges[e.twin?].loop_id?].face?;
        let p = t.vertices[e.origin].point;
        rim.push((wall, p));
    }
    let mut seen = HashSet::new();
    let holes = if let Some((f, p)) = floor {
        vec![pocket(b, f, p, top, bottom, lo.origin, axis, h, &mut seen)?]
    } else {
        through_bores(b, top, bottom, hi.origin, axis, h, &mut seen)?
            .into_iter()
            .map(|circle| Bore {
                circle,
                pocket: None,
            })
            .collect()
    };
    let mut arcs = Vec::new();
    for i in 0..rim.len() {
        let (id, p) = rim[i];
        if rim[(i + rim.len() - 1) % rim.len()].0 == id {
            continue;
        }
        if !seen.insert(id) || t.faces[id].orientation != Orientation::Forward {
            return None;
        }
        let n = rim
            .iter()
            .cycle()
            .skip(i)
            .take_while(|v| v.0 == id)
            .take(rim.len())
            .count();
        let Some(wall) = walls.get(&id)? else {
            let q = rim[(i + 1) % rim.len()].1;
            let d = q - p;
            if n != 1 || d.norm() < EPS || d.dot(axis).abs() > EPS {
                return None;
            }
            let normal = d.cross(axis).normalize();
            let face = &t.faces[id];
            let plane = b.geometry.surfaces[face.surface_index]
                .as_any()
                .downcast_ref::<Plane>()?;
            if (*plane.normal_dir.as_ref() - normal).norm() > 1e-9
                || t.loop_len(face.outer_loop) != 4
            {
                return None;
            }
            for pt in [p, q] {
                if !t.loop_half_edges(face.outer_loop).any(|he| {
                    (t.vertices[t.half_edges[he].origin].point - (pt - axis * h)).norm() <= EPS
                }) {
                    return None;
                }
            }
            arcs.push(Piece::Line {
                start: p - axis * h,
                normal,
            });
            continue;
        };
        let c = wall.center + axis * (hi.origin - wall.center).dot(axis);
        let mut w = 0.;
        for j in 0..n {
            let a = rim[(i + j) % rim.len()].1 - c;
            let z = rim[(i + j + 1) % rim.len()].1 - c;
            let delta = turn(a, z, axis);
            if delta <= 0. || delta >= PI {
                return None;
            }
            w += delta;
        }
        // Summing short positive rim steps preserves major arcs. Convex
        // trimming unwraps the two contact angles from the original start.
        if n < 2 || w >= TAU - 1e-9 {
            return None;
        }
        let mut levels = [0usize; 2];
        for he in t.loop_half_edges(t.faces[id].outer_loop) {
            let d = t.vertices[t.half_edges[he].origin].point - c;
            let z = d.dot(axis);
            if ((d - axis * z).norm() - wall.radius).abs() > EPS {
                return None;
            }
            if z.abs() < EPS {
                levels[0] += 1;
            } else if (z + h).abs() < EPS {
                levels[1] += 1;
            } else {
                return None;
            }
        }
        if levels != [n + 1, n + 1] {
            return None;
        }
        arcs.push(Piece::Curve(Arc {
            center: c - axis * h,
            radius: wall.radius,
            radial: (p - c).normalize(),
            sweep: w,
        }));
    }
    (seen.len() == walls.len() && arcs.len() >= 2).then_some((arcs, holes, axis, h))
}

fn reentrant(arcs: &[Arc], axis: Vec3, r: f64) -> Option<Vec<Arc>> {
    let mut centers = Vec::new();
    let n = arcs.len();
    for (i, b) in arcs.iter().enumerate() {
        let a = &arcs[(i + n - 1) % n];
        let p = b.center + b.radial * b.radius;
        // Reentrant trimming below still uses principal signed angles.
        if b.sweep > PI + 1e-9
            || b.radius <= r + EPS
            || turn(p - a.center, p - b.center, axis) >= -1e-7
        {
            return None;
        }
        // Exterior tangency to both cylinders. The negative turn selects
        // the intersection on the right of the line between their axes.
        let delta = b.center - a.center;
        let d = delta.norm();
        if d <= EPS {
            return None;
        }
        let e = delta / d;
        let (u, v) = (a.radius + r, b.radius + r);
        let x = (d * d + u * u - v * v) / (2. * d);
        let y2 = u * u - x * x;
        if y2 <= EPS * EPS {
            return None;
        }
        centers.push(a.center + e * x + e.cross(axis) * y2.sqrt());
    }
    let mut rounded = Vec::with_capacity(2 * n);
    for (i, a) in arcs.iter().enumerate() {
        let j = (i + 1) % n;
        let c = centers[j];
        let start = (centers[i] - a.center).normalize();
        let end = (c - a.center).normalize();
        let sweep = turn(start, end, axis);
        let corner = turn(-end, arcs[j].center - c, axis);
        if sweep <= 1e-7
            || corner >= -1e-7
            || turn(a.radial, start, axis) < 0.
            || turn(a.radial, end, axis) > a.sweep
        {
            return None;
        }
        rounded.push(Arc {
            center: a.center,
            radius: a.radius,
            radial: start,
            sweep,
        });
        rounded.push(Arc {
            center: c,
            radius: r,
            radial: -end,
            sweep: corner,
        });
    }
    ((rounded.iter().map(|a| a.sweep).sum::<f64>() - TAU).abs() < 1e-8).then_some(rounded)
}

/// Intersection of two inward offsets at a convex turn. Select the
/// solution local to the original junction, then check trim order on
/// both source pieces before creating a solid.
fn intersection(a: Piece, b: Piece, axis: Vec3, r: f64) -> Option<Point3> {
    let p = b.start();
    let u = a.normal(p);
    let v = b.normal(p);
    let angle = turn(u, v, axis);
    if !(-1e-9..PI - 1e-7).contains(&angle) {
        return None;
    }
    if angle.abs() < 1e-9 {
        return Some(p - v * r);
    }
    let nearest = |c: Point3, direction: Vec3, d2: f64| {
        if d2 <= EPS * EPS {
            return None;
        }
        let sign = if (p - c).dot(direction) < 0. { -1. } else { 1. };
        Some(c + direction * (sign * d2.sqrt()))
    };
    match (a, b) {
        (Piece::Line { .. }, Piece::Line { .. }) => Some(p - (u + v) * (r / (1. + u.dot(v)))),
        (Piece::Line { normal, .. }, Piece::Curve(arc))
        | (Piece::Curve(arc), Piece::Line { normal, .. }) => {
            let d = (p - arc.center).dot(normal) - r;
            nearest(
                arc.center + normal * d,
                axis.cross(normal),
                (arc.radius - r).powi(2) - d * d,
            )
        }
        (Piece::Curve(s), Piece::Curve(t)) => {
            let diff = t.center - s.center;
            let len = diff.norm();
            if len < EPS {
                return None;
            }
            let e = diff / len;
            let rr = (s.radius - r).powi(2);
            let x = (len * len + rr - (t.radius - r).powi(2)) / (2. * len);
            nearest(s.center + e * x, axis.cross(e), rr - x * x)
        }
    }
}

/// An authored split on the same circle does not define a contact
/// direction. Remove it before computing the moving angular intervals.
fn coalesce(profile: &[Piece]) -> Vec<Piece> {
    let merge = |a: Piece, b: Piece| match (a, b) {
        (Piece::Curve(a), Piece::Curve(b))
            if (a.center - b.center).norm() <= 1e-10 && (a.radius - b.radius).abs() <= 1e-10 =>
        {
            Some(Piece::Curve(Arc {
                sweep: a.sweep + b.sweep,
                ..a
            }))
        }
        _ => None,
    };
    let n = profile.len();
    let Some(start) = (0..n).find(|&i| merge(profile[(i + n - 1) % n], profile[i]).is_none())
    else {
        return profile.to_vec();
    };
    let mut out = vec![profile[start]];
    for i in 1..n {
        let next = profile[(i + start) % n];
        let last = out.last_mut().unwrap();
        if let Some(joined) = merge(*last, next) {
            *last = joined;
        } else {
            out.push(next);
        }
    }
    out
}

fn convex(profile: &[Piece], axis: Vec3, r: f64) -> Option<Vec<Piece>> {
    let profile = coalesce(profile);
    let n = profile.len();
    if profile
        .iter()
        .any(|s| matches!(s, Piece::Curve(a) if a.radius <= r+EPS))
    {
        return None;
    }
    let centers = (0..n)
        .map(|i| intersection(profile[(i + n - 1) % n], profile[i], axis, r))
        .collect::<Option<Vec<_>>>()?;
    let mut rounded = Vec::new();
    let mut total = 0.;
    for (i, &piece) in profile.iter().enumerate() {
        let j = (i + 1) % n;
        let (p, q) = (centers[i], centers[j]);
        let next = profile[j];
        let normal = piece.normal(q);
        match piece {
            Piece::Line { start, normal } => {
                let d = axis.cross(normal);
                if (p - start).dot(d) < -EPS
                    || (next.start() - q).dot(d) < -EPS
                    || (q - p).dot(d) <= EPS
                {
                    return None;
                }
                rounded.push(Piece::Line {
                    start: p + normal * r,
                    normal,
                });
            }
            Piece::Curve(a) => {
                let radial = piece.normal(p);
                let angle = |u: Vec3| {
                    let t = turn(a.radial, u, axis);
                    if t < -1e-9 {
                        t + TAU
                    } else {
                        t
                    }
                };
                let sweep = angle(normal) - angle(radial);
                if sweep <= 1e-7 || angle(normal) > a.sweep + 1e-9 {
                    return None;
                }
                rounded.push(Piece::Curve(Arc { radial, sweep, ..a }));
                total += sweep;
            }
        }
        let sweep = turn(normal, next.normal(q), axis);
        if sweep < -1e-9 || sweep >= PI - 1e-7 {
            return None;
        }
        if sweep > 1e-9 {
            rounded.push(Piece::Curve(Arc {
                center: q,
                radius: r,
                radial: normal,
                sweep,
            }));
            total += sweep;
        }
    }
    ((total - TAU).abs() < 1e-8).then_some(rounded)
}

/// Every rim edge and every sharp vertical junction is rounded. A
/// tangent seam between the source walls needs no blend of its own.
pub(super) fn outcomes(b: &BRepSolid) -> Vec<super::EdgeBlendOutcome> {
    let topo = &b.topology;
    let mut edges = Vec::new();
    for edge in topo.edges.keys() {
        let endpoints = super::edge_endpoints(b, edge);
        let (a, z) = topo.edge_faces(edge);
        if let (Some(a), Some(z), Some((p, _))) = (a, z, endpoints) {
            let normal = |face: vcad_kernel_topo::FaceId| {
                let s = b.geometry.surfaces[topo.faces[face].surface_index].as_any();
                if let Some(plane) = s.downcast_ref::<Plane>() {
                    return Some(*plane.normal_dir.as_ref());
                }
                let c = s.downcast_ref::<CylinderSurface>()?;
                let axis = *c.axis.as_ref();
                let offset = p - c.center;
                Some((offset - axis * offset.dot(axis)).normalize())
            };
            if let (Some(u), Some(v)) = (normal(a), normal(z)) {
                if (u - v).norm() < 1e-9 {
                    continue;
                }
            }
        }
        edges.push(super::EdgeBlendOutcome {
            edge,
            endpoints,
            skipped: None,
        });
    }
    edges
}

pub(super) fn build(b: &BRepSolid, r: f64) -> Option<BRepSolid> {
    let (profile, holes, axis, h) = profile(b)?;
    if h <= 2. * r + EPS || r <= EPS {
        return None;
    }
    let rounded = convex(&profile, axis, r).or_else(|| {
        if !holes.is_empty() {
            return None;
        }
        let arcs = profile
            .iter()
            .map(|s| match s {
                Piece::Curve(a) => Some(*a),
                _ => None,
            })
            .collect::<Option<Vec<_>>>()?;
        Some(
            reentrant(&arcs, axis, r)?
                .into_iter()
                .map(Piece::Curve)
                .collect(),
        )
    })?;
    if clearance(&profile, &holes, axis, h).0 <= 2. * r + EPS {
        return None;
    }
    let mut t = Topology::new();
    let mut g = GeometryStore::new();
    let mut faces = Vec::new();
    let mut caps = [None; 2];
    append_ring(&rounded, axis, h, r, &mut t, &mut g, &mut faces, &mut caps)?;
    let mut ring = |mut a: Arc, low: f64, high: f64, ends: &mut [Option<FaceId>; 2]| {
        a.center += axis * low;
        // Two half-turn patches give distinct seam vertices on all
        // four rails. Their torus major radius is the bore radius + r.
        append_ring(
            &[
                Piece::Curve(Arc { sweep: -PI, ..a }),
                Piece::Curve(Arc {
                    radial: -a.radial,
                    sweep: -PI,
                    ..a
                }),
            ],
            axis,
            high - low,
            r,
            &mut t,
            &mut g,
            &mut faces,
            ends,
        )
    };
    for bore in holes {
        if let Some(p) = bore.pocket {
            let side = usize::from(p.from_top);
            let mut ends = caps;
            ends[1 - side] = None;
            let (lo, hi) = if p.from_top { (p.z, h) } else { (0., p.z) };
            ring(bore.circle, lo, hi, &mut ends)?;
            if let Some(inner) = p.narrow {
                let mut narrow = caps;
                narrow[side] = Some(ends[1 - side]?);
                let (lo, hi) = if p.from_top { (0., p.z) } else { (p.z, h) };
                ring(inner, lo, hi, &mut narrow)?;
            }
        } else {
            ring(bore.circle, 0., h, &mut caps)?;
        }
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    Some(BRepSolid {
        topology: t,
        geometry: g,
        solid_id,
    })
}

#[allow(clippy::too_many_arguments)]
fn append_ring(
    rounded: &[Piece],
    axis: Vec3,
    h: f64,
    r: f64,
    t: &mut Topology,
    g: &mut GeometryStore,
    faces: &mut Vec<FaceId>,
    caps: &mut [Option<FaceId>; 2],
) -> Option<()> {
    let mut rows = Vec::<[VertexId; 4]>::new();
    // A missing cap opposite an existing one is a new pocket floor.
    // Its rail shrinks inward and the concave torus faces the void.
    let create = caps.map(|id| id.is_none());
    let floor = [create[0] && !create[1], create[1] && !create[0]];
    let mut spans = Vec::new();
    let mut poles = Vec::new();
    for piece in rounded {
        let first = rows.len();
        // All four rails share a subdivision. The corner cylinder
        // ends in two spheres. Its cap rails collapse to their poles.
        let corner = matches!(piece,Piece::Curve(a) if a.radius == r && a.sweep>0.);
        let count = match *piece {
            Piece::Curve(a) if !corner => {
                ((384. * a.sweep.abs() / TAU - 1e-9).ceil() as usize).max(4)
            }
            _ => 1,
        };
        for i in 0..count {
            let (wall, outward) = match *piece {
                Piece::Line { start, normal } => (start, normal),
                Piece::Curve(a) => {
                    let u = a.sweep * i as f64 / count as f64;
                    let dir = a.radial * u.cos() + axis.cross(a.radial) * u.sin();
                    (a.center + dir * a.radius, dir * a.sweep.signum())
                }
            };
            let cap = |side: usize| wall - outward * if floor[side] { -r } else { r };
            if corner {
                poles.push(first);
                let v = t.add_vertex(wall + axis * r);
                let w = t.add_vertex(wall + axis * (h - r));
                // The next piece owns both pole vertices, including
                // when this is the final piece around the profile.
                rows.push([v, v, w, w]);
            } else {
                rows.push(
                    [
                        cap(0),
                        wall + axis * r,
                        wall + axis * (h - r),
                        cap(1) + axis * h,
                    ]
                    .map(|p| t.add_vertex(p)),
                );
            }
        }
        spans.push(first..=rows.len());
    }
    for i in poles {
        let next = rows[(i + 1) % rows.len()];
        rows[i][0] = next[0];
        rows[i][3] = next[3];
    }
    let mut pending = HashMap::<(VertexId, VertexId), HalfEdgeId>::new();
    let mut face =
        |ids: Vec<VertexId>, s: Option<usize>, orient, cap: Option<usize>| -> Option<()> {
            let hes: Vec<_> = ids.iter().map(|&id| t.add_half_edge(id)).collect();
            let ring = t.add_loop(&hes);
            if let Some(id) = cap.and_then(|i| caps[i]) {
                t.add_inner_loop(id, ring);
            } else {
                let id = t.add_face(ring, s?, orient);
                if let Some(i) = cap {
                    caps[i] = Some(id);
                }
                faces.push(id);
            }
            for (i, &u) in ids.iter().enumerate() {
                let v = ids[(i + 1) % ids.len()];
                if let Some(other) = pending.remove(&(v, u)) {
                    t.add_edge(other, hes[i]);
                } else if pending.insert((u, v), hes[i]).is_some() {
                    return None;
                }
            }
            Some(())
        };
    for (piece, range) in rounded.iter().zip(spans) {
        for k in 0..3 {
            let mut ids: Vec<_> = range
                .clone()
                .map(|i| rows[i % rows.len()][k])
                .chain(range.clone().rev().map(|i| rows[i % rows.len()][k + 1]))
                .collect();
            ids.dedup();
            let mut orient = Orientation::Forward;
            let z = if k == 0 { r } else { h - r };
            let s = match *piece {
                Piece::Line { start, normal } if k == 1 => {
                    g.add_surface(Box::new(Plane::from_normal(start, normal)))
                }
                Piece::Line { start, normal } => g.add_surface(Box::new(CylinderSurface {
                    center: start - normal * r + axis * z,
                    axis: Dir3::new_normalize(axis.cross(normal)),
                    ref_dir: Dir3::new_normalize(normal),
                    radius: r,
                })),
                Piece::Curve(a) if k == 1 => {
                    if a.sweep < 0. {
                        orient = Orientation::Reversed;
                    }
                    g.add_surface(Box::new(CylinderSurface {
                        center: a.center,
                        axis: Dir3::new_normalize(axis),
                        ref_dir: Dir3::new_normalize(a.radial),
                        radius: a.radius,
                    }))
                }
                Piece::Curve(a) if ids.len() == 3 => g.add_surface(Box::new(SphereSurface {
                    center: a.center + axis * z,
                    radius: r,
                    axis: Dir3::new_normalize(axis),
                    ref_dir: Dir3::new_normalize(a.radial),
                })),
                Piece::Curve(a) => {
                    if floor[k / 2] {
                        orient = Orientation::Reversed;
                    }
                    g.add_surface(Box::new(TorusSurface {
                        center: a.center + axis * z,
                        axis: Dir3::new_normalize(if k == 0 { -axis } else { axis }),
                        ref_dir: Dir3::new_normalize(a.radial),
                        major_radius: a.radius
                            - if floor[k / 2] {
                                r
                            } else {
                                r * a.sweep.signum()
                            },
                        minor_radius: r,
                    }))
                }
            };
            face(ids, Some(s), orient, None)?;
        }
    }
    for k in [0, 3] {
        let mut ids: Vec<_> = rows.iter().map(|v| v[k]).collect();
        ids.dedup();
        if ids.first() == ids.last() {
            ids.pop();
        }
        if ids.len() < 3 {
            return None;
        }
        if k == 0 {
            ids.reverse();
        }
        let p = rounded[0].start() + axis * if k == 0 { 0. } else { h };
        let s = create[k / 3].then(|| {
            g.add_surface(Box::new(Plane::from_normal(
                p,
                if (k == 0) != floor[k / 3] {
                    -axis
                } else {
                    axis
                },
            )))
        });
        face(ids, s, Orientation::Forward, Some(k / 3))?;
    }
    if !pending.is_empty() {
        return None;
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Point2;
    use vcad_kernel_sketch::{extrude, SketchProfile, SketchSegment};
    use vcad_kernel_tessellate::{
        frozen::{capture_plan, evaluate_plan},
        manifold::check_manifold,
        tessellate_brep, TessellationParams,
    };

    fn bored(xs: &[f64], direction: Vec3) -> crate::Solid {
        let base = SketchProfile::rectangle(Point3::origin(), Vec3::x(), Vec3::y(), 48., 32.);
        let holes = xs
            .iter()
            .map(|&x| {
                let center = Point2::new(x, 16.);
                let start = Point2::new(x + 4., 16.);
                let end = Point2::new(x - 4., 16.);
                vec![
                    SketchSegment::Arc {
                        start,
                        end,
                        center,
                        ccw: false,
                    },
                    SketchSegment::Arc {
                        start: end,
                        end: start,
                        center,
                        ccw: false,
                    },
                ]
            })
            .collect::<Vec<_>>();
        crate::Solid::from_brep(
            vcad_kernel_sketch::extrude_with_holes(&base, &holes, direction).unwrap(),
        )
    }

    #[test]
    fn pocket_roundovers_preserve_floors_and_shoulders() {
        use crate::Solid;
        let plate = Solid::cube(48., 32., 12.);
        let cylinder = |r, z, h| Solid::cylinder(r, h, 64).translate(17., 18., z);
        let top = plate.try_difference(&cylinder(4., 5., 9.)).unwrap();
        let bottom = plate.try_difference(&cylinder(4., -2., 9.)).unwrap();
        let pilot = plate.try_difference(&cylinder(4., -2., 16.)).unwrap();
        let counter = pilot.try_difference(&cylinder(8., 7., 7.)).unwrap();
        // Independent CadQuery volume at a 1 mm all-edge radius.
        for (raw, expected, rings) in [
            (&top, 18001.905010, 1),
            (&bottom, 18001.905010, 1),
            (&counter, 16985.205925, 3),
        ] {
            let body = raw.fillet(1.).unwrap();
            let b = body.as_brep().unwrap();
            let t = &b.topology;
            assert_eq!(
                t.faces.values().map(|f| f.inner_loops.len()).sum::<usize>(),
                rings
            );
            for (h, e) in &t.half_edges {
                let other = e.twin.unwrap();
                assert_eq!(t.half_edges[other].twin, Some(h));
                assert_eq!(t.half_edge_dest(other), e.origin);
            }
            let v = body.signed_volume();
            assert!((v - expected).abs() < 5., "volume {v} vs {expected}");
            for n in [32, 96] {
                assert!(check_manifold(&tessellate_brep(b, n)).is_manifold());
                let plan = capture_plan(b, &TessellationParams::from_segments(n)).unwrap();
                assert_eq!(evaluate_plan(b, &plan).unwrap().open_edge_count(), 0);
            }
        }
        for (raw, r) in [(&top, 3.5), (&counter, 2.)] {
            assert!(matches!(
                raw.fillet(r),
                Err(crate::BlendError::DoesNotFit(_))
            ));
        }
        // The floor's torus has equal major and minor radii at r=2.
        // Its outer quarter keeps both seam frames across that point.
        for r in [1.9, 2., 2.1] {
            let body = top.fillet(r).unwrap();
            let frames =
                vcad_kernel_tessellate::frozen::split_torus_frames(body.as_brep().unwrap());
            assert_eq!(frames.len(), 4);
        }
        let off_axis = pilot
            .try_difference(&cylinder(8., 7., 7.).translate(1., 0., 0.))
            .unwrap();
        assert!(off_axis.fillet(1.).is_err());
    }

    #[test]
    fn circular_bores_keep_both_cap_loops_and_their_rims() {
        for sign in [-1., 1.] {
            let plate = bored(&[14., 32.], Vec3::z() * (sign * 12.));
            let (result, report) = plate.fillet_reported(1.65);
            let body = result.unwrap();
            assert_eq!(report.requested, report.applied);
            assert!(report.requested > 12);
            let crate::SolidRepr::BRep(b) = &body.repr else {
                panic!()
            };
            let split = vcad_kernel_tessellate::frozen::split_torus_frames(b);
            assert_eq!(split.len(), 8, "two half-turns per cap and bore");
            assert_eq!(
                b.topology
                    .faces
                    .values()
                    .filter(|f| f.inner_loops.len() == 2)
                    .count(),
                2
            );
            assert!(b.topology.half_edges.values().all(|e| e.twin.is_some()));
            assert!(body.volume() < plate.volume());
            assert!(body.volume() > plate.volume() * 0.95);
            for n in [32, 96] {
                assert!(check_manifold(&tessellate_brep(b, n)).is_manifold());
                let plan = capture_plan(b, &TessellationParams::from_segments(n)).unwrap();
                assert_eq!(evaluate_plan(b, &plan).unwrap().open_edge_count(), 0);
            }
        }
    }

    #[test]
    fn circular_bores_all_edge_query_obeys_fillet_limits() {
        use vcad_kernel_fillet::{BlendKey, BlendSection, EdgeQuery};
        let key = |shape| {
            [BlendKey {
                t: 0.,
                section: BlendSection { size: 1.5, shape },
            }]
        };
        let axis = Vec3::z() * 12.;
        let plate = bored(&[14., 32.], axis);
        let (direct, dr) = plate.fillet_reported(1.5);
        let (all, ar) = plate.edge_blend_reported(&EdgeQuery::All, &key(1.));
        assert_eq!(ar.applied, dr.applied);
        assert_eq!(ar.requested, dr.requested);
        assert!((direct.unwrap().volume() - all.unwrap().volume()).abs() < 1e-8);
        for shape in [0., 0.5] {
            assert!(matches!(
                plate.edge_blend(&EdgeQuery::All, &key(shape)),
                Err(crate::BlendError::InnerLoops { .. })
            ));
        }
        for (xs, reason) in [
            (&[7.][..], "outer wall"),
            (&[14., 25.][..], "between circular bores"),
        ] {
            let tight = bored(xs, axis);
            let e = tight.edge_blend(&EdgeQuery::All, &key(1.)).unwrap_err();
            assert_eq!(e, tight.fillet(1.5).unwrap_err());
            assert!(e.to_string().contains(reason));
        }
    }

    #[test]
    fn circular_bores_require_axial_stock_and_disjoint_offsets() {
        let axis = Vec3::z() * 12.;
        for plate in [
            bored(&[6.9], axis),
            bored(&[7.], axis),
            bored(&[14., 24.9], axis),
            bored(&[14., 25.], axis),
            bored(&[14.], Vec3::new(1., 0., 12.)),
        ] {
            let (result, report) = plate.fillet_reported(1.5);
            assert!(result.is_err() && report.declined());
            assert_eq!(report.applied, 0);
        }
        for xs in [&[7.1][..], &[14., 25.1][..]] {
            bored(xs, axis).fillet(1.5).unwrap();
        }
    }

    fn mixed(arch: bool) -> BRepSolid {
        segment(0., arch)
    }

    fn segment(x: f64, arch: bool) -> BRepSolid {
        let y = (144. - x * x).sqrt();
        let start = Point2::new(x, -y);
        let end = Point2::new(x, y);
        let mut segments = vec![SketchSegment::Arc {
            start,
            end,
            center: Point2::origin(),
            ccw: true,
        }];
        let mut p = end;
        if arch {
            for q in [Point2::new(-18., 12.), Point2::new(-18., -12.)] {
                segments.push(SketchSegment::Line { start: p, end: q });
                p = q;
            }
        }
        segments.push(SketchSegment::Line {
            start: p,
            end: start,
        });
        let profile = SketchProfile::new(Point3::origin(), Vec3::x(), Vec3::y(), segments).unwrap();
        extrude(&profile, Vec3::z() * 15.).unwrap()
    }

    #[test]
    fn mixed_arc_retains_major_segment() {
        for x in [-4.5, -9.5] {
            let base = segment(x, false);
            let (pieces, _, axis, _) = profile(&base).unwrap();
            let rounded = convex(&pieces, axis, 2.5).unwrap();
            let expected = 2. * ((x + 2.5) / 9.5).acos();
            assert!(expected > PI);
            assert!(rounded.iter().any(|piece| {
                matches!(piece, Piece::Curve(a) if (a.sweep - expected).abs() < 1e-10)
            }));
            let solid = build(&base, 2.5).unwrap();
            assert!(check_manifold(&tessellate_brep(&solid, 32)).is_manifold());
            let plan = capture_plan(&solid, &TessellationParams::from_segments(32)).unwrap();
            use vcad_kernel_tessellate::frozen::NodeRecipe;
            assert!(plan.nodes.iter().any(|recipe| {
                matches!(recipe, NodeRecipe::TangentBand(b)
                    if (b.sweep.abs() - expected).abs() < 1e-10
                        && (0.45..0.55).contains(&b.fraction))
            }));
        }
    }

    #[test]
    fn mixed_arc_report_excludes_tangent_seams() {
        for (arch, expected) in [(true, 24), (false, 20)] {
            let stock = crate::Solid::from_brep(mixed(arch));
            let (body, report) = stock.fillet_reported(2.5);
            body.unwrap();
            assert_eq!(report.requested, expected);
            assert_eq!(report.applied, expected);
            assert_eq!(report.edges.len(), expected);
            assert!(report
                .edges
                .iter()
                .all(|e| e.endpoints.is_some() && e.skipped.is_none()));
        }
    }

    #[test]
    fn mixed_arc_corners_close_both_caps() {
        let mut ok = true;
        for arch in [true, false] {
            let base = mixed(arch);
            let solid = build(&base, 2.5).expect("recognized analytic extrusion");
            assert!(solid
                .topology
                .half_edges
                .iter()
                .all(|(_, e)| e.twin.is_some()));
            for n in [32, 128] {
                let mesh = tessellate_brep(&solid, n);
                let check = check_manifold(&mesh);
                let plan = capture_plan(&solid, &TessellationParams::from_segments(n)).unwrap();
                let frozen = evaluate_plan(&solid, &plan).unwrap();
                println!(
                    "arch={arch} n={n} {check:?} frozen_open={}",
                    frozen.open_edge_count()
                );
                for e in mesh.boundary_edge_positions().iter().take(5) {
                    println!("{e:?}");
                }
                ok &= check.is_manifold() && frozen.open_edge_count() == 0;
            }
        }
        assert!(ok);
    }
}
