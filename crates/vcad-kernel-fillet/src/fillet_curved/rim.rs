//! Fillet both complete rims of a straight extrusion of circular arcs.
//! Keep each vertical junction sharp. The blend patches meet along
//! intersections of two tori, not along meridians or spherical patches.
use crate::FilletResult;
use std::collections::{HashMap, HashSet};
use std::f64::consts::{PI, TAU};
use vcad_kernel_geom::{CylinderSurface, GeometryStore, Plane, RimIntersection, TorusSurface};
use vcad_kernel_math::{Dir3, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{EdgeId, Orientation, ShellType, Topology};

const EPS: f64 = 1e-7;

struct Arc {
    center: Point3,
    radius: f64,
    start: Vec3,
    sweep: f64,
}

fn angle(a: Vec3, b: Vec3, z: Vec3) -> f64 {
    z.dot(a.cross(b)).atan2(a.dot(b))
}

impl Arc {
    fn dir(&self, z: Vec3, u: f64) -> Vec3 {
        self.start * u.cos() + z.cross(self.start) * u.sin()
    }

    fn band(&self, z: Vec3, h: f64, r: f64, top: bool) -> TorusSurface {
        TorusSurface {
            center: self.center + z * if top { h - r } else { r },
            axis: Dir3::new_normalize(if top { z } else { -z }),
            ref_dir: Dir3::new_normalize(self.start),
            major_radius: self.radius - r,
            minor_radius: r,
        }
    }
}

pub(super) fn build(
    b: &BRepSolid,
    edges: &[EdgeId],
    r: f64,
) -> Option<(BRepSolid, Vec<FilletResult>)> {
    let t = &b.topology;
    let solid = &t.solids[b.solid_id];
    if !solid.void_shells.is_empty() {
        return None;
    }
    let mut walls = HashMap::new();
    let mut caps = Vec::new();
    let mut axis = None;
    let mut ids: HashSet<_> = edges.iter().copied().collect();
    if ids.len() != edges.len() {
        return None;
    }
    for &id in &t.shells[solid.outer_shell].faces {
        let f = &t.faces[id];
        if !f.inner_loops.is_empty() || f.orientation != Orientation::Forward {
            return None;
        }
        let s = b.geometry.surfaces[f.surface_index].as_any();
        if let Some(plane) = s.downcast_ref::<Plane>() {
            for he in t.loop_half_edges(f.outer_loop) {
                if !ids.remove(&t.half_edges[he].edge?) {
                    return None;
                }
            }
            caps.push((f, plane));
        } else {
            let c = s.downcast_ref::<CylinderSurface>()?;
            let z = *c.axis.as_ref();
            if (z - *axis.get_or_insert(z)).norm() > 1e-10 {
                return None;
            }
            walls.insert(id, c);
        }
    }
    if !ids.is_empty() || caps.len() != 2 || walls.len() < 3 {
        return None;
    }
    let z = axis?;
    if caps[0].1.normal_dir.as_ref().dot(z) < 0. {
        caps.swap(0, 1);
    }
    let [(top, hi), (_, lo)] = [caps[0], caps[1]];
    if (*hi.normal_dir.as_ref() - z).norm() > 1e-10 || (*lo.normal_dir.as_ref() + z).norm() > 1e-10
    {
        return None;
    }
    let h = (hi.origin - lo.origin).dot(z);
    let mut rim = Vec::new();
    for he in t.loop_half_edges(top.outer_loop) {
        let e = &t.half_edges[he];
        let wall = t.loops[t.half_edges[e.twin?].loop_id?].face?;
        rim.push((wall, t.vertices[e.origin].point));
    }
    let mut arcs = Vec::new();
    for i in 0..rim.len() {
        let (id, p) = rim[i];
        if rim[(i + rim.len() - 1) % rim.len()].0 == id {
            continue;
        }
        let c = walls.remove(&id)?;
        let center = c.center + z * (hi.origin - c.center).dot(z);
        let mut sweep = 0.;
        let mut n = 0;
        while rim[(i + n) % rim.len()].0 == id && n < rim.len() {
            let a = rim[(i + n) % rim.len()].1 - center;
            let b = rim[(i + n + 1) % rim.len()].1 - center;
            let du = angle(a, b, z);
            if du <= 0. || du >= PI {
                return None;
            }
            sweep += du;
            n += 1;
        }
        let mut levels = [0; 2];
        for he in t.loop_half_edges(t.faces[id].outer_loop) {
            let d = t.vertices[t.half_edges[he].origin].point - center;
            let v = d.dot(z);
            if ((d - z * v).norm() - c.radius).abs() > EPS {
                return None;
            }
            if v.abs() < EPS {
                levels[0] += 1;
            } else if (v + h).abs() < EPS {
                levels[1] += 1;
            } else {
                return None;
            }
        }
        if levels != [n + 1, n + 1] || sweep >= TAU - EPS {
            return None;
        }
        arcs.push(Arc {
            center: center - z * h,
            radius: c.radius,
            start: (p - center).normalize(),
            sweep,
        });
    }
    if !walls.is_empty() {
        return None;
    }
    // Smooth split arcs have no transverse intersection. Leave those to
    // the ordinary circular-rim builder.
    for i in 0..arcs.len() {
        let a = &arcs[i];
        let b = &arcs[(i + 1) % arcs.len()];
        if a.dir(z, a.sweep).cross(b.start).norm() < EPS {
            return None;
        }
    }
    let Some(body) = construct(&arcs, z, h, r) else {
        return Some((
            b.clone(),
            edges
                .iter()
                .map(|&edge_id| FilletResult::Unsupported {
                    edge_id,
                    reason: "circular rim offsets lack a clear, ordered intersection".into(),
                })
                .collect(),
        ));
    };
    Some((
        body,
        edges
            .iter()
            .map(|&edge_id| FilletResult::Success { edge_id })
            .collect(),
    ))
}

// Inset both circles by s. In the frame along their center line the
// cosine of the intersection angle is a ratio of two linear functions
// of s, hence monotone until the circles separate. Bound both branches
// over the full interval and exclude every nonincident crossing.
fn clear(arcs: &[Arc], bounds: &[(f64, f64)], z: Vec3, r: f64) -> bool {
    for (i, a) in arcs.iter().enumerate() {
        for (j, b) in arcs.iter().enumerate().skip(i + 1) {
            let delta = b.center - a.center;
            let d = delta.norm();
            if d > (a.radius + b.radius) + EPS || d < (a.radius - b.radius).abs() - EPS {
                continue;
            }
            if d < EPS {
                return false;
            }
            let e = delta / d;
            let hits = |x: &Arc, y: &Arc, k: usize, dir: Vec3, side: f64| {
                let u = angle(x.start, dir, z);
                let at = |s: f64| {
                    let v = (d * d + (x.radius - y.radius) * (x.radius + y.radius - 2. * s))
                        / (2. * d * (x.radius - s));
                    u + side * v.clamp(-1., 1.).acos()
                };
                let (p, q) = (at(0.), at(r));
                let (lo, hi) = bounds[k];
                (-1..=2).any(|turn| {
                    let w = turn as f64 * TAU;
                    p.min(q) + w <= hi + EPS && p.max(q) + w >= lo - EPS
                })
            };
            for sign in [-1., 1.] {
                if (j == i + 1 && z.dot(e.cross(b.start)) * sign > 0.)
                    || (i == 0 && j + 1 == arcs.len() && z.dot(e.cross(a.start)) * sign > 0.)
                {
                    continue;
                }
                if hits(a, b, i, e, sign) && hits(b, a, j, -e, -sign) {
                    return false;
                }
            }
        }
    }
    true
}

fn construct(arcs: &[Arc], z: Vec3, h: f64, r: f64) -> Option<BRepSolid> {
    if !r.is_finite() || r <= EPS || h <= 2. * r + EPS || arcs.iter().any(|a| a.radius <= r + EPS) {
        return None;
    }
    let mut cap = Vec::new();
    for (i, b) in arcs.iter().enumerate() {
        let a = &arcs[(i + arcs.len() - 1) % arcs.len()];
        let wall = b.center + b.start * b.radius + z * (h - r);
        let seam = RimIntersection::new(&a.band(z, h, r, true), &b.band(z, h, r, true), wall)?;
        cap.push(seam.sample(1.).0 - z * h);
    }
    let mut bounds = Vec::new();
    let mut ranges = Vec::new();
    for (i, a) in arcs.iter().enumerate() {
        let u = angle(a.start, cap[i] - a.center, z);
        let v = a.sweep + angle(a.dir(z, a.sweep), cap[(i + 1) % arcs.len()] - a.center, z);
        // Each endpoint angle moves monotonically. Require a positive
        // common interval and no wrap across the opposite branch.
        if v.min(a.sweep) - u.max(0.) < EPS || v.max(a.sweep) - u.min(0.) >= PI - EPS {
            return None;
        }
        bounds.push((u.min(0.), v.max(a.sweep)));
        ranges.push((u, v));
    }
    if !clear(arcs, &bounds, z, r) {
        return None;
    }

    let mut t = Topology::new();
    let mut g = GeometryStore::new();
    let mut rows = Vec::new();
    let mut spans = Vec::new();
    for (a, (u, v)) in arcs.iter().zip(ranges) {
        let first = rows.len();
        let count = ((384. * a.sweep.max(v - u) / TAU - 1e-9).ceil() as usize).max(4);
        for j in 0..count {
            let f = j as f64 / count as f64;
            let wall = a.center + a.dir(z, a.sweep * f) * a.radius;
            let trim = a.center + a.dir(z, u + (v - u) * f) * (a.radius - r);
            rows.push(
                [trim, wall + z * r, wall + z * (h - r), trim + z * h].map(|p| t.add_vertex(p)),
            );
        }
        spans.push(first..=rows.len());
    }
    let mut faces = Vec::new();
    let mut pending = HashMap::new();
    let mut face = |ids: Vec<_>, s| {
        let hes: Vec<_> = ids.iter().map(|&id| t.add_half_edge(id)).collect();
        let ring = t.add_loop(&hes);
        faces.push(t.add_face(ring, s, Orientation::Forward));
        for (j, &u) in ids.iter().enumerate() {
            let v = ids[(j + 1) % ids.len()];
            if let Some(other) = pending.remove(&(v, u)) {
                t.add_edge(other, hes[j]);
            } else if pending.insert((u, v), hes[j]).is_some() {
                return None;
            }
        }
        Some(())
    };
    for (a, range) in arcs.iter().zip(spans) {
        for k in 0..3 {
            let ids = range
                .clone()
                .map(|i| rows[i % rows.len()][k])
                .chain(range.clone().rev().map(|i| rows[i % rows.len()][k + 1]))
                .collect();
            let s = if k == 1 {
                g.add_surface(Box::new(CylinderSurface {
                    center: a.center,
                    axis: Dir3::new_normalize(z),
                    ref_dir: Dir3::new_normalize(a.start),
                    radius: a.radius,
                }))
            } else {
                g.add_surface(Box::new(a.band(z, h, r, k == 2)))
            };
            face(ids, s)?;
        }
    }
    for (k, n) in [(0, -z), (3, z)] {
        let mut ids: Vec<_> = rows.iter().map(|row| row[k]).collect();
        if k == 0 {
            ids.reverse();
        }
        let origin = cap[0] + z * if k == 0 { 0. } else { h };
        face(ids, g.add_surface(Box::new(Plane::from_normal(origin, n))))?;
    }
    if !pending.is_empty() {
        return None;
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    Some(BRepSolid {
        topology: t,
        geometry: g,
        solid_id,
    })
}
