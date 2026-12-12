//! Constant-radius blends of straight extrusions with circular walls.
//! At a reentrant junction the middle section gains a clockwise tangent
//! arc. Offsetting that section inward by the blend radius defines both
//! cap loops. Revolving each quarter-circle between the two sections
//! then gives matching torus patches, including across the junctions.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{PI, TAU};
use vcad_kernel_geom::{CylinderSurface, GeometryStore, Plane, TorusSurface};
use vcad_kernel_math::{Dir3, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{HalfEdgeId, Orientation, ShellType, Topology, VertexId};

const EPS: f64 = 1e-6;

struct Arc {
    center: Point3,
    radius: f64,
    radial: Vec3,
    sweep: f64,
}

fn turn(a: Vec3, b: Vec3, axis: Vec3) -> f64 {
    a.cross(b).dot(axis).atan2(a.dot(b))
}

/// Require two hole-free planar caps and one forward cylindrical
/// wall per arc, each spanning the full extrusion. Traverse the upper
/// cap to recover the profile independently of face allocation order.
fn profile(b: &BRepSolid) -> Option<(Vec<Arc>, Vec3, f64)> {
    let t = &b.topology;
    let solid = &t.solids[b.solid_id];
    if !solid.void_shells.is_empty() {
        return None;
    }
    let faces = &t.shells[solid.outer_shell].faces;
    let mut caps = Vec::new();
    let mut walls = HashMap::new();
    let mut direction = None;
    for &id in faces {
        let f = &t.faces[id];
        if !f.inner_loops.is_empty() || f.orientation != Orientation::Forward {
            return None;
        }
        let s = b.geometry.surfaces[f.surface_index].as_any();
        if let Some(p) = s.downcast_ref::<Plane>() {
            caps.push((f, p));
        } else {
            let cyl = s.downcast_ref::<CylinderSurface>()?;
            let axis = *cyl.axis.as_ref();
            if (axis - *direction.get_or_insert(axis)).norm() > 1e-10 {
                return None;
            }
            walls.insert(id, cyl);
        }
    }
    let axis = direction?;
    if caps.len() != 2 || walls.len() < 2 {
        return None;
    }
    if caps[0].1.normal_dir.as_ref().dot(axis) < 0. {
        caps.swap(0, 1);
    }
    let [(top, hi), (_, lo)] = [caps[0], caps[1]];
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
    let mut arcs = Vec::new();
    for i in 0..rim.len() {
        let (id, p) = rim[i];
        if rim[(i + rim.len() - 1) % rim.len()].0 == id {
            continue;
        }
        if !seen.insert(id) {
            return None;
        }
        let wall = walls.get(&id)?;
        let c = wall.center + axis * (hi.origin - wall.center).dot(axis);
        let n = rim
            .iter()
            .cycle()
            .skip(i)
            .take_while(|v| v.0 == id)
            .take(rim.len())
            .count();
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
        if n < 2 || w >= PI {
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
        arcs.push(Arc {
            center: c - axis * h,
            radius: wall.radius,
            radial: (p - c).normalize(),
            sweep: w,
        });
    }
    (seen.len() == walls.len()).then_some((arcs, axis, h))
}

fn round(arcs: &[Arc], axis: Vec3, r: f64) -> Option<Vec<Arc>> {
    let mut centers = Vec::new();
    let n = arcs.len();
    for (i, b) in arcs.iter().enumerate() {
        let a = &arcs[(i + n - 1) % n];
        let p = b.center + b.radial * b.radius;
        if b.radius <= r + EPS || turn(p - a.center, p - b.center, axis) >= -1e-7 {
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

pub(super) fn build(b: &BRepSolid, r: f64) -> Option<BRepSolid> {
    let (arcs, axis, h) = profile(b)?;
    if h <= 2. * r + EPS || r <= EPS {
        return None;
    }
    let rounded = round(&arcs, axis, r)?;
    let mut t = Topology::new();
    let mut g = GeometryStore::new();
    let mut rows = Vec::<[VertexId; 4]>::new();
    let mut spans = Vec::new();
    for a in &rounded {
        let tangent = axis.cross(a.radial);
        let major = a.radius - r * a.sweep.signum();
        let first = rows.len();
        // Keep all four rails in angular lockstep. These subdivisions
        // seed tessellation along the arc even at low cross-section LOD.
        let count = ((384. * a.sweep.abs() / TAU).ceil() as usize).max(4);
        for i in 0..count {
            let u = a.sweep * i as f64 / count as f64;
            let dir = a.radial * u.cos() + tangent * u.sin();
            let cap = a.center + dir * major;
            let wall = a.center + dir * a.radius;
            rows.push(
                [cap, wall + axis * r, wall + axis * (h - r), cap + axis * h]
                    .map(|p| t.add_vertex(p)),
            );
        }
        spans.push(first..=rows.len());
    }
    let mut pending = HashMap::<(VertexId, VertexId), HalfEdgeId>::new();
    let mut faces = Vec::new();
    let mut face = |ids: Vec<VertexId>, s, orient| -> Option<()> {
        let hes: Vec<_> = ids.iter().map(|&id| t.add_half_edge(id)).collect();
        let ring = t.add_loop(&hes);
        faces.push(t.add_face(ring, s, orient));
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
    for (a, range) in rounded.iter().zip(spans) {
        let major = a.radius - r * a.sweep.signum();
        let ref_dir = Dir3::new_normalize(a.radial);
        for k in 0..3 {
            let ids = range
                .clone()
                .map(|i| rows[i % rows.len()][k])
                .chain(range.clone().rev().map(|i| rows[i % rows.len()][k + 1]))
                .collect();
            let mut orient = Orientation::Forward;
            let s = if k == 1 {
                if a.sweep < 0. {
                    orient = Orientation::Reversed;
                }
                g.add_surface(Box::new(CylinderSurface {
                    center: a.center,
                    axis: Dir3::new_normalize(axis),
                    ref_dir,
                    radius: a.radius,
                }))
            } else {
                let bottom = k == 0;
                g.add_surface(Box::new(TorusSurface {
                    center: a.center + axis * if bottom { r } else { h - r },
                    axis: Dir3::new_normalize(if bottom { -axis } else { axis }),
                    ref_dir,
                    major_radius: major,
                    minor_radius: r,
                }))
            };
            face(ids, s, orient)?;
        }
    }
    for k in [0, 3] {
        let mut ids: Vec<_> = rows.iter().map(|v| v[k]).collect();
        if k == 0 {
            ids.reverse();
        }
        let p = arcs[0].center + axis * if k == 0 { 0. } else { h };
        let s = g.add_surface(Box::new(Plane::from_normal(
            p,
            if k == 0 { -axis } else { axis },
        )));
        face(ids, s, Orientation::Forward)?;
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
