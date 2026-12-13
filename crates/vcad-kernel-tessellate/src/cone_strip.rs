//! Triangulate a conical graph over a trim rectangle using its moving
//! boundary nodes. A generator projects to a ray of constant y / height.
//! Connecting the chains in generator order keeps chords near the surface
//! without adding fixed-UV samples that slide when the apex moves.
use super::TriangleMesh;
use vcad_kernel_geom::{ConeSurface, GeometryStore, Plane};
use vcad_kernel_math::Point3;
use vcad_kernel_topo::{FaceId, Topology};

pub(super) fn strip(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    c: &ConeSurface,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[face_id];
    if topo.trim_stations.is_empty() || !face.inner_loops.is_empty() {
        return None;
    }
    let ids = topo.loop_vertices(face.outer_loop);
    let corners: Vec<_> = ids
        .iter()
        .enumerate()
        .filter_map(|(i, id)| (!topo.trim_stations.contains_key(id)).then_some(i))
        .collect();
    let &[0, b, d, e] = corners.as_slice() else {
        return None;
    };
    let n = ids.len();
    if b < 2 || d - b < 2 || e - d != b || n - e != d - b {
        return None;
    }
    let ([_, right], _) = topo.trim_stations[&ids[1]];
    let z = *c.axis.as_ref();
    let plane = geom.surfaces[topo.faces.get(right)?.surface_index]
        .as_any()
        .downcast_ref::<Plane>()?;
    let y = *plane.normal_dir.as_ref();
    if y.dot(z).abs() > 1e-12 {
        return None;
    }
    let x = y.cross(z);
    let points: Vec<_> = ids.iter().map(|&id| topo.vertices[id].point).collect();
    let local = |i: usize| {
        let v = points[i] - c.apex;
        (v.dot(y), v.dot(z))
    };
    let (lo, bottom) = local(0);
    let (hi, top) = local(d);
    if (local(b).0 - hi).abs() > 1e-8
        || (local(e).0 - lo).abs() > 1e-8
        || !(hi > lo && top > bottom && bottom > 0.)
    {
        return None;
    }
    let mut mesh = TriangleMesh::new();
    let mut angles = Vec::with_capacity(n);
    for (i, &p) in points.iter().enumerate() {
        let (v, h) = local(i);
        let delta = p - c.apex;
        let radial = delta - z * h;
        let err = (radial.norm() - h * c.half_angle.tan()).abs();
        let side = if i <= b {
            (h - bottom).abs()
        } else if i <= d {
            (v - hi).abs()
        } else if i <= e {
            (h - top).abs()
        } else {
            (v - lo).abs()
        };
        if !(err < 1e-8 && side < 1e-8 && delta.dot(x) > 0.) {
            return None;
        }
        angles.push(v.atan2(delta.dot(x)));
        let normal = (radial * (c.half_angle.cos() / radial.norm()) - z * c.half_angle.sin())
            * if reversed { -1. } else { 1. };
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals
            .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
    }
    // Split at the two extreme rays. The lower chain runs in loop
    // order, the upper chain in reverse. Each step takes one boundary
    // edge. Never advance either chain all the way to the final corner
    // until its neighbour can also reach it.
    let start = if lo < 0. { 0 } else { e };
    let end = if hi > 0. { b } else { d };
    let next = |i: usize| (i + 1) % n;
    let prev = |i: usize| (i + n - 1) % n;
    let tri = |i: usize, j: usize, k: usize| -> Option<[u32; 3]> {
        let a = points[j] - points[i];
        let b = points[k] - points[i];
        if a.cross(b).dot(x) <= 1e-14 {
            return None;
        }
        let mut indices = [i as u32, j as u32, k as u32];
        if reversed {
            indices.swap(1, 2);
        }
        Some(indices)
    };
    let (mut i, mut j) = (next(start), prev(start));
    mesh.indices.extend(tri(start, i, j)?);
    while next(i) != end || prev(j) != end {
        let (a, b) = (next(i), prev(j));
        if angles[a] <= angles[i] || angles[b] <= angles[j] {
            return None;
        }
        if b == end || (a != end && angles[i] + angles[a] <= angles[j] + angles[b]) {
            mesh.indices.extend(tri(i, a, j)?);
            i = a;
        } else {
            mesh.indices.extend(tri(i, b, j)?);
            j = b;
        }
    }
    mesh.indices.extend(tri(i, end, j)?);
    if let Some(out) = precise {
        out.extend(points);
    }
    Some(mesh)
}
