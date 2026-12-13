//! Triangulate a conical graph over a trim rectangle using its moving
//! boundary nodes. A generator projects to a ray of constant y / height.
//! Connecting the chains in generator order keeps chords near the surface
//! without adding fixed-UV samples that slide when the apex moves.
use super::TriangleMesh;
use vcad_kernel_geom::{ConeSurface, GeometryStore, Plane};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_topo::{FaceId, Topology};

pub(super) fn strip(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    c: &ConeSurface,
    params: &super::TessellationParams,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[face_id];
    if topo.trim_stations.is_empty() {
        return None;
    }
    let z = *c.axis.as_ref();
    let (ids, outer) = match face.inner_loops.as_slice() {
        [] => {
            let mut ids = topo.loop_vertices(face.outer_loop);
            if reversed {
                ids.reverse();
            }
            (ids, None)
        }
        &[hole] if !reversed => {
            let seam = topo.loop_vertices(face.outer_loop);
            let &[a, b, d, e] = seam.as_slice() else {
                return None;
            };
            if a != b || d != e || a == d {
                return None;
            }
            let mut ids = topo.loop_vertices(hole);
            ids.reverse();
            let h = |i: usize| (topo.vertices[ids[i]].point - c.apex).dot(z);
            let low = (0..ids.len()).map(h).fold(f64::INFINITY, f64::min);
            let first = (0..ids.len()).find(|&i| {
                !topo.trim_stations.contains_key(&ids[i])
                    && (h(i) - low).abs() < 1e-8
                    && (h((i + 1) % ids.len()) - low).abs() < 1e-8
            })?;
            ids.rotate_left(first);
            (ids, Some([topo.vertices[a].point, topo.vertices[d].point]))
        }
        _ => return None,
    };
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
    let plane = geom.surfaces[topo.faces.get(right)?.surface_index]
        .as_any()
        .downcast_ref::<Plane>()?;
    let mut y = *plane.normal_dir.as_ref();
    if y.cross(z).dot(topo.vertices[ids[0]].point - c.apex) < 0. {
        y = -y;
    }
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
    if let Some(outer) = outer {
        return Opening {
            cone: c,
            y,
            outer,
            points,
            angles,
            mesh,
        }
        .complete(start, end, [b, d, e], params, precise);
    }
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

// A periodic wall with one interior rectangular opening. The opening runs
// between two extreme rays. Join its lower and upper chains independently
// to the two cap circles. Two triangles close the transition to the full
// generators outside that interval. Use the cap seam to share every node.
struct Opening<'a> {
    cone: &'a ConeSurface,
    y: Vec3,
    outer: [Point3; 2],
    points: Vec<Point3>,
    angles: Vec<f64>,
    mesh: TriangleMesh,
}

impl Opening<'_> {
    fn complete(
        mut self,
        start: usize,
        end: usize,
        [b, d, e]: [usize; 3],
        params: &super::TessellationParams,
        precise: Option<&mut Vec<Point3>>,
    ) -> Option<TriangleMesh> {
        let c = self.cone;
        let z = *c.axis.as_ref();
        let y = self.y;
        let x = y.cross(z);
        let n = self.points.len();
        let mut rims = self.outer.map(|p| {
            let d = p - c.apex;
            let h = d.dot(z);
            (h, d - z * h)
        });
        rims.sort_by(|a, b| a.0.total_cmp(&b.0));
        let [(low, first), (high, last)] = rims;
        if low <= 0.
            || high <= low
            || self.points.iter().any(|p| {
                let h = (*p - c.apex).dot(z);
                h <= low || h >= high
            })
        {
            return None;
        }
        let axis = first.normalize();
        if (axis - last.normalize()).norm() > 1e-9 {
            return None;
        }
        let phase = axis.dot(y).atan2(axis.dot(x));
        let count = params.circle_segments_for_radius(first.norm()) as usize;
        if count < 3 || count != params.circle_segments_for_radius(last.norm()) as usize {
            return None;
        }
        let step = std::f64::consts::TAU / count as f64;
        let left = ((self.angles[start] - phase) / step - 1e-8).floor();
        let right = ((self.angles[end] - phase) / step + 1e-8).ceil();
        let width = (right - left) as usize;
        if width == 0 || width >= count {
            return None;
        }
        for (h, radial) in rims {
            let r = radial.norm();
            if (r - h * c.half_angle.tan()).abs() > 1e-8 {
                return None;
            }
            for j in 0..count {
                let a = phase + (left + j as f64) * step;
                let v = x * a.cos() + y * a.sin();
                let p = c.apex + z * h + v * r;
                let normal = v * c.half_angle.cos() - z * c.half_angle.sin();
                self.points.push(p);
                self.angles.push(a);
                self.mesh
                    .vertices
                    .extend([p.x as f32, p.y as f32, p.z as f32]);
                self.mesh
                    .normals
                    .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
            }
        }
        let lower = |i: usize| n + i % count;
        let upper = |i: usize| n + count + i % count;
        for k in width..count {
            self.triangle(lower(k), lower(k + 1), upper(k))?;
            self.triangle(lower(k + 1), upper(k + 1), upper(k))?;
        }
        self.triangle(lower(0), start, upper(0))?;
        self.triangle(lower(width), upper(width), end)?;
        // Along a nearly axial hyperbola, the closest angle on a
        // cap can be inside the cutout. Use the bracketing rim vertex
        // on the outside for the whole side to avoid inverted triangles.
        let left_corner = if start == 0 { upper(0) } else { lower(0) };
        let right_corner = if end == b { upper(width) } else { lower(width) };
        for i in e..n {
            self.triangle(i, left_corner, (i + 1) % n)?;
        }
        for i in b..d {
            self.triangle(i, right_corner, i + 1)?;
        }
        self.join(
            &(0..=width).map(lower).collect::<Vec<_>>(),
            &(0..=b).collect::<Vec<_>>(),
        )?;
        self.join(
            &(d..=e).rev().collect::<Vec<_>>(),
            &(0..=width).map(upper).collect::<Vec<_>>(),
        )?;
        if let Some(out) = precise {
            out.extend(self.points);
        }
        Some(self.mesh)
    }

    fn triangle(&mut self, i: usize, j: usize, k: usize) -> Option<()> {
        let [a, b, c] = [i, j, k].map(|q| self.points[q]);
        let z = *self.cone.axis.as_ref();
        let mid = (a - self.cone.apex) + (b - self.cone.apex) + (c - self.cone.apex);
        let radial = mid - z * mid.dot(z);
        if (b - a).cross(c - a).dot(radial) <= 0. {
            return None;
        }
        self.mesh.indices.extend([i as u32, j as u32, k as u32]);
        Some(())
    }

    fn join(&mut self, lower: &[usize], upper: &[usize]) -> Option<()> {
        let (mut i, mut j) = (0, 0);
        while i + 1 < lower.len() || j + 1 < upper.len() {
            let a = lower[i];
            let c = upper[j];
            let take = j + 1 == upper.len()
                || (i + 1 < lower.len()
                    && self.angles[a] + self.angles[lower[i + 1]]
                        <= self.angles[c] + self.angles[upper[j + 1]]);
            let b = if take {
                i += 1;
                lower[i]
            } else {
                j += 1;
                upper[j]
            };
            self.triangle(a, b, c)?;
        }
        Some(())
    }
}
