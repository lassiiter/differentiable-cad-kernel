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
    if !reversed && face.inner_loops.len() > 1 {
        return stacked(topo, face_id, c, params, precise);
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
            mesh,
        }
        .complete(start, end, Grid::new(topo, face_id, c, params)?, precise);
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
    mesh: TriangleMesh,
}

impl Opening<'_> {
    fn complete(
        mut self,
        start: usize,
        end: usize,
        grid: Grid,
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
        if (axis + x).norm() > 1e-8 {
            return None;
        }
        let [bottom, top] = grid.rims;
        for ((h, radial), ring) in rims.into_iter().zip([&bottom, &top]) {
            let r = radial.norm();
            if (r - h * c.half_angle.tan()).abs() > 1e-8 {
                return None;
            }
            for &a in &ring.angles {
                let v = x * a.cos() + y * a.sin();
                let p = c.apex + z * h + v * r;
                let normal = v * c.half_angle.cos() - z * c.half_angle.sin();
                self.points.push(p);
                self.mesh
                    .vertices
                    .extend([p.x as f32, p.y as f32, p.z as f32]);
                self.mesh
                    .normals
                    .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
            }
        }
        let len = bottom.angles.len();
        let lower = |i: usize| n + i % len;
        let upper = |i: usize| n + len + i % top.angles.len();
        let left = bottom.knots.first()?.1;
        let right = bottom.knots.last()?.1;
        let far = top.knots.last()?.1;
        if left != top.knots.first()?.1 || len - right != top.angles.len() - far {
            return None;
        }
        // At each extreme the complete generator is split by the opening
        // vertex. Split the adjacent quadrilateral into three triangles,
        // avoiding a zero-area triangle along the generator itself.
        for i in 0..left - 1 {
            self.triangle(lower(i), lower(i + 1), upper(i))?;
            self.triangle(lower(i + 1), upper(i + 1), upper(i))?;
        }
        self.triangle(lower(left - 1), lower(left), start)?;
        self.triangle(lower(left - 1), start, upper(left - 1))?;
        self.triangle(upper(left - 1), start, upper(left))?;
        self.triangle(lower(right), lower(right + 1), end)?;
        self.triangle(lower(right + 1), upper(far + 1), end)?;
        self.triangle(upper(far + 1), upper(far), end)?;
        for i in 1..len - right {
            self.triangle(lower(right + i), lower(right + i + 1), upper(far + i))?;
            self.triangle(lower(right + i + 1), upper(far + i + 1), upper(far + i))?;
        }
        for (ring, base, reverse) in [(&bottom, n, false), (&top, n + len, true)] {
            for pair in ring.knots.windows(2) {
                let (i, l) = pair[0];
                let (j, r) = pair[1];
                let mut add = |a, b, c| {
                    if reverse {
                        self.triangle(a, c, b)
                    } else {
                        self.triangle(a, b, c)
                    }
                };
                // Keep any tightly spaced trim vertices omitted on
                // the smaller cap. Fan from the outermost ray.
                if i + j < ring.chain.len() {
                    add(base + l, base + r, ring.chain[j])?;
                    for k in i..j {
                        add(base + l, ring.chain[k + 1], ring.chain[k])?;
                    }
                } else {
                    add(base + l, base + r, ring.chain[i])?;
                    for k in i..j {
                        add(base + r, ring.chain[k + 1], ring.chain[k])?;
                    }
                }
            }
        }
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
}

// Direction of a cap node projected from a trim node. Intermediate
// stations turn from the nearest transverse diameter towards the trim.
#[derive(Clone, Copy)]
struct Direction {
    station: usize,
    weight: f64,
    offset: f64,
}
struct Rim {
    angles: Vec<f64>,
    rays: Vec<(usize, Direction)>,
    diameter: [usize; 2],
    // Local indices into the aperture and into this rim, respectively.
    chain: Vec<usize>,
    knots: Vec<(usize, usize)>,
}

impl Rim {
    fn new(
        chain: Vec<usize>,
        angles: &[f64],
        radius: f64,
        quarter: usize,
        bridge: [usize; 2],
    ) -> Self {
        use std::f64::consts::{FRAC_PI_2 as HALF, PI};
        let [nl, nr] = bridge;
        let mut rim = Self {
            angles: Vec::new(),
            rays: Vec::new(),
            diameter: [quarter, 0],
            chain,
            knots: Vec::new(),
        };
        for j in 0..=quarter {
            rim.angles.push(-PI + HALF * j as f64 / quarter as f64);
        }
        let last = rim.chain.len() - 1;
        for j in 1..nl {
            rim.project(0, j as f64 / nl as f64, -HALF, angles);
        }
        // Adjacent stations of an almost axial trace can project to
        // indistinguishable points. Keep both extreme directions, then
        // group intervals shorter than the point-welding tolerance.
        let start = angles[rim.chain[0]];
        let end = angles[rim.chain[last]];
        let gap = (0.003 / radius).min((end - start) / 2.);
        let mut prev = start;
        for i in 0..=last {
            let angle = angles[rim.chain[i]];
            if i != 0 && i != last && (angle - prev < gap || end - angle < gap) {
                continue;
            }
            rim.knots.push((i, rim.angles.len()));
            rim.project(i, 1., 0., angles);
            prev = angle;
        }
        for j in 1..nr {
            rim.project(last, 1. - j as f64 / nr as f64, HALF, angles);
        }
        rim.diameter[1] = rim.angles.len();
        for j in 0..quarter {
            rim.angles.push(HALF + HALF * j as f64 / quarter as f64);
        }
        rim
    }

    fn project(&mut self, i: usize, weight: f64, limit: f64, angles: &[f64]) {
        let station = self.chain[i];
        let offset = (1. - weight) * limit;
        self.rays.push((
            self.angles.len(),
            Direction {
                station,
                weight,
                offset,
            },
        ));
        self.angles.push(angles[station] * weight + offset);
    }
}

struct Grid {
    n: usize,
    rims: [Rim; 2],
    heights: [f64; 2],
}

impl Grid {
    fn new(
        t: &Topology,
        wall: FaceId,
        c: &ConeSurface,
        params: &super::TessellationParams,
    ) -> Option<Self> {
        if t.trim_stations.is_empty() || t.faces.len() != 8 {
            return None;
        }
        let face = &t.faces[wall];
        let &[hole] = face.inner_loops.as_slice() else {
            return None;
        };
        let seam = t.loop_vertices(face.outer_loop);
        let &[a, b, d, e] = seam.as_slice() else {
            return None;
        };
        if a != b || d != e || a == d {
            return None;
        }
        let axis = *c.axis.as_ref();
        let delta = |v: vcad_kernel_topo::VertexId| t.vertices[v].point - c.apex;
        let height = |v| delta(v).dot(axis);
        let mut heights = [height(a), height(d)];
        heights.sort_by(f64::total_cmp);
        let x = (axis * height(a) - delta(a)).normalize();
        let y = axis.cross(x);
        let mut ids = t.loop_vertices(hole);
        ids.reverse();
        let n = ids.len();
        let low = ids
            .iter()
            .map(|&id| height(id))
            .fold(f64::INFINITY, f64::min);
        let first = (0..n).find(|&i| {
            !t.trim_stations.contains_key(&ids[i])
                && (height(ids[i]) - low).abs() < 1e-8
                && (height(ids[(i + 1) % n]) - low).abs() < 1e-8
        })?;
        ids.rotate_left(first);
        let mut angles = Vec::new();
        for id in &ids {
            let v = delta(*id);
            if v.dot(x) <= 0. {
                return None;
            }
            angles.push(v.dot(y).atan2(v.dot(x)));
        }
        let corners: Vec<_> = (0..n)
            .filter(|&i| !t.trim_stations.contains_key(&ids[i]))
            .collect();
        let &[0, b, d, e] = corners.as_slice() else {
            return None;
        };
        let mut bottom: Vec<_> = (0..=b).collect();
        let mut top: Vec<_> = (d..=e).rev().collect();
        if angles[0] < 0. {
            top.splice(..0, std::iter::once(0).chain((e + 1..n).rev()));
        } else {
            bottom.splice(..0, e..n);
        }
        if angles[b] > 0. {
            top.extend((b..d).rev());
        } else {
            bottom.extend(b + 1..=d);
        }
        for chain in [&bottom, &top] {
            if chain.windows(2).any(|w| angles[w[1]] <= angles[w[0]]) {
                return None;
            }
        }
        let radii = heights.map(|h| h * c.half_angle.tan());
        let quarter = (params.circle_segments_for_radius(radii[1]) as usize)
            .div_ceil(4)
            .max(96);
        // Only the front semicircle has variable angular coverage.
        // Bound the normal change between its rays and choose counts
        // in groups so small edits ordinarily preserve correspondence.
        use std::f64::consts::{FRAC_PI_2 as HALF, PI};
        let count = |span: f64| {
            let target = (span * 768. / PI / 16.).ceil() as usize * 16;
            target.min((span * radii[0] / 0.003) as usize).max(1)
        };
        let bridge = [
            count(HALF + angles[bottom[0]]),
            count(HALF - angles[*bottom.last()?]),
        ];
        let rims = [
            Rim::new(bottom, &angles, radii[0], quarter, bridge),
            Rim::new(top, &angles, radii[1], quarter, bridge),
        ];
        Some(Self { n, rims, heights })
    }
}

pub(super) fn cap_angles(
    t: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    params: &super::TessellationParams,
) -> Option<Vec<f64>> {
    if t.trim_stations.is_empty() {
        return None;
    }
    let first = t.loops[t.faces[id].outer_loop].half_edge;
    let twin = t.half_edges[first].twin?;
    let wall = t.loops[t.half_edges[twin].loop_id?].face?;
    let c = geom.surfaces[t.faces[wall].surface_index]
        .as_any()
        .downcast_ref::<ConeSurface>()?;
    let grid = Grid::new(t, wall, c, params)?;
    let h = (t.vertices[t.half_edges[first].origin].point - c.apex).dot(*c.axis.as_ref());
    let [a, b] = grid.rims;
    use std::f64::consts::PI;
    if (h - grid.heights[0]).abs() < 1e-8 {
        Some(
            std::iter::once(0.)
                .chain(a.angles[1..].iter().rev().map(|v| PI - v))
                .collect(),
        )
    } else {
        Some(b.angles.iter().map(|v| v + PI).collect())
    }
}

pub(super) fn register(
    brep: &vcad_kernel_primitives::BRepSolid,
    wall: FaceId,
    params: &super::TessellationParams,
    local: &[u32],
    out: &mut Vec<super::frozen::ConeRay>,
) {
    let t = &brep.topology;
    if t.trim_stations.is_empty() {
        return;
    }
    let Some(c) = brep.geometry.surfaces[t.faces[wall].surface_index]
        .as_any()
        .downcast_ref::<ConeSurface>()
    else {
        return;
    };
    let Some(grid) = Grid::new(t, wall, c, params) else {
        return;
    };
    if grid.n + grid.rims.iter().map(|r| r.angles.len()).sum::<usize>() != local.len() {
        return;
    }
    let mut base = grid.n;
    for rim in grid.rims {
        let [l, r] = rim.diameter;
        for (i, d) in rim.rays {
            out.push(super::frozen::ConeRay {
                node: local[base + i] as usize,
                inputs: [base + l, base + r, base, d.station].map(|j| local[j] as usize),
                weight: d.weight,
                offset: d.offset,
            });
        }
        base += rim.angles.len();
    }
}

pub(super) fn rim_radius(t: &Topology, ring: vcad_kernel_topo::LoopId, c: &ConeSurface) -> f64 {
    let z = *c.axis.as_ref();
    t.loop_half_edges(ring)
        .map(|he| {
            let d = t.vertices[t.half_edges[he].origin].point - c.apex;
            (d.dot(z) * c.half_angle.tan()).abs()
        })
        .fold(0., f64::max)
}

// Keep the circular sag below 5e-5 of radius on both sides of a thin
// tapered wall. Both cones and every adjacent cap need the same floor.
pub(super) fn rim_params(
    t: &Topology,
    geom: &GeometryStore,
    mut params: super::TessellationParams,
) -> super::TessellationParams {
    // On a plain frustum the two disk radii differ, but both disks
    // have to match the larger ring used by the wall. Keep tolerance
    // requests live for other surfaces and for interior refinement.
    if params.chord_tolerance.is_some() && t.faces.len() == 3 {
        for face in t.faces.values() {
            let Some(c) = geom.surfaces[face.surface_index]
                .as_any()
                .downcast_ref::<ConeSurface>()
            else {
                continue;
            };
            let radius = rim_radius(t, face.outer_loop, c);
            params.circle_segments = params.circle_segments_for_radius(radius);
        }
    }
    if !t.trim_stations.is_empty()
        && t.faces.values().any(|f| {
            f.inner_loops.len() >= 2 && geom.surfaces[f.surface_index].as_any().is::<ConeSurface>()
        })
    {
        params.circle_segments = params.circle_segments.max(320);
    }
    params
}

// Several disjoint openings stacked along the axis. The trim edges
// already have material coordinates on the adjacent planar faces.
// Share those vertices, including the stations on the hyperbolas,
// and use the cap circles for the rest of the wall.
fn stacked(
    t: &Topology,
    id: FaceId,
    c: &ConeSurface,
    params: &super::TessellationParams,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    use std::f64::consts::{PI, TAU};
    let face = &t.faces[id];
    let seam = t.loop_vertices(face.outer_loop);
    let &[a, b, d, e] = seam.as_slice() else {
        return None;
    };
    if a != b || d != e || a == d {
        return None;
    }
    let z = *c.axis.as_ref();
    let delta = |v: vcad_kernel_topo::VertexId| t.vertices[v].point - c.apex;
    let height = |v| delta(v).dot(z);
    let mut heights = [height(a), height(d)];
    heights.sort_by(f64::total_cmp);
    let [low, high] = heights;
    if low <= 0. || high <= low {
        return None;
    }
    let x = (z * height(a) - delta(a)).normalize();
    let y = z.cross(x);
    let slope = c.half_angle.tan();
    if [a, d]
        .into_iter()
        .any(|v| (delta(v) - z * height(v) + x * (height(v) * slope)).norm() > 1e-8)
    {
        return None;
    }
    let count = params.circle_segments_for_radius(high * slope) as usize;
    if count < 8 || count != params.circle_segments_for_radius(low * slope) as usize {
        return None;
    }
    let mut mesh = TriangleMesh::new();
    let mut points = Vec::new();
    let mut emit = |p: Point3, angle: f64| {
        points.push(p);
        let radial = x * angle.cos() + y * angle.sin();
        let n = radial * c.half_angle.cos() - z * c.half_angle.sin();
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals.extend([n.x as f32, n.y as f32, n.z as f32]);
    };
    let pitch = TAU / count as f64;
    for h in heights {
        for j in 0..count {
            let angle = j as f64 * pitch - PI;
            emit(
                c.apex + z * h + (x * angle.cos() + y * angle.sin()) * (h * slope),
                angle,
            );
        }
    }
    let mut holes = Vec::new();
    // Bracket each side independently. A symmetric envelope leaves a
    // wide fan on the narrow side of an offset opening, biasing the
    // lateral moments even when both boundary curves are exact.
    let mut left_span = 0.0_f64;
    let mut right_span = 0.0_f64;
    let mut base = count * 2;
    for &hole in &face.inner_loops {
        let mut ids = t.loop_vertices(hole);
        ids.reverse();
        let n = ids.len();
        let bottom = ids.iter().map(|&v| height(v)).fold(f64::INFINITY, f64::min);
        let first = (0..n).find(|&i| {
            !t.trim_stations.contains_key(&ids[i])
                && (height(ids[i]) - bottom).abs() < 1e-8
                && (height(ids[(i + 1) % n]) - bottom).abs() < 1e-8
        })?;
        ids.rotate_left(first);
        let corners: Vec<_> = (0..n)
            .filter(|&i| !t.trim_stations.contains_key(&ids[i]))
            .collect();
        let &[0, b, d, e] = corners.as_slice() else {
            return None;
        };
        let top = height(ids[d]);
        let left = delta(ids[0]).dot(y);
        let right = delta(ids[b]).dot(y);
        if !(bottom > low && top > bottom && high > top && left < 0. && right > 0.) {
            return None;
        }
        for (i, &v) in ids.iter().enumerate() {
            let r = delta(v);
            let h = height(v);
            let u = r.dot(x);
            let w = r.dot(y);
            let err = if i <= b {
                h - bottom
            } else if i <= d {
                w - right
            } else if i <= e {
                h - top
            } else {
                w - left
            };
            if u <= 0. || err.abs() > 1e-8 || (u.hypot(w) - h * slope).abs() > 1e-8 {
                return None;
            }
            let angle = w.atan2(u);
            left_span = left_span.max(-angle);
            right_span = right_span.max(angle);
            emit(t.vertices[v].point, angle);
        }
        let idx = |i: usize| base + i % n;
        let lower: Vec<_> = (0..=b).map(idx).collect();
        let upper: Vec<_> = (d..=e).rev().map(idx).collect();
        let left: Vec<_> = (e..=n).rev().map(idx).collect();
        let right: Vec<_> = (b..=d).map(idx).collect();
        holes.push((bottom, top, lower, upper, left, right));
        base += n;
    }
    holes.sort_by(|a, b| a.0.total_cmp(&b.0));
    if holes.windows(2).any(|w| w[0].1 >= w[1].0) {
        return None;
    }
    let margin = |span: f64| ((PI - span) / pitch - 1e-8_f64).floor() as usize;
    let l = margin(left_span);
    let r = count - margin(right_span);
    if l == 0 || r >= count || l >= r {
        return None;
    }
    let mut tri = |i: usize, j: usize, k: usize| -> Option<()> {
        let [a, b, d] = [i, j, k].map(|s| points[s]);
        let mid = (a - c.apex) + (b - c.apex) + (d - c.apex);
        if (b - a).cross(d - a).dot(mid - z * mid.dot(z)) <= 0. {
            return None;
        }
        mesh.indices.extend([i as u32, j as u32, k as u32]);
        Some(())
    };
    for i in (0..l).chain(r..count) {
        let j = (i + 1) % count;
        tri(i, j, i + count)?;
        tri(j, j + count, i + count)?;
    }
    let mut lower: Vec<_> = (l..=r).collect();
    let mut left = vec![l];
    let mut right = vec![r];
    {
        // A prism cuts every row at the same two transverse positions.
        // Estimate those positions once on the smallest trim ring,
        // using the center of each half interval. Project that one pair
        // onto all other rows. Rounding each row independently can flip
        // many diagonals as the tool slides within the same two intervals.
        // These estimates affect connectivity only.
        let first_height = holes.first()?.0;
        let bound = |angle: f64| {
            let step = pitch * 0.5;
            let center = ((angle / step).floor() + 0.5) * step;
            center.min(PI * 0.5).sin() * first_height
        };
        let span = (-bound(left_span), bound(right_span));
        let midpoints = |row: &[usize]| {
            let angle = |i: usize| {
                let d = points[i] - c.apex;
                d.dot(y).atan2(d.dot(x))
            };
            let n = row.len() - 1;
            let h = (points[row[0]] - c.apex).dot(z);
            let (first, last) = (span.0 / h, span.1 / h);
            (0..n)
                .map(|k| {
                    if row[0] < 2 * count {
                        (angle(row[k]) + angle(row[k + 1])) * 0.5
                    } else {
                        let f = (k as f64 + 0.5) / n as f64;
                        (first * (1. - f) + last * f).clamp(-1., 1.).asin()
                    }
                })
                .collect::<Vec<_>>()
        };
        let mut band = |a: &[usize], b: &[usize]| -> Option<()> {
            let bottom = midpoints(a);
            let top = midpoints(b);
            let (mut i, mut j) = (0, 0);
            while i < bottom.len() || j < top.len() {
                // Break equal-angle ties in opposite directions on the
                // two sides to preserve mirror symmetry.
                if j == top.len()
                    || (i < bottom.len()
                        && (bottom[i] < top[j] - 1e-12
                            || ((bottom[i] - top[j]).abs() <= 1e-12 && bottom[i] < 0.)))
                {
                    tri(a[i], a[i + 1], b[j])?;
                    i += 1;
                } else {
                    tri(a[i], b[j + 1], b[j])?;
                    j += 1;
                }
            }
            Some(())
        };
        for (_, _, bottom, top, a, b) in holes {
            band(&lower, &bottom)?;
            lower = top;
            left.extend(a);
            right.extend(b);
        }
        let upper: Vec<_> = (l + count..=r + count).collect();
        band(&lower, &upper)?;
    }
    for w in left.windows(2) {
        tri(w[0], w[1], l + count)?;
    }
    for w in right.windows(2) {
        tri(w[1], w[0], r + count)?;
    }
    if let Some(out) = precise {
        out.extend(points);
    }
    Some(mesh)
}
