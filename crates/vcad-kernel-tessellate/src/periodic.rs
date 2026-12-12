//! Periodic, linearly extruded faces with two sampled trim rails.
//!
//! A general triangulation in (u,v) admits slanted, high-sag diagonals
//! across a long extrusion. Instead lift narrow strips along each rail
//! and join them with straight generators. Keep the original rim samples
//! so neighbouring faces need no change to their sampling schedules.
use super::{TessellationParams, TriangleMesh};
use vcad_kernel_geom::{GeometryStore, SurfaceKind};
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_topo::{FaceId, Topology};

struct Sample {
    p: Point3,
    uv: Point2,
    // Fraction around the profile from the shared seam.
    t: f64,
}

/// Indices increase in u along both rails. Choose the shorter span in
/// parameter space when joining rails with different sample counts.
fn join(lower: &[(f64, u32)], upper: &[(f64, u32)], out: &mut Vec<[u32; 3]>) {
    let (mut i, mut j) = (0, 0);
    while i + 1 < lower.len() || j + 1 < upper.len() {
        let a = lower[i].1;
        let c = upper[j].1;
        let advance = j + 1 == upper.len()
            || (i + 1 < lower.len()
                && (lower[i + 1].0 - upper[j].0).abs()
                    <= (upper[j + 1].0 - lower[i].0).abs() + 1e-10);
        let b = if advance {
            i += 1;
            lower[i].1
        } else {
            j += 1;
            upper[j].1
        };
        out.push([a, b, c]);
    }
}

pub(super) fn strip(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
    chart: Option<&mut Vec<Point2>>,
) -> Option<TriangleMesh> {
    strip_for(topo, geom, id, id, params, reversed, precise, chart)
}

#[allow(clippy::too_many_arguments)]
fn strip_for(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    target: FaceId,
    params: &TessellationParams,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
    chart: Option<&mut Vec<Point2>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[id];
    let surface = geom.surfaces[face.surface_index].as_ref();
    let cyl = surface.surface_type() == SurfaceKind::Cylinder;
    if !(cyl || surface.is_extruded_in_v())
        || !face.inner_loops.is_empty()
        || topo.loop_len(face.outer_loop) < 18
    {
        return None;
    }
    let edges: Vec<_> = topo.loop_half_edges(face.outer_loop).collect();
    let n = edges.len();
    let seam = edges
        .iter()
        .map(|&h| {
            let twin = topo.half_edges.get(topo.half_edges[h].twin?)?;
            Some(twin.loop_id? == face.outer_loop)
        })
        .collect::<Option<Vec<_>>>()?;
    let starts: Vec<_> = (0..n)
        .filter(|&i| !seam[i] && seam[(i + n - 1) % n])
        .collect();
    let &[a, b] = starts.as_slice() else {
        return None;
    };
    let ((u0, u1), (v0, v1)) = surface.domain();
    let period = u1 - u0;
    if !(period.is_finite() && period > 0.) {
        return None;
    }
    if !cyl
        && [v0, v1].iter().any(|&v| {
            (surface.evaluate(Point2::new(u1, v)) - surface.evaluate(Point2::new(u0, v))).norm()
                > 1e-8
        })
    {
        return None;
    }
    let point = |i| topo.vertices[topo.half_edges[edges[i]].origin].point;
    let anchor = super::frozen::invert_uv(surface, &point(a)).ok()?.x;
    let phase = |u: f64| (u - anchor).rem_euclid(period) / period;
    let at = |t: f64| u0 + (anchor - u0 + period * t).rem_euclid(period);
    let read = |start: usize| -> Option<Vec<Sample>> {
        let mut i = start;
        let mut rail = Vec::new();
        loop {
            // Use exactly the samples read by the cap. A planar end
            // may subdivide its arcs beyond the topology's resolution.
            let extra = super::edge_samples::edge_interior_samples(topo, geom, edges[i], params);
            if seam[i] && !extra.is_empty() {
                return None;
            }
            for p in std::iter::once(point(i)).chain(extra) {
                let uv = super::frozen::invert_uv(surface, &p).ok()?;
                if (surface.evaluate(uv) - p).norm() > 1e-7 {
                    return None;
                }
                rail.push(Sample {
                    p,
                    uv,
                    t: phase(uv.x),
                });
            }
            if seam[i] {
                break;
            }
            i = (i + 1) % n;
        }
        let last = rail.len() - 1;
        if last < 8
            || (rail[0].p - rail[last].p).norm() > 1e-8
            || rail[0].t.min(1. - rail[0].t) > 1e-8
        {
            return None;
        }
        if rail[1].t > 0.5 {
            rail.reverse();
        }
        rail[0].t = 0.;
        rail[last].t = 1.;
        if rail
            .windows(2)
            .any(|s| !(1e-10..0.125).contains(&(s[1].t - s[0].t)))
        {
            return None;
        }
        Some(rail)
    };
    let mut lo = read(a)?;
    let mut hi = read(b)?;
    if lo[0].uv.y > hi[0].uv.y {
        std::mem::swap(&mut lo, &mut hi);
    }
    // Discard only a redundant seam along a generator. A bent or
    // backtracking shared edge has its own geometry.
    let line = hi[0].p - lo[0].p;
    if line.norm() < 1e-7 {
        return None;
    }
    for i in 0..n {
        if seam[i] {
            let step = point((i + 1) % n) - point(i);
            let prev = (i + n - 1) % n;
            if step.dot(line).abs() < 1e-14 * line.norm_squared()
                || (seam[prev] && step.dot(point(i) - point(prev)) <= 0.)
            {
                return None;
            }
            let d = point(i) - lo[0].p;
            let t = d.dot(line) / line.norm_squared();
            if !(-1e-9..=1. + 1e-9).contains(&t) || (d - line * t).norm() > 1e-7 {
                return None;
            }
        }
    }
    let range = |r: &[Sample]| {
        r.iter().fold((f64::MAX, f64::MIN), |(a, b), s| {
            (a.min(s.uv.y), b.max(s.uv.y))
        })
    };
    let (a, b) = range(&lo);
    let (c, d) = range(&hi);
    if c - b < 1e-7 * (d - a) || (cyl && (b - a).max(d - c) < 1e-7 * (d - a)) {
        return None;
    }
    if !cyl {
        if let Some(grid) = paired(topo, geom, id, target, params, &lo, &hi, at) {
            let s = geom.surfaces[topo.faces[target].surface_index].as_ref();
            let mut mesh = TriangleMesh::new();
            for (p, w) in grid.points.iter().zip(&grid.chart) {
                let n = *s.normal(*w);
                let n = if reversed { -n } else { n };
                mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
                mesh.normals.extend([n.x as f32, n.y as f32, n.z as f32]);
            }
            for [a, b, c] in grid.triangles {
                mesh.indices
                    .extend(if reversed { [a, c, b] } else { [a, b, c] });
            }
            if let Some(p) = precise {
                p.extend(grid.points);
            }
            if let Some(q) = chart {
                q.extend(grid.chart);
            }
            return Some(mesh);
        }
    }
    if target != id {
        return None;
    }
    let interp = |rail: &[Sample], t: f64| {
        let i = rail.partition_point(|s| s.t <= t);
        let (l, r) = (&rail[i - 1], &rail[i]);
        l.uv.y + (r.uv.y - l.uv.y) * ((t - l.t) / (r.t - l.t))
    };
    let mut pts = Vec::new();
    let mut uv = Vec::new();
    let mut add = |p, w| {
        let id = pts.len() as u32;
        pts.push(p);
        uv.push(w);
        id
    };
    let mut tris = Vec::new();
    let close = |rail: &mut Vec<(f64, u32)>| rail.push((1., rail[0].1));
    let mut prev: Vec<_> = lo[..lo.len() - 1]
        .iter()
        .map(|s| (s.t, add(s.p, s.uv)))
        .collect();
    close(&mut prev);
    let mut count = 4 * params.circle_segments.clamp(24, super::EXPLICIT_SEG_CEIL) as usize;
    // Parameter speed can vary on a spline. Respect explicit sag and
    // normal-angle controls also between its non-uniform knot spans.
    let chord = params.chord_tolerance.filter(|&d| d > 0. && d.is_finite());
    let angle = params
        .angular_tolerance
        .filter(|&d| d > 0. && d.is_finite());
    while (chord.is_some() || angle.is_some()) && count < 4 * super::EXPLICIT_SEG_CEIL as usize {
        let eval = |i: f64| Point2::new(at(i / count as f64), lo[0].uv.y);
        if (0..count).all(|i| {
            let (w0, w1) = (eval(i as f64), eval((i + 1) as f64));
            chord.is_none_or(|d| {
                let mid = surface.evaluate(eval(i as f64 + 0.5));
                let p = surface.evaluate(w0);
                (mid - (p + (surface.evaluate(w1) - p) * 0.5)).norm() <= d
            }) && angle.is_none_or(|a| {
                surface
                    .normal(w0)
                    .as_ref()
                    .dot(*surface.normal(w1).as_ref())
                    >= a.min(std::f64::consts::PI).cos()
            })
        }) {
            break;
        }
        count = (2 * count).min(4 * super::EXPLICIT_SEG_CEIL as usize);
    }
    let layers = params.height_segments.clamp(1, 128);
    let inset = 0.01;
    for j in 0..=layers {
        let f = inset + (1. - 2. * inset) * j as f64 / layers as f64;
        let mut row = Vec::new();
        for i in 0..count {
            let t = i as f64 / count as f64;
            let v = interp(&lo, t) * (1. - f) + interp(&hi, t) * f;
            let w = Point2::new(at(t), v);
            row.push((t, add(surface.evaluate(w), w)));
        }
        close(&mut row);
        join(&prev, &row, &mut tris);
        prev = row;
    }
    let mut last: Vec<_> = hi[..hi.len() - 1]
        .iter()
        .map(|s| (s.t, add(s.p, s.uv)))
        .collect();
    close(&mut last);
    join(&prev, &last, &mut tris);
    let mut mesh = TriangleMesh::new();
    let normals: Vec<_> = uv.iter().map(|&w| *surface.normal(w)).collect();
    for (&p, &normal) in pts.iter().zip(&normals) {
        let q = if reversed { -normal } else { normal };
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals.extend([q.x as f32, q.y as f32, q.z as f32]);
    }
    for [a, b, c] in tris {
        let [x, y, z] = [a, b, c].map(|i| pts[i as usize]);
        let dot = (y - x).cross(z - x).dot(normals[a as usize]);
        if !dot.is_finite() || dot <= 1e-16 {
            return None;
        }
        mesh.indices
            .extend(if reversed { [a, c, b] } else { [a, b, c] });
    }
    if let Some(p) = precise {
        p.extend(pts);
    }
    if let Some(w) = chart {
        w.extend(uv);
    }
    Some(mesh)
}

/// A planar spline cap bounded by the end of a spline extrusion.
/// Reuse all shared boundary points. The area test proves the centre
/// sees every edge of the simple loop before accepting the fan.
pub(super) fn cap(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
    mut chart: Option<&mut Vec<Point2>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[id];
    let s = geom.surfaces[face.surface_index].as_ref();
    if !face.inner_loops.is_empty()
        || topo.loop_len(face.outer_loop) < 12
        || !s.is_extruded_in_v()
        || !s.has_linear_boundary()
    {
        return None;
    }
    let mut wall = None;
    for e in topo.loop_half_edges(face.outer_loop) {
        let mate = topo.half_edges.get(topo.half_edges[e].twin?)?;
        let other = topo.loops.get(mate.loop_id?)?.face?;
        if other == id || wall.is_some_and(|w| w != other) {
            return None;
        }
        wall = Some(other);
    }
    let side = geom.surfaces.get(topo.faces.get(wall?)?.surface_index)?;
    if !side.is_extruded_in_v() || side.has_linear_boundary() {
        return None;
    }
    if let Some(mesh) = strip_for(
        topo,
        geom,
        wall?,
        id,
        params,
        reversed,
        precise.as_deref_mut(),
        chart.as_deref_mut(),
    ) {
        return Some(mesh);
    }
    let mut pts = super::loop_points(topo, geom, face.outer_loop, params);
    let n = pts.len();
    if n != topo.loop_len(face.outer_loop) {
        return None;
    }
    let mut coords = Vec::new();
    let ((a, b), (c, d)) = s.domain();
    let midpoint = Point2::new((a + b) * 0.5, (c + d) * 0.5);
    for p in &pts {
        let w = super::frozen::invert_uv(s, p).ok()?;
        if (s.evaluate(w) - p).norm() > 1e-8 {
            return None;
        }
        coords.push(w);
    }
    let center = s.evaluate(midpoint);
    let normal = *s.normal(midpoint) * if reversed { -1. } else { 1. };
    let mut mesh = TriangleMesh::new();
    for i in 0..n {
        let j = (i + 1) % n;
        let area = (pts[i] - center).cross(pts[j] - center).dot(normal);
        if !area.is_finite() || area <= 1e-14 {
            return None;
        }
        mesh.indices.extend([i as u32, j as u32, n as u32]);
    }
    pts.push(center);
    coords.push(midpoint);
    for p in &pts {
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals
            .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
    }
    if let Some(p) = precise {
        p.extend(pts);
    }
    if let Some(w) = chart {
        w.extend(coords);
    }
    Some(mesh)
}

/// A closed extrusion with matching plane caps can carry the *same*
/// subdivided polygon across its entire height. Retain every imported
/// trim vertex. Decide eligibility for all three faces together so a
/// failed projection never refines just one side of a shared edge.
struct Grid {
    points: Vec<Point3>,
    chart: Vec<Point2>,
    triangles: Vec<[u32; 3]>,
}

#[allow(clippy::too_many_arguments)]
fn paired(
    topo: &Topology,
    geom: &GeometryStore,
    wall: FaceId,
    target: FaceId,
    params: &TessellationParams,
    lo: &[Sample],
    hi: &[Sample],
    at: impl Fn(f64) -> f64,
) -> Option<Grid> {
    let face = &topo.faces[wall];
    let side = geom.surfaces[face.surface_index].as_ref();
    if !side.is_extruded_in_v()
        || side.has_linear_boundary()
        || lo.len() != hi.len()
        || params.chord_tolerance.is_some()
        || params.angular_tolerance.is_some()
    {
        return None;
    }
    let ((_, _), (v0, v1)) = side.domain();
    let count = lo.len() - 1;
    if count < 12 || !(v1 > v0) {
        return None;
    }
    let mut ends = Vec::new();
    for h in topo.loop_half_edges(face.outer_loop) {
        let twin = topo.half_edges.get(topo.half_edges[h].twin?)?;
        let other = topo.loops.get(twin.loop_id?)?.face?;
        if other == wall || ends.contains(&other) {
            continue;
        }
        if ends.len() == 2 {
            return None;
        }
        let f = &topo.faces[other];
        let s = geom.surfaces[f.surface_index].as_ref();
        if !s.is_extruded_in_v()
            || !s.has_linear_boundary()
            || !f.inner_loops.is_empty()
            || topo.loop_len(f.outer_loop) != count
        {
            return None;
        }
        for e in topo.loop_half_edges(f.outer_loop) {
            let mate = topo.half_edges.get(topo.half_edges[e].twin?)?;
            if mate.loop_id? != face.outer_loop {
                return None;
            }
        }
        ends.push(other);
    }
    if ends.len() != 2 {
        return None;
    }
    let get = |id: FaceId| geom.surfaces[topo.faces[id].surface_index].as_ref();
    let on = |id, p: &Point3| {
        let surface = get(id);
        let uv = super::frozen::invert_uv(surface, p).ok()?;
        ((surface.evaluate(uv) - *p).norm() < 1e-8).then_some(uv)
    };
    if on(ends[0], &lo[0].p).is_none() {
        ends.swap(0, 1);
    }
    let grid = || Grid {
        points: Vec::new(),
        chart: Vec::new(),
        triangles: Vec::new(),
    };
    let mut caps = [grid(), grid()];
    let mut stations = Vec::new();
    let budget = 4. * params.circle_segments.clamp(24, super::EXPLICIT_SEG_CEIL) as f64;
    for i in 0..count {
        let start = lo[i].t;
        let end = lo[i + 1].t;
        if (start - hi[i].t).abs() > 1e-9 {
            return None;
        }
        // Avoid a discontinuous count change at an integer due to
        // roundoff in the inverse map after moving the solid.
        let parts = ((budget * (end - start) - 1e-7).ceil() as usize).max(1);
        for j in 0..parts {
            let u = at(start + (end - start) * (j as f64 / parts as f64));
            stations.push(u);
            for (k, (rail, v)) in [(lo, v0), (hi, v1)].into_iter().enumerate() {
                let mut p = side.evaluate(Point2::new(u, v));
                if j == 0 {
                    if (p - rail[i].p).norm() > 1e-8 {
                        return None;
                    }
                    p = rail[i].p;
                }
                caps[k].points.push(p);
                caps[k].chart.push(on(ends[k], &p)?);
            }
        }
    }
    let m = stations.len();
    for (k, cap) in caps.iter_mut().enumerate() {
        let surface = get(ends[k]);
        // Moving a profile within a fixed plane changes the mean of
        // its boundary samples. Keep the fan centre at a material UV,
        // as replay does. The area test below enforces visibility.
        let ((a, b), (c, d)) = surface.domain();
        let center = Point2::new((a + b) * 0.5, (c + d) * 0.5);
        let p = surface.evaluate(center);
        let normal = *surface.normal(center);
        let mut sign = None;
        for i in 0..m {
            let j = (i + 1) % m;
            let area = (cap.points[i] - p).cross(cap.points[j] - p).dot(normal);
            if !area.is_finite() || area.abs() <= 1e-14 || sign.is_some_and(|s| s != (area > 0.)) {
                return None;
            }
            sign = Some(area > 0.);
            cap.triangles.push(if area > 0. {
                [i as u32, j as u32, m as u32]
            } else {
                [j as u32, i as u32, m as u32]
            });
        }
        cap.chart.push(center);
        cap.points.push(p);
    }
    for i in 0..m {
        let p = caps[0].points[i];
        let n = *side.normal(Point2::new(stations[i], v0));
        let step = caps[0].points[(i + 1) % m] - p;
        let area = step.cross(caps[1].points[i] - p).dot(n);
        if !area.is_finite() || area <= 1e-14 {
            return None;
        }
    }
    if target != wall {
        return caps
            .into_iter()
            .zip(ends)
            .find_map(|(cap, id)| (id == target).then_some(cap));
    }
    let mut out = grid();
    let layers = params.height_segments.clamp(1, 128);
    for j in 0..=layers {
        let v = v0 + (v1 - v0) * (j as f64 / layers as f64);
        for (i, &u) in stations.iter().enumerate() {
            let w = Point2::new(u, v);
            let p = if j == 0 {
                caps[0].points[i]
            } else if j == layers {
                caps[1].points[i]
            } else {
                side.evaluate(w)
            };
            out.points.push(p);
            out.chart.push(w);
            if j == layers {
                continue;
            }
            let a = j * m as u32 + i as u32;
            let b = j * m as u32 + ((i + 1) % m) as u32;
            let (c, d) = (a + m as u32, b + m as u32);
            out.triangles.extend([[a, b, c], [c, b, d]]);
        }
    }
    Some(out)
}
