//! Parameter-space rings on a complete spline patch with one sampled hole.
//! Each ray from the hole centre must hit the trim exactly once. Keep
//! both shared boundaries intact. Decline folded or overlapping strips.
use super::{loop_points, TessellationParams, TriangleMesh};
use std::f64::consts::{PI, TAU};
use vcad_kernel_geom::GeometryStore;
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_topo::{FaceId, Topology};

fn angle(o: Point2, p: Point2) -> f64 {
    (p.y - o.y).atan2(p.x - o.x)
}
fn det(o: Point2, a: Point2, b: Point2) -> f64 {
    (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x)
}

pub(super) fn rings(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    params: &TessellationParams,
    n: usize,
    reversed: bool,
    samples: Option<(&mut Vec<Point3>, &mut Vec<Point2>)>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[id];
    let &[hole] = face.inner_loops.as_slice() else {
        return None;
    };
    let mut rim = loop_points(topo, geom, hole, params);
    let m = rim.len();
    // The final m positions must correspond to real trim vertices. This
    // also keeps the seam welder's private range separate from the rim.
    if m < 12 || m != topo.loop_len(hole) {
        return None;
    }
    if !reversed {
        rim.reverse();
    }
    let surface = geom.surfaces[face.surface_index].as_ref();
    let ((u0, u1), (v0, v1)) = surface.domain();
    let abs = |t: Point2| Point2::new(u0 + t.x * (u1 - u0), v0 + t.y * (v1 - v0));
    let mut trim = Vec::new();
    let mut o = Point2::new(0., 0.);
    let pad = 1. / ((n + 2) as f64).powi(2);
    for p in &rim {
        let w = super::frozen::invert_uv(surface, p).ok()?;
        let q = Point2::new((w.x - u0) / (u1 - u0), (w.y - v0) / (v1 - v0));
        if (surface.evaluate(w) - p).norm() > 1e-7
            || q.x.min(q.y) <= 2. * pad
            || q.x.max(q.y) >= 1. - 2. * pad
        {
            return None;
        }
        o.x += q.x / m as f64;
        o.y += q.y / m as f64;
        trim.push(q);
    }
    // For a circular opening on an affine height patch, the chart rim
    // is an ellipse. Moving the rim must not move all the interior UV
    // samples: replay treats them as material coordinates. Construct the
    // radial grid from a slightly larger, quantized guide. Only the final
    // band meets the actual trim. Test visibility and winding as below.
    let mut guide = trim.clone();
    let extent = trim.iter().fold(Point2::new(0., 0.), |e, q| {
        Point2::new(e.x.max((q.x - o.x).abs()), e.y.max((q.y - o.y).abs()))
    });
    let step = 1. / (8 * n) as f64;
    if extent.x.min(extent.y) > step
        && trim.iter().all(|q| {
            let r = (q.x - o.x) / extent.x;
            let s = (q.y - o.y) / extent.y;
            (r * r + s * s - 1.).abs() < 1e-9
        })
    {
        let snap = |x: f64| (x / step).round() * step;
        let center = Point2::new(snap(o.x), snap(o.y));
        let rx = snap(extent.x) + 2. * step;
        let ry = snap(extent.y) + 2. * step;
        if center.x.min(1. - center.x) > rx + 2. * pad
            && center.y.min(1. - center.y) > ry + 2. * pad
        {
            let unit = |v: f64| (v * 1e10).round() / 1e10;
            for q in &mut guide {
                q.x = center.x + rx * unit((q.x - o.x) / extent.x);
                q.y = center.y + ry * unit((q.y - o.y) / extent.y);
            }
            o = center;
        }
    }
    let corner = |i: usize| match i % 4 {
        0 => Point2::new(0., 0.),
        1 => Point2::new(1., 0.),
        2 => Point2::new(1., 1.),
        _ => Point2::new(0., 1.),
    };
    let inset = |w: Point2| Point2::new(pad + (1. - 2. * pad) * w.x, pad + (1. - 2. * pad) * w.y);
    let start = angle(o, inset(corner(0)));
    let phase = |q| (angle(o, q) - start).rem_euclid(TAU);
    let first = (0..m).min_by(|&i, &j| phase(guide[i]).total_cmp(&phase(guide[j])))?;
    guide.rotate_left(first);
    trim.rotate_left(first);
    rim.rotate_left(first);
    let a: Vec<_> = guide.iter().copied().map(phase).collect();
    if (0..m).any(|i| {
        let d = if i + 1 == m {
            TAU + a[0] - a[i]
        } else {
            a[i + 1] - a[i]
        };
        !(1e-10..PI / 3.).contains(&d)
    }) {
        return None;
    }
    let count = 4 * n;
    let mut rays = Vec::with_capacity(count);
    for i in 0..count {
        let lo = corner(i / n);
        let hi = corner(i / n + 1);
        let outer = inset(lo + (hi - lo) * ((i % n) as f64 / n as f64));
        let t = phase(outer);
        let k = a.partition_point(|&q| q <= t);
        let (x, y) = (guide[(k + m - 1) % m], guide[k % m]);
        let (sx, sy) = (det(o, outer, x), det(o, outer, y));
        let f = sx / (sx - sy);
        if !(-1e-9..=1. + 1e-9).contains(&f) {
            return None;
        }
        rays.push((outer, x + (y - x) * f, t));
    }
    let mut pts = Vec::new();
    let mut coords = Vec::new();
    let mut add = |q, p: Option<Point3>| {
        let w = abs(q);
        coords.push(w);
        pts.push(p.unwrap_or_else(|| surface.evaluate(w)));
    };
    for i in 0..4 {
        add(corner(i), None);
    }
    // The outermost ring sits close to the straight edges. Span each
    // edge with one thin triangle and fan its halves towards the corners.
    let mut triangles = Vec::new();
    let idx = |row: usize, i: usize| 4 + row * count + i % count;
    for side in 0..4 {
        let next = (side + 1) % 4;
        triangles.push([side, next, idx(0, side * n + n / 2)]);
        for i in 0..n {
            triangles.push([
                if i < n / 2 { side } else { next },
                idx(0, side * n + i + 1),
                idx(0, side * n + i),
            ]);
        }
    }
    let last = n / 2;
    for j in 0..=last {
        let t = j as f64 / (last as f64 + 0.5);
        for (i, &(outer, inner, _)) in rays.iter().enumerate() {
            add(outer + (inner - outer) * t, None);
            if j > 0 {
                let (x, y, z, w) = (idx(j - 1, i), idx(j - 1, i + 1), idx(j, i + 1), idx(j, i));
                if (i + j) % 2 == 0 {
                    triangles.extend([[x, y, z], [x, z, w]]);
                } else {
                    triangles.extend([[x, y, w], [y, z, w]]);
                }
            }
        }
    }
    let base = idx(last + 1, 0);
    for (q, p) in trim.into_iter().zip(rim) {
        add(q, Some(p));
    }
    // Walk the two different circular orders once around the hole.
    let offset = if a[0] < TAU - a[m - 1] { 0 } else { m - 1 };
    let inner = |j: usize| base + (j + offset) % m;
    let inner_angle = |j: usize| {
        let k = j + offset;
        a[k % m] + TAU * ((k / m) as f64 - if offset == 0 { 0. } else { 1. })
    };
    let outer_angle = |i: usize| rays[i % count].2 + TAU * (i / count) as f64;
    let (mut i, mut j) = (0, 0);
    while i < count || j < m {
        let x = idx(last, i);
        let z = inner(j);
        let y = if j == m
            || (i < count
                && (outer_angle(i + 1) - inner_angle(j)).abs()
                    <= (inner_angle(j + 1) - outer_angle(i)).abs())
        {
            i += 1;
            idx(last, i)
        } else {
            j += 1;
            inner(j)
        };
        triangles.push([x, y, z]);
    }
    let mut mesh = TriangleMesh::new();
    for (&p, &w) in pts.iter().zip(&coords) {
        let v = *surface.normal(w) * if reversed { -1. } else { 1. };
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals.extend([v.x as f32, v.y as f32, v.z as f32]);
    }
    for [x, y, z] in triangles {
        let area = det(coords[x], coords[y], coords[z]);
        if !area.is_finite() || area <= 0. {
            return None;
        }
        let tri = if reversed { [x, z, y] } else { [x, y, z] };
        mesh.indices.extend(tri.map(|k| k as u32));
    }
    if let Some((p, w)) = samples {
        p.extend(pts);
        w.extend(coords);
    }
    Some(mesh)
}
