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
    capture: Option<&mut Vec<super::frozen::RingRay>>,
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
    // Assign rays in a canonical chart. The assignment depends on
    // station directions, never on the hole centre or its radii. In
    // the true chart the inner endpoints still follow the exact trim.
    let mut guide = trim.clone();
    let extent = trim.iter().fold(Point2::new(0., 0.), |e, q| {
        Point2::new(e.x.max((q.x - o.x).abs()), e.y.max((q.y - o.y).abs()))
    });
    let elliptic = extent.x.min(extent.y) > 1e-10
        && trim.iter().all(|q| {
            let r = (q.x - o.x) / extent.x;
            let s = (q.y - o.y) / extent.y;
            (r * r + s * s - 1.).abs() < 1e-9
        });
    if elliptic {
        // Suppress inverse-map noise at angular ties.
        let unit = |v: f64| (v * 1e10).round() / 1e10;
        for q in &mut guide {
            q.x = 0.5 + 0.25 * unit((q.x - o.x) / extent.x);
            q.y = 0.5 + 0.25 * unit((q.y - o.y) / extent.y);
        }
        o = Point2::new(0.5, 0.5);
    }
    let corner = |i: usize| match i % 4 {
        0 => Point2::new(0., 0.),
        1 => Point2::new(1., 0.),
        2 => Point2::new(1., 1.),
        _ => Point2::new(0., 1.),
    };
    let inset = |w: Point2| Point2::new(pad + (1. - 2. * pad) * w.x, pad + (1. - 2. * pad) * w.y);
    let start = angle(o, inset(corner(0)));
    let phase = |q| {
        let a = (angle(o, q) - start).rem_euclid(TAU);
        if a > TAU - 1e-12 {
            0.
        } else {
            a
        }
    };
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
        let ends = [(k + m - 1) % m, k % m];
        let [a, b] = ends.map(|index| trim[index]);
        let inner = a + (b - a) * f;
        // A fixed side midpoint can put a ray across the hole when
        // the cut is close to two sides. Pull the outer point along
        // its side toward the projection of its own inner point.
        // The weight vanishes at corners and reaches one at mid-side.
        let mut outer = outer;
        let mut slide = [0.; 2];
        if elliptic {
            let weight = 1. - (2. * (i % n) as f64 / n as f64 - 1.).abs();
            if (i / n) % 2 == 0 {
                outer.x += weight * (inner.x - 0.5);
                slide[0] = weight;
            } else {
                outer.y += weight * (inner.y - 0.5);
                slide[1] = weight;
            }
        }
        rays.push((outer, inner, t, ends, f, slide));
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
    // Unmarked patches retain their original four outer corners.
    let mut triangles = Vec::new();
    let idx = |row: usize, i: usize| 4 + row * count + i % count;
    let shared = topo.trimmed_patch == Some(id);
    if !shared {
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
    }
    let last = n / 2;
    for j in 0..=last {
        let t = j as f64 / (last as f64 + 0.5);
        for (i, &(outer, inner, ..)) in rays.iter().enumerate() {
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
    let mut base = idx(last + 1, 0);
    if shared {
        super::opening::outer_band(
            base,
            n,
            |side, i| idx(0, side * n + i),
            |w| add(w, None),
            |tri| triangles.push(tri),
        );
        base += 4 * (n - 1);
    }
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
    if let Some(out) = capture.filter(|_| elliptic) {
        for (i, &(_, _, _, ends, fraction, slide)) in rays.iter().enumerate() {
            let ends = ends.map(|k| base + k);
            out.push(super::frozen::RingRay {
                face: 0, // resolved with the node indices during welding
                ends,
                uv: ends.map(|k| coords[k]),
                fraction,
                slide,
                nodes: (0..=last).map(|j| idx(j, i)).collect(),
            });
        }
    }
    if let Some((p, w)) = samples {
        p.extend(pts);
        w.extend(coords);
    }
    Some(mesh)
}

/// A convex hole in a convex quadrilateral. Join each side to its
/// supporting rim vertex, then fan the intervening clockwise rim edges
/// to the shared outer corner. Support order is invariant under uniform
/// scaling and translation of the bore, unlike distance-based flips.
/// Use only strictly nested, consistently wound, nondegenerate rings.
pub(super) fn cap(outer: &[(f64, f64)], holes: &[Vec<(f64, f64)>]) -> Option<Vec<[u32; 3]>> {
    let [hole] = holes else { return None };
    let m = hole.len();
    if outer.len() != 4 || m < 12 {
        return None;
    }
    let point = |(x, y)| Point2::new(x, y);
    let side = |i: usize| point(outer[i % 4]);
    let rim = |i: usize| point(hole[i % m]);
    let scale = (0..4)
        .map(|i| (side(i) - side(i + 1)).norm_squared())
        .fold(0., f64::max);
    if !scale.is_finite() || scale <= 0. {
        return None;
    }
    let eps = 1e-13 * scale;
    if (0..m).any(|i| det(rim(i), rim(i + 1), rim(i + 2)) >= -eps) {
        return None;
    }
    let mut support = [0; 4];
    for (i, index) in support.iter_mut().enumerate() {
        let (a, b) = (side(i), side(i + 1));
        if det(a, b, side(i + 2)) <= eps {
            return None;
        }
        let mut best = f64::INFINITY;
        for j in 0..m {
            let distance = det(a, b, rim(j));
            if !distance.is_finite() || distance <= eps {
                return None;
            }
            if distance < best - eps {
                best = distance;
                *index = j;
            }
        }
    }
    let mut tris = Vec::with_capacity(m + 4);
    let idx = |i: usize| (4 + i % m) as u32;
    for i in 0..4 {
        let k = support[i];
        let n = (support[(i + 3) % 4] + m - k) % m;
        tris.push([i as u32, ((i + 1) % 4) as u32, idx(k)]);
        for j in k..k + n {
            if det(side(i), rim(j), rim(j + 1)) <= eps {
                return None;
            }
            tris.push([i as u32, idx(j), idx(j + 1)]);
        }
    }
    (tris.len() == m + 4).then_some(tris)
}

#[cfg(test)]
mod tests {
    use super::cap;
    use std::f64::consts::TAU;

    #[test]
    fn cap_support_survives_near_corner_radius_and_translation() {
        let outer = [(0., 0.), (12., 0.), (12., 10.), (0., 10.)];
        let circle = |x: f64, y: f64, r: f64| {
            (0..384)
                .map(|i| {
                    let (s, c) = (-TAU * i as f64 / 384.).sin_cos();
                    (x + r * c, y + r * s)
                })
                .collect::<Vec<_>>()
        };
        let tris = cap(&outer, &[circle(6., 5., 2.)]).unwrap();
        assert_eq!(tris.len(), 388);
        for dx in [-0.0005, 0., 0.0005] {
            for dr in [-0.0005, 0., 0.0005] {
                assert_eq!(
                    cap(&outer, &[circle(0.6 + dx, 9.4, 0.5 + dr)]).unwrap(),
                    tris
                );
            }
        }
        assert!(cap(&outer, &[circle(0.5, 3., 0.5)]).is_none());
        assert!(cap(&outer, &[circle(1., 3., 2.)]).is_none());
        let mut concave = circle(6., 5., 2.);
        concave[5] = (6., 5.);
        assert!(cap(&outer, &[concave]).is_none());
    }
}
