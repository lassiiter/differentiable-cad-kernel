//! Strip between two nested convex boundaries. Sweep the supporting
//! line direction on both rings together. Each outer edge sees a point
//! inside it, and each inner edge sees the outer support point beyond it.
//! Translations or changes in radii leave this ordering intact.

#[cfg(feature = "joined-bore-study")]
pub(crate) mod joined;

use super::TriangleMesh;
use vcad_kernel_math::Point3;

type XY = (f64, f64);
const ANGLE_EPS: f64 = 1e-10;

/// Walk edges counterclockwise, starting at the minimum direction angle.
/// The caller projects along the first outer edge and normalizes the
/// inner loop clockwise. Keep the original vertex indices.
fn ordered_edges(points: &[XY], inner: bool, offset: usize) -> Option<Vec<(f64, usize)>> {
    let n = points.len();
    if n < 3 {
        return None;
    }
    let mut edges = Vec::with_capacity(n);
    for k in 0..n {
        let (i, j) = if inner {
            ((n - k) % n, n - 1 - k)
        } else {
            (k, (k + 1) % n)
        };
        let dx = points[j].0 - points[i].0;
        let dy = points[j].1 - points[i].1;
        if dx.hypot(dy) < 1e-12 {
            return None;
        }
        let angle = dy.atan2(dx);
        // Avoid wrapping small negative roundoff to nearly a full turn.
        let angle = if angle.abs() < ANGLE_EPS {
            0.
        } else {
            angle.rem_euclid(std::f64::consts::TAU)
        };
        edges.push((angle, offset + i));
    }
    let start = (0..n).min_by(|&i, &j| edges[i].0.total_cmp(&edges[j].0))?;
    edges.rotate_left(start);
    for i in 0..n {
        let next = if i + 1 == n {
            edges[0].0 + std::f64::consts::TAU
        } else {
            edges[i + 1].0
        };
        let turn = next - edges[i].0;
        if !(ANGLE_EPS..std::f64::consts::PI).contains(&turn) {
            return None;
        }
    }
    Some(edges)
}

pub(super) fn triangulate(
    outer: &[XY],
    inner: &[XY],
    outside: &[Point3],
    inside: &[Point3],
    reversed: bool,
) -> Option<TriangleMesh> {
    let a = ordered_edges(outer, false, 0)?;
    let b = ordered_edges(inner, true, outer.len())?;
    let mut mesh = TriangleMesh::new();
    for p in outside.iter().chain(inside) {
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
    }
    let xy = |i: usize| {
        if i < outer.len() {
            outer[i]
        } else {
            inner[i - outer.len()]
        }
    };
    sweep(&a, &b, &mut |p, q, r| {
        let ((x, y), (s, t), (m, n)) = (xy(p), xy(q), xy(r));
        let area = (s - x) * (n - y) - (t - y) * (m - x);
        if !area.is_finite() || area <= 0. {
            return None;
        }
        let mut tri = [p as u32, q as u32, r as u32];
        if reversed {
            tri.swap(1, 2);
        }
        mesh.indices.extend(tri);
        Some(())
    })?;
    Some(mesh)
}

fn sweep(
    a: &[Edge],
    b: &[Edge],
    emit: &mut impl FnMut(usize, usize, usize) -> Option<()>,
) -> Option<()> {
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let u = a[i % a.len()].1;
        let v = b[j % b.len()].1;
        // The order of parallel edges is immaterial geometrically but
        // must be deterministic for an indexed loss through a rigid pose.
        let (p, q, r) = if j == b.len() || (i < a.len() && a[i].0 <= b[j].0 + ANGLE_EPS) {
            i += 1;
            (u, a[i % a.len()].1, v)
        } else {
            j += 1;
            (u, b[j % b.len()].1, v)
        };
        emit(p, q, r)?;
    }
    Some(())
}

type Edge = (f64, usize);

// An edge parallel to the common tangent can sit either on the hull or
// on the facing arc. Give it to the hull: otherwise the gap can contain
// a zero-area triangle. This is an ordering preference only. Check every
// actual triangle below, independently of the angular tolerance.
const PARALLEL: f64 = 1e-4;

fn bridge(xy: &[XY], a: &[Edge], b: &[Edge]) -> Option<(usize, usize, f64)> {
    use std::f64::consts::TAU;
    let mean = |ring: &[Edge]| {
        let (x, y) = ring
            .iter()
            .fold((0., 0.), |(x, y), &(_, i)| (x + xy[i].0, y + xy[i].1));
        (x / ring.len() as f64, y / ring.len() as f64)
    };
    let direction = |p: XY, q: XY| (q.1 - p.1).atan2(q.0 - p.0).rem_euclid(TAU);
    let support =
        |ring: &[Edge], t: f64| ring.partition_point(|e| e.0 < t.rem_euclid(TAU)) % ring.len();
    // A common support is a fixed point: the line through the two
    // support vertices has the same direction as the trial line.
    let mut angle = direction(mean(a), mean(b));
    let mut last = None;
    for _ in 0..16 {
        let i = support(a, angle + PARALLEL);
        let j = support(b, angle - PARALLEL);
        if last == Some((i, j)) {
            return Some((i, j, angle));
        }
        angle = direction(xy[a[i].1], xy[b[j].1]);
        last = Some((i, j));
    }
    None
}

fn arc(ring: &[Edge], from: usize, to: usize) -> Vec<Edge> {
    let count = (to + ring.len() - from) % ring.len();
    ring.iter()
        .cycle()
        .skip(from)
        .take(count)
        .copied()
        .collect()
}

/// Join two convex holes by the external tangents. Walk the exposed
/// arcs as one inner ring, then triangulate the intervening gap by
/// advancing the two facing arcs in order of fractional progress.
pub(super) fn pair(
    outer: &[XY],
    holes: &[Vec<XY>],
    outside: &[Point3],
    inside: &[Vec<Point3>],
    reversed: bool,
) -> Option<TriangleMesh> {
    let [left, right] = holes else { return None };
    let xy: Vec<_> = outer
        .iter()
        .chain(holes.iter().flatten())
        .copied()
        .collect();
    let frame = ordered_edges(outer, false, 0)?;
    let a = ordered_edges(left, true, outer.len())?;
    let b = ordered_edges(right, true, outer.len() + left.len())?;
    let (u, v, lower) = bridge(&xy, &a, &b)?;
    let (w, z, upper) = bridge(&xy, &b, &a)?;
    if u == z || v == w {
        return None;
    }
    // Keep a moving tangent in the same order relative to a parallel
    // stock edge. The first edge of the projection frame has angle 0.
    let stable = |t: f64| {
        if std::f64::consts::TAU - t < PARALLEL {
            return 0.;
        }
        frame
            .iter()
            .find(|e| (e.0 - t).abs() < PARALLEL)
            .map_or(t, |e| e.0)
    };
    let mut hull = vec![(stable(lower), a[u].1)];
    hull.extend(arc(&b, v, w));
    hull.push((stable(upper), b[w].1));
    hull.extend(arc(&a, z, u));
    let start = (0..hull.len()).min_by(|&i, &j| hull[i].0.total_cmp(&hull[j].0))?;
    hull.rotate_left(start);

    let mut mesh = TriangleMesh::new();
    for p in outside.iter().chain(inside.iter().flatten()) {
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
    }
    let mut emit = |i: usize, j: usize, k: usize| {
        let [(x, y), (p, q), (r, s)] = [xy[i], xy[j], xy[k]];
        let area = (p - x) * (s - y) - (q - y) * (r - x);
        if !area.is_finite() || area <= 0. {
            return None;
        }
        let mut tri = [i as u32, j as u32, k as u32];
        if reversed {
            tri.swap(1, 2);
        }
        mesh.indices.extend(tri);
        Some(())
    };
    sweep(&frame, &hull, &mut emit)?;

    let mut l = arc(&a, u, z);
    l.push(a[z]);
    let mut r = arc(&b, w, v);
    r.push(b[v]);
    r.reverse();
    let (m, n) = (l.len() - 1, r.len() - 1);
    let (mut i, mut j) = (0, 0);
    while i < m || j < n {
        let (p, q) = (l[i].1, r[j].1);
        if (i + 1) * n <= (j + 1) * m {
            i += 1;
            emit(p, q, l[i].1)?;
        } else {
            j += 1;
            emit(p, q, r[j].1)?;
        }
    }
    Some(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strip(outer: &[XY], inner: &[XY]) -> Option<TriangleMesh> {
        let points = |ring: &[XY]| {
            ring.iter()
                .map(|&(x, y)| Point3::new(x, y, 0.))
                .collect::<Vec<_>>()
        };
        triangulate(outer, inner, &points(outer), &points(inner), false)
    }

    #[test]
    fn parallel_edges_keep_order_across_a_tie() {
        let frame = [(0., 0.), (6., 0.), (6., 4.), (0., 4.)];
        let hole = |x, dy| [(x, 1.), (x, 3.), (x + 1., 3.), (x + 1., 1. + dy)];
        let reference = strip(&frame, &hole(1., 0.)).unwrap();
        assert_eq!(reference.num_triangles(), 8);
        for dy in [-1e-14, 1e-14] {
            assert_eq!(
                strip(&frame, &hole(3., dy)).unwrap().indices,
                reference.indices
            );
        }
        assert!(strip(&frame, &hole(5.1, 0.)).is_none());
    }

    #[test]
    fn reject_reflex_or_flat_turn() {
        let ring = [(0., 0.), (4., 0.), (4., 4.), (2., 2.), (0., 4.)];
        assert!(ordered_edges(&ring, false, 0).is_none());
        let flat = [(0., 0.), (2., 0.), (4., 0.), (4., 4.), (0., 4.)];
        assert!(ordered_edges(&flat, false, 0).is_none());
    }

    fn two(a: f64, b: f64, y: f64) -> Option<TriangleMesh> {
        let frame = [(0., 0.), (12., 0.), (12., 8.), (0., 8.)];
        let hole = |x, y| {
            vec![
                (x - 1., y - 1.),
                (x - 1., y + 1.),
                (x + 1., y + 1.),
                (x + 1., y - 1.),
            ]
        };
        let rings = [hole(a, y), hole(b, 4.)];
        let points = |ring: &[XY]| {
            ring.iter()
                .map(|&(x, y)| Point3::new(x, y, 0.))
                .collect::<Vec<_>>()
        };
        let holes = [points(&rings[0]), points(&rings[1])];
        pair(&frame, &rings, &points(&frame), &holes, false)
    }

    #[test]
    fn parallel_support_bridges_preserve_two_hole_layout() {
        let mesh = two(3., 9., 4.).unwrap();
        assert_eq!(mesh.num_triangles(), 14);
        for y in [4. - 1e-5, 4. + 1e-5] {
            assert_eq!(two(3., 9., y).unwrap().indices, mesh.indices);
        }
        let mut total = 0.;
        let xy = |i: u32| {
            let j = 3 * i as usize;
            (mesh.vertices[j], mesh.vertices[j + 1])
        };
        for tri in mesh.indices.chunks_exact(3) {
            let [(x, y), (p, q), (r, s)] = [tri[0], tri[1], tri[2]].map(xy);
            let twice_area = (p - x) * (s - y) - (q - y) * (r - x);
            assert!(twice_area > 0.);
            total += twice_area * 0.5;
        }
        assert_eq!(total, 88.);
    }

    #[test]
    fn intersecting_boundaries_cannot_use_the_strip() {
        assert!(two(4., 5., 4.).is_none());
        assert!(two(4., 11.5, 4.).is_none());
    }
}
