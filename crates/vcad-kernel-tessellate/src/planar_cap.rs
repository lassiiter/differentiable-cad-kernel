//! Triangulate small holed polygons in boundary station order. A metric
//! tie or a rigid change of the projection frame should not change the
//! diagonal chosen on the next capture.
use vcad_kernel_math::{Point3, Vec3};

/// The outer loop is CCW, holes CW. The outstanding directed edges have
/// material on their left. Each accepted triangle consumes one or more
/// edges and exposes the reverses of its new diagonals. This only handles
/// small caps: each adjacency row fits in one word and the candidate
/// search is cubic. Larger or ambiguous inputs keep the general path.
pub(super) fn triangulate(
    outer: &[(f64, f64)],
    holes: &[Vec<(f64, f64)>],
    vertices: &[f32],
    normal: Vec3,
) -> Option<Vec<[u32; 3]>> {
    let n = vertices.len() / 3;
    if holes.is_empty() || n > u64::BITS as usize || outer.len() < 3 {
        return None;
    }
    let xy: Vec<_> = outer
        .iter()
        .chain(holes.iter().flatten())
        .copied()
        .collect();
    if n != xy.len() {
        return None;
    }
    let det = |a: usize, b: usize, c: usize| {
        let [(x, y), (p, q), (r, s)] = [a, b, c].map(|i| xy[i]);
        (p - x) * (s - y) - (q - y) * (r - x)
    };
    let span = xy
        .iter()
        .map(|&(x, y)| (x - xy[0].0).abs().max((y - xy[0].1).abs()))
        .fold(0., f64::max);
    let tol = 1e-12 * span * span;
    let point = |i: usize| {
        let [x, y, z] = [0, 1, 2].map(|k| vertices[3 * i + k] as f64);
        Point3::new(x, y, z)
    };
    let target = n + 2 * holes.len() - 2;
    let mut triangles = Vec::with_capacity(target);
    let mut front = [0u64; 64];
    let mut edges = Vec::new();
    let mut base = 0;
    let mut area = 0.;
    for ring in std::iter::once(outer).chain(holes.iter().map(Vec::as_slice)) {
        if ring.len() < 3 {
            return None;
        }
        for i in 0..ring.len() {
            let (a, b) = (base + i, base + (i + 1) % ring.len());
            front[a] |= 1u64 << b;
            edges.push((a, b));
            area += det(0, a, b);
        }
        base += ring.len();
    }
    let mut covered = 0.;
    while let Some(a) = front[..n].iter().position(|&row| row != 0) {
        if triangles.len() == target {
            return None;
        }
        let b = front[a].trailing_zeros() as usize;
        // For an empty triangle, a constrained edge can enter only by
        // crossing one of the two candidate sides. Include points on a
        // side in the emptiness test to prevent long edges over stations.
        let visible = |u, v| {
            edges.iter().all(|&(s, t)| {
                if u == s || u == t || v == s || v == t {
                    return true;
                }
                let separates = |x, y, i, j| {
                    let (p, q) = (det(x, y, i), det(x, y, j));
                    (p > tol && q > tol) || (p < -tol && q < -tol)
                };
                let apart = |coord: fn((f64, f64)) -> f64| {
                    let [a, b, c, d] = [u, v, s, t].map(|i| coord(xy[i]));
                    a.min(b) > c.max(d) || c.min(d) > a.max(b)
                };
                separates(u, v, s, t) || separates(s, t, u, v) || apart(|p| p.0) || apart(|p| p.1)
            })
        };
        let c = (0..n).find(|&c| {
            if det(a, b, c) <= tol || front[c] & (1u64 << b) != 0 || front[a] & (1u64 << c) != 0 {
                return false;
            }
            let empty = (0..n).all(|i| {
                i == a
                    || i == b
                    || i == c
                    || det(a, b, i) < -tol
                    || det(b, c, i) < -tol
                    || det(c, a, i) < -tol
            });
            let [x, y, z] = [a, b, c].map(point);
            empty && (y - x).cross(z - x).dot(normal) > 0. && visible(b, c) && visible(c, a)
        })?;
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if front[u] & (1u64 << v) != 0 {
                front[u] &= !(1u64 << v);
            } else {
                front[v] |= 1u64 << u;
                edges.push((v, u));
            }
        }
        triangles.push([a as u32, b as u32, c as u32]);
        covered += det(a, b, c);
    }
    (triangles.len() == target && (covered - area).abs() <= tol * n as f64).then_some(triangles)
}
