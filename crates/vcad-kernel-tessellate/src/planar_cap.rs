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
    let mut used = [0u64; 64];
    let mut bypass = [0u64; 64];
    let mut edges = Vec::new();
    let mut base = 0;
    let mut area = 0.;
    for ring in std::iter::once(outer).chain(holes.iter().map(Vec::as_slice)) {
        if ring.len() < 3 {
            return None;
        }
        for i in 0..ring.len() {
            let (a, b) = (base + i, base + (i + 1) % ring.len());
            // Do not bridge the neighbors of a nearly straight corner.
            // Its distance from that diagonal can be below f32 resolution
            // even though the polygon in the f64 chart has a real bend.
            // Filling the sliver can then switch winding after a tiny edit.
            let c = base + (i + 2) % ring.len();
            let [(x, y), (u, v), (p, q)] = [a, b, c].map(|k| xy[k]);
            let length2 = (p - x).powi(2) + (q - y).powi(2);
            let along = (u - x) * (p - x) + (v - y) * (q - y);
            if ring.len() > 3
                && along > 0.
                && along < length2
                && det(a, b, c).abs() <= f32::EPSILON as f64 * length2
            {
                bypass[a] |= 1u64 << c;
                bypass[c] |= 1u64 << a;
            }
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
            // A directed edge can belong to only one triangle. Reject
            // reversed boundary edges as well as previously filled sides.
            if det(a, b, c) <= tol
                || front[c] & (1u64 << b) != 0
                || front[a] & (1u64 << c) != 0
                || (used[b] | bypass[b]) & (1u64 << c) != 0
                || (used[c] | bypass[c]) & (1u64 << a) != 0
            {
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
            used[u] |= 1u64 << v;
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aligned_square_holes_use_each_cap_edge_once_up_to_the_word_limit() {
        let outer = [(0., 0.), (64., 0.), (64., 6.), (0., 6.)];
        for count in [1, 2, 5, 15, 16] {
            let holes: Vec<_> = (0..count)
                .map(|i| {
                    let a = 1. + 4. * i as f64;
                    vec![(a, 2.), (a, 4.), (a + 2., 4.), (a + 2., 2.)]
                })
                .collect();
            let positions: Vec<_> = outer
                .iter()
                .chain(holes.iter().flatten())
                .flat_map(|&(x, y)| [x as f32, y as f32, 0.])
                .collect();
            let tris = triangulate(&outer, &holes, &positions, Vec3::new(0., 0., 1.));
            if count == 16 {
                assert!(tris.is_none());
                continue;
            }
            let mut edges = std::collections::BTreeSet::new();
            let tris = tris.unwrap();
            assert_eq!(tris.len(), 2 + 6 * count);
            for t in tris {
                for i in 0..3 {
                    assert!(edges.insert((t[i], t[(i + 1) % 3])));
                }
            }
            for j in 0..=count as u32 {
                for i in 0..4 {
                    let edge = (4 * j + i, 4 * j + (i + 1) % 4);
                    assert!(edges.remove(&edge));
                }
            }
            assert!(edges.iter().all(|&(a, b)| edges.contains(&(b, a))));
        }
    }
}
