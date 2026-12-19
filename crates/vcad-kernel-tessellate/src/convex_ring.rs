//! Strip between two nested convex boundaries. Sweep the supporting
//! line direction on both rings together. Each outer edge sees a point
//! inside it, and each inner edge sees the outer support point beyond it.
//! Translations or changes in radii leave this ordering intact.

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
}
