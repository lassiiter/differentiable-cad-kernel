//! Preserve the outer fans and junctions of a multi-bore base. Inside
//! each two-rim strip, a diagonal is a pair of material rim vertices.
//! Ordering those pairs by station avoids Earcut's moving sweep ties.
use std::collections::{BTreeMap, BTreeSet};
use vcad_kernel_math::Point3;

type Link = [usize; 2];
type Triangle = [usize; 3];

/// Read a single chain of triangles between two rims. At each step
/// one rim advances along its oriented boundary, the other against it.
/// The directed links at the ends are shared with untouched triangles.
fn arcs(tris: &[Triangle], slots: &[usize], split: usize) -> Option<[Vec<usize>; 2]> {
    let mut next = BTreeMap::<Link, Link>::new();
    let mut reached = BTreeSet::new();
    for &slot in slots {
        let t = tris[slot];
        let mut entry = None;
        let mut exit = None;
        for k in 0..3 {
            let (u, v) = (t[k], t[(k + 1) % 3]);
            if u < split && v >= split {
                exit = Some([u, v]);
            } else if u >= split && v < split {
                entry = Some([v, u]);
            }
        }
        if !reached.insert(exit?) || next.insert(entry?, exit?).is_some() {
            return None;
        }
    }
    let mut link = *next.keys().find(|key| !reached.contains(*key))?;
    let mut rows = link.map(|i| vec![i]);
    while let Some(end) = next.remove(&link) {
        for k in 0..2 {
            if link[k] != end[k] {
                rows[k].push(end[k]);
            }
        }
        link = end;
    }
    // Leave disconnected strips and single-point fans alone.
    (next.is_empty() && rows.iter().all(|r| r.len() > 1)).then_some(rows)
}

fn strip(
    points: &[Point3],
    m: usize,
    rims: Link,
    [a, b]: [Vec<usize>; 2],
) -> Option<Vec<Triangle>> {
    if a.len() > m || b.len() > m {
        return None;
    }
    // Both rims start at their negative stock V extremum. Use a
    // pair of opposite quarter stations, independent of which sample
    // happens to be closest to the line of centers on this edit.
    // Decline ambiguous strips rather than changing the anchor by angle.
    let [u, v] = rims;
    let mut anchors = (0..4).filter_map(|q| {
        let x = u + q * (m / 4);
        let y = v + ((q + 2) % 4) * (m / 4);
        Some((
            a.iter().position(|&k| k == x)?,
            b.iter().position(|&k| k == y)?,
        ))
    });
    let (i0, j0) = anchors.next()?;
    if anchors.next().is_some() {
        return None;
    }
    let normal = (points[1] - points[0])
        .cross(points[3] - points[0])
        .normalize();
    let valid = |[p, q, r]: [Point3; 3]| (q - p).cross(r - p).dot(normal) > 1e-12;
    let mut result = Vec::with_capacity(a.len() + b.len() - 2);
    let (mut i, mut j) = (0, 0);
    while i + 1 < a.len() || j + 1 < b.len() {
        // Merge signed station offsets i-i0 and j-j0, advancing the
        // first rim on ties. The initial/final excess forms a fan.
        let t = if j + 1 == b.len() || (i + 1 < a.len() && i + j0 <= j + i0) {
            i += 1;
            [a[i - 1], a[i], b[j]]
        } else {
            j += 1;
            [a[i], b[j], b[j - 1]]
        };
        let p = t.map(|k| points[k]);
        if !valid(p)
            || !valid(
                p.map(|v| Point3::new(v.x as f32 as f64, v.y as f32 as f64, v.z as f32 as f64)),
            )
        {
            return None;
        }
        result.push(t);
    }
    Some(result)
}

/// The first four positions are stock corners, followed by equal
/// length circular rims. Replace a strip only as a complete unit. A
/// positive triangulation of the same simple boundary covers it once.
pub(super) fn stabilize(points: &[Point3], m: usize, tris: &mut [Triangle]) {
    // Index triangles by the two rims they touch. A stock corner or
    // three distinct rims indicate a junction and must remain untouched.
    let mut strips = BTreeMap::<Link, Vec<usize>>::new();
    for (i, &t) in tris.iter().enumerate() {
        if t.iter().any(|&k| k < 4) {
            continue;
        }
        let mut rims = t.map(|k| 4 + (k - 4) / m * m);
        rims.sort_unstable();
        let [u, mid, v] = rims;
        if u != v && (mid == u || mid == v) {
            strips.entry([u, v]).or_default().push(i);
        }
    }
    for ([u, v], slots) in strips {
        let Some(rows) = arcs(tris, &slots, v) else {
            continue;
        };
        let Some(replacement) = strip(points, m, [u, v], rows) else {
            continue;
        };
        if replacement.len() == slots.len() {
            for (i, t) in slots.into_iter().zip(replacement) {
                tris[i] = t;
            }
        }
    }
}

/// A long diagonal tangent to another hole can put a whole rim segment
/// inside the f32 rounding envelope. Exchange the longest edge only if
/// both replacement triangles are safely oriented in the base plane.
pub(super) fn remove_slivers(p: &[Point3], m: usize, triangles: &mut [Triangle]) {
    let n = (p[1] - p[0]).cross(p[3] - p[0]).normalize();
    let tolerance = 4. * f32::EPSILON as f64 * (p[2] - p[0]).norm();
    let length = |a: usize, b: usize| (p[b] - p[a]).norm_squared();
    // The polyline approximates each circle to its chord sagitta.
    // A near-tangent diagonal within this band can move from one
    // side of the rounding guard to the other on a tiny edit. For
    // each rim use r * (1 - cos(pi/m)), evaluated without cancellation.
    let factor = (std::f64::consts::FRAC_PI_2 / m as f64).sin().powi(2);
    let sagitta: Vec<_> = (4..p.len())
        .step_by(m)
        .map(|i| (p[i + m / 2] - p[i]).norm() * factor)
        .collect();
    let envelope = |t: Triangle| {
        t.into_iter()
            .filter(|&k| k >= 4)
            .map(|k| sagitta[(k - 4) / m])
            .fold(tolerance, f64::max)
    };
    let clears = |[a, b, c]: Triangle, margin: f64| {
        let cross = (p[b] - p[a]).cross(p[c] - p[a]).dot(n);
        let longest_sq = length(a, b).max(length(b, c)).max(length(c, a));
        // The scale-relative altitude test also catches nearly tangent
        // triangles before rounding changes sign on a small pose edit.
        cross > 0. && cross * cross > margin * margin * longest_sq
    };
    for i in 0..triangles.len() {
        let mut t = triangles[i];
        let margin = envelope(t);
        if clears(t, margin) {
            continue;
        }
        for _ in 0..2 {
            if length(t[0], t[1]) >= length(t[1], t[2]).max(length(t[2], t[0])) {
                break;
            }
            t.rotate_left(1);
        }
        let [a, b, c] = t;
        // Only search for a neighbor on demand. A boundary edge
        // has no reverse and must never be flipped.
        let Some((j, d)) = neighbor(triangles, a, b) else {
            continue;
        };
        let (l, r) = ([c, a, d], [d, b, c]);
        // Keep the mandatory rounding repair even when the tighter
        // geometric target cannot be reached. For an optional flip,
        // both new triangles must clear the original and their own
        // chord envelopes. This also keeps us from flipping back.
        let required = if clears(t, tolerance) {
            margin.max(envelope(l)).max(envelope(r))
        } else {
            tolerance
        };
        if clears(l, required) && clears(r, required) {
            triangles[i] = l;
            triangles[j] = r;
        }
    }
    // Two almost tangent rims can make *both* diagonals of a
    // quadrilateral fragile. Walk the fan toward a better apex on
    // either rim. A change must strictly improve the worst altitude
    // and preserve positive orientation. Never accept an intermediate
    // layout as a successful repair without clearing the rounding guard.
    let altitude = |[a, b, c]: Triangle| {
        let longest = length(a, b).max(length(b, c)).max(length(c, a));
        (p[b] - p[a]).cross(p[c] - p[a]).dot(n) / longest.sqrt()
    };
    for i in 0..triangles.len() {
        if clears(triangles[i], tolerance) {
            continue;
        }
        let mut active = i;
        let mut undo = Vec::new();
        // Bound the search by one rim traversal. No new vertices or
        // boundary edges are introduced, even on rollback.
        for _ in 0..m {
            let mut current = triangles[active];
            if clears(current, envelope(current)) {
                break;
            }
            let mut best = altitude(current).max(0.);
            let mut choice = None;
            for _ in 0..3 {
                let [a, b, c] = current;
                current.rotate_left(1);
                let Some((j, d)) = neighbor(triangles, a, b) else {
                    continue;
                };
                let l = [c, a, d];
                let r = [d, b, c];
                let (left, right) = (altitude(l), altitude(r));
                // Keep at most one fragile triangle in this fan.
                if left.min(right) > best && left.max(right) > tolerance {
                    best = left.min(right);
                    choice = Some((j, l, r, left < right));
                }
            }
            let Some((j, l, r, keep_left)) = choice else {
                break;
            };
            undo.push((active, triangles[active], j, triangles[j]));
            triangles[active] = l;
            triangles[j] = r;
            if !keep_left {
                active = j;
            }
        }
        if !clears(triangles[active], tolerance) {
            for (k, a, j, b) in undo.into_iter().rev() {
                triangles[k] = a;
                triangles[j] = b;
            }
        }
    }

    // The sweep can emit the same oriented triangle starting at
    // different corners. Index by material vertices, never by
    // spatial coordinates or the order of local diagonal exchanges.
    for t in triangles.iter_mut() {
        let first = if t[0] < t[1] { 0 } else { 1 };
        let offset = if t[first] < t[2] { first } else { 2 };
        t.rotate_left(offset);
    }
    triangles.sort_unstable();
}

fn neighbor(triangles: &[Triangle], a: usize, b: usize) -> Option<(usize, usize)> {
    triangles.iter().enumerate().find_map(|(j, other)| {
        let k = (0..3).find(|&k| other[k] == b && other[(k + 1) % 3] == a)?;
        Some((j, other[(k + 2) % 3]))
    })
}
