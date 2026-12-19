//! Preserve the outer fans and junctions of a three-bore base. Inside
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

/// The first four positions are stock corners, followed by three equal
/// length circular rims. Replace a strip only as a complete unit. A
/// positive triangulation of the same simple boundary covers it once.
pub(super) fn stabilize(points: &[Point3], m: usize, tris: &mut [Triangle]) {
    for [u, v] in [[4, 4 + m], [4, 4 + 2 * m], [4 + m, 4 + 2 * m]] {
        let mut slots = Vec::new();
        for (i, t) in tris.iter().enumerate() {
            let mut mask = 0;
            for &k in t {
                mask |= if (u..u + m).contains(&k) {
                    1
                } else if (v..v + m).contains(&k) {
                    2
                } else {
                    4
                };
            }
            if mask == 3 {
                slots.push(i);
            }
        }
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
