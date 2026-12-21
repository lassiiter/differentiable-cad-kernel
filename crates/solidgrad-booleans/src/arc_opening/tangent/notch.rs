//! A single transverse opening in one planar side. The clockwise tool
//! boundary leaves the stock at the upper root and returns at the lower.
//! Clip each directed line or arc against the same half-plane. The cap
//! and wall share the solved endpoints, including on a split arc.
use super::{
    projected_roundoff, CylinderSurface, GeometryStore, Plane, Point3, Vec3, CLEAR, EPS, TAU,
};

use crate::history::{ArcJoin, NotchDraft};

type Rail = (usize, Vec<Point3>);

fn roundoff(c: &CylinderSurface) -> f64 {
    (64. * f64::EPSILON * (1. + c.radius + c.center.coords().norm())).min(EPS)
}

// None rejects ambiguous joins. Some(None) keeps the ordinary clip.
fn junction(
    geometry: &GeometryStore,
    origin: Point3,
    normal: Vec3,
    z: Vec3,
    hole: &[Rail],
) -> Option<Option<ArcJoin>> {
    let gap = |p: Point3| (origin - p).dot(normal);
    // A redundant vertex can create a vanishing strip between a root
    // and the join. Clip the pair as one arc, retaining the original
    // angular split for ancestry. Never join merely tangent supports.
    let cylinder = |i: usize| {
        geometry.surfaces[i]
            .as_any()
            .downcast_ref::<CylinderSurface>()
    };
    let mut join = None;
    for (i, (id, points)) in hole.iter().enumerate() {
        let a = points[0];
        let (next, next_points) = &hole[(i + 1) % hole.len()];
        let b = next_points[0];
        // Keep ordinary rails when even their projected spacing is
        // clear. Use the sketch sampling count, independent of mesh LOD.
        if gap(b).abs() > CLEAR * points.len().max(next_points.len()) as f64 {
            continue;
        }
        let (Some(c), Some(other)) = (cylinder(*id), cylinder(*next)) else {
            continue;
        };
        let last = hole[(i + 2) % hole.len()].1[0];
        let tol = roundoff(c);
        if gap(a) <= CLEAR
            || gap(last) <= CLEAR
            || gap(c.center) >= c.radius
            || (c.center - other.center).norm() > tol
            || (c.radius - other.radius).abs() > tol
            || (*c.axis.as_ref() - *other.axis.as_ref()).norm() > 64. * f64::EPSILON
        {
            continue;
        }
        let center = c.center + z * (origin - c.center).dot(z);
        let angle = |p: Point3, q: Point3| {
            let (u, v) = (p - center, q - center);
            z.dot(v.cross(u)).atan2(u.dot(v)).rem_euclid(TAU)
        };
        let (first, second) = (angle(a, b), angle(b, last));
        // The maximum in the side normal direction must be on
        // this pair, not the continuation of its circle.
        if angle(a, center + normal * c.radius) >= first + second {
            continue;
        }
        if (first + second - angle(a, last)).abs() > 1e-12
            || first.min(second) * c.radius <= CLEAR
            || join
                .replace(([*id, *next], second / (first + second)))
                .is_some()
        {
            return None;
        }
    }

    Some(join)
}

// Along the clockwise tool contour, a transverse crossing at a
// line/arc join belongs to the vertex, not to either open interval.
#[derive(Clone, Copy, PartialEq)]
enum Crossing {
    Enter,
    Exit,
}

pub(super) fn clip(
    geometry: &GeometryStore,
    z: Vec3,
    side: usize,
    path: &mut Vec<Rail>,
    hole: &[Rail],
) -> Option<NotchDraft> {
    let (wall, points) = &path[side];
    let wall = *wall;
    let origin = points[0];
    let normal = *geometry.surfaces[wall]
        .as_any()
        .downcast_ref::<Plane>()?
        .normal_dir
        .as_ref();
    let along = z.cross(normal);
    let length = (path[(side + 1) % 4].1[0] - origin).dot(along);
    let gap = |p: Point3| (origin - p).dot(normal);
    let mut join = junction(geometry, origin, normal, z, hole)?;
    // Certify incidence only if the shared point also matches the
    // analytic circle root to roundoff. Otherwise a transverse join
    // with a well-resolved sign can use the ordinary open intervals.
    // profile() already checked the normals on either side of the join.
    let endpoint = |i: usize| -> Option<Option<Crossing>> {
        let prev = (i + hole.len() - 1) % hole.len();
        let p = hole[i].1[0];
        let distance = gap(p).abs();
        if distance > CLEAR {
            return Some(None);
        }
        let cylinder = |j: usize| {
            geometry.surfaces[hole[j].0]
                .as_any()
                .downcast_ref::<CylinderSurface>()
        };
        let (c, line) = match (cylinder(prev), cylinder(i)) {
            (Some(c), None) => (c, hole[(i + 1) % hole.len()].1[0] - p),
            (None, Some(c)) => (c, p - hole[prev].1[0]),
            _ => return None,
        };
        let r = c.radius;
        let d = gap(c.center);
        let half = ((r - d) * (r + d)).sqrt();
        let tol = roundoff(c);
        let advance = -line.dot(normal);
        if !half.is_finite() || half <= CLEAR || advance.abs() <= CLEAR {
            return None;
        }
        if distance > tol {
            // Include the scale of both projected points. The cap on
            // the incidence tolerance must not shrink this uncertainty.
            let error = 64.
                * f64::EPSILON
                * (1. + r + c.center.coords().norm() + origin.coords().norm() + p.coords().norm());
            return (distance > error).then_some(None);
        }
        // Do not certify exact support-change incidence when world-coordinate
        // rounding along the wall normal already exceeds the EPS incidence band.
        if projected_roundoff(origin, p, normal) > EPS {
            return None;
        }
        let center = c.center + z * (origin - c.center).dot(z);
        let (event, offset) = if advance > 0. {
            (Crossing::Enter, -half)
        } else {
            (Crossing::Exit, half)
        };
        let root = center + normal * d + along * offset;
        ((p - root).norm() <= (tol * r / half).min(EPS)).then_some(Some(event))
    };
    let mut support_change = false;
    let mut runs = Vec::new();
    let mut ranges = Vec::new();
    let mut discarded = Vec::new();
    let mut entry = None;
    let mut exit = None;

    for (i, (id, points)) in hole.iter().enumerate() {
        if join.is_some_and(|([_, end], _)| end == *id) {
            continue;
        }
        let a = points[0];
        let joined = join.is_some_and(|([start, _], _)| start == *id);
        let (tail, tail_points) = &hole[(i + usize::from(joined)) % hole.len()];
        let b = hole[(i + 1 + usize::from(joined)) % hole.len()].1[0];
        let at_a = endpoint(i)?;
        let at_b = endpoint((i + 1 + usize::from(joined)) % hole.len())?;
        // Use the side immediately inside this rail at each end.
        // Register each crossing once, at the start of its next rail.
        let (da, db) = (gap(a), gap(b));
        let inside_a = at_a.map_or(da > 0., |e| e == Crossing::Enter);
        let inside_b = at_b.map_or(db > 0., |e| e == Crossing::Exit);
        if let Some(event) = at_a {
            support_change = true;
            match event {
                Crossing::Enter => entry.replace((runs.len(), a)).is_none().then_some(())?,
                Crossing::Exit => exit.replace(a).is_none().then_some(())?,
            }
        }
        let mut whole = || {
            runs.push((*id, points.clone()));
            ranges.push((*id, [1., 0.]));
        };
        let Some(c) = geometry.surfaces[*id]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        else {
            if inside_a && inside_b {
                whole();
            } else if !inside_a && !inside_b {
                discarded.push(*id);
            } else {
                // The tool runs clockwise here, opposite its source.
                // Interpolate the crossing once in that traversal.
                let t = da / (da - db);
                let root = a + (b - a) * t;
                let kept = if da > 0. { a } else { b };
                if (root - kept).norm() <= CLEAR {
                    return None;
                }
                if da > 0. {
                    if exit.replace(root).is_some() {
                        return None;
                    }
                    runs.push((*id, vec![a]));
                    ranges.push((*id, [1., 1. - t]));
                } else {
                    if entry.replace((runs.len(), root)).is_some() {
                        return None;
                    }
                    runs.push((*id, vec![root]));
                    ranges.push((*id, [1. - t, 0.]));
                }
            }
            continue;
        };
        let r = c.radius;
        let d = gap(c.center);
        if d >= r {
            whole();
            continue;
        }
        let center = c.center + z * (origin - c.center).dot(z);
        let radial = (a - center) / r;
        let phase = |v: Vec3| z.dot(v.cross(radial)).atan2(v.dot(radial)).rem_euclid(TAU);
        let sweep = phase(b - center);
        if sweep * r <= CLEAR {
            return None;
        }
        // Intersect the support analytically, then test each root
        // against this arc's own directed interval. The support may
        // cross the plane outside the sketch sweep.
        if !inside_a && !inside_b {
            // Two outside endpoints alone do not exclude a returning
            // arc. Its largest gap is at an endpoint or opposite the
            // wall normal, if that direction lies on its sweep.
            if joined || (phase(-normal) <= sweep && d + r >= -CLEAR) {
                return None;
            }
            discarded.push(*id);
            continue;
        }
        let half = ((r - d) * (r + d)).sqrt();
        if !half.is_finite() {
            return None;
        }
        let lower = center + normal * d - along * half;
        let upper = center + normal * d + along * half;
        // A certified endpoint must not also produce a tiny strip
        // when atan2 wraps around zero or rounds just inside the arc.
        let interior = |root: Point3, event| {
            if at_a == Some(event) || at_b == Some(event) {
                TAU
            } else {
                phase(root - center)
            }
        };
        let from = interior(lower, Crossing::Enter);
        let to = interior(upper, Crossing::Exit);
        if joined {
            if from >= sweep || to >= sweep || to >= from || half <= CLEAR {
                return None;
            }
            // At exact incidence, roundoff in the plane distance is
            // amplified by r/half at the root. Avoid attributing a
            // phantom sliver to the other parent. Only the history
            // split changes, never the solved geometry.
            let vertex = tail_points[0];
            let tol = roundoff(c);
            if gap(vertex).abs() <= tol {
                for (root, phase) in [(upper, to), (lower, from)] {
                    if (root - vertex).norm() <= (tol * r / half).min(EPS) {
                        join.as_mut()?.1 = 1. - phase / sweep;
                    }
                }
            }
        }
        if from >= sweep && to >= sweep {
            if !inside_a || !inside_b {
                return None;
            }
            whole();
            continue;
        }
        if half <= CLEAR || (from < sweep) != inside_b || (to < sweep) != inside_a {
            return None;
        }
        // Sample each surviving strip at equal angular fractions.
        // Original end stations and the two solved roots are shared
        // exactly by the cap and wall rather than rounded separately.
        let mut strip = |support, n, start: Point3, lo: f64, hi: f64| {
            let delta = hi - lo;
            // Keep the analytic cylinder and source interval. A short
            // arc needs no interior stations when even its full bend is
            // below STEP resolution. Resampling a nearly straight rail
            // can otherwise switch the cap triangulation on tiny edits.
            const RESOLUTION: f64 = 1e-7; // mm, OCCT linear confusion
            let length = delta * r;
            // Sagitta = r (1 - cos(delta/2)) <= length * delta / 8.
            // Use the same small-angle limit as refine_single.
            let flat = length * delta <= 8. * RESOLUTION;
            // A redundant arc/arc split has its own sampling and
            // ownership rules in junction(). Only simplify a strip
            // whose surviving sketch endpoint adjoins a straight line.
            let neighbor = if lo == 0. {
                (i + hole.len() - 1) % hole.len()
            } else {
                (i + 1 + usize::from(joined)) % hole.len()
            };
            let beside_line = geometry.surfaces[hole[neighbor].0].as_any().is::<Plane>();
            let n = if beside_line && (length <= CLEAR || (delta <= 2e-4 && flat)) {
                // Require disjoint endpoint tolerance balls. Use chord
                // length rather than an angular or projected distance.
                if !flat || 2. * r * (delta * 0.5).sin() <= 2. * RESOLUTION {
                    return None;
                }
                1
            } else if length <= CLEAR {
                return None;
            } else {
                n
            };
            let u = start - center;
            let v = u.cross(z);
            let mut rail = Vec::with_capacity(n);
            rail.push(start);
            for j in 1..n {
                let (s, c) = (delta * j as f64 / n as f64).sin_cos();
                rail.push(center + u * c + v * s);
            }
            ranges.push((support, [1. - lo / sweep, 1. - hi / sweep]));
            runs.push((support, rail));
            Some(())
        };
        if to < sweep {
            if exit.replace(upper).is_some() {
                return None;
            }
            strip(*id, points.len(), a, 0., to)?;
        }
        if from < sweep {
            strip(*tail, tail_points.len(), lower, from, sweep)?;
            if entry.replace((runs.len() - 1, lower)).is_some() {
                return None;
            }
        }
    }
    let (k, lower) = entry?;
    let upper = exit?;
    let start = (lower - origin).dot(along);
    let stop = (upper - origin).dot(along);
    if start <= CLEAR
        || stop - start <= CLEAR
        || length - stop <= CLEAR
        || gap(lower).abs() > EPS + projected_roundoff(origin, lower, normal)
        || gap(upper).abs() > EPS + projected_roundoff(origin, upper, normal)
    {
        return None;
    }
    runs.rotate_left(k);
    ranges.rotate_left(k);
    let mut intervals: Vec<_> = path.iter().map(|(s, _)| (*s, [0., 1.])).collect();
    intervals[side].1[1] = start / length;
    ranges.push((wall, [stop / length, 1.]));
    runs.push((wall, vec![upper]));
    path.splice(side + 1..side + 1, runs);
    intervals.splice(side + 1..side + 1, ranges);
    Some(NotchDraft {
        intervals,
        discarded,
        support_change,
        join,
    })
}
