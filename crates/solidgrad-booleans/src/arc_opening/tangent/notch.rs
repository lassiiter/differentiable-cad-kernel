//! A single transverse opening in one planar side. The clockwise tool
//! boundary leaves the stock at the upper root and returns at the lower.
//! Keep whole lines and clip only circular arcs, including the case where
//! two adjacent sketch arcs each supply one root.
use super::{CylinderSurface, GeometryStore, Plane, Point3, Vec3, CLEAR, EPS, TAU};

type Rail = (usize, Vec<Point3>);

pub(super) fn clip(
    geometry: &GeometryStore,
    z: Vec3,
    side: usize,
    path: &mut Vec<Rail>,
    hole: &[Rail],
) -> Option<Vec<(usize, [f64; 2])>> {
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
    let mut runs = Vec::new();
    let mut ranges = Vec::new();
    let mut entry = None;
    let mut exit = None;

    for (i, (id, points)) in hole.iter().enumerate() {
        let a = points[0];
        let b = hole[(i + 1) % hole.len()].1[0];
        let (da, db) = (gap(a), gap(b));
        // A root at a junction needs its own motion contract. Also
        // exclude discarded walls and any clipping of a straight rail.
        if da.abs() <= CLEAR || db.abs() <= CLEAR || (da < 0. && db < 0.) {
            return None;
        }
        let mut whole = || {
            runs.push((*id, points.clone()));
            ranges.push((*id, [1., 0.]));
        };
        let Some(c) = geometry.surfaces[*id]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        else {
            if da < 0. || db < 0. {
                return None;
            }
            whole();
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
        let half = ((r - d) * (r + d)).sqrt();
        if !half.is_finite() {
            return None;
        }
        let lower = center + normal * d - along * half;
        let upper = center + normal * d + along * half;
        let from = phase(lower - center);
        let to = phase(upper - center);
        if from >= sweep && to >= sweep {
            if da < 0. || db < 0. {
                return None;
            }
            whole();
            continue;
        }
        if half <= CLEAR || (from < sweep) != (db > 0.) || (to < sweep) != (da > 0.) {
            return None;
        }
        // Sample each surviving strip at equal angular fractions.
        // Original end stations and the two solved roots are shared
        // exactly by the cap and wall rather than rounded separately.
        let mut strip = |start: Point3, lo: f64, hi: f64| {
            let delta = hi - lo;
            if delta * r <= CLEAR {
                return None;
            }
            let u = start - center;
            let v = u.cross(z);
            let n = points.len();
            let mut rail = Vec::with_capacity(n);
            rail.push(start);
            for j in 1..n {
                let (s, c) = (delta * j as f64 / n as f64).sin_cos();
                rail.push(center + u * c + v * s);
            }
            ranges.push((*id, [1. - lo / sweep, 1. - hi / sweep]));
            runs.push((*id, rail));
            Some(())
        };
        if to < sweep {
            if exit.replace(upper).is_some() {
                return None;
            }
            strip(a, 0., to)?;
        }
        if from < sweep {
            strip(lower, from, sweep)?;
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
        || gap(lower).abs() > EPS
        || gap(upper).abs() > EPS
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
    Some(intervals)
}
