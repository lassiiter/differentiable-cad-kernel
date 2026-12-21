//! Convex line-and-arc openings can also cross one side of the stock.
//! Intersect its original generators with both planes. A world-aligned
//! circle sample near a tangent join would otherwise compete with the
//! moving sketch endpoint during sewing.
mod notch;

use super::{coord_excess, projected_roundoff, Section, CLEAR, EPS, TANGENCY};
use crate::ssi::SsiError;
use solidgrad_geom::{CylinderSurface, GeometryStore, Plane, SurfaceKind};
use solidgrad_math::{Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::Orientation;
use std::collections::HashMap;
use std::f64::consts::{PI, TAU};

pub(super) fn apply(
    stock: &BRepSolid,
    tool: &BRepSolid,
    first: &CylinderSurface,
    faces: &[usize],
    mut history: Option<&mut crate::history::Draft>,
) -> Option<Result<BRepSolid, SsiError>> {
    if !super::has_slot_walls(tool) {
        return None;
    }
    let z = *first.axis.as_ref();
    let normal = |i: usize| {
        let plane = stock.geometry.surfaces[i]
            .as_any()
            .downcast_ref::<Plane>()?;
        Some(*plane.normal_dir.as_ref())
    };
    let x = faces
        .iter()
        .find_map(|&i| normal(i).filter(|n| n.dot(z).abs() < 1e-12))?;
    let y = z.cross(x);
    let center = first.center;
    let (low, high) = crate::roof::block_bounds(stock, center, [x, y, z])?;
    let section = Section {
        center,
        x,
        y,
        z,
        radius: first.radius,
        low,
        high,
    };
    let side = |n: Vec3| {
        faces
            .iter()
            .copied()
            .find(|&i| normal(i).is_some_and(|a| (a - n).norm() < 1e-12))
    };
    let [u, v, _] = low;
    let [w, d, _] = high;
    let mut perimeter = vec![
        (side(-y)?, vec![section.point(u, v)]),
        (side(x)?, vec![section.point(w, v)]),
        (side(y)?, vec![section.point(w, d)]),
        (side(-x)?, vec![section.point(u, d)]),
    ];
    let mut geometry = GeometryStore::new();
    geometry.surfaces = stock.geometry.surfaces.clone();
    let mut walls = Vec::new();
    let mut inner = profile(
        &section,
        tool,
        &mut geometry,
        history.is_some().then_some(&mut walls),
    )?;
    // Paired contours do not weld across the gap. Keep the same
    // tangency exclusion as a single circular segment, padded for
    // subtraction and projection in world coordinates.
    let scale = stock
        .topology
        .vertices
        .values()
        .map(|v| v.point.x.abs().max(v.point.y.abs()).max(v.point.z.abs()))
        .fold(1., f64::max);
    let guard = TANGENCY + 32. * f64::EPSILON * scale;
    let gap = inner.gaps.into_iter().fold(f64::INFINITY, f64::min);
    let mut intervals = None;
    if gap < -CLEAR {
        let side = inner.gaps.iter().position(|d| *d < -CLEAR)?;
        if inner
            .gaps
            .iter()
            .enumerate()
            .any(|(j, d)| j != side && *d <= CLEAR)
        {
            return None;
        }
        // A transverse opening needs certified trim correspondence.
        // If clipping or assembly declines and general sewing succeeds,
        // keep the solid but do not silently infer motion from its faces.
        if let Some(record) = history.as_deref_mut() {
            record.slot = Some(Err(crate::history::HistoryError::IncompleteLineage));
        }
        let trim = notch::clip(&geometry, z, side, &mut perimeter, &inner.rails)?;
        if history.is_some() {
            intervals = Some(trim);
        }
        inner.rails.clear();
    } else if gap <= guard {
        // A nearly tangent intersection can be lost in the general
        // sewing pass. Never turn that into an enclosed through cut.
        return Some(Err(SsiError::Uncertified {
            a: SurfaceKind::Plane,
            b: SurfaceKind::Cylinder,
        }));
    }
    let caps = [side(-z)?, side(z)?];
    let solid = section.assemble(
        stock.geometry.surfaces.len(),
        geometry,
        caps,
        perimeter,
        inner.rails,
    )?;
    if let Some(record) = history {
        // Commit only once the entire contour has been paired. A failed
        // candidate can still be followed by a different construction.
        record.slot = Some(Ok(crate::history::SlotDraft {
            walls,
            intervals,
            caps,
            lower: z * low[2],
            lift: z * (high[2] - low[2]),
        }));
    }
    Some(Ok(solid))
}

struct Profile {
    rails: Vec<(usize, Vec<Point3>)>,
    gaps: [f64; 4],
}

// When translation consumes the angular precision of a radius vector,
// extrapolating the first chord multiplies its error by the sample count.
// Refine the sweep from the best resolved station coordinate.
// For fraction u, d(position)/d(sweep) = u * radius * tangent. Require
// enough resolution to check tangency independently of the next wall.
pub(crate) fn resolved_step(
    c: &CylinderSurface,
    z: Vec3,
    n: usize,
    point: impl Fn(usize) -> Point3,
    estimate: f64,
) -> Option<f64> {
    let x = *c.ref_dir.as_ref();
    let y = z.cross(x);
    let mut best = EPS / 16.;
    let mut correction = None;
    for j in 1..=n {
        let u = j as f64 / n as f64;
        let (s, co) = (estimate * u).sin_cos();
        let error = (point(j) - c.center) - (x * co + y * s) * c.radius;
        let rate = (y * co - x * s) * (u * c.radius);
        for (center, residual, slope) in [
            (c.center.x, error.x, rate.x),
            (c.center.y, error.y, rate.y),
            (c.center.z, error.z, rate.z),
        ] {
            let uncertainty = f64::EPSILON * (center.abs() + c.radius) / slope.abs();
            if uncertainty < best {
                best = uncertainty;
                correction = Some(residual / slope);
            }
        }
    }
    let sweep = estimate + correction?;
    let step = sweep / n as f64;
    if !(0. < step && step < PI) || c.radius * step <= CLEAR {
        return None;
    }
    // One Newton step is only a proposal. Require the entire rail to
    // agree to angular precision plus rounding of the two world points
    // in each coordinate. The absolute distance check still applies.
    for j in 0..=n {
        let (s, co) = (step * j as f64).sin_cos();
        let pt = point(j);
        let error = pt - c.center - (x * co + y * s) * c.radius;
        let fits = |delta: f64, p: f64, center: f64| {
            delta.abs() <= EPS * c.radius + 4. * f64::EPSILON * p.abs().max(center.abs())
        };
        if !fits(error.x, pt.x, c.center.x)
            || !fits(error.y, pt.y, c.center.y)
            || !fits(error.z, pt.z, c.center.z)
        {
            return None;
        }
    }
    Some(step)
}

fn profile(
    section: &Section,
    tool: &BRepSolid,
    geometry: &mut GeometryStore,
    mut walls: Option<&mut Vec<(solidgrad_topo::FaceId, usize)>>,
) -> Option<Profile> {
    let t = &tool.topology;
    if t.shells.len() != 1 || t.solids.len() != 1 || !crate::validate::paired_boundary(tool) {
        return None;
    }
    let z = section.z;
    let height = |p: Point3| (p - section.center).dot(z);
    // A segment attains its extreme projection at an endpoint.
    // For a circular arc also test each side normal in its sweep.
    // Do not infer contact from the extension of a trimmed arc.
    let mut gaps = [f64::INFINITY; 4];
    let mut support = |p: Point3, arc: Option<(Vec3, f64, f64)>| {
        for (i, axis) in [section.x, section.y].into_iter().enumerate() {
            let q = (p - section.center).dot(axis);
            // Perimeter order is -Y, +X, +Y, -X.
            for (side, dir, distance) in [
                ([3, 0][i], -axis, q - section.low[i]),
                ([1, 2][i], axis, section.high[i] - q),
            ] {
                let mut d = distance;
                if let Some((start, sweep, radius)) = arc {
                    if d - radius >= gaps[side] {
                        continue;
                    }
                    let angle = z
                        .dot(start.cross(dir))
                        .atan2(start.dot(dir))
                        .rem_euclid(TAU);
                    if angle > sweep {
                        continue;
                    }
                    d -= radius;
                }
                if !d.is_finite() {
                    return None;
                }
                gaps[side] = gaps[side].min(d);
            }
        }
        Some(())
    };
    let mut caps = [None; 2];
    let mut runs = HashMap::new();
    let mut start = None;
    for (key, f) in &t.faces {
        if f.orientation != Orientation::Forward || !f.inner_loops.is_empty() {
            return None;
        }
        let ring = t.loop_vertices(f.outer_loop);
        if let Some(p) = tool.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()
        {
            let n = *p.normal_dir.as_ref();
            if ring.iter().any(|&v| {
                let pt = t.vertices[v].point;
                (pt - p.origin).dot(n).abs() > EPS + projected_roundoff(pt, p.origin, n)
            }) {
                return None;
            }
            if n.cross(z).norm() < 1e-12 {
                let upper = usize::from(n.dot(z) > 0.);
                if caps[upper]
                    .replace((
                        height(p.origin),
                        ring.len(),
                        projected_roundoff(p.origin, section.center, z),
                    ))
                    .is_some()
                {
                    return None;
                }
                continue;
            }
        }
        let n = f.sketch_arc_steps.unwrap_or(1);
        if n == 0 || n > ring.len() / 2 || ring.len() != 2 * (n + 1) {
            return None;
        }
        start.get_or_insert(ring[0]);
        if runs
            .insert(ring[0], (key, f.surface_index, n, ring))
            .is_some()
        {
            return None;
        }
    }
    let [(bottom, count, bottom_tol), (top, other, top_tol)] = [caps[0]?, caps[1]?];
    if bottom.abs() > EPS + bottom_tol
        || section.low[2] <= bottom + CLEAR
        || section.high[2] >= top - CLEAR
        || count != other
        || t.vertices.len() != 2 * count
    {
        return None;
    }
    let lift_extra = Vec3::new(z.x.abs(), z.y.abs(), z.z.abs()) * (top_tol + bottom_tol);

    // Walk the lower wire in sketch order. A continuous outward normal
    // turning monotonically through exactly one revolution certifies
    // convexity and excludes repeated wraps and crossing profiles.
    let start = start?;
    let mut v = start;
    let mut turns = 0.;
    let mut normals = Vec::new();
    let mut hole = Vec::new();
    let mut stations = 0;
    loop {
        let (key, i, n, ring) = runs.remove(&v)?;
        let point = |j: usize| t.vertices[ring[j]].point;
        for j in 0..=n {
            let bot = point(j);
            let top_pt = point(2 * n + 1 - j);
            if height(bot).abs() > EPS + projected_roundoff(bot, section.center, z)
                || coord_excess(top_pt - bot - z * (top - bottom), top_pt, bot, lift_extra).norm()
                    > EPS
            {
                return None;
            }
        }
        support(point(0), None)?;
        let surface = &tool.geometry.surfaces[i];
        let mut rail = Vec::new();
        if let Some(c) = surface.as_any().downcast_ref::<CylinderSurface>() {
            if n < 2
                || (*c.axis.as_ref() - z).norm() > 1e-12
                || height(c.center).abs() > EPS + projected_roundoff(c.center, section.center, z)
                || c.radius <= CLEAR
            {
                return None;
            }
            let first = *c.ref_dir.as_ref();
            let radial = |j| (point(j) - c.center) / c.radius;
            let mut step = z.dot(first.cross(radial(1))).atan2(first.dot(radial(1)));
            if !(0. < step && step < PI) || c.radius * step <= CLEAR {
                return None;
            }
            let mut end = radial(n);
            if 16. * (n as f64) * f64::EPSILON * c.center.coords().norm() > EPS * c.radius {
                if let Some(refined) = resolved_step(c, z, n, point, n as f64 * step) {
                    step = refined;
                    let (s, co) = (step * n as f64).sin_cos();
                    end = first * co + z.cross(first) * s;
                }
            }
            for j in 0..=n {
                let (s, co) = (step * j as f64).sin_cos();
                let pt = point(j);
                let err = pt - c.center - (first * co + z.cross(first) * s) * c.radius;
                if coord_excess(err, pt, c.center, Vec3::zeros()).norm() > EPS {
                    return None;
                }
            }
            let sweep = n as f64 * step;
            support(c.center, Some((first, sweep, c.radius)))?;
            turns += sweep;
            normals.push((first, end));
        } else {
            let plane = surface.as_any().downcast_ref::<Plane>()?;
            let a = *plane.normal_dir.as_ref();
            if n != 1 || a.dot(z).abs() > 1e-12 || (point(1) - point(0)).cross(z).dot(a) <= CLEAR {
                return None;
            }
            normals.push((a, a));
        }
        // Traverse the original stations backwards, borrowing the last
        // point of each reversed run from its neighbor.
        for j in (1..=n).rev() {
            rail.push(point(j) + z * section.low[2]);
        }
        let dst = geometry.add_surface(surface.clone());
        if let Some(map) = &mut walls {
            map.push((key, dst));
        }
        hole.push((dst, rail));
        stations += n;
        v = ring[n];
        if v == start {
            break;
        }
    }
    if !runs.is_empty()
        || stations != count
        || (turns - TAU).abs() > EPS
        || normals
            .iter()
            .zip(normals.iter().cycle().skip(1))
            .any(|(a, b)| (a.1 - b.0).norm() > EPS)
    {
        return None;
    }
    hole.reverse();
    Some(Profile { rails: hole, gaps })
}
