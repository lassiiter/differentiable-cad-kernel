//! An enclosed convex line-and-arc profile crosses only the two caps.
//! Intersect its original generators with both planes. A world-aligned
//! circle sample near a tangent join would otherwise compete with the
//! moving sketch endpoint during sewing.
use super::{Section, CLEAR, EPS};
use std::collections::HashMap;
use std::f64::consts::{PI, TAU};
use vcad_kernel_geom::{CylinderSurface, GeometryStore, Plane};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::Orientation;

pub(super) fn enclosed(
    stock: &BRepSolid,
    tool: &BRepSolid,
    first: &CylinderSurface,
    faces: &[usize],
) -> Option<BRepSolid> {
    let t = &tool.topology;
    // Require at least two straight walls besides the two end caps.
    if t.faces
        .values()
        .filter(|f| f.sketch_arc_steps.is_none())
        .count()
        < 4
    {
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
    let perimeter = vec![
        (side(-y)?, vec![section.point(u, v)]),
        (side(x)?, vec![section.point(w, v)]),
        (side(y)?, vec![section.point(w, d)]),
        (side(-x)?, vec![section.point(u, d)]),
    ];
    let mut geometry = GeometryStore::new();
    geometry.surfaces = stock.geometry.surfaces.clone();
    let inner = profile(&section, tool, &mut geometry)?;
    section.assemble(stock, geometry, [side(-z)?, side(z)?], perimeter, inner)
}

fn profile(
    section: &Section,
    tool: &BRepSolid,
    geometry: &mut GeometryStore,
) -> Option<Vec<(usize, Vec<Point3>)>> {
    let t = &tool.topology;
    if t.shells.len() != 1 || t.solids.len() != 1 || !crate::validate::paired_boundary(tool) {
        return None;
    }
    let z = section.z;
    let height = |p: Point3| (p - section.center).dot(z);
    // The entire supporting disk must clear the lateral stock planes.
    let inside = |p: Point3, r: f64| {
        [section.x, section.y]
            .into_iter()
            .enumerate()
            .all(|(i, axis)| {
                let q = (p - section.center).dot(axis);
                q - r > section.low[i] + CLEAR && q + r < section.high[i] - CLEAR
            })
    };
    let mut caps = [None; 2];
    let mut runs = HashMap::new();
    let mut start = None;
    for f in t.faces.values() {
        if f.orientation != Orientation::Forward || !f.inner_loops.is_empty() {
            return None;
        }
        let ring = t.loop_vertices(f.outer_loop);
        if let Some(p) = tool.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()
        {
            if ring.iter().any(|&v| {
                (t.vertices[v].point - p.origin)
                    .dot(*p.normal_dir.as_ref())
                    .abs()
                    > EPS
            }) {
                return None;
            }
            if p.normal_dir.as_ref().cross(z).norm() < 1e-12 {
                let upper = usize::from(p.normal_dir.as_ref().dot(z) > 0.);
                if caps[upper]
                    .replace((height(p.origin), ring.len()))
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
        if runs.insert(ring[0], (f.surface_index, n, ring)).is_some() {
            return None;
        }
    }
    let [(bottom, count), (top, other)] = [caps[0]?, caps[1]?];
    if bottom.abs() > EPS
        || section.low[2] <= bottom + CLEAR
        || section.high[2] >= top - CLEAR
        || count != other
        || t.vertices.len() != 2 * count
    {
        return None;
    }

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
        let (i, n, ring) = runs.remove(&v)?;
        let point = |j: usize| t.vertices[ring[j]].point;
        for j in 0..=n {
            if height(point(j)).abs() > EPS
                || (point(2 * n + 1 - j) - point(j) - z * (top - bottom)).norm() > EPS
            {
                return None;
            }
        }
        let surface = &tool.geometry.surfaces[i];
        let mut rail = Vec::new();
        if let Some(c) = surface.as_any().downcast_ref::<CylinderSurface>() {
            if n < 2
                || (*c.axis.as_ref() - z).norm() > 1e-12
                || height(c.center).abs() > EPS
                || c.radius <= CLEAR
                || !inside(c.center, c.radius)
            {
                return None;
            }
            let first = *c.ref_dir.as_ref();
            let radial = |j| (point(j) - c.center) / c.radius;
            let step = z.dot(first.cross(radial(1))).atan2(first.dot(radial(1)));
            if !(0. < step && step < PI) || c.radius * step <= CLEAR {
                return None;
            }
            for j in 0..=n {
                let (s, co) = (step * j as f64).sin_cos();
                if (point(j) - c.center - (first * co + z.cross(first) * s) * c.radius).norm() > EPS
                {
                    return None;
                }
            }
            turns += n as f64 * step;
            normals.push((first, radial(n)));
        } else {
            let plane = surface.as_any().downcast_ref::<Plane>()?;
            let a = *plane.normal_dir.as_ref();
            if n != 1
                || a.dot(z).abs() > 1e-12
                || (point(1) - point(0)).cross(z).dot(a) <= CLEAR
                || !inside(point(0), 0.)
                || !inside(point(1), 0.)
            {
                return None;
            }
            normals.push((a, a));
        }
        // Traverse the original stations backwards, borrowing the last
        // point of each reversed run from its neighbor.
        for j in (1..=n).rev() {
            rail.push(point(j) + z * section.low[2]);
        }
        hole.push((geometry.add_surface(surface.clone()), rail));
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
    Some(hole)
}
