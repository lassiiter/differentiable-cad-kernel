//! Shared outer samples for trimmed graph faces and grids around rectangular holes.
mod base;
mod divider;
use super::{padded_grid, TessellationParams, TriangleMesh};
use divider::{intersects, Divider};
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_topo::{FaceId, Topology};

pub(super) fn grid_steps(params: &TessellationParams) -> u32 {
    let n = params.circle_segments.clamp(24, super::EXPLICIT_SEG_CEIL);
    n + n % 2
}

/// Use one fixed subdivision on both twins of a straight outer edge.
/// Leave tolerance-driven and arbitrary trim paths unchanged.
pub(super) fn outer_steps(
    topo: &Topology,
    face: FaceId,
    params: &TessellationParams,
) -> Option<usize> {
    if topo.trimmed_patch != Some(face)
        || params
            .chord_tolerance
            .is_some_and(|x| x.is_finite() && x > 0.)
        || params
            .angular_tolerance
            .is_some_and(|x| x.is_finite() && x > 0.)
    {
        return None;
    }
    Some(grid_steps(params) as usize)
}

pub(super) fn edge_uv(side: usize, i: usize, n: usize) -> Point2 {
    let t = i as f64 / n as f64;
    let back = (n - i) as f64 / n as f64;
    match side {
        0 => Point2::new(t, 0.),
        1 => Point2::new(1., t),
        2 => Point2::new(back, 1.),
        _ => Point2::new(0., back),
    }
}

pub(super) fn outer_index(base: usize, n: usize, side: usize, i: usize) -> usize {
    match i {
        0 => side,
        k if k == n => (side + 1) % 4,
        k => base + side * (n - 1) + k - 1,
    }
}

/// The outer corners occupy slots 0..4 and the inset grid is already
/// complete. Append shared samples in side order. Connect corresponding
/// intervals without choosing a diagonal from the current geometry.
pub(super) fn outer_band(
    base: usize,
    n: usize,
    rails: usize,
    inner: impl Fn(usize, usize) -> usize,
    mut sample: impl FnMut(Point2),
    mut triangle: impl FnMut([usize; 3]),
) {
    for side in 0..4 {
        for i in 1..n {
            sample(edge_uv(side, i, n));
        }
        let outer = |i| outer_index(base, n, side, i);
        if rails == n {
            // Preserve both the diagonal and triangle order on matched rows.
            for i in 0..n {
                let (a, b) = (outer(i), outer(i + 1));
                let (c, d) = (inner(side, i + 1), inner(side, i));
                triangle([a, b, c]);
                triangle([a, c, d]);
            }
            continue;
        }
        // Merge the two ordered rows by interval midpoint. Moving rim
        // stations may slide along the inset, without changing indices.
        let (mut i, mut j) = (0, 0);
        while i < n || j < rails {
            if j == rails || (i < n && (2 * i + 1) * rails < (2 * j + 1) * n) {
                triangle([outer(i), outer(i + 1), inner(side, j)]);
                i += 1;
            } else {
                triangle([outer(i), inner(side, j + 1), inner(side, j)]);
                j += 1;
            }
        }
    }
}

/// Triangulate between two ordered rows of a graph mesh. Every step
/// advances exactly one row, so a monotone path uses every boundary
/// interval once. Minimize the sum of squared bridge lengths among
/// paths with positive chart area both before and after f32 storage.
/// Use this metric for unconstrained rows.
pub(super) fn bridge(
    points: &[Point3],
    outer: &[usize],
    inner: &[usize],
) -> Option<Vec<[usize; 3]>> {
    bridge_by(points, outer, inner, |i, j| {
        (points[outer[i]] - points[inner[j]]).norm_squared()
    })
}

/// Match fractions along ordered rows. Use the numerator of the
/// difference so equal costs stay equal during edits. Keep the same
/// signed area constraints as the minimum-length path.
fn ordered_bridge(points: &[Point3], outer: &[usize], inner: &[usize]) -> Option<Vec<[usize; 3]>> {
    bridge_by(points, outer, inner, |i, j| {
        let offset = (i * (inner.len() - 1)).abs_diff(j * (outer.len() - 1)) as f64;
        offset * offset
    })
}

fn bridge_by(
    points: &[Point3],
    outer: &[usize],
    inner: &[usize],
    weight: impl Fn(usize, usize) -> f64,
) -> Option<Vec<[usize; 3]>> {
    let axis = (points[1] - points[0]).cross(points[3] - points[0]);
    let rounded = |i: usize| {
        let p = points[i];
        Point3::new(p.x as f32 as f64, p.y as f32 as f64, p.z as f32 as f64)
    };
    let valid = |a: usize, b: usize, c: usize| {
        (points[b] - points[a])
            .cross(points[c] - points[a])
            .dot(axis)
            > 0.
            && (rounded(b) - rounded(a))
                .cross(rounded(c) - rounded(a))
                .dot(axis)
                > 0.
    };
    let mut step = vec![false; outer.len() * inner.len()];
    let mut cost = vec![f64::INFINITY; inner.len()];
    for (i, &a) in outer.iter().enumerate() {
        for (j, &b) in inner.iter().enumerate() {
            if i == 0 && j == 0 {
                cost[j] = 0.;
                continue;
            }
            let from_outer = i > 0 && valid(outer[i - 1], a, b);
            let from_inner = j > 0 && valid(a, b, inner[j - 1]);
            let x = if from_outer { cost[j] } else { f64::INFINITY };
            let y = if from_inner {
                cost[j - 1]
            } else {
                f64::INFINITY
            };
            step[i * inner.len() + j] = x <= y;
            cost[j] = x.min(y) + weight(i, j);
        }
    }
    let (mut i, mut j) = (outer.len() - 1, inner.len() - 1);
    if !cost[j].is_finite() {
        return None;
    }
    let mut triangles = Vec::with_capacity(i + j);
    while i + j > 0 {
        let (a, b) = (outer[i], inner[j]);
        if step[i * inner.len() + j] {
            i -= 1;
            triangles.push([outer[i], a, b]);
        } else {
            j -= 1;
            triangles.push([a, b, inner[j]]);
        }
    }
    triangles.reverse();
    Some(triangles)
}

// Select a fixed material band, so small edits do not move grid
// coordinates without a corresponding derivative. Narrow cuts need
// room between this band and the rim even at coarse resolution.
pub(super) fn band(n: usize, gap: f64, shared: bool, replayable: bool) -> Option<f64> {
    let pad = 1. / ((n + 2) as f64).powi(2);
    if gap > 2. * pad {
        return Some(pad);
    }
    // An ordinary f32 mesh can pick its inset afresh. Preserve its
    // wider separation to limit roundoff. An f64 capture needs room
    // for a moving rim. Four epsilons stay below the 1e-5 mm cut
    // margin for spans up to 20 mm. Replay checks signed areas
    // independently, including on larger spans.
    let spacings = if replayable { 4. } else { 8. };
    let thin = spacings * f32::EPSILON as f64;
    shared.then(|| {
        if gap > 1.5 * thin {
            thin
        } else {
            2f64.powi(gap.log2().floor() as i32 - 1)
        }
    })
}

// Near tangency a chord of the grid line can span the whole narrow
// region. Flip a shared diagonal only when both replacement triangles
// agree with all corner normals before and after f32 conversion.
fn orient_strip(
    mesh: &mut TriangleMesh,
    points: &[Point3],
    coords: &[Point2],
    surface: &dyn vcad_kernel_geom::Surface,
    reversed: bool,
) -> Option<()> {
    let normal: Vec<_> = coords
        .iter()
        .map(|&uv| *surface.normal(uv) * if reversed { -1. } else { 1. })
        .collect();
    if normal.iter().any(|n| !n.norm_squared().is_finite()) {
        return None;
    }
    let axis =
        (points[1] - points[0]).cross(points[3] - points[0]) * if reversed { -1. } else { 1. };
    let quality = |[a, b, c]: [u32; 3]| {
        let ids = [a as usize, b as usize, c as usize];
        let [a, b, c] = ids.map(|i| points[i]);
        let rounded =
            |p: Point3| Point3::new(p.x as f32 as f64, p.y as f32 as f64, p.z as f32 as f64);
        let check = |x: Point3, y: Point3, z: Point3| {
            let n = (y - x).cross(z - x);
            let area = n.dot(axis);
            if !area.is_finite() || area <= 0. || !n.norm_squared().is_finite() {
                return -1.;
            }
            let agreement = ids
                .iter()
                .map(|&i| n.dot(normal[i]))
                .fold(f64::INFINITY, f64::min);
            agreement / n.norm()
        };
        check(a, b, c).min(check(rounded(a), rounded(b), rounded(c)))
    };
    let tris = mesh.indices.as_chunks_mut::<3>().0;
    for i in 0..tris.len() {
        // A nearly tangent triangle can invert on the next edit even
        // when the chart area is positive. Prefer a diagonal that keeps
        // both triangles closer to the normal than to the tangent plane.
        let original = quality(tris[i]);
        if original >= std::f64::consts::FRAC_1_SQRT_2 {
            continue;
        }
        let mut best = None;
        let mut score = original.max(0.);
        for k in 0..3 {
            let [a, b, c] = [0, 1, 2].map(|j| tris[i][(k + j) % 3]);
            let Some((j, d)) = tris.iter().enumerate().find_map(|(j, t)| {
                (0..3)
                    .find(|&l| t[l] == b && t[(l + 1) % 3] == a)
                    .map(|l| (j, t[(l + 2) % 3]))
            }) else {
                continue;
            };
            let pair = [[a, d, c], [b, c, d]];
            let candidate = quality(pair[0]).min(quality(pair[1]));
            if candidate > score {
                score = candidate;
                best = Some((j, pair));
            }
        }
        if let Some((j, pair)) = best {
            tris[i] = pair[0];
            tris[j] = pair[1];
        } else if original <= 0. {
            return None;
        }
    }
    // A bridge and a repaired bridge can produce the same oriented
    // triangles in different slots. Use only local material indices to
    // choose the first corner and order, before welding split normals.
    for tri in tris.iter_mut() {
        let first = if tri[0] < tri[1].min(tri[2]) {
            0
        } else if tri[1] < tri[2] {
            1
        } else {
            2
        };
        tri.rotate_left(first);
    }
    tris.sort_unstable();
    Some(())
}

// A rectangular trim at fixed material fractions can connect to a fixed
// chart grid. Keep every sample of the opening and never place a grid
// vertex inside it. Leave other trims to the general region triangulator.
pub(super) fn opening_grid(
    topo: &Topology,
    face_id: FaceId,
    surface: &dyn vcad_kernel_geom::Surface,
    n: u32,
    reversed: bool,
    rays: Option<&mut Vec<super::frozen::RingRay>>,
    samples: Option<(&mut Vec<Point3>, &mut Vec<Point2>)>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[face_id];
    let holes = &face.inner_loops;
    let shared = topo.trimmed_patch == Some(face_id);
    if holes.len() != 1
        && !(shared && (holes.len() == 2 || (holes.len() >= 3 && topo.trim_stations.is_empty())))
    {
        return None;
    }
    let mut stations = 0;
    let ((u0, u1), (v0, v1)) = surface.domain();
    let uv = |x, y| Point2::new(u0 + (u1 - u0) * x, v0 + (v1 - v0) * y);
    let origin = surface.evaluate(uv(0., 0.));
    let dx = surface.evaluate(uv(1., 0.)) - origin;
    let dy = surface.evaluate(uv(0., 1.)) - origin;
    let xy = |p: Point3| {
        let r = p - origin;
        [r.dot(dx) / dx.norm_squared(), r.dot(dy) / dy.norm_squared()]
    };
    // Index each rectangular rim in its own material coordinates.
    // All holes share a single grid and its fixed outer band.
    let mut clearance = [1_f64; 4];
    let mut trims = Vec::new();
    for &hole in holes {
        let ids = topo.loop_vertices(hole);
        let m = ids.len() / 4;
        if m < 2 || ids.len() != 4 * m {
            return None;
        }
        // Match natural parameter order, independently of the loop direction.
        let mut ids = ids;
        if !reversed {
            ids.reverse();
        }
        if shared && holes.len() >= 2 && ids.iter().all(|v| !topo.trim_stations.contains_key(v)) {
            // The periodic wall has no linear station constraints.
            // Its four rational arcs start at the axial extrema.
            let mut trim = Vec::new();
            for id in ids {
                let p = topo.vertices[id].point;
                let [x, y] = xy(p);
                let w = uv(x, y);
                if (surface.evaluate(w) - p).norm() > 1e-8 {
                    return None;
                }
                trim.push((p, w));
            }
            let first = (0..trim.len()).min_by(|&a, &b| trim[a].1.y.total_cmp(&trim[b].1.y))?;
            trim.rotate_left(first);
            let [x, y, r, s] = [
                xy(trim[3 * m].0)[0],
                xy(trim[0].0)[1],
                xy(trim[m].0)[0],
                xy(trim[2 * m].0)[1],
            ];
            if !(0. < x && x < r && r < 1. && 0. < y && y < s && s < 1.) {
                return None;
            }
            for &(p, _) in &trim {
                let [u, v] = xy(p);
                let a = (2. * u - x - r) / (r - x);
                let b = (2. * v - y - s) / (s - y);
                if (a * a + b * b - 1.).abs() > 1e-8 {
                    return None;
                }
            }
            for (gap, d) in clearance.iter_mut().zip([x, y, 1. - r, 1. - s]) {
                *gap = gap.min(d);
            }
            trims.push(([x, y, r, s], trim, true));
            continue;
        }
        stations += 4 * (m - 1);
        let start = (0..ids.len()).min_by(|&a, &b| {
            let key = |i: usize| xy(topo.vertices[ids[i]].point).iter().sum::<f64>();
            key(a).total_cmp(&key(b))
        })?;
        ids.rotate_left(start);
        let [x, y] = xy(topo.vertices[ids[0]].point);
        let [r, s] = xy(topo.vertices[ids[2 * m]].point);
        if !(0. < x && x < r && r < 1. && 0. < y && y < s && s < 1.) {
            return None;
        }
        let mut trim = Vec::new();
        for (i, &id) in ids.iter().enumerate() {
            let f = (i % m) as f64 / m as f64;
            let w = match i / m {
                0 => uv(x + (r - x) * f, y),
                1 => uv(r, y + (s - y) * f),
                2 => uv(r - (r - x) * f, s),
                _ => uv(x, s - (s - y) * f),
            };
            let p = topo.vertices[id].point;
            let err = (surface.evaluate(w) - p).norm();
            if !err.is_finite()
                || err > 1e-8
                || topo.trim_stations.contains_key(&id) != (i % m != 0)
            {
                return None;
            }
            trim.push((p, w));
        }
        for (gap, d) in clearance.iter_mut().zip([x, y, 1. - r, 1. - s]) {
            *gap = gap.min(d);
        }
        trims.push(([x, y, r, s], trim, false));
    }
    if topo.trim_stations.len() != stations {
        return None;
    }
    // Away from the shared outer band, reserve a quarter cell between the moving boundary
    // and the fixed grid. A grid point on the rim would flip ownership
    // on infinitesimal edits at simple fractions such as one quarter.
    let inset = band(
        n as usize,
        clearance.into_iter().fold(1., f64::min),
        shared,
        samples.is_some(),
    )?;
    let index = |t: f64| (t - inset) * n as f64 / (1. - 2. * inset);
    let interval = |a, b| {
        let lo = (index(a) - 0.25).floor();
        let hi = (index(b) + 0.25).ceil();
        if shared {
            Some((lo.max(0.) as u32, hi.min(n as f64) as u32))
        } else {
            (lo >= 0. && hi <= n as f64).then_some((lo as u32, hi as u32))
        }
    };
    let mut boxes: Vec<[u32; 4]> = Vec::new();
    for &([x, y, r, s], _, _) in &trims {
        let (left, right) = interval(x, r)?;
        let (bottom, top) = interval(y, s)?;
        boxes.push([left, right, bottom, top]);
    }
    let mut moving = if boxes.len() > 3 {
        let rims: Vec<_> = trims.iter().map(|t| t.0).collect();
        divider::partition(&mut boxes, &rims, index, n)?
    } else {
        Vec::new()
    };
    let mut dividers = Vec::new();
    let mut separator = None;
    let mut moving_supports = None;
    if boxes.len() == 3 {
        // First split the three windows along existing material lines.
        // A gap between lines can use a fixed dyadic coordinate, as
        // long as relocating that line preserves the other window.
        for i in 0..boxes.len() {
            for j in 0..i {
                if !intersects(boxes[i], boxes[j]) {
                    continue;
                }
                let mut best = None;
                for axis in 0..2 {
                    for (a, b) in [(i, j), (j, i)] {
                        let lo = index(trims[a].0[axis + 2]);
                        let hi = index(trims[b].0[axis]);
                        let k = ((lo + hi) / 2.).round();
                        if hi - lo > 0.5 && best.is_none_or(|(_, _, _, _, gap)| hi - lo > gap) {
                            best = Some((a, b, axis, k as u32, hi - lo));
                        }
                    }
                }
                let Some((a, b, axis, k, _)) = best else {
                    continue;
                };
                let (lo, hi) = (trims[a].0[axis + 2], trims[b].0[axis]);
                let side = 2 * axis;
                if index(lo) + 0.125 >= k as f64 || k as f64 + 0.125 >= index(hi) {
                    let other = boxes[3 - i - j];
                    if other[side] == k || other[side + 1] == k {
                        continue;
                    }
                    let unit = 2f64.powi((hi - lo).log2().floor() as i32 - 2);
                    let mid = ((lo + hi) * 0.5 / unit).round() * unit;
                    dividers.push((axis, k, mid));
                }
                boxes[a][side + 1] = boxes[a][side + 1].min(k);
                boxes[b][side] = boxes[b][side].max(k);
            }
        }
        // Two overlaps can remain when one bore shares cells with
        // both neighbors. Give the more nearly aligned pair a moving
        // divider and leave the staggered pair in one diagonal patch.
        // Only one row moves, so no grid node needs two motion recipes.
        let joins = |i: usize, j: usize| intersects(boxes[i], boxes[j]);
        let middle = (0..3).find(|&i| {
            let (a, b) = ((i + 1) % 3, (i + 2) % 3);
            joins(i, a) && joins(i, b) && !joins(a, b)
        });
        if let Some(c) = middle {
            let m = trims[0].1.len();
            if !trims.iter().all(|t| t.2 && t.1.len() == m) {
                return None;
            }
            let mut best: Option<(f64, usize, usize, usize, f64)> = None;
            for end in [(c + 1) % 3, (c + 2) % 3] {
                for axis in 0..2 {
                    let (u, v) = (trims[c].0, trims[end].0);
                    let t = 1 - axis;
                    let overlap = u[t + 2].min(v[t + 2]) - u[t].max(v[t]);
                    let score = overlap / (u[t + 2] - u[t]).min(v[t + 2] - v[t]);
                    let (a, b) = if u[axis] < v[axis] {
                        (c, end)
                    } else {
                        (end, c)
                    };
                    let (lo, hi) = (trims[a].0[axis + 2], trims[b].0[axis]);
                    if lo < hi && score > 0. && best.is_none_or(|(s, ..)| score > s) {
                        best = Some((score, axis, a, b, (lo + hi) * 0.5));
                    }
                }
            }
            let (_, axis, a, b, mid) = best?;
            let k = (index(mid).round() as u32).clamp(1, n - 1);
            if boxes[a][2 * axis] >= k || boxes[b][2 * axis + 1] <= k {
                return None;
            }
            boxes[a][2 * axis + 1] = k;
            boxes[b][2 * axis] = k;
            separator = Some((axis, k, mid));
            moving_supports = Some([a, b]);
        }
        // Put the remaining overlapping windows first. Keep the two
        // divider support identities in the same order as their rims.
        if let Some(i) = (0..3).find(|&i| intersects(boxes[(i + 1) % 3], boxes[(i + 2) % 3])) {
            let shift = (i + 1) % 3;
            boxes.rotate_left(shift);
            trims.rotate_left(shift);
            moving_supports = moving_supports.map(|pair| pair.map(|h| (h + 3 - shift) % 3));
        } else if moving_supports.is_some() {
            // The cut also removed the second overlap. There is no
            // diagonal patch, and the two-rim web assumes slots 0, 1.
            return None;
        }
    }
    // Two disjoint holes may need the same cell. In that case
    // allocate a common grid line in the gap. It belongs to both
    // strips, which traverse its intervals in opposite directions.
    let mut overlap = None;
    if let [[l, r, b, t], [x, y, u, v], ..] = boxes.as_slice() {
        if l < y && x < r && b < v && u < t {
            let mut best = None;
            for axis in 0..2 {
                for i in 0..2 {
                    let lo = trims[i].0[axis + 2];
                    let hi = trims[1 - i].0[axis];
                    if hi > lo && best.is_none_or(|(_, _, a, z)| hi - lo > z - a) {
                        best = Some((axis, i, lo, hi));
                    }
                }
            }
            // Avoid squeezing a grid line into a vanishing projected
            // gap when the disks are well separated diagonally. Extend
            // the diagonal layout by two radial station scales.
            let across = separator.is_some()
                || best.is_none_or(|(axis, _, lo, hi)| {
                    let [a, b] = [trims[0].0, trims[1].0];
                    let j = 1 - axis;
                    let span = |v: [f64; 4], k: usize| v[k + 2] - v[k];
                    let delta = (a[j] + a[j + 2] - b[j] - b[j + 2]).abs();
                    delta > span(a, j).min(span(b, j))
                        && hi - lo < 4. * span(a, axis).min(span(b, axis)) / trims[0].1.len() as f64
                });
            if across && trims.iter().all(|r| r.2) && trims[0].1.len() == trims[1].1.len() {
                // Each axis has an earlier and a later center. Extend
                // the outside ends if one grid interval contains the
                // other. This keeps the union boundary in eight runs,
                // including zero-length runs for coincident sides.
                let mut lengths = [0usize; 2];
                for (axis, length) in lengths.iter_mut().enumerate() {
                    let center = |i: usize| trims[i].0[axis] + trims[i].0[axis + 2];
                    let i = usize::from(center(0) > center(1));
                    let j = 2 * axis;
                    boxes[i][j] = boxes[i][j].min(boxes[1 - i][j]);
                    boxes[1 - i][j + 1] = boxes[i][j + 1].max(boxes[1 - i][j + 1]);
                    *length = (boxes[i][j + 1] - boxes[1 - i][j]) as usize;
                }
                overlap = Some(lengths);
            } else {
                let (axis, i, lo, hi) = best?;
                // The three-window bridge can follow the exact gap
                // midpoint. Preserve the fixed material grid of the
                // older two-window fan.
                let mid = if boxes.len() == 3 {
                    moving_supports = Some([i, 1 - i]);
                    (lo + hi) * 0.5
                } else {
                    let unit = 2f64.powi((hi - lo).log2().floor() as i32 - 2);
                    ((lo + hi) * 0.5 / unit).round() * unit
                };
                if !(lo < mid && mid < hi) {
                    return None;
                }
                let k = (index(mid).round() as u32).clamp(1, n - 1);
                let j = 2 * axis;
                boxes[i][j] = boxes[i][j].min(k - 1);
                boxes[i][j + 1] = k;
                boxes[1 - i][j] = k;
                boxes[1 - i][j + 1] = boxes[1 - i][j + 1].max(k + 1);
                separator = Some((axis, k, mid));
            }
        }
    }
    if boxes.len() == 3 {
        if (0..2).any(|i| intersects(boxes[i], boxes[2])) {
            return None;
        }
        // A divider applies along a whole grid row. Check all three
        // windows against it, including the one outside the strip.
        for (axis, k, mid) in dividers.iter().copied().chain(separator) {
            if k == 0 || k >= n || (index(mid) - k as f64).abs() >= 1. {
                return None;
            }
            for (bounds, (rim, _, _)) in boxes.iter().zip(&trims) {
                if (bounds[2 * axis] == k && mid >= rim[axis])
                    || (bounds[2 * axis + 1] == k && mid <= rim[axis + 2])
                {
                    return None;
                }
            }
        }
    }
    let mut points = Vec::new();
    let mut coords = Vec::new();
    // A single small gap must not squeeze the grid against the
    // other three sides. In ordinary precision reserve half of each
    // gap, capped at the regular pad. Captures keep a fixed chart.
    let pad = 1. / ((n + 2) as f64).powi(2);
    let adaptive = shared && samples.is_none() && inset < pad;
    let margins = adaptive.then(|| clearance.map(|g| (g * 0.5).min(pad)));
    let mut mesh = padded_grid(
        surface,
        n + 2,
        reversed,
        Some(&mut points),
        Some(&mut coords),
        inset,
        margins,
    );
    let active = moving
        .iter()
        .map(|cut| (cut.axis, cut.line, cut.mid, cut.span.clone()));
    for (axis, k, mid, span) in dividers
        .into_iter()
        .chain(separator)
        .map(|(axis, k, mid)| (axis, k, mid, 0..=n))
        .chain(active)
    {
        for h in span {
            let (i, j) = if axis == 0 { (k, h) } else { (h, k) };
            let slot = (4 + i + j * (n + 1)) as usize;
            let w = &mut coords[slot];
            if axis == 0 {
                w.x = u0 + (u1 - u0) * mid;
            } else {
                w.y = v0 + (v1 - v0) * mid;
            }
            let point = surface.evaluate(*w);
            let normal = *surface.normal(*w) * if reversed { -1. } else { 1. };
            points[slot] = point;
            mesh.vertices[3 * slot..3 * slot + 3].copy_from_slice(&[
                point.x as f32,
                point.y as f32,
                point.z as f32,
            ]);
            mesh.normals[3 * slot..3 * slot + 3].copy_from_slice(&[
                normal.x as f32,
                normal.y as f32,
                normal.z as f32,
            ]);
        }
    }
    // A grid chord across nearly tangent arcs can be orders of magnitude
    // longer than the gap. For aligned rims, omit the middle of the shared
    // line and join corresponding material stations directly. Use the
    // central half of each facing arc, leaving the ends for the grid.
    // The omitted web grid nodes are specific to an isolated pair.
    if let (Some(pair), Some((axis, line, mid))) = (moving_supports, separator) {
        moving.push(Divider {
            pair,
            axis,
            line,
            mid,
            span: 0..=n,
            web: None,
        });
    }
    let web = |cut: &Divider| {
        let [lower, upper] = cut.pair;
        let axis = cut.axis;
        let along = 1 - axis;
        let m = trims[lower].1.len() / 4;
        let half = m / 4;
        if half == 0 || trims[upper].1.len() != 4 * m {
            return None;
        }
        let start = (1 + axis) * m;
        let opposite = ((3 + axis) % 4 + 4) * m;
        let mut lo = 1_f64;
        let mut hi = 0_f64;
        let mut previous = None;
        for j in 0..=2 * half {
            let a = xy(trims[lower].1[start - half + j].0)[along];
            let b = xy(trims[upper].1[(opposite + half - j) % (4 * m)].0)[along];
            // The pairs must be strictly ordered in the common projection.
            // For staggered arcs retain the independent bridges.
            let (left, right) = if axis == 0 { (a, b) } else { (-a, -b) };
            if boxes.len() == 3 && previous.is_some_and(|p| left.min(right) <= p) {
                return None;
            }
            previous = Some(left.max(right));
            lo = lo.min(a).min(b);
            hi = hi.max(a).max(b);
        }
        let (l, r) = interval(lo, hi)?;
        let j = 2 * along;
        (l + 1 < r
            && cut
                .pair
                .iter()
                .all(|&h| boxes[h][j] <= l && r <= boxes[h][j + 1]))
        .then_some((l, r))
    };
    let mut owner = vec![None; boxes.len()];
    if overlap.is_none() {
        for cut in &mut moving {
            cut.web = web(cut);
            for h in cut.pair {
                owner[h] = Some((cut.axis, h == cut.pair[1], cut.web.is_some()));
            }
        }
    }
    let mut map = vec![u32::MAX; points.len()];
    let mut kept = 0;
    for (i, out) in map.iter_mut().enumerate() {
        if i >= 4 {
            let j = i as u32 - 4;
            let (u, v) = (j % (n + 1), j / (n + 1));
            if moving.iter().any(|cut| {
                let (line, pos) = if cut.axis == 0 { (u, v) } else { (v, u) };
                line == cut.line && cut.web.is_some_and(|(l, r)| l < pos && pos < r)
            }) {
                continue;
            }
            if boxes
                .iter()
                .any(|&[left, right, bottom, top]| left < u && u < right && bottom < v && v < top)
            {
                continue;
            }
        }
        *out = kept as u32;
        points[kept] = points[i];
        coords[kept] = coords[i];
        for d in 0..3 {
            mesh.vertices[3 * kept + d] = mesh.vertices[3 * i + d];
            mesh.normals[3 * kept + d] = mesh.normals[3 * i + d];
        }
        kept += 1;
    }
    points.truncate(kept);
    coords.truncate(kept);
    mesh.vertices.truncate(3 * kept);
    mesh.normals.truncate(3 * kept);
    // padded_grid emits two triangles per cell followed by the outside fan.
    if shared {
        mesh.indices.truncate((6 * n * n) as usize);
    }
    for (i, tri) in std::mem::take(&mut mesh.indices)
        .chunks_exact(3)
        .enumerate()
    {
        let j = i as u32 / 2;
        if boxes.iter().any(|&[left, right, bottom, top]| {
            (left..right).contains(&(j % n)) && (bottom..top).contains(&(j / n))
        }) {
            continue;
        }
        mesh.indices.extend(tri.iter().map(|&id| map[id as usize]));
    }
    if shared {
        let n = n as usize;
        let inner = |side, i| {
            let (x, y) = match side {
                0 => (i, 0),
                1 => (n, i),
                2 => (n - i, n),
                _ => (0, n - i),
            };
            map[4 + x + y * (n + 1)] as usize
        };
        outer_band(
            kept,
            n,
            n,
            inner,
            |w| {
                let w = uv(w.x, w.y);
                let p = surface.evaluate(w);
                let normal = *surface.normal(w) * if reversed { -1. } else { 1. };
                mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
                mesh.normals
                    .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
                points.push(p);
                coords.push(w);
            },
            |[a, b, c]| {
                let tri = if reversed { [a, c, b] } else { [a, b, c] };
                mesh.indices.extend(tri.map(|i| i as u32));
            },
        );
        kept = points.len();
    }
    let first = kept;
    let mut facing = vec![Vec::new(); boxes.len()];
    let mut runs: [[Vec<usize>; 4]; 2] = Default::default();
    for (h, (([x, y, r, s], trim, circular), [left, right, bottom, top])) in
        trims.into_iter().zip(boxes.iter().copied()).enumerate()
    {
        let m = trim.len() / 4;
        for (p, w) in trim {
            let normal = *surface.normal(w) * if reversed { -1. } else { 1. };
            mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
            mesh.normals
                .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
            points.push(p);
            coords.push(w);
        }
        // Use fixed fractions for every captured strip and for roomy
        // sides. On a tight side the endpoints of a grid interval can
        // overhang the rim. Rounding can reverse a long diagonal there.
        for side in 0..4 {
            let count = if side % 2 == 0 {
                right - left
            } else {
                top - bottom
            };
            let outer = |i| {
                let (x, y) = match side {
                    0 => (left + i, bottom),
                    1 => (right, bottom + i),
                    2 => (right - i, top),
                    _ => (left, top - i),
                };
                map[(4 + x + y * (n + 1)) as usize]
            };
            if overlap.is_some() && h < 2 {
                runs[h][side] = (0..=count).map(|i| outer(i) as usize).collect();
                continue;
            }
            let inner = |j: usize| (kept + (side * m + j) % (4 * m)) as u32;
            if circular
                && (owner[h].is_some()
                    || (boxes.len() == 3 && separator.is_some() && overlap.is_some()))
            {
                // A squeezed side cannot safely fan to one tangent point.
                // Join the side to the arc between the two angular bisectors.
                let row: Vec<_> = (0..=count).map(|i| outer(i) as usize).collect();
                let rim: Vec<_> = (0..=m).map(|j| inner(4 * m - m / 2 + j) as usize).collect();
                let triangles = if owner[h].is_some_and(|(axis, upper, web)| {
                    web && side == (1 + axis + 2 * usize::from(upper)) % 4
                }) {
                    let missing = |i: &usize| *i == u32::MAX as usize;
                    let l = row.iter().position(missing)?;
                    let r = row.iter().rposition(missing)? + 1;
                    let (a, b) = (m / 2 - m / 4, m / 2 + m / 4);
                    let mut tails = ordered_bridge(&points, &row[..l], &rim[..=a])?;
                    tails.extend(ordered_bridge(&points, &row[r..], &rim[b..])?);
                    facing[h].push(row[l - 1]);
                    facing[h].extend_from_slice(&rim[a..=b]);
                    facing[h].push(row[r]);
                    tails
                } else {
                    // Use material order even when the facing stations
                    // are staggered. A shortest diagonal can switch under
                    // an infinitesimal edit with both triangles valid.
                    ordered_bridge(&points, &row, &rim)?
                };
                for [a, b, c] in triangles {
                    let tri = if reversed { [a, c, b] } else { [a, b, c] };
                    mesh.indices.extend(tri.map(|i| i as u32));
                }
                continue;
            }
            if circular {
                // Each box edge sees the corresponding support point.
                // The next corner lies outside every tangent along
                // the following quadrant. This choice is invariant
                // under local edits of the center and radius.
                let mut push = |a, b, c| {
                    mesh.indices
                        .extend(if reversed { [a, c, b] } else { [a, b, c] });
                };
                for i in 0..count {
                    push(outer(i), outer(i + 1), inner(0));
                }
                for j in 0..m {
                    push(outer(count), inner(j + 1), inner(j));
                }
                continue;
            }
            if adaptive && [y, 1. - r, 1. - s, x][side] <= 2. * pad {
                let row: Vec<_> = (0..=count).map(|i| outer(i) as usize).collect();
                let rim: Vec<_> = (0..=m).map(|j| inner(j) as usize).collect();
                for [a, b, c] in bridge(&points, &row, &rim)? {
                    let tri = if reversed { [a, c, b] } else { [a, b, c] };
                    mesh.indices.extend(tri.map(|i| i as u32));
                }
                continue;
            }
            let (mut i, mut j) = (0, 0);
            while i < count || j < m {
                let a = outer(i);
                let c = inner(j);
                let b = if j == m || (i < count && (i + 1) as usize * m <= (j + 1) * count as usize)
                {
                    i += 1;
                    outer(i)
                } else {
                    j += 1;
                    inner(j)
                };
                mesh.indices
                    .extend(if reversed { [a, c, b] } else { [a, b, c] });
            }
        }
        kept += 4 * m;
    }
    if let Some(lengths) = overlap {
        for [a, b, c] in diagonal_pair(
            &points,
            first,
            (kept - first) / (4 * boxes.len()),
            runs,
            lengths,
            separator.is_some(),
        )? {
            let tri = if reversed { [a, c, b] } else { [a, b, c] };
            mesh.indices.extend(tri.map(|i| i as u32));
        }
    }
    for cut in &moving {
        let [lower, upper] = cut.pair;
        if cut.web.is_some() {
            // Both rows run from the same first cap to the same last cap.
            facing[upper].reverse();
            let (a, b) = (&facing[lower], &facing[upper]);
            if a.len() != b.len() || a.first() != b.first() || a.last() != b.last() {
                return None;
            }
            let mut push = |a, b, c| {
                let tri = if reversed { [a, c, b] } else { [a, b, c] };
                mesh.indices.extend(tri.map(|i| i as u32));
            };
            for i in 1..a.len() {
                if i > 1 {
                    push(a[i - 1], b[i - 1], b[i]);
                }
                if i + 1 < a.len() {
                    push(a[i - 1], b[i], a[i]);
                }
            }
        }
    }
    if !moving.is_empty() {
        orient_strip(&mut mesh, &points, &coords, surface, reversed)?;
    }
    if let Some(out) = rays {
        for cut in moving {
            let [lower, upper] = cut.pair;
            let (axis, k) = (cut.axis, cut.line);
            // Each rim starts at -Y and runs through +X, +Y, -X.
            // Track the opposing extremal stations after window rotation.
            let m = (kept - first) / (4 * boxes.len());
            let ends = [
                first + (4 * lower + 1 + axis) * m,
                first + (4 * upper + (3 + axis) % 4) * m,
            ];
            let nodes = cut
                .span
                .filter_map(|h| {
                    let (x, y) = if axis == 0 { (k, h) } else { (h, k) };
                    let id = map[(4 + x + y * (n + 1)) as usize];
                    (id != u32::MAX).then_some(id as usize)
                })
                .collect();
            out.push(super::frozen::RingRay {
                face: 0, // Remapped along with local nodes during welding.
                ends,
                uv: ends.map(|i| coords[i]),
                fraction: 0.5,
                chart: super::frozen::ChartMotion::Divider(axis),
                nodes,
            });
        }
    }
    if let Some((p, w)) = samples {
        p.extend(points);
        w.extend(coords);
    }
    Some(mesh)
}

// Rotate the frame by quarter turns until the first base opening
// lies to the left of the second. Connect the facing vertical sides,
// then fill the four exterior strips. The caller checks each signed
// area and declines the layout if a diagonal crosses a corner.
fn paired_base(p: &[Point3]) -> Option<Vec<[usize; 3]>> {
    let shift = (0..4).find(|&i| {
        let next = (i + 1) % 4;
        (p[8 + i] - p[4 + next]).dot(p[next] - p[i]) > 0.
    })?;
    let index = |i: usize| i / 4 * 4 + (i + shift) % 4;
    let triangles = [
        [3, 0, 4],
        [3, 4, 7],
        [1, 2, 10],
        [1, 10, 9],
        [5, 8, 11],
        [5, 11, 6],
        [0, 5, 4],
        [1, 9, 8],
        [0, 1, 8],
        [0, 8, 5],
        [2, 11, 10],
        [3, 7, 6],
        [2, 3, 6],
        [2, 6, 11],
    ];
    Some(triangles.map(|t| t.map(index)).to_vec())
}

// The first four positions are the outer corners and the next four
// the rectangular corners. Turn the frame until the disk is on the
// left. In the two facing quadrants, move the apex of the fan from
// the outer corner to the adjacent corner of the rectangular hole.
// The planar caller verifies the winding of every resulting triangle.
fn mixed_base(p: &[Point3]) -> Option<Vec<[usize; 3]>> {
    let m = (p.len() - 8) / 4;
    let shift = (0..4).find(|&i| {
        let next = (i + 1) % 4;
        (p[4 + i] - p[8 + next * m]).dot(p[next] - p[i]) > 0.
    })?;
    let corner = |i: usize| i / 4 * 4 + (i + shift) % 4;
    let ring = |i: usize| 8 + (i + shift * m) % (4 * m);
    let mut triangles = vec![[1, 5, 4], [1, 2, 6], [1, 6, 5], [2, 7, 6]]
        .into_iter()
        .map(|t| t.map(corner))
        .collect::<Vec<_>>();
    for (i, (a, b)) in [(0, 1), (4, 7), (2, 3), (3, 0)].into_iter().enumerate() {
        triangles.push([corner(a), corner(b), ring(i * m)]);
        let next = [4, 2, 3, 0][i];
        for j in 0..m {
            let k = i * m + j;
            if b != next && j == m / 2 {
                triangles.push([corner(b), corner(next), ring(k)]);
            }
            let apex = if j < m / 2 { b } else { next };
            triangles.push([corner(apex), ring(k + 1), ring(k)]);
        }
    }
    Some(triangles)
}

// For very different radii the closest stations need not see one
// another. A path through pairs of rim indices represents a strip.
// Each step advances just one arc. Allow both ends of the path to
// slide so long as the remaining fans see their grid corners.
fn unequal_strip(
    p: &[Point3],
    first: usize,
    quarter: usize,
    a: &[usize],
    b: &[usize],
    [c, d]: [usize; 2],
    positive: impl Fn([usize; 3]) -> bool,
) -> Option<Vec<[usize; 3]>> {
    let m = a.len() - 1;
    // Work in stock coordinates. Roof height does not affect the
    // projected clearance or the cost of a bridge between the rims.
    let u = (p[1] - p[0]).normalize();
    let v = (p[3] - p[0]).normalize();
    let project = |i: usize| {
        let q = p[i] - p[0];
        Point2::new(q.dot(u), q.dot(v))
    };
    let circles = [first, first + 4 * quarter].map(|i| {
        let bottom = project(i);
        let diameter = project(i + 2 * quarter).y - bottom.y;
        (bottom.x, bottom.y + diameter / 2., diameter / 2.)
    });
    let radius = circles[0].2.min(circles[1].2);
    if !radius.is_finite() || radius <= 0. {
        return None;
    }
    // Minimize the sum of inverse mean ratios in the stock plane.
    // Up to a fixed factor this is the sum of squared edge lengths
    // divided by area. It penalizes slivers at either rim even if the
    // bridge itself is short. No rounding of the moving circles.
    let quality_cost = |i: usize, j: usize, k: usize| {
        let edge = |y: usize| {
            let e = p[y] - p[i];
            (e.dot(u), e.dot(v))
        };
        let ((ax, ay), (bx, by)) = (edge(j), edge(k));
        let area = (ax * by - ay * bx).abs();
        if area == 0. {
            return f64::INFINITY;
        }
        (ax * ax + ay * ay + bx * bx + by * by - ax * bx - ay * by) / area
    };
    // Resolve indistinguishable accumulated costs in traversal order.
    let better = |cost: f64, best: f64| cost * (1. + 64. * f64::EPSILON * m as f64) < best;
    // Prefix/suffix costs include the fan spokes. An invisible edge
    // invalidates the rest of that fan.
    let fans = |rim: &[usize], ccw: bool| {
        let mut left = vec![0.; m + 1];
        let mut right = vec![0.; m + 1];
        let sees = |i: usize, x| {
            let [a, b] = [rim[i], rim[i + 1]];
            positive(if ccw { [x, b, a] } else { [x, a, b] })
        };
        for i in 0..m {
            left[i + 1] = if sees(i, c) {
                left[i] + quality_cost(c, rim[i], rim[i + 1])
            } else {
                f64::INFINITY
            };
        }
        for i in (0..m).rev() {
            right[i] = if sees(i, d) {
                right[i + 1] + quality_cost(d, rim[i], rim[i + 1])
            } else {
                f64::INFINITY
            };
        }
        (left, right)
    };
    let (ac, ad) = fans(a, true);
    let (bc, bd) = fans(b, false);
    // A short bridge can leave a triangle almost tangent to a
    // rim. Compare the opposite station's altitude over the rim
    // chord to the actual gap. Allow for the chord's sagitta, so
    // the decision scales with angular resolution. A fixed fraction
    // of the gap instead introduces a new switch as the gap changes.
    // If no complete strip meets this preference, fall back to the
    // original visibility test. Neither path relaxes orientation.
    let [(x0, y0, r0), (x1, y1, r1)] = circles;
    let gap = ((x1 - x0).hypot(y1 - y0) - r0 - r1).max(0.);
    let normal = u.cross(v);
    let search = |margin: f64| {
        let visible = |i: usize, j: usize, k: usize| {
            if !positive([i, k, j]) {
                return false;
            }
            if margin == 0. {
                return true;
            }
            let chord = p[j] - p[i];
            let outward = chord.cross(normal);
            let length = outward.norm();
            let r = circles[(i - first) / (4 * quarter)].2;
            // l²/(8r) bounds r - sqrt(r² - l²/4) from below.
            let slack = length * length / (8. * r);
            (p[k] - p[i]).dot(outward) >= (margin - slack) * length
        };
        let mut steps = vec![0u8; (m + 1) * (m + 1)];
        let mut costs = vec![f64::INFINITY; m + 1];
        let mut best = f64::INFINITY;
        let mut end = None;
        for i in 0..=m {
            for j in 0..=m {
                let (x, y) = (a[i], b[j]);
                let mut value = if positive([c, y, x]) {
                    ac[i] + bc[j] + quality_cost(c, x, y)
                } else {
                    f64::INFINITY
                };
                let step = &mut steps[i * (m + 1) + j];
                if i > 0 && costs[j] < value && visible(a[i - 1], x, y) {
                    let next = costs[j] + quality_cost(a[i - 1], x, y);
                    if better(next, value) {
                        value = next;
                        *step = 1;
                    }
                }
                if j > 0 && costs[j - 1] < value && visible(y, b[j - 1], x) {
                    let next = costs[j - 1] + quality_cost(y, b[j - 1], x);
                    if better(next, value) {
                        value = next;
                        *step = 2;
                    }
                }
                costs[j] = value;
                let full = value + ad[i] + bd[j] + quality_cost(d, x, y);
                if better(full, best) && positive([d, x, y]) {
                    best = full;
                    end = Some((i, j));
                }
            }
        }
        end.map(|pair| (pair, steps))
    };
    let ((mut i, mut j), steps) = search(gap).or_else(|| search(0.))?;
    let mut tris = vec![[d, a[i], b[j]]];
    tris.extend((i..m).map(|k| [d, a[k + 1], a[k]]));
    tris.extend((j..m).map(|k| [d, b[k], b[k + 1]]));
    loop {
        match steps[i * (m + 1) + j] {
            1 => {
                tris.push([a[i - 1], b[j], a[i]]);
                i -= 1;
            }
            2 => {
                tris.push([a[i], b[j - 1], b[j]]);
                j -= 1;
            }
            _ => break,
        }
    }
    tris.push([c, b[j], a[i]]);
    tris.extend((0..i).map(|k| [c, a[k + 1], a[k]]));
    tris.extend((0..j).map(|k| [c, b[k], b[k + 1]]));
    Some(tris)
}

// In a frame where the first center is southwest of the second,
// each disk has two full outside runs and two runs ending at the
// reentrant corners of the union of the two windows. On the base the
// windows coincide and those shorter runs have zero length.
fn diagonal_pair(
    points: &[Point3],
    first: usize,
    m: usize,
    mut runs: [[Vec<usize>; 4]; 2],
    overlap: [usize; 2],
    squeezed: bool,
) -> Option<Vec<[usize; 3]>> {
    let u = (points[1] - points[0]).normalize();
    let v = (points[3] - points[0]).normalize();
    let normal = u.cross(v);
    let positive = |[a, b, c]: [usize; 3]| {
        (points[b] - points[a])
            .cross(points[c] - points[a])
            .dot(normal)
            > 0.
    };
    let rim = |h: usize, i: usize| first + 4 * m * h + i % (4 * m);
    let d =
        (points[rim(1, 0)] - points[rim(0, 0)]) + (points[rim(1, 2 * m)] - points[rim(0, 2 * m)]);
    let axes = [u, v, -u, -v];
    let shift = (0..4).find(|&s| d.dot(axes[s]) > 0. && d.dot(axes[(s + 1) % 4]) > 0.)?;
    for (h, ring) in runs.iter_mut().enumerate() {
        let turn = shift + 2 * h;
        let end = &mut ring[(turn + 1) % 4];
        end.truncate(end.len().checked_sub(overlap[(turn + 1) % 2])?);
        let start = &mut ring[(turn + 2) % 4];
        start.drain(..overlap[turn % 2]);
    }
    // Split the facing arcs at the station closest to the line
    // of centers in projection. The two passes share this edge.
    let axis = u * d.dot(u) + v * d.dot(v);
    let start = (shift + 1) * m;
    let k = (0..=m).max_by(|&i, &j| {
        let dot = |t| (points[rim(0, start + t)] - points[rim(0, start)]).dot(axis);
        dot(i).total_cmp(&dot(j))
    })?;
    let mut tris = Vec::new();
    for h in 0..2 {
        let turn = shift + 2 * h;
        let side = |i: usize| &runs[h][(turn + i) % 4];
        let a = |i| rim(h, turn * m + i);
        for i in 0..4 {
            if squeezed {
                // A moving divider can pass arbitrarily close to one
                // of the outer extrema. Bridge the exterior arcs up to
                // the two supports reserved for the facing quadrant.
                let half = m / 2;
                let (lo, hi) = [
                    (4 * m - half, 4 * m + half),
                    (half, m),
                    (2 * m, 2 * m + half),
                    (2 * m + half, 4 * m - half),
                ][i];
                let arc: Vec<_> = (lo..=hi).map(a).collect();
                tris.extend(ordered_bridge(points, side(i), &arc)?);
                continue;
            }
            for edge in side(i).windows(2) {
                tris.push([edge[0], edge[1], a(i * m)]);
            }
            if i != 1 {
                let corner = *side(i).last()?;
                for j in i * m..(i + 1) * m {
                    tris.push([corner, a(j + 1), a(j)]);
                }
            }
        }
        let corner = *side(1).last()?;
        if runs[1 - h][turn % 4].first() != Some(&corner) {
            return None;
        }
    }
    let outside = tris.len();
    for h in 0..2 {
        let turn = shift + 2 * h;
        let a = |i| rim(h, turn * m + i);
        let b = |i| rim(1 - h, (turn + 2) * m + i);
        let corner = *runs[h][(turn + 1) % 4].last()?;
        let start = tris.len();
        // Widen or narrow the strip until both remaining arc
        // fans are visible from the grid corner. Prefer fixed
        // fractions to metric ties on symmetric layouts.
        let limit = k.min(m - k);
        for count in [m / 5, m / 8, m / 4, m / 3, 0].into_iter().chain(0..=limit) {
            let count = count.min(limit);
            tris.truncate(start);
            for j in 0..count {
                let i = m + k;
                let (l, r) = (a(i - j), b(i + j));
                let (x, y) = (a(i - j - 1), b(i + j + 1));
                tris.extend([[x, y, r], [x, r, l]]);
            }
            tris.push([corner, b(m + k + count), a(m + k - count)]);
            for j in m..m + k - count {
                tris.push([corner, a(j + 1), a(j)]);
            }
            for j in m + k + count..2 * m {
                tris.push([corner, b(j + 1), b(j)]);
            }
            if tris[start..].iter().copied().all(positive) {
                break;
            }
        }
        if !tris[start..].iter().copied().all(positive) {
            tris.truncate(start);
            break;
        }
        if h == 1 {
            return tris.iter().copied().all(positive).then_some(tris);
        }
    }
    tris.truncate(outside);
    let a: Vec<_> = (0..=m).map(|j| rim(0, (shift + 1) * m + j)).collect();
    let b: Vec<_> = (0..=m).map(|j| rim(1, (shift + 4) * m - j)).collect();
    let c = *runs[0][(shift + 1) % 4].last()?;
    let d = *runs[1][(shift + 3) % 4].last()?;
    tris.extend(unequal_strip(points, first, m, &a, &b, [c, d], positive)?);
    tris.iter().copied().all(positive).then_some(tris)
}

// Connect two sampled circles with a strip between their facing
// quadrants. Work in the separating frame. Fixed station fractions
// keep connectivity independent of small translations and radii.
// The two half-turns meet at the edge between the facing extrema.
fn circular_base(p: &[Point3]) -> Option<Vec<[usize; 3]>> {
    let m = (p.len() - 4) / 8;
    let rim = |hole: usize, k: usize| 4 + 4 * m * hole + k % (4 * m);
    let gap = |i: usize| {
        let axis = (p[(i + 1) % 4] - p[i]).normalize();
        (p[rim(1, (i + 3) * m)] - p[rim(0, (i + 1) * m)]).dot(axis)
    };
    let shift = (0..4).max_by(|&i, &j| gap(i).total_cmp(&gap(j)))?;
    let axis = (p[(shift + 2) % 4] - p[(shift + 1) % 4]).normalize();
    let diameter = |h| (p[rim(h, 0)] - p[rim(h, 2 * m)]).norm();
    let delta = (p[rim(1, 0)] - p[rim(0, 0)]) + (p[rim(1, 2 * m)] - p[rim(0, 2 * m)]);
    if gap(shift) <= 0.
        || (gap(shift) < diameter(0).min(diameter(1)) / m as f64
            && delta.dot(axis).abs() > diameter(0).min(diameter(1)))
    {
        let runs = std::array::from_fn(|_| std::array::from_fn(|i| vec![i, (i + 1) % 4]));
        if let Some(tris) = diagonal_pair(p, 4, m, runs, [1, 1], false) {
            return Some(tris);
        }
        // On a shared base a large disk may obscure an extremum of
        // its smaller neighbor from a stock corner. Allow the bridge
        // to reach beyond the facing quadrants. Only the two far
        // quadrants and four stock edges then have prescribed fans.
        let u = (p[1] - p[0]).normalize();
        let v = (p[3] - p[0]).normalize();
        let axes = [u, v, -u, -v];
        let normal = u.cross(v);
        let turn =
            (0..4).find(|&i| delta.dot(axes[i]) > 0. && delta.dot(axes[(i + 1) % 4]) > 0.)?;
        let mut tris = Vec::new();
        for h in 0..2 {
            let s = turn + 2 * h;
            let a = |i| rim(h, s * m + i);
            let c = s % 4;
            tris.extend([[(c + 3) % 4, c, a(3 * m)], [c, (c + 1) % 4, a(0)]]);
            tris.extend((3 * m..4 * m).map(|i| [c, a(i + 1), a(i)]));
        }
        let a: Vec<_> = (0..=3 * m).map(|j| rim(0, turn * m + j)).collect();
        let b: Vec<_> = (0..=3 * m).map(|j| rim(1, (turn + 5) * m - j)).collect();
        let positive = |[a, b, c]: [usize; 3]| (p[b] - p[a]).cross(p[c] - p[a]).dot(normal) > 1e-12;
        tris.extend(unequal_strip(
            p,
            4,
            m,
            &a,
            &b,
            [(turn + 1) % 4, (turn + 3) % 4],
            positive,
        )?);
        return Some(tris);
    }
    let normal = (p[1] - p[0]).cross(p[3] - p[0]);
    let positive = |[a, b, c]: [usize; 3]| (p[b] - p[a]).cross(p[c] - p[a]).dot(normal) > 0.;
    let mut triangles = Vec::with_capacity(8 * m + 6);
    for h in 0..2 {
        let turn = shift + 2 * h;
        let corner = |i: usize| (i + turn) % 4;
        let left = |k: usize| rim(h, turn * m + k);
        let right = |k: usize| rim(1 - h, turn * m + k);
        let (a, b) = (corner(0), corner(1));
        triangles.push([corner(3), a, left(3 * m)]);
        for i in 0..m {
            triangles.push([a, left(3 * m + i + 1), left(3 * m + i)]);
            triangles.push([b, right(i + 1), right(i)]);
        }
        // A wide bridge start leaves a longer corner fan. A narrow
        // one requires more mutual visibility between the arcs. Try a
        // fixed sequence and accept only consistently oriented strips.
        let start = triangles.len();
        for split in [m / 3, m / 4, m / 2, m / 6, 0] {
            triangles.truncate(start);
            let (x, y) = (left(split), right(4 * m - split));
            let first = [[a, b, y], [a, y, x]];
            triangles.extend(if first.iter().copied().all(positive) {
                first
            } else {
                [[a, b, x], [b, y, x]]
            });
            for i in 0..split {
                triangles.push([a, left(i + 1), left(i)]);
                triangles.push([b, right(4 * m - i), right(4 * m - i - 1)]);
            }
            for i in split..m {
                let (l, r) = (left(i), right(4 * m - i));
                let (u, v) = (left(i + 1), right(4 * m - i - 1));
                triangles.extend([[l, r, v], [l, v, u]]);
            }
            if triangles[start..].iter().copied().all(positive) {
                break;
            }
        }
    }
    // The caller verifies the entire triangulation before accepting.
    Some(triangles)
}

// The matching base and walls also need repeatable connectivity.
// Keep triangles in the original loop order. Decline the candidate if a
// steep profile would turn any of the fan triangles inside out.
pub(super) fn planar(
    topo: &Topology,
    face_id: FaceId,
    outer: &[Point3],
    flip: bool,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[face_id];
    let circular = topo.trimmed_patch.is_some()
        && face.inner_loops.len() >= 2
        && topo.trim_stations.is_empty();
    if topo.trim_stations.is_empty() && !circular {
        return None;
    }
    let mut points = outer.to_vec();
    let mut tris = Vec::new();
    if matches!(face.inner_loops.len(), 1 | 2) || circular {
        let mut rings = face.inner_loops.clone();
        rings.sort_by_key(|&hole| topo.loop_len(hole));
        for &hole in &rings {
            let count = topo.loop_len(hole);
            if circular {
                if outer.len() != 4
                    || count != topo.loop_len(rings[0])
                    || count < 12
                    || count % 4 != 0
                {
                    return None;
                }
            } else if outer.len() != 4
                || (count != 4
                    && !(rings.len() == 2 && points.len() == 8 && count >= 12 && count % 4 == 0))
            {
                return None;
            }
            let u = outer[1] - outer[0];
            let v = outer[3] - outer[0];
            let mut inner = topo.loop_vertices(hole);
            inner.reverse();
            let key = |i: usize| {
                let d = topo.vertices[inner[i]].point - outer[0];
                if count == 4 {
                    d.dot(u) / u.norm_squared() + d.dot(v) / v.norm_squared()
                } else {
                    d.dot(v)
                }
            };
            let first = (0..count).min_by(|&i, &j| key(i).total_cmp(&key(j)))?;
            inner.rotate_left(first);
            points.extend(inner.iter().map(|&id| topo.vertices[id].point));
        }
        if face.inner_loops.len() >= 3 {
            // Use an intrinsic diagonal for the sweep so rigid rotations
            // preserve bridge selection even on aligned rows of bores.
            let u = (outer[2] - outer[0]).normalize();
            let v = super::newell_normal(outer).normalize().cross(u);
            let xy: Vec<_> = points
                .iter()
                .flat_map(|p| {
                    let d = *p - outer[0];
                    [d.dot(u), d.dot(v)]
                })
                .collect();
            let m = topo.loop_len(rings[0]);
            let offsets: Vec<_> = (0..rings.len()).map(|i| 4 + i * m).collect();
            let ids = earcutr::earcut(&xy, &offsets, 2).ok()?;
            // A polygon with H holes and no interior vertices has
            // V + 2H - 2 triangles. Do not lose collinear rim stations.
            if ids.len() != 3 * (points.len() + 2 * rings.len() - 2) {
                return None;
            }
            tris.extend(ids.chunks_exact(3).map(|t| [t[0], t[1], t[2]]));
            base::stabilize(&points, m, &mut tris);
            if rings.len() >= 4 {
                base::remove_slivers(&points, m, &mut tris);
            }
        } else if face.inner_loops.len() == 2 {
            tris = if circular {
                circular_base(&points)?
            } else if points.len() == 12 {
                paired_base(&points)?
            } else {
                mixed_base(&points)?
            };
        } else {
            for a in 0..4 {
                let b = (a + 1) % 4;
                tris.extend([[a, b, 4 + b], [a, 4 + b, 4 + a]]);
            }
        }
    } else {
        let ids = topo.loop_vertices(face.outer_loop);
        if !face.inner_loops.is_empty() || ids.len() != outer.len() || ids.len() < 5 {
            return None;
        }
        let n = ids.len() - 3;
        if !ids
            .iter()
            .enumerate()
            .all(|(i, id)| topo.trim_stations.contains_key(id) == (i > 0 && i < n))
        {
            return None;
        }
        for i in 0..n {
            tris.push([i, i + 1, if i < n / 2 { n + 2 } else { n + 1 }]);
        }
        tris.push([n / 2, n + 1, n + 2]);
    }
    let normal = super::newell_normal(outer);
    let mut mesh = TriangleMesh::new();
    for p in &points {
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
    }
    for [a, b, c] in tris {
        let area = (points[b] - points[a])
            .cross(points[c] - points[a])
            .dot(normal);
        if !area.is_finite() || area <= 1e-12 * normal.norm() {
            return None;
        }
        let tri = if flip { [a, c, b] } else { [a, b, c] };
        mesh.indices.extend(tri.map(|i| i as u32));
    }
    if let Some(out) = precise {
        out.extend(points);
    }
    Some(mesh)
}
