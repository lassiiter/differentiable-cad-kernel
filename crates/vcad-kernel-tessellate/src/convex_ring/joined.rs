//! An annular strip and two pockets for a joined pair of cylindrical cuts.
//! The cyclic order comes from the wall junctions and material station IDs.
//! Positions are used to validate the proposed triangulation, never sorted.

use super::{ordered_edges, sweep, TriangleMesh, ANGLE_EPS, XY};
use std::f64::consts::{PI, TAU};
use vcad_kernel_geom::{GeometryStore, SurfaceKind};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_topo::{LoopId, Orientation, Topology};

/// Match two equal chains of half-edges on distinct inward cylinders.
/// Return the index of one of their junctions in the normalized CW ring.
/// Decline if interpolation or edge splits changed the sample count.
fn junction(t: &Topology, geom: &GeometryStore, ring: LoopId, inside: &[Point3]) -> Option<usize> {
    let n = inside.len();
    if n < 8 || !n.is_multiple_of(8) || t.loop_len(ring) != n {
        return None;
    }
    // Check the length of each wall only once. Traversing a wall for
    // every sample of the rim would make the recognition quadratic.
    let mut owners = Vec::with_capacity(n);
    for h in t.loop_half_edges(ring) {
        let twin = t.half_edges[h].twin?;
        owners.push(t.loops[t.half_edges[twin].loop_id?].face?);
    }
    let mut switches = (0..n).filter(|&i| owners[i] != owners[(i + n - 1) % n]);
    let start = switches.next()?;
    let end = switches.next()?;
    if end - start != n / 2 || switches.next().is_some() {
        return None;
    }
    for id in [owners[start], owners[end]] {
        let f = &t.faces[id];
        if f.orientation != Orientation::Reversed
            || geom.surfaces[f.surface_index].surface_type() != SurfaceKind::Cylinder
            || t.loop_len(f.outer_loop) != n + 2
            || !f.inner_loops.is_empty()
        {
            return None;
        }
    }
    let e = t.loop_half_edges(ring).nth(start)?;
    let p = t.vertices[t.half_edges[e].origin].point;
    inside.iter().position(|&q| q == p)
}

pub(crate) fn triangulate(
    t: &Topology,
    geom: &GeometryStore,
    ring: LoopId,
    (outer, outside): (&[XY], &[Point3]),
    (inner, inside): (&[XY], &[Point3]),
    reversed: bool,
) -> Option<TriangleMesh> {
    let start = junction(t, geom, ring, inside)?;
    // A large radius disparity can put the last cross edge past a
    // supporting tangent. Then keep a shorter pocket on both sides.
    let tris = [inside.len() / 8, 3 * inside.len() / 32]
        .into_iter()
        .find_map(|depth| partition(outer, inner, start, depth))?;
    let mut mesh = TriangleMesh::new();
    for p in outside.iter().chain(inside) {
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
    }
    // Check again on the actual f32 coordinates after placement. A
    // positive planar area in double precision need not survive rounding.
    let normal = crate::newell_normal(outside);
    let at = |i: usize| {
        let a = &mesh.vertices[3 * i..];
        Vec3::new(a[0] as f64, a[1] as f64, a[2] as f64)
    };
    for [p, q, r] in tris {
        let cos_area = (at(q) - at(p)).cross(at(r) - at(p)).dot(normal);
        if !cos_area.is_finite() || cos_area <= 0. {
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

fn partition(outer: &[XY], inner: &[XY], start: usize, depth: usize) -> Option<Vec<[usize; 3]>> {
    let frame = ordered_edges(outer, false, 0)?;
    let n = inner.len();
    let half = n / 2;

    let offset = outer.len();
    // Traverse the opening counterclockwise. Two opposite transitions
    // between wall faces delimit the arcs. Their common chord is normal
    // to the line of centers, including for unequal radii.
    let id = |i: usize| offset + (start + n - i % n) % n;
    let xy = |i: usize| {
        if i < offset {
            outer[i]
        } else {
            inner[i - offset]
        }
    };
    let (x, y) = xy(id(0));
    let (u, v) = xy(id(half));
    // Register both arcs on one angular grid in the stock frame.
    // Rounding the phase once avoids a separate ordering switch for
    // every nearly parallel pair of material and stock edges.
    let step = PI / (half - 2 * depth) as f64;
    let theta = (((v - y).atan2(u - x) - PI / 2.) / step).round() * step;
    let mut band = Vec::new();
    let mut triangles = Vec::with_capacity(offset + n);
    let mut emit = |i: usize, j: usize, k: usize| {
        let [(x, y), (u, v), (s, t)] = [xy(i), xy(j), xy(k)];
        let area = (u - x) * (t - y) - (v - y) * (s - x);
        if !area.is_finite() || area <= 0. {
            return None;
        }
        triangles.push([i, j, k]);
        Some(())
    };
    for arc in 0..2 {
        let j = n + arc * half;
        // Zip the facing chains from the shared
        // root. Their last cross edge is an edge of the outer strip.
        emit(id(j), id(j - 1), id(j + 1))?;
        for i in 1..depth {
            let (a, b) = (id(j - i), id(j + i));
            let (p, q) = (id(j - i - 1), id(j + i + 1));
            emit(a, p, b)?;
            emit(b, p, q)?;
        }
        // Order strip edges as if each remaining arc were a semicircle.
        // The cross edge has the support direction of the seam. This
        // reference order is independent of the fast-moving arc angles.
        let base = theta + PI * arc as f64;
        band.push((base, id(j - depth)));
        for i in depth..half - depth {
            let fraction = ((i - depth) as f64 + 0.5) / (half - 2 * depth) as f64;
            band.push((base + PI * fraction, id(j + i)));
        }
    }
    for (angle, _) in &mut band {
        let a = angle.rem_euclid(TAU);
        *angle = if TAU - a < ANGLE_EPS { 0. } else { a };
    }
    let first = (0..band.len()).min_by(|&i, &j| band[i].0.total_cmp(&band[j].0))?;
    band.rotate_left(first);
    // Both pockets and the strip must have positive oriented area in
    // real coordinates. Their internal edges cancel in opposite pairs.
    sweep(&frame, &band, &mut emit)?;
    (triangles.len() == n + offset).then_some(triangles)
}
