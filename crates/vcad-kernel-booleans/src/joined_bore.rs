//! Staged construction of a single opening from two transverse parallel bores.
//! This bypasses neither exact-mode refusal nor the solver's motion checks.
//! Only the standalone boundary experiment calls this module.

use std::{collections::BTreeMap, f64::consts::PI};
use vcad_kernel_geom::{CylinderSurface, Plane};
use vcad_kernel_math::{Dir3, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, HalfEdgeId, LoopId, Orientation, ShellType, Topology, VertexId};

const N: usize = 48; // intervals on each half of an exposed arc
const CLEAR: f64 = 1e-8;

/// One exposed arc. The parameter seam lies in the discarded lens.
/// The two angle increments have a constant sum of segment areas,
/// independent of the separation. The margin keeps them distinct.
struct Rail {
    surface: CylinderSurface,
    alpha: f64,
    h: f64,
    delta: f64,
}

impl Rail {
    fn new(center: Point3, axis: Vec3, toward: Vec3, a: f64, b: f64, d: f64) -> Option<Self> {
        let alpha = 2.
            * (((a + b - d) * (d + b - a)) / ((a + b + d) * (d + a - b)))
                .sqrt()
                .atan();
        let m = PI / N as f64;
        let h = (PI - alpha) / N as f64;
        let deficit = 1.03 * (m - m.sin());
        let delta = ((h - deficit) / h.sin()).acos();
        if !(delta > 0. && delta < h && a * (1. - ((h + delta) * 0.5).cos()) < 0.001) {
            return None;
        }
        let surface = CylinderSurface {
            center,
            axis: Dir3::new_normalize(axis),
            ref_dir: Dir3::new_normalize(toward),
            radius: a,
        };
        Some(Self {
            surface,
            alpha,
            h,
            delta,
        })
    }

    fn point(&self, i: usize) -> Point3 {
        let k = i.min(2 * N - i);
        let sign = if i <= N { 1. } else { -1. };
        let theta = sign * (self.alpha + self.h * k as f64 - self.delta * k.min(N - k) as f64);
        let (s, c) = theta.sin_cos();
        let x = *self.surface.ref_dir.as_ref();
        let y = self.surface.axis.as_ref().cross(x);
        self.surface.center + self.surface.radius * (c * x + s * y)
    }
}

/// Each disk must fit the inward half-spaces of the cap polygon.
/// Chords of a convex rounded corner give a conservative inner bound.
fn caps(stock: &BRepSolid, a: &CylinderSurface, b: &CylinderSurface) -> Option<[(FaceId, f64); 2]> {
    let t = &stock.topology;
    let z = *a.axis.as_ref();
    let mut ends = [None, None];
    for (id, f) in &t.faces {
        if f.inner_loops.is_empty() {
            continue;
        }
        let cap = stock.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let n = *cap.normal_dir.as_ref();
        let i = usize::from(n.dot(z) > 0.);
        let h = (cap.origin - a.center).dot(z);
        if f.orientation != Orientation::Forward
            || f.inner_loops.len() != 1
            || n.cross(z).norm() > 1e-12
            || !h.is_finite()
            || ends[i].replace((id, h)).is_some()
        {
            return None;
        }
        for e in t.loop_half_edges(f.outer_loop) {
            let p = t.vertices[t.half_edges[e].origin].point;
            let q = t.vertices[t.half_edge_dest(e)].point;
            let inward = n.cross(q - p);
            for wall in [a, b] {
                if !((wall.center - p).dot(inward) > (wall.radius + CLEAR) * inward.norm()) {
                    return None;
                }
            }
        }
    }
    Some([ends[0]?, ends[1]?])
}

#[derive(Default)]
struct Sewing {
    pending: BTreeMap<(VertexId, VertexId), HalfEdgeId>,
}

impl Sewing {
    fn wire(&mut self, t: &mut Topology, vs: &[VertexId]) -> Option<LoopId> {
        let mut half = Vec::with_capacity(vs.len());
        for (&p, &q) in vs.iter().zip(vs.iter().cycle().skip(1)) {
            let h = t.add_half_edge(p);
            if let Some(other) = self.pending.remove(&(q, p)) {
                t.add_edge(h, other);
            } else if p == q || self.pending.insert((p, q), h).is_some() {
                return None;
            }
            half.push(h);
        }
        Some(t.add_loop(&half))
    }
}

/// Attempt the boundary experiment on a box with one certified intact hole.
/// No general Boolean fallback. Only complete cuts with interior, regular
/// intersections and the prescribed arc resolution are eligible.
pub fn construct(stock: &BRepSolid, tool: &BRepSolid) -> Option<BRepSolid> {
    let old = &stock.topology;
    let first = old.rounded_bore?;
    if !old.additional_rounded_bores.is_empty() || old.shells.len() != 1 {
        return None;
    }
    let a = stock.geometry.surfaces[first]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let (b, [lo, hi]) = crate::roof::through_tool(tool, a)?;
    let z = *a.axis.as_ref();
    let ends = caps(stock, a, &b)?;
    let h0 = ends[0].1;
    let h1 = ends[1].1;
    if lo >= h0 - CLEAR || hi <= h1 + CLEAR || h1 <= h0 + CLEAR {
        return None;
    }
    let offset = b.center - a.center;
    let arm = offset - z * offset.dot(z);
    let d = arm.norm();
    if !(d > (a.radius - b.radius).abs() + CLEAR && d < a.radius + b.radius - CLEAR) {
        return None;
    }
    let x = arm / d;
    let base = a.center + z * h0;
    let rails = [
        Rail::new(base, z, x, a.radius, b.radius, d)?,
        Rail::new(base + arm, z, -x, b.radius, a.radius, d)?,
    ];
    for i in 0..2 {
        if (rails[i].point(2 * N) - rails[1 - i].point(0)).norm() > 1e-9 {
            return None;
        }
    }

    // Retain every outer support and its original cyclic vertex order.
    // Build the replacement topology without orphaned edges or vertices
    // from the old full cylinder. No proximity welding.
    let mut t = Topology::new();
    let mut geometry = stock.geometry.clone();
    let mut sewing = Sewing::default();
    let mut vertices = BTreeMap::new();
    let mut faces = Vec::new();
    let mut caps = BTreeMap::new();
    for (id, f) in &old.faces {
        if f.surface_index == first {
            continue;
        }
        let vs: Vec<_> = old
            .loop_vertices(f.outer_loop)
            .into_iter()
            .map(|v| {
                *vertices
                    .entry(v)
                    .or_insert_with(|| t.add_vertex(old.vertices[v].point))
            })
            .collect();
        let outer = sewing.wire(&mut t, &vs)?;
        let face = t.add_face(outer, f.surface_index, f.orientation);
        faces.push(face);
        if !f.inner_loops.is_empty() {
            caps.insert(id, face);
        }
    }
    if !sewing.pending.is_empty() {
        return None;
    }
    let mut lower = Vec::with_capacity(4 * N);
    let mut upper = Vec::with_capacity(4 * N);
    for arc in &rails {
        for i in 0..2 * N {
            let p = arc.point(i);
            lower.push(t.add_vertex(p));
            upper.push(t.add_vertex(p + z * (h1 - h0)));
        }
    }
    let bottom = sewing.wire(&mut t, &lower)?;
    let top = sewing.wire(&mut t, &upper.iter().rev().copied().collect::<Vec<_>>())?;
    t.add_inner_loop(*caps.get(&ends[0].0)?, bottom);
    t.add_inner_loop(*caps.get(&ends[1].0)?, top);
    // Close both strips on the very same generators. Each junction
    // occurs once per cap and belongs to exactly three incident faces.
    lower.push(lower[0]);
    upper.push(upper[0]);
    for (i, rail) in rails.into_iter().enumerate() {
        let index = if i == 0 {
            geometry.surfaces[first] = Box::new(rail.surface);
            first
        } else {
            geometry.add_surface(Box::new(rail.surface))
        };
        let range = 2 * N * i..=2 * N * (i + 1);
        let vs: Vec<_> = lower[range.clone()]
            .iter()
            .rev()
            .chain(&upper[range])
            .copied()
            .collect();
        let wire = sewing.wire(&mut t, &vs)?;
        faces.push(t.add_face(wire, index, Orientation::Reversed));
    }
    if !sewing.pending.is_empty() || t.vertices.len() + t.faces.len() != t.edges.len() + 2 {
        return None;
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    Some(BRepSolid {
        topology: t,
        geometry,
        solid_id,
    })
}
