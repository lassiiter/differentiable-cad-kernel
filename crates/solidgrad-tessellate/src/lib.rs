#![warn(missing_docs)]

//! B-rep to triangle mesh tessellation for the SolidGrad kernel.
//!
//! Converts B-rep faces into triangle meshes by:
//! 1. Sampling face boundaries in parameter space
//! 2. Generating interior sample points
//! 3. Triangulating via ear-clipping
//! 4. Mapping back to 3D via surface evaluation

use std::f64::consts::PI;
use solidgrad_geom::{BilinearSurface, GeometryStore, SurfaceKind};
use solidgrad_math::{Point2, Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{FaceId, Orientation, Topology};

pub mod canonical_arc;
pub mod clearance;
mod edge_samples;
mod paired_chords;
pub(crate) use edge_samples::loop_points;
mod creased_normals;
pub mod display;
pub mod frozen;
pub mod manifold;
pub mod mesh_props;
pub mod mesh_ray;
pub use mesh_props::{compute_mesh_properties, MeshBBox, MeshProperties};
mod convex_ring;
mod planar_cap;
mod precision;
pub use precision::{checked_f32_positions, MeshPrecisionError};
pub mod placement;
pub mod probe;
pub mod query;
mod render_bake;
mod rim;

pub use clearance::{mesh_clearance, mesh_surface_distance, ClearanceResult, MeshInsideTester};
pub use creased_normals::{
    apply_creased_normals, apply_default_creased_normals, DEFAULT_CREASE_ANGLE_RAD,
};
pub use manifold::{check_manifold, make_manifold, ManifoldReport, DEFAULT_WELD_EPS};
pub use probe::{run_probe_file, run_suite, ProbeReport, ProbeSuite};
pub use query::{
    clearance, is_inside, Assembly, DistanceSample, FrozenQuery, Pose, QueryError, SolidQuery,
};
pub use render_bake::{render_bake, render_bake_default, RenderBakeOptions};

/// Per-triangle tag identifying which face kind the triangle came from.
/// Encoded as a single byte per triangle; `FanFill` = 8 marks the
/// synthetic armpit-fan triangles added post-weld.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceKindTag {
    /// Default / unknown.
    Unknown = 0,
    /// Plane.
    Plane = 1,
    /// Cylinder.
    Cylinder = 2,
    /// Sphere.
    Sphere = 3,
    /// Cone.
    Cone = 4,
    /// Bilinear.
    Bilinear = 5,
    /// Torus.
    Torus = 6,
    /// B-spline surface.
    BSpline = 7,
    /// Synthetic fan-fill triangle (added post-weld in
    /// `fill_tiny_boundary_loops` to close armpit gaps). Doesn't
    /// correspond to a BRep face.
    FanFill = 8,
}

impl From<SurfaceKind> for FaceKindTag {
    fn from(kind: SurfaceKind) -> Self {
        match kind {
            SurfaceKind::Plane => FaceKindTag::Plane,
            SurfaceKind::Cylinder => FaceKindTag::Cylinder,
            SurfaceKind::Sphere => FaceKindTag::Sphere,
            SurfaceKind::Cone => FaceKindTag::Cone,
            SurfaceKind::Bilinear => FaceKindTag::Bilinear,
            SurfaceKind::Torus => FaceKindTag::Torus,
            SurfaceKind::BSpline => FaceKindTag::BSpline,
        }
    }
}

/// Output triangle mesh for rendering and export.
#[derive(Debug, Clone)]
pub struct TriangleMesh {
    /// Flat array of vertex positions: `[x0, y0, z0, x1, y1, z1, ...]` (f32).
    pub vertices: Vec<f32>,
    /// Flat array of triangle indices: `[i0, i1, i2, ...]` (u32).
    pub indices: Vec<u32>,
    /// Flat array of vertex normals: `[nx0, ny0, nz0, ...]` (f32). Same length as vertices.
    pub normals: Vec<f32>,
    /// One byte per triangle (same length as `indices / 3`) tagging
    /// which face kind contributed it. Populated by `tessellate_brep`
    /// for debugging / inspection. Empty when the mesh was built
    /// without tagging (legacy paths).
    pub face_kinds: Vec<u8>,
    /// One id per triangle (same length as `indices / 3`) naming WHICH face of
    /// the solid contributed it — the ordinal of the face within its shell.
    /// `face_kinds` says a triangle came from *a plane*; this says it came from
    /// *that* plane, which is what a viewport needs to hover, select, or
    /// measure one face rather than a whole part.
    ///
    /// NOT a durable name. The ordinal is stable for a given topology, so it
    /// survives re-tessellation of the same solid, but any edit that changes
    /// the B-rep renumbers it. Persisting a face reference across edits is the
    /// topological-naming problem and needs its own scheme.
    ///
    /// `u32::MAX` marks a triangle whose provenance was lost (padding, legacy
    /// paths); empty means the mesh was never tagged.
    pub face_ids: Vec<u32>,
}

/// Marks a triangle whose originating face is unknown.
pub const FACE_ID_UNKNOWN: u32 = u32::MAX;

impl TriangleMesh {
    /// Create an empty mesh.
    pub fn new() -> Self {
        Self {
            vertices: Vec::new(),
            indices: Vec::new(),
            normals: Vec::new(),
            face_kinds: Vec::new(),
            face_ids: Vec::new(),
        }
    }

    /// Number of triangles.
    pub fn num_triangles(&self) -> usize {
        self.indices.len() / 3
    }

    /// Number of vertices.
    pub fn num_vertices(&self) -> usize {
        self.vertices.len() / 3
    }

    /// Merge another mesh into this one.
    pub fn merge(&mut self, other: &TriangleMesh) {
        let offset = self.num_vertices() as u32;

        // Validate other mesh indices before merge
        #[cfg(debug_assertions)]
        {
            let other_num_verts = other.num_vertices();
            for (i, &idx) in other.indices.iter().enumerate() {
                debug_assert!(
                    (idx as usize) < other_num_verts,
                    "Other mesh has invalid index {} at position {} (only {} vertices)",
                    idx,
                    i,
                    other_num_verts
                );
            }
        }

        // Keep the normals buffer in lockstep with vertices so the invariant
        // `normals.is_empty() || normals.len() == vertices.len()` survives in
        // release builds — the old check was debug-only and silently let a
        // mismatch through in release, where parallel-buffer consumers
        // (RealityKit/Metal, GLB/STL export, raytracer normal sampling) then
        // read out of bounds or render garbage. In the common case both
        // meshes carry one normal per vertex and this is a plain concat; if
        // either side is missing or partial, recompute that side's normals
        // from its own geometry before appending. Must run before the
        // vertices/indices extends below so it sees `self`'s pre-merge mesh.
        let self_normals_ok = self.normals.len() == self.vertices.len();
        let other_normals_ok = other.normals.len() == other.vertices.len();
        if self_normals_ok && other_normals_ok {
            self.normals.extend_from_slice(&other.normals);
        } else {
            if !self_normals_ok {
                self.normals = computed_vertex_normals(&self.vertices, &self.indices);
            }
            if other_normals_ok {
                self.normals.extend_from_slice(&other.normals);
            } else {
                self.normals
                    .extend_from_slice(&computed_vertex_normals(&other.vertices, &other.indices));
            }
        }

        self.vertices.extend_from_slice(&other.vertices);
        self.indices
            .extend(other.indices.iter().map(|&i| i + offset));
        // face_kinds is per-triangle (one u8 per 3 indices). Pad with
        // Unknown when one side doesn't carry tags so the combined
        // array stays in lockstep with `indices / 3`.
        let self_tri_before = (self.indices.len() - other.indices.len()) / 3;
        let other_tri = other.indices.len() / 3;
        if !other.face_kinds.is_empty() {
            while self.face_kinds.len() < self_tri_before {
                self.face_kinds.push(FaceKindTag::Unknown as u8);
            }
            self.face_kinds.extend_from_slice(&other.face_kinds);
        } else if !self.face_kinds.is_empty() {
            for _ in 0..other_tri {
                self.face_kinds.push(FaceKindTag::Unknown as u8);
            }
        }
        // Same lockstep rule for face ids.
        if !other.face_ids.is_empty() {
            while self.face_ids.len() < self_tri_before {
                self.face_ids.push(FACE_ID_UNKNOWN);
            }
            self.face_ids.extend_from_slice(&other.face_ids);
        } else if !self.face_ids.is_empty() {
            for _ in 0..other_tri {
                self.face_ids.push(FACE_ID_UNKNOWN);
            }
        }
    }

    /// Build a map of undirected edge `(min_idx, max_idx)` → number of
    /// adjacent triangles. Used by boundary / non-manifold diagnostics.
    fn edge_use_counts(&self) -> std::collections::HashMap<(u32, u32), u32> {
        let mut counts: std::collections::HashMap<(u32, u32), u32> =
            std::collections::HashMap::new();
        let tri_count = self.indices.len() / 3;
        for t in 0..tri_count {
            let tri = [
                self.indices[3 * t],
                self.indices[3 * t + 1],
                self.indices[3 * t + 2],
            ];
            for i in 0..3 {
                let a = tri[i];
                let b = tri[(i + 1) % 3];
                let key = if a < b { (a, b) } else { (b, a) };
                *counts.entry(key).or_insert(0) += 1;
            }
        }
        counts
    }

    /// Find boundary edges: edges adjacent to exactly one triangle. In a
    /// closed manifold mesh this vector is empty; any entry points at a
    /// hole in the tessellation (e.g. the visible armpit gaps on the
    /// pork-chop fillet).
    ///
    /// Returned as `(vertex_index_a, vertex_index_b)` with `a < b`.
    /// Sorted by vertex index. The sort is not cosmetic: the boolean
    /// pipeline's t-junction healing stitches boundary vertices back in
    /// *in the order this returns them*, so leaking the hash map's
    /// iteration order here made the same boolean emit different meshes on
    /// different runs (measured on the rana-60c shell: 11188 vs 11194
    /// triangles from identical operands). Callers diff STLs across
    /// regenerations, so this order is part of the contract.
    pub fn boundary_edges(&self) -> Vec<(u32, u32)> {
        let mut edges: Vec<(u32, u32)> = self
            .edge_use_counts()
            .into_iter()
            .filter(|(_, n)| *n == 1)
            .map(|(e, _)| e)
            .collect();
        edges.sort_unstable();
        edges
    }

    /// Like `boundary_edges` but returns each edge as a pair of world-
    /// space endpoints `[p_a, p_b]`. Convenient for dumping directly
    /// into a visualizer or log.
    pub fn boundary_edge_positions(&self) -> Vec<[[f32; 3]; 2]> {
        self.boundary_edges()
            .into_iter()
            .map(|(a, b)| {
                let ia = a as usize * 3;
                let ib = b as usize * 3;
                [
                    [
                        self.vertices[ia],
                        self.vertices[ia + 1],
                        self.vertices[ia + 2],
                    ],
                    [
                        self.vertices[ib],
                        self.vertices[ib + 1],
                        self.vertices[ib + 2],
                    ],
                ]
            })
            .collect()
    }

    /// Extract view-independent feature edges for wireframe/edge-overlay
    /// display: every edge that is either a boundary (one adjacent
    /// triangle) or a crease whose adjacent triangles' normals differ by
    /// more than `angle_deg` degrees.
    ///
    /// Vertices are welded positionally (1e-5 quantization) before
    /// adjacency is computed, so meshes tessellated per-face with
    /// duplicated seam vertices don't report every face border as a
    /// boundary. With the default tessellation a cylinder facet spans a
    /// few degrees, well under a 25–30° threshold — so hole rims,
    /// chamfer breaks, and box edges draw while curvature facet seams
    /// stay invisible.
    ///
    /// Returns flat segment endpoints `[ax, ay, az, bx, by, bz]` per edge.
    pub fn feature_edge_segments(&self, angle_deg: f32) -> Vec<[f32; 6]> {
        self.edge_segments(angle_deg, false)
    }

    /// B-rep topological edges, the way Fusion 360 draws model outlines:
    /// every mesh edge whose two triangles come from different B-rep faces
    /// (per [`face_ids`](Self::face_ids)), plus boundary and non-manifold
    /// edges — including tangent edges such as fillet boundaries, which a
    /// crease-angle filter misses, and never the tessellation edges inside a
    /// face. Falls back to [`feature_edge_segments`](Self::feature_edge_segments)
    /// with `angle_deg` for an untagged mesh, and per edge when either
    /// triangle's provenance is unknown.
    pub fn topology_edge_segments(&self, angle_deg: f32) -> Vec<[f32; 6]> {
        self.edge_segments(angle_deg, true)
    }

    fn edge_segments(&self, angle_deg: f32, by_face: bool) -> Vec<[f32; 6]> {
        let tri_count = self.indices.len() / 3;
        let by_face = by_face
            && self.face_ids.len() == tri_count
            && self.face_ids.iter().any(|&f| f != FACE_ID_UNKNOWN);
        let tri_count = self.indices.len() / 3;
        if tri_count == 0 {
            return Vec::new();
        }
        // Weld by quantized position.
        let quant = |i: u32| -> [i64; 3] {
            let p = i as usize * 3;
            [
                (self.vertices[p] as f64 * 1e5).round() as i64,
                (self.vertices[p + 1] as f64 * 1e5).round() as i64,
                (self.vertices[p + 2] as f64 * 1e5).round() as i64,
            ]
        };
        let mut weld: std::collections::HashMap<[i64; 3], u32> = std::collections::HashMap::new();
        let mut canon = vec![0u32; self.num_vertices()];
        for i in 0..self.num_vertices() as u32 {
            let key = quant(i);
            canon[i as usize] = *weld.entry(key).or_insert(i);
        }

        // Face normal per triangle.
        let normal = |t: usize| -> [f32; 3] {
            let i = [
                self.indices[3 * t] as usize * 3,
                self.indices[3 * t + 1] as usize * 3,
                self.indices[3 * t + 2] as usize * 3,
            ];
            let a = [
                self.vertices[i[0]],
                self.vertices[i[0] + 1],
                self.vertices[i[0] + 2],
            ];
            let b = [
                self.vertices[i[1]],
                self.vertices[i[1] + 1],
                self.vertices[i[1] + 2],
            ];
            let c = [
                self.vertices[i[2]],
                self.vertices[i[2] + 1],
                self.vertices[i[2] + 2],
            ];
            let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let n = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            if len < 1e-20 {
                [0.0, 0.0, 0.0]
            } else {
                [n[0] / len, n[1] / len, n[2] / len]
            }
        };

        // Undirected welded edge → adjacent triangle list. Capped at 3
        // entries: two is the manifold case, a third only marks the edge
        // non-manifold below — further pushes would be unbounded memory on
        // degenerate input for no extra information.
        let mut adj: std::collections::HashMap<(u32, u32), Vec<u32>> =
            std::collections::HashMap::new();
        for t in 0..tri_count {
            let tri = [
                canon[self.indices[3 * t] as usize],
                canon[self.indices[3 * t + 1] as usize],
                canon[self.indices[3 * t + 2] as usize],
            ];
            for i in 0..3 {
                let (a, b) = (tri[i], tri[(i + 1) % 3]);
                if a == b {
                    continue; // degenerate sliver edge
                }
                let key = if a < b { (a, b) } else { (b, a) };
                let tris = adj.entry(key).or_default();
                if tris.len() < 3 {
                    tris.push(t as u32);
                }
            }
        }

        let cos_thresh = (angle_deg.to_radians()).cos();
        let mut out = Vec::new();
        for ((a, b), tris) in &adj {
            let feature = match tris.as_slice() {
                [_] => true, // boundary
                [t0, t1]
                    if by_face
                        && self.face_ids[*t0 as usize] != FACE_ID_UNKNOWN
                        && self.face_ids[*t1 as usize] != FACE_ID_UNKNOWN =>
                {
                    self.face_ids[*t0 as usize] != self.face_ids[*t1 as usize]
                }
                [t0, t1] => {
                    let n0 = normal(*t0 as usize);
                    let n1 = normal(*t1 as usize);
                    let dot = n0[0] * n1[0] + n0[1] * n1[1] + n0[2] * n1[2];
                    dot < cos_thresh
                }
                _ => true, // non-manifold (3+ adjacent tris): surface it
            };
            if feature {
                let (ia, ib) = (*a as usize * 3, *b as usize * 3);
                out.push([
                    self.vertices[ia],
                    self.vertices[ia + 1],
                    self.vertices[ia + 2],
                    self.vertices[ib],
                    self.vertices[ib + 1],
                    self.vertices[ib + 2],
                ]);
            }
        }
        out
    }

    /// Find non-manifold edges: edges adjacent to 3 or more triangles.
    /// A closed manifold mesh has none; any entry indicates a topology
    /// bug (overlapping faces, welded seams crossing themselves, etc.).
    /// Sorted by vertex index, for the same reason as
    /// [`boundary_edges`](Self::boundary_edges): reproducible output.
    pub fn non_manifold_edges(&self) -> Vec<(u32, u32, u32)> {
        let mut edges: Vec<(u32, u32, u32)> = self
            .edge_use_counts()
            .into_iter()
            .filter(|(_, n)| *n >= 3)
            .map(|((a, b), n)| (a, b, n))
            .collect();
        edges.sort_unstable();
        edges
    }

    /// Group boundary edges into connected loops (chains of vertex
    /// indices). Each loop should close on itself in a well-formed
    /// hole; if it doesn't, the returned chain ends at the first
    /// vertex that has no unvisited boundary neighbor.
    pub fn boundary_loops(&self) -> Vec<Vec<u32>> {
        let edges = self.boundary_edges();
        if edges.is_empty() {
            return Vec::new();
        }
        let mut adj: std::collections::HashMap<u32, Vec<u32>> = std::collections::HashMap::new();
        for &(a, b) in &edges {
            adj.entry(a).or_default().push(b);
            adj.entry(b).or_default().push(a);
        }
        let mut visited_edges: std::collections::HashSet<(u32, u32)> =
            std::collections::HashSet::new();
        let ek = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };
        let mut loops: Vec<Vec<u32>> = Vec::new();
        for &(start_a, start_b) in &edges {
            if visited_edges.contains(&ek(start_a, start_b)) {
                continue;
            }
            visited_edges.insert(ek(start_a, start_b));
            let mut chain = vec![start_a, start_b];
            loop {
                let cur = *chain.last().unwrap();
                let prev = chain[chain.len() - 2];
                let next = match adj.get(&cur) {
                    Some(nbrs) => nbrs
                        .iter()
                        .copied()
                        .find(|&n| n != prev && !visited_edges.contains(&ek(cur, n))),
                    None => None,
                };
                match next {
                    Some(n) => {
                        visited_edges.insert(ek(cur, n));
                        if n == start_a {
                            break;
                        }
                        chain.push(n);
                    }
                    None => break,
                }
            }
            loops.push(chain);
        }
        loops
    }
}

impl Default for TriangleMesh {
    fn default() -> Self {
        Self::new()
    }
}

/// Tessellation parameters controlling mesh quality.
///
/// `circle_segments` / `latitude_segments` set a lower bound up to the
/// 512-segment limit of the canonical circular grid. When
/// `chord_tolerance` and/or `angular_tolerance` are also set, the per-feature
/// segment count is raised so curvature error stays below the tolerance — a
/// 1mm fillet then gets fewer triangles than a 100mm cylinder, while large
/// cylinders no longer look faceted under polished lighting.
#[derive(Debug, Clone, Copy)]
pub struct TessellationParams {
    /// Minimum number of segments for circular features.
    pub circle_segments: u32,
    /// Number of segments along the height of cylindrical/conical features.
    pub height_segments: u32,
    /// Minimum number of latitude bands for spherical features.
    pub latitude_segments: u32,
    /// Optional sag tolerance in model units (mm). When set, segment counts
    /// are raised so the chord between two adjacent samples never deviates
    /// from the true surface by more than this distance.
    pub chord_tolerance: Option<f64>,
    /// Optional angular tolerance in radians. When set, segment counts are
    /// raised so no single segment subtends more than this angle.
    pub angular_tolerance: Option<f64>,
}

impl Default for TessellationParams {
    fn default() -> Self {
        Self {
            circle_segments: 32,
            height_segments: 1,
            latitude_segments: 16,
            chord_tolerance: None,
            angular_tolerance: None,
        }
    }
}

const ADAPTIVE_SEG_FLOOR: u32 = 3;
const ADAPTIVE_SEG_CEIL: u32 = 256;
// Explicit high-resolution captures can exceed the automatic refinement
// budget. Keep their upper bound consistent with canonical_arc::arc_segments.
const EXPLICIT_SEG_CEIL: u32 = 512;

impl TessellationParams {
    /// Create params from a segment count hint (used for circular features).
    pub fn from_segments(segments: u32) -> Self {
        Self {
            circle_segments: segments.max(3),
            height_segments: 1,
            latitude_segments: (segments / 2).max(4),
            chord_tolerance: None,
            angular_tolerance: None,
        }
    }

    /// Create params from a chord tolerance (mm) and an angular tolerance
    /// (radians). Both are optional, but at least one must be specified to
    /// drive adaptive subdivision.
    pub fn from_tolerances(chord: Option<f64>, angular: Option<f64>) -> Self {
        Self {
            circle_segments: 16,
            height_segments: 1,
            latitude_segments: 8,
            chord_tolerance: chord,
            angular_tolerance: angular,
        }
    }

    /// Number of segments around the circumference of a feature with the
    /// given radius. Automatic refinement stops at 256. Explicit requests
    /// can go up to 512, the canonical rim grid limit.
    pub fn circle_segments_for_radius(&self, radius: f64) -> u32 {
        let mut n = self.circle_segments.max(ADAPTIVE_SEG_FLOOR);
        if let Some(tol) = self.chord_tolerance {
            // Sag for a chord on a circle of radius r with n segments is
            //   e = r * (1 - cos(π/n))
            // Solving for n given a target e gives
            //   n = π / acos(1 − e/r)
            // Clamp the acos argument so a degenerate (tol >= r) case
            // doesn't blow up — we just fall through to the floor.
            if radius > 0.0 && tol > 0.0 && tol < radius {
                let arg = (1.0 - tol / radius).clamp(-1.0, 1.0);
                let denom = arg.acos();
                if denom > 1e-9 {
                    let segs = (PI / denom).ceil() as u32;
                    n = n.max(segs);
                }
            }
        }
        if let Some(ang) = self.angular_tolerance {
            if ang > 1e-9 {
                let segs = ((2.0 * PI) / ang).ceil() as u32;
                n = n.max(segs);
            }
        }
        let limit = self.circle_segments.clamp(ADAPTIVE_SEG_CEIL, EXPLICIT_SEG_CEIL);
        n.min(limit)
    }

    /// Number of latitude bands for a sphere of the given radius.
    /// Balance the leading relative volume losses of the inscribed mesh:
    /// longitude contributes (2π / lon)² / 6, latitude (π / lat)² / 4.
    /// Round down in groups of four bands so the balanced grid includes
    /// the equator and ±45° without overspending the coarse mesh budget. Respect
    /// the original lower bounds for latitude and angular tolerances.
    pub fn latitude_segments_for_radius(&self, radius: f64) -> u32 {
        let lon = self.circle_segments_for_radius(radius);
        let balanced = 4 * (0.25 * lon as f64 * (3.0_f64 / 8.0).sqrt()).floor() as u32;
        self.latitude_segments
            .max(ADAPTIVE_SEG_FLOOR)
            .max(lon / 2)
            .max(balanced)
            .min(EXPLICIT_SEG_CEIL)
    }
}

/// Tessellate an entire B-rep solid into a triangle mesh.
/// Tessellate each face independently, returning one mesh per face along
/// with the face's id and surface kind. Useful for diagnostic overlays
/// that color-code faces by surface type, and for the standalone fillet
/// harness (dumps an OBJ where each face becomes a separate `g` group).
pub fn tessellate_brep_by_face(
    brep: &BRepSolid,
    params: &TessellationParams,
) -> Vec<(FaceId, SurfaceKind, TriangleMesh)> {
    let mut out = Vec::with_capacity(brep.topology.faces.len());
    for face_id in brep.topology.solid_faces(brep.solid_id) {
        let surface = &brep.geometry.surfaces[brep.topology.faces[face_id].surface_index];
        let kind = surface.surface_type();
        let face_mesh = if kind == SurfaceKind::Plane
            && solidgrad_primitives::AxialTorus::from_solid(&brep.topology, &brep.geometry).is_some()
        {
            tessellate_degenerate_cap(brep, face_id, params, false, None)
        } else {
            tessellate_face(&brep.topology, &brep.geometry, face_id, params)
        };
        out.push((face_id, kind, face_mesh));
    }
    out
}

/// Legacy solid tessellation entry point. Most callers should prefer
/// `tessellate_brep` (which also runs armpit fan-fill). This path is
/// retained for internal use by paths that don't need the post-weld
/// fill (e.g. intermediate meshes produced during boolean operations).
pub fn tessellate_solid(brep: &BRepSolid, params: &TessellationParams) -> TriangleMesh {
    if let Some(mesh) = axial_grid::mesh(brep, params) {
        return mesh;
    }
    let mut mesh = TriangleMesh::new();
    let mut interiors = Vec::new();
    for face_id in brep.topology.solid_faces(brep.solid_id) {
        let mut face_mesh =
            solid_inset_grid(brep, face_id, params, mesh.num_vertices(), &mut interiors)
                .unwrap_or_else(|| {
                    tessellate_face(&brep.topology, &brep.geometry, face_id, params)
                });

        // Both ordinary entry points refine large cap triangles.
        // A frozen capture retains only the moving boundary stations.
        let face = &brep.topology.faces[face_id];
        if face.inner_loops.len() > 1
            && brep.geometry.surfaces[face.surface_index].surface_type() == SurfaceKind::Plane
        {
            refine_cap_interior(&mut face_mesh, params.circle_segments);
        }

        // Validate face mesh before merge
        #[cfg(debug_assertions)]
        {
            let num_verts = face_mesh.num_vertices();
            for (i, &idx) in face_mesh.indices.iter().enumerate() {
                debug_assert!(
                    (idx as usize) < num_verts,
                    "Face {:?} has invalid index {} at position {} (only {} vertices)",
                    face_id,
                    idx,
                    i,
                    num_verts
                );
            }
        }

        mesh.merge(&face_mesh);
    }

    // Each face tessellates independently and `merge` concatenates without
    // deduplicating vertices, so adjacent faces that share a 3D edge emit
    // four boundary edges in the combined mesh instead of two shared ones
    // — the "armpit hole" pattern visible on extruded multi-arc profiles.
    // Weld coincident vertices so the shell is watertight at face seams.
    let shared = shared_trim_seams(&brep.topology, &interiors);
    weld_face_seams(&mut mesh, &interiors, shared);

    // NOTE: we don't run fill_tiny_boundary_loops here because this
    // path doesn't track sphere-face vertex positions. The primary
    // `tessellate_brep` entrypoint handles armpit-gap fill via the
    // sphere-key gate, and this function is only reached via the
    // legacy tessellate_solid entrypoint which doesn't need it.

    // Validate final mesh
    #[cfg(debug_assertions)]
    {
        let num_verts = mesh.num_vertices();
        for (i, &idx) in mesh.indices.iter().enumerate() {
            debug_assert!(
                (idx as usize) < num_verts,
                "Final mesh has invalid index {} at position {} (only {} vertices)",
                idx,
                i,
                num_verts
            );
        }
    }

    mesh
}

/// Smooth per-vertex normals computed from indexed triangle geometry: each
/// vertex accumulates the area-weighted face normals of the triangles that
/// use it, then is normalized. This is the canonical "fill missing normals"
/// path for an *indexed* mesh — used by [`TriangleMesh::merge`] and
/// [`weld_coincident_vertices`] to repair an empty or partial normals buffer
/// so `normals.len()` always matches `vertices.len()`. (For an unindexed,
/// crease-split result use [`apply_creased_normals`] instead.) Degenerate
/// accumulators fall back to `+Z`, matching `creased_normals`.
fn computed_vertex_normals(vertices: &[f32], indices: &[u32]) -> Vec<f32> {
    let vcount = vertices.len() / 3;
    let mut acc = vec![0.0f32; vertices.len()];
    let tri_count = indices.len() / 3;
    for t in 0..tri_count {
        let i0 = indices[3 * t] as usize;
        let i1 = indices[3 * t + 1] as usize;
        let i2 = indices[3 * t + 2] as usize;
        if i0 >= vcount || i1 >= vcount || i2 >= vcount {
            continue;
        }
        let p = |i: usize| [vertices[3 * i], vertices[3 * i + 1], vertices[3 * i + 2]];
        let (a, b, c) = (p(i0), p(i1), p(i2));
        let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        // Unnormalized cross product → area-weighted accumulation. Winding
        // matches `creased_normals::face_normal` (cross(p1-p0, p2-p0)).
        let n = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ];
        for &vi in &[i0, i1, i2] {
            acc[3 * vi] += n[0];
            acc[3 * vi + 1] += n[1];
            acc[3 * vi + 2] += n[2];
        }
    }
    for v in 0..vcount {
        let (nx, ny, nz) = (acc[3 * v], acc[3 * v + 1], acc[3 * v + 2]);
        let len = (nx * nx + ny * ny + nz * nz).sqrt();
        if len > 1e-12 {
            acc[3 * v] = nx / len;
            acc[3 * v + 1] = ny / len;
            acc[3 * v + 2] = nz / len;
        } else {
            acc[3 * v] = 0.0;
            acc[3 * v + 1] = 0.0;
            acc[3 * v + 2] = 1.0;
        }
    }
    acc
}

/// Distance (mm) within which a vertex counts as lying on a triangle edge.
///
/// Matches [`weld_coincident_vertices`]'s 0.001 mm lattice: a point closer
/// than that to an edge would already have been welded onto its endpoint if
/// it were meant to be one, so anything still standing off the edge by less
/// than this is a genuine T-junction rather than a distinct vertex.
const T_JUNCTION_TOL: f64 = 1e-3;

/// Maximum stitch passes.
///
/// Each pass re-triangulates the triangles that gained edge points, which can
/// expose a vertex that only became edge-interior once its neighbour was
/// split. In practice one pass closes a tessellation and two closes a chained
/// boolean; the cap only bounds pathological input.
const T_JUNCTION_MAX_PASSES: usize = 8;

/// Stitch T-junctions closed.
///
/// A T-junction is a vertex sitting in the *interior* of another triangle's
/// edge. The surface has no actual gap there — the two sides meet exactly —
/// but the edge is unpaired combinatorially, so every watertightness check
/// (and every consumer that needs a closed shell: STL for printing, STEP,
/// ray tracing) reads it as a hole.
///
/// They arise wherever the boolean splitters conform one side of a shared
/// edge and not the other, which is routine on curved faces. Healing them
/// here rather than in the boolean is what lets the result keep its analytic
/// surfaces: the alternative — swapping the solid for a re-meshed triangle
/// soup — closes the same cracks but throws away the cylinders and spheres
/// downstream code depends on.
///
/// The repair is exact, not a tolerance fudge. It only ever inserts a vertex
/// that already lies on the edge it splits, so no position moves and no
/// volume changes; only which triangles agree along that edge does.
///
/// The split is decided **per undirected edge, once**, and then applied to
/// every triangle that uses that edge. Deciding it per triangle instead is
/// what made the first version of this pass raise the defect count it was
/// meant to lower: splitting one side of an edge that was already correctly
/// paired leaves the other side holding the unsplit edge, turning one good
/// edge into three bad ones — which is why a healed mesh grew non-manifold
/// edges (use-count 3 and up) it did not start with.
///
/// Triangles that gain edge points are re-emitted as a centroid fan. A fan
/// from an existing corner would be cheaper, but when the points sit on an
/// edge adjacent to that corner it emits exactly-degenerate triangles, whose
/// zero-length normals surface downstream as `DIRECTION((NaN,NaN,NaN))` in
/// the STEP writer. The centroid lies strictly inside, so every fan triangle
/// has area; it inherits the interpolated normal and the face-kind tag of the
/// triangle it replaces.
fn heal_t_junctions(mesh: &mut TriangleMesh) {
    let mut before = defective_edge_count(mesh);
    for _ in 0..T_JUNCTION_MAX_PASSES {
        if before == 0 {
            return;
        }
        let snapshot = mesh.clone();
        if !heal_t_junctions_pass(mesh) {
            return;
        }
        let after = defective_edge_count(mesh);
        // Never hand back a mesh worse than the one handed in. The pass is a
        // repair, not a heuristic that gets to gamble: if a split did not
        // reduce the defect count it is churning, so keep the input. This is
        // also what bounds the work — a pass that stops paying for itself
        // ends the loop instead of compounding.
        if after >= before {
            *mesh = snapshot;
            return;
        }
        before = after;
    }
}

/// Undirected edges used by a number of triangles other than two — the
/// watertightness defect count. Zero on a closed manifold mesh.
/// Should the heavy repair pipeline touch this mesh at all?
///
/// Hairline seams — rails coincident to well under a micron — are already
/// handled exactly by the weld and T-junction stitch, and the heavy
/// passes move real vertices (rail snapping alone may shift them by
/// millimetres), which measurably perturbs volume. So the pipeline only
/// engages on *structural* defects: an overused or direction-imbalanced
/// edge (doubled sheet, fin, membrane rim), or an open slit whose two
/// rails sit visibly apart.
fn worth_repairing(mesh: &TriangleMesh) -> bool {
    // Matches the boolean layer's wide-crack threshold: seams narrower
    // than this belong to results whose analytic form is worth keeping
    // untouched (a blade-annulus sliver cut reads 0.25 mm), while real
    // trim mismatches measure 2.9-4.0 mm.
    const WIDE_GAP: f64 = 0.5;
    const ISOLATED: f64 = 5.0;

    let q = |x: f32| (x as f64 * 1e4).round() as i64;
    let vkey = |i: u32| {
        let k = i as usize * 3;
        (
            q(mesh.vertices[k]),
            q(mesh.vertices[k + 1]),
            q(mesh.vertices[k + 2]),
        )
    };
    type K = (i64, i64, i64);
    let mut counts: std::collections::HashMap<(K, K), (u32, i32)> =
        std::collections::HashMap::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (vkey(t[k]), vkey(t[(k + 1) % 3]));
            if a == b {
                continue;
            }
            let (key, s) = if a < b { ((a, b), 1) } else { ((b, a), -1) };
            let e = counts.entry(key).or_default();
            e.0 += 1;
            e.1 += s;
        }
    }
    let mut open: Vec<([f64; 3], [f64; 3])> = Vec::new();
    for (&(a, b), &(n, net)) in &counts {
        if n > 2 || net.unsigned_abs() > 1 {
            // Severity, not count, decides: known-good results carry over
            // a hundred short three-way seam edges (a 23-instance
            // blade-annulus pattern scores 184, all n=3 and 0.5 mm) and
            // repairing them buys nothing but vertex perturbation — while
            // a flap a slicer trips on stands on a LONG or heavily-shared
            // edge (the chained shell-ring's residuals: n=8, and n=4 at
            // 2.1-3.5 mm).
            let p = |k: (i64, i64, i64)| [k.0 as f64 * 1e-4, k.1 as f64 * 1e-4, k.2 as f64 * 1e-4];
            let (pa, pb) = (p(a), p(b));
            let len = ((pa[0] - pb[0]).powi(2) + (pa[1] - pb[1]).powi(2) + (pa[2] - pb[2]).powi(2))
                .sqrt();
            if n > 4 || len > 1.5 {
                return true;
            }
            continue;
        }
        if n != 2 || net != 0 {
            let p = |k: K| [k.0 as f64 * 1e-4, k.1 as f64 * 1e-4, k.2 as f64 * 1e-4];
            open.push((p(a), p(b)));
        }
    }
    // Any open edge whose nearest fellow open edge sits visibly apart is a
    // real slit; coincident rails (and isolated pinholes) are not.
    let seg_dist = |p: [f64; 3], a: [f64; 3], b: [f64; 3]| -> f64 {
        let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let l2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
        let t = if l2 > 0.0 {
            (((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1] + (p[2] - a[2]) * ab[2]) / l2)
                .clamp(0.0, 1.0)
        } else {
            0.0
        };
        let qq = [a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]];
        ((qq[0] - p[0]).powi(2) + (qq[1] - p[1]).powi(2) + (qq[2] - p[2]).powi(2)).sqrt()
    };
    for (i, &(a, b)) in open.iter().enumerate() {
        let mid = [
            (a[0] + b[0]) / 2.0,
            (a[1] + b[1]) / 2.0,
            (a[2] + b[2]) / 2.0,
        ];
        let mut nearest = f64::INFINITY;
        for (j, &(c, d)) in open.iter().enumerate() {
            if i != j {
                nearest = nearest.min(seg_dist(mid, c, d));
            }
        }
        if nearest > WIDE_GAP && nearest <= ISOLATED {
            return true;
        }
    }
    false
}

fn mesh_signed_volume_f64(mesh: &TriangleMesh) -> f64 {
    let mut vol = 0.0_f64;
    for tri in mesh.indices.chunks(3) {
        let p = |k: u32| {
            let i = k as usize * 3;
            [
                mesh.vertices[i] as f64,
                mesh.vertices[i + 1] as f64,
                mesh.vertices[i + 2] as f64,
            ]
        };
        let (a, b, c) = (p(tri[0]), p(tri[1]), p(tri[2]));
        vol += a[0] * (b[1] * c[2] - c[1] * b[2]) - b[0] * (a[1] * c[2] - c[1] * a[2])
            + c[0] * (a[1] * b[2] - b[1] * a[2]);
    }
    vol / 6.0
}

fn defective_edge_count(mesh: &TriangleMesh) -> usize {
    // Two subtleties both matter here. Direction: a same-winding double
    // cover pairs "cleanly" in undirected counts (two uses) while both
    // traversals run the same way (net ±2) — a doubled sheet, not a
    // closed surface. Position: consumers (STL slicers, the exports) pair
    // faces by coordinates, not by our vertex indices, so counting on
    // quantized positions measures what they will actually see.
    let q = |x: f32| (x as f64 * 1e4).round() as i64;
    let vkey = |i: u32| {
        let k = i as usize * 3;
        (
            q(mesh.vertices[k]),
            q(mesh.vertices[k + 1]),
            q(mesh.vertices[k + 2]),
        )
    };
    type K = (i64, i64, i64);
    let mut counts: std::collections::HashMap<(K, K), (u32, i32)> =
        std::collections::HashMap::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (vkey(t[k]), vkey(t[(k + 1) % 3]));
            if a == b {
                continue;
            }
            let (key, s) = if a < b { ((a, b), 1) } else { ((b, a), -1) };
            let e = counts.entry(key).or_default();
            e.0 += 1;
            e.1 += s;
        }
    }
    counts
        .values()
        .filter(|&&(n, net)| n != 2 || net != 0)
        .count()
}

/// One stitch pass. Returns whether anything changed.
fn heal_t_junctions_pass(mesh: &mut TriangleMesh) -> bool {
    if mesh.indices.is_empty() {
        return false;
    }

    // Fast path: a mesh whose every edge is used by exactly two triangles has
    // nothing to stitch, and this is the common case, so it must cost no more
    // than the edge-pairing pass.
    let counts = mesh.edge_use_counts();
    if counts.values().all(|&n| n == 2) {
        return false;
    }

    // Only vertices that terminate a defective edge can close one, which is a
    // handful even on a badly cracked mesh — far cheaper than testing every
    // vertex against every edge. Both under-used (a hole) and over-used
    // (non-manifold) edges seed candidates: the original pass took boundary
    // edges alone and so never even looked at the use-count-3+ junctions that
    // dominate a chained boolean result.
    let mut candidates: Vec<u32> = Vec::new();
    {
        let mut seen: std::collections::HashSet<u32> = std::collections::HashSet::new();
        for (&(a, b), &n) in counts.iter() {
            if n == 2 {
                continue;
            }
            for v in [a, b] {
                if seen.insert(v) {
                    candidates.push(v);
                }
            }
        }
    }
    if candidates.is_empty() {
        return false;
    }
    // `counts` is a HashMap, so the seed decides what order the candidates
    // came out in — and the slab scan below keeps ties in that order, where
    // two coincident candidates on one edge make `dedup_by_key` keep a
    // different one per process. Sort by index: cheap, and the whole pass
    // becomes a function of the mesh alone.
    candidates.sort_unstable();

    let pos = |i: u32| -> [f64; 3] {
        let k = i as usize * 3;
        [
            mesh.vertices[k] as f64,
            mesh.vertices[k + 1] as f64,
            mesh.vertices[k + 2] as f64,
        ]
    };

    // Sorted-axis prefilter: on a badly cracked mesh (a chained fallback) the
    // candidate count can approach the triangle count, and testing every
    // candidate against every edge goes quadratic. Sorting candidates along
    // one axis lets each edge binary-search the slab its AABB (padded by the
    // stitch tolerance) covers and test only those.
    let mut sorted_candidates: Vec<(f64, u32)> =
        candidates.iter().map(|&vi| (pos(vi)[0], vi)).collect();
    sorted_candidates.sort_by(|x, y| x.0.total_cmp(&y.0));

    // Decide the split for each undirected edge exactly once. The list is
    // stored ordered from the low-index endpoint to the high one, so both
    // triangles sharing the edge walk the same points in opposite directions
    // and stay paired.
    let mut splits: std::collections::HashMap<(u32, u32), Vec<u32>> =
        std::collections::HashMap::new();
    for &(lo, hi) in counts.keys() {
        let (a, b) = (pos(lo), pos(hi));
        let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let len2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
        if len2 <= 0.0 {
            continue;
        }
        // Scale the tolerance to the edge. An absolute 1 µm band is a large
        // fraction of a sliver edge, so on a freshly-split mesh a sliver
        // swallows every nearby vertex, splits again, and each pass makes
        // finer slivers that swallow more — the cascade that took one part
        // from 164 to 2.9M triangles in five passes. A point genuinely on an
        // edge is on it to machine precision; only a fudge needs the slack.
        let tol = T_JUNCTION_TOL.min(0.25 * len2.sqrt());
        let mut on_edge: Vec<(f64, u32)> = Vec::new();
        let x_lo = a[0].min(b[0]) - tol;
        let x_hi = a[0].max(b[0]) + tol;
        let start = sorted_candidates.partition_point(|&(x, _)| x < x_lo);
        for &(x, vi) in &sorted_candidates[start..] {
            if x > x_hi {
                break;
            }
            if vi == lo || vi == hi {
                continue;
            }
            let v = pos(vi);
            let av = [v[0] - a[0], v[1] - a[1], v[2] - a[2]];
            let s = (av[0] * ab[0] + av[1] * ab[1] + av[2] * ab[2]) / len2;
            if s <= 0.0 || s >= 1.0 {
                continue;
            }
            let c = [a[0] + s * ab[0], a[1] + s * ab[1], a[2] + s * ab[2]];
            let d2 = (v[0] - c[0]).powi(2) + (v[1] - c[1]).powi(2) + (v[2] - c[2]).powi(2);
            if d2 > tol * tol {
                continue;
            }
            on_edge.push((s, vi));
        }
        if on_edge.is_empty() {
            continue;
        }
        on_edge.sort_by(|x, y| x.0.total_cmp(&y.0));
        on_edge.dedup_by_key(|(_, vi)| *vi);
        splits.insert((lo, hi), on_edge.into_iter().map(|(_, vi)| vi).collect());
    }
    if splits.is_empty() {
        return false;
    }

    let has_normals = mesh.normals.len() == mesh.vertices.len();
    let has_kinds = mesh.face_kinds.len() == mesh.indices.len() / 3;
    let has_ids = mesh.face_ids.len() == mesh.indices.len() / 3;
    let mut new_indices: Vec<u32> = Vec::with_capacity(mesh.indices.len());
    let mut new_kinds: Vec<u8> = Vec::new();
    let mut new_ids: Vec<u32> = Vec::new();
    let mut added_verts: Vec<f32> = Vec::new();
    let mut added_normals: Vec<f32> = Vec::new();
    let base_vert_count = mesh.num_vertices() as u32;
    let mut healed = 0usize;

    for t in 0..mesh.indices.len() / 3 {
        let corners = [
            mesh.indices[t * 3],
            mesh.indices[t * 3 + 1],
            mesh.indices[t * 3 + 2],
        ];
        let kind = if has_kinds { mesh.face_kinds[t] } else { 0 };
        let face_id = if has_ids {
            mesh.face_ids[t]
        } else {
            FACE_ID_UNKNOWN
        };
        let mut loop_idx: Vec<u32> = Vec::with_capacity(3);
        let mut inserted = false;

        for e in 0..3 {
            let (ai, bi) = (corners[e], corners[(e + 1) % 3]);
            loop_idx.push(ai);
            let key = if ai < bi { (ai, bi) } else { (bi, ai) };
            let Some(pts) = splits.get(&key) else {
                continue;
            };
            inserted = true;
            if ai < bi {
                loop_idx.extend(pts.iter().copied());
            } else {
                loop_idx.extend(pts.iter().rev().copied());
            }
        }

        if !inserted {
            new_indices.extend_from_slice(&corners);
            if has_kinds {
                new_kinds.push(kind);
            }
            if has_ids {
                new_ids.push(face_id);
            }
            continue;
        }
        healed += 1;

        // Centroid of the original triangle: strictly interior, so every fan
        // triangle has area.
        let (p0, p1, p2) = (pos(corners[0]), pos(corners[1]), pos(corners[2]));
        let ci = base_vert_count + (added_verts.len() / 3) as u32;
        for k in 0..3 {
            added_verts.push(((p0[k] + p1[k] + p2[k]) / 3.0) as f32);
        }
        if has_normals {
            let mut n = [0.0f32; 3];
            for c in corners {
                for (k, acc) in n.iter_mut().enumerate() {
                    *acc += mesh.normals[c as usize * 3 + k];
                }
            }
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            for c in n {
                added_normals.push(if len > 0.0 { c / len } else { 0.0 });
            }
        }
        let n = loop_idx.len();
        for k in 0..n {
            let (a, b) = (loop_idx[k], loop_idx[(k + 1) % n]);
            if a == b {
                continue;
            }
            new_indices.extend_from_slice(&[ci, a, b]);
            if has_kinds {
                new_kinds.push(kind);
            }
            // The healed fan inherits the face of the triangle it replaced —
            // a T-junction split does not create new geometry, it re-triangulates
            // the same face.
            if has_ids {
                new_ids.push(face_id);
            }
        }
    }

    if healed == 0 {
        return false;
    }
    mesh.vertices.extend_from_slice(&added_verts);
    if has_normals {
        mesh.normals.extend_from_slice(&added_normals);
    }
    mesh.indices = new_indices;
    if has_kinds {
        mesh.face_kinds = new_kinds;
    }
    if has_ids {
        mesh.face_ids = new_ids;
    }
    true
}

/// Maximum mean width (mm) of a boundary loop that counts as a bridgeable
/// slit: 2·area/perimeter of the min-area triangulation. Real defects the
/// splitters leave on multi-tool arrangements measure 0.3–1.25 mm across
/// (the shell-ring reproducer); genuinely missing surface — an unpunched
/// mouth, a lost cap — is far wider than its perimeter suggests (a 5 mm
/// disc scores 2.5) and must NOT be papered over.
const SLIT_MAX_WIDTH: f64 = 2.0;

/// Largest boundary loop (vertices) `bridge_boundary_slits` will attempt.
/// The min-area triangulation is O(n³); slit loops on real parts run a few
/// dozen vertices.
const SLIT_MAX_VERTS: usize = 96;

/// Zip slit rails together by snapping each boundary vertex onto the
/// nearest opposite boundary edge.
///
/// The splitters can trim two adjacent faces to *different* polylines
/// along what should be one shared curve — measured on the shell-ring
/// reproducer, a slot side plane crossing a bored cylinder leaves the
/// cylindrical band's trim snapped to its arc grid while the planar wall
/// keeps the exact plane∩cylinder line, opening a slit 0.3–1.25 mm wide.
/// No vertex-on-edge stitch can close a gap that wide.
///
/// Each boundary vertex is projected onto the nearest boundary edge it is
/// not itself part of; if that projection is within [`SLIT_MAX_WIDTH`],
/// the vertex moves there. The two rails collapse onto one polyline,
/// after which [`weld_coincident_vertices`] merges coincident points and
/// [`heal_t_junctions`] pairs the survivors — both exact operations. Like
/// the other repair passes, the whole thing is reverted unless the
/// defective-edge count strictly drops.
fn snap_boundary_rails(mesh: &mut TriangleMesh) {
    let before = defective_edge_count(mesh);
    if before == 0 {
        return;
    }
    let snapshot = mesh.clone();

    // Unpaired undirected edges and the vertices on them.
    let counts = mesh.edge_use_counts();
    let mut open: Vec<(u32, u32)> = counts
        .iter()
        .filter(|&(_, &n)| n == 1)
        .map(|(&e, _)| e)
        .collect();
    if open.is_empty() {
        return;
    }
    // Sorted, not `counts` order. The snap below keeps the FIRST nearest
    // edge (strict `d2 < bd`), and a slit's two rails routinely offer a
    // vertex two exactly-equidistant candidates — so HashMap order, which
    // is seeded per process, chose where the vertex landed. Measured on
    // the rana-60 stator: the same 172-face union repaired to two
    // different 6704-triangle meshes across runs, and the mesh fallback
    // three unions later returned 8118.6 mm³ or 8150.6 mm³ from it.
    open.sort_unstable();
    let pos = |i: u32| -> [f64; 3] {
        let k = i as usize * 3;
        [
            mesh.vertices[k] as f64,
            mesh.vertices[k + 1] as f64,
            mesh.vertices[k + 2] as f64,
        ]
    };
    let mut boundary_verts: Vec<u32> = Vec::new();
    {
        let mut seen: std::collections::HashSet<u32> = std::collections::HashSet::new();
        for &(a, b) in &open {
            for v in [a, b] {
                if seen.insert(v) {
                    boundary_verts.push(v);
                }
            }
        }
    }

    let mut moves: Vec<(u32, [f64; 3])> = Vec::new();
    for &v in &boundary_verts {
        let p = pos(v);
        let mut best: Option<(f64, [f64; 3])> = None;
        for &(a, b) in &open {
            if a == v || b == v {
                continue;
            }
            let (pa, pb) = (pos(a), pos(b));
            let ab = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let len2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
            if len2 <= 0.0 {
                continue;
            }
            let t =
                ((p[0] - pa[0]) * ab[0] + (p[1] - pa[1]) * ab[1] + (p[2] - pa[2]) * ab[2]) / len2;
            let t = t.clamp(0.0, 1.0);
            let q = [pa[0] + t * ab[0], pa[1] + t * ab[1], pa[2] + t * ab[2]];
            let d2 = (q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2);
            if best.is_none_or(|(bd, _)| d2 < bd) {
                best = Some((d2, q));
            }
        }
        if let Some((d2, q)) = best {
            let d = d2.sqrt();
            // Only genuinely displaced vertices move — coincident ones are
            // the weld's job, and moving them here would churn.
            if d > 1e-6 && d <= SLIT_MAX_WIDTH {
                moves.push((v, q));
            }
        }
    }
    if moves.is_empty() {
        return;
    }
    for (v, q) in moves {
        let k = v as usize * 3;
        mesh.vertices[k] = q[0] as f32;
        mesh.vertices[k + 1] = q[1] as f32;
        mesh.vertices[k + 2] = q[2] as f32;
    }
    weld_coincident_vertices(mesh);
    heal_t_junctions(mesh);
    if defective_edge_count(mesh) >= before {
        *mesh = snapshot;
    }
}

/// Bridge narrow boundary slits closed.
///
/// `heal_t_junctions` closes cracks whose two sides pass through the same
/// points. On a multi-tool boolean arrangement (a bore crossed by both a
/// groove cylinder and slot side planes) the splitters can trim two
/// adjacent faces to *different* polylines along what should be one shared
/// curve, leaving a genuine slit — measured 0.3–1.25 mm wide and up to
/// 5 mm long on the shell-ring reproducer — that no vertex-on-edge stitch
/// can reach. The solid is right; only its skin has a gap, so every
/// watertightness consumer (STL slicing, STEP, ray tracing) reads a hole
/// and slicers "repair" it by fusing the part solid.
///
/// The repair chains unpaired *directed* edges into closed loops and fills
/// each loop with its minimum-area triangulation (the tightest surface the
/// boundary admits — correct for the near-ruled slot-wall-to-bore bands
/// these slits actually are). Emitting the patch along the loop's own
/// direction supplies exactly the reversed directed edges the surface is
/// missing, so pairing — including winding — is restored by construction.
///
/// Fail-safe on two levels: a loop is only filled when it closes, its
/// vertices are distinct, and its mean width (2·area/perimeter) is below
/// [`SLIT_MAX_WIDTH`] — a genuinely missing cap is wider and is left
/// visible; and like `heal_t_junctions` the whole pass is reverted unless
/// it strictly reduces the defective-edge count.
fn bridge_boundary_slits(mesh: &mut TriangleMesh) {
    let before = defective_edge_count(mesh);
    if before == 0 {
        return;
    }
    let snapshot = mesh.clone();
    fill_closed_boundary_loops(mesh, SLIT_MAX_VERTS, Some(SLIT_MAX_WIDTH), false);
    if defective_edge_count(mesh) >= before {
        *mesh = snapshot;
    }
}

/// Chain unpaired directed edges into closed loops, fill each narrow one
/// with its minimum-area triangulation, and (when `zip_pairs` is set)
/// close pairs of leftover loops — the two rims of an annular hole — with
/// a zipped band. Returns the number of triangles added.
///
/// With `width_gate` set, a lone loop is filled only when its mean width
/// (2·area/perimeter) stays under the gate — the caller is patching slits
/// in an otherwise intact surface and must not paper over a genuinely
/// missing cap. Callers refilling holes they themselves carved pass
/// `None`.
/// Does a candidate patch CONTINUE the surface it is being sewn onto?
///
/// For every patch triangle that consumes an unpaired surface edge,
/// compare its plane against the surface triangle on the other side of
/// that edge. A defect slit's fill lies in the surface (normals nearly
/// parallel); a patch capping a designed cavity mouth meets the cavity
/// walls edge-on (normals nearly perpendicular) — sealing a relief notch
/// shut is exactly the "repair" a slicer gets blamed for.
fn patch_continues_surface(
    patch: &[u32],
    edge_normal: &std::collections::HashMap<(u32, u32), [f64; 3]>,
    pos: &dyn Fn(u32) -> [f64; 3],
    strict: bool,
) -> bool {
    const MIN_DOT: f64 = 0.25;
    // A slit fill routinely turns a corner (wall to cap), where SOME
    // triangles legitimately meet one side edge-on; only a patch that
    // meets the surface steeply along MOST of its rim is capping a
    // designed opening. Strict mode (width-gated fills) tolerates a
    // minority of steep edges; zips demand full agreement.
    let mut checked = 0usize;
    let mut steep = 0usize;
    for t in patch.chunks(3) {
        let (a, b, c) = (pos(t[0]), pos(t[1]), pos(t[2]));
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        if l < 1e-12 {
            continue;
        }
        for k in 0..3 {
            let e = (t[k], t[(k + 1) % 3]);
            if let Some(sn) = edge_normal.get(&e) {
                let dot = (n[0] * sn[0] + n[1] * sn[1] + n[2] * sn[2]).abs() / l;
                checked += 1;
                if dot < MIN_DOT {
                    steep += 1;
                }
            }
        }
    }
    if checked == 0 {
        return true;
    }
    if strict {
        steep * 3 < checked
    } else {
        steep == 0
    }
}

fn fill_closed_boundary_loops(
    mesh: &mut TriangleMesh,
    max_verts: usize,
    width_gate: Option<f64>,
    zip_pairs: bool,
) -> usize {
    // Directed edges without a reverse partner. The surface holds (a, b);
    // the patch must supply (b, a) — so chain successor b → a and walk
    // loops in that reversed direction (same construction the mesh-CSG
    // hole capper uses). A duplicate key marks a non-manifold boundary
    // vertex; loops through those are left alone.
    let mut dir: std::collections::HashMap<(u32, u32), i32> = std::collections::HashMap::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *dir.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
        }
    }
    // b → [a, …]: multiple unpaired edges may meet at one vertex (two
    // slits sharing a corner). Loops are chained edge-by-edge, choosing
    // the straightest continuation at such branch points.
    let mut succ: std::collections::HashMap<u32, Vec<u32>> = std::collections::HashMap::new();
    let mut patch_edges: Vec<(u32, u32)> = Vec::new();
    // Unit normal of the surface triangle that owns each unpaired edge —
    // used to decide whether a patch CONTINUES the surface (a defect
    // slit) or caps a designed cavity mouth (which meets its walls at a
    // steep angle and must be left open).
    let mut edge_normal: std::collections::HashMap<(u32, u32), [f64; 3]> =
        std::collections::HashMap::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            let net = dir.get(&(a.min(b), a.max(b))).copied().unwrap_or(0);
            let unpaired = if a < b { net > 0 } else { net < 0 };
            if unpaired {
                succ.entry(b).or_default().push(a);
                patch_edges.push((b, a));
                let g = |i: u32| {
                    let k = i as usize * 3;
                    [
                        mesh.vertices[k] as f64,
                        mesh.vertices[k + 1] as f64,
                        mesh.vertices[k + 2] as f64,
                    ]
                };
                let (pa, pb, pc) = (g(t[0]), g(t[1]), g(t[2]));
                let u = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
                let v = [pc[0] - pa[0], pc[1] - pa[1], pc[2] - pa[2]];
                let n = [
                    u[1] * v[2] - u[2] * v[1],
                    u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0],
                ];
                let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                if l > 1e-12 {
                    edge_normal.insert((b, a), [n[0] / l, n[1] / l, n[2] / l]);
                }
            }
        }
    }

    let pos = |i: u32| -> [f64; 3] {
        let k = i as usize * 3;
        [
            mesh.vertices[k] as f64,
            mesh.vertices[k + 1] as f64,
            mesh.vertices[k + 2] as f64,
        ]
    };
    let tri_area = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| -> f64 {
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
    };

    let mut used: std::collections::HashSet<(u32, u32)> = std::collections::HashSet::new();
    let mut loops: Vec<Vec<u32>> = Vec::new();
    for &(b0, a0) in &patch_edges {
        if used.contains(&(b0, a0)) {
            continue;
        }
        let mut lp = vec![b0, a0];
        let mut trail = vec![(b0, a0)];
        let mut closed = false;
        while trail.len() <= max_verts {
            let &(prev, cur) = trail.last().unwrap();
            let Some(nexts) = succ.get(&cur) else { break };
            // Straightest continuation: keeps each slit's own polyline at a
            // corner where two slits touch.
            let (pp, pc) = (pos(prev), pos(cur));
            let dir_in = [pc[0] - pp[0], pc[1] - pp[1], pc[2] - pp[2]];
            let mut pick: Option<(f64, u32)> = None;
            for &n in nexts {
                if used.contains(&(cur, n)) || trail.contains(&(cur, n)) {
                    continue;
                }
                let pn = pos(n);
                let dir_out = [pn[0] - pc[0], pn[1] - pc[1], pn[2] - pc[2]];
                let dot = dir_in[0] * dir_out[0] + dir_in[1] * dir_out[1] + dir_in[2] * dir_out[2];
                let norm = ((dir_in[0].powi(2) + dir_in[1].powi(2) + dir_in[2].powi(2))
                    * (dir_out[0].powi(2) + dir_out[1].powi(2) + dir_out[2].powi(2)))
                .sqrt();
                let score = if norm > 0.0 { dot / norm } else { -2.0 };
                if pick.is_none_or(|(s, _)| score > s) {
                    pick = Some((score, n));
                }
            }
            let Some((_, next)) = pick else { break };
            trail.push((cur, next));
            if next == b0 {
                closed = true;
                break;
            }
            lp.push(next);
        }
        if !closed {
            continue;
        }
        for &e in &trail {
            used.insert(e);
        }
        let n = lp.len();
        if n < 3 || n > max_verts {
            continue;
        }
        let set: std::collections::HashSet<u32> = lp.iter().copied().collect();
        if set.len() != n {
            continue;
        }
        loops.push(lp);
    }

    let mut new_indices: Vec<u32> = Vec::new();
    let mut leftovers: Vec<Vec<u32>> = Vec::new();
    for lp in loops {
        let n = lp.len();
        let p: Vec<[f64; 3]> = lp.iter().map(|&v| pos(v)).collect();
        let mut perimeter = 0.0;
        for i in 0..n {
            let (a, b) = (p[i], p[(i + 1) % n]);
            perimeter +=
                ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt();
        }
        if perimeter <= 0.0 {
            continue;
        }

        // Minimum-area triangulation over the loop (classic interval DP).
        let mut cost = vec![vec![0.0_f64; n]; n];
        let mut pick = vec![vec![usize::MAX; n]; n];
        for span in 2..n {
            for i in 0..n - span {
                let j = i + span;
                let mut best = f64::INFINITY;
                let mut best_k = usize::MAX;
                for k in i + 1..j {
                    let c = cost[i][k] + cost[k][j] + tri_area(p[i], p[k], p[j]);
                    if c < best {
                        best = c;
                        best_k = k;
                    }
                }
                cost[i][j] = best;
                pick[i][j] = best_k;
            }
        }
        let area = cost[0][n - 1];
        // A zero-area "loop" is an edge traversed both ways (a fin, not a
        // hole); filling it would add a degenerate flap and new overused
        // edges. A non-finite one has a NaN/inf vertex: no triangle ever
        // won the DP, `pick` still holds `usize::MAX`, and walking it would
        // index out of bounds (fuzz F11) — leave that hole alone.
        if !area.is_finite() || area <= 1e-9 {
            continue;
        }
        if let Some(gate) = width_gate {
            if 2.0 * area / perimeter > gate {
                leftovers.push(lp);
                continue;
            }
        }
        let mut fill: Vec<u32> = Vec::new();
        let mut stack = vec![(0usize, n - 1)];
        while let Some((i, j)) = stack.pop() {
            if j - i < 2 {
                continue;
            }
            let k = pick[i][j];
            fill.extend_from_slice(&[lp[i], lp[k], lp[j]]);
            stack.push((i, k));
            stack.push((k, j));
        }
        if patch_continues_surface(&fill, &edge_normal, &pos, width_gate.is_some()) {
            new_indices.extend(fill);
        }
    }

    // A hole with two rims — an annular strip carved out around a rim
    // circle — cannot be disk-filled per loop: each rim alone spans the
    // whole opening (a fill there would cap the bore). Pair leftover loops
    // whose vertices stay mutually close and zip each pair into a band.
    // Both loops are already walked in patch direction, so a band that
    // uses each loop's consecutive directed edges restores pairing on both
    // rims, and the alternating advance keeps the shared diagonals paired.
    if zip_pairs && leftovers.len() >= 2 {
        let centroid = |lp: &[u32]| -> [f64; 3] {
            let mut c = [0.0; 3];
            for &v in lp {
                let q = pos(v);
                for k in 0..3 {
                    c[k] += q[k];
                }
            }
            for k in &mut c {
                *k /= lp.len() as f64;
            }
            c
        };
        let mutual_gap = |a: &[u32], b: &[u32]| -> f64 {
            let mut worst = 0.0_f64;
            for &v in a {
                let q = pos(v);
                let mut best = f64::INFINITY;
                for &w in b {
                    let r = pos(w);
                    let d2 = (q[0] - r[0]).powi(2) + (q[1] - r[1]).powi(2) + (q[2] - r[2]).powi(2);
                    best = best.min(d2);
                }
                worst = worst.max(best);
            }
            worst.sqrt()
        };
        let mut used = vec![false; leftovers.len()];
        for i in 0..leftovers.len() {
            if used[i] {
                continue;
            }
            let ci = centroid(&leftovers[i]);
            let mut partner: Option<(usize, f64)> = None;
            for j in i + 1..leftovers.len() {
                if used[j] {
                    continue;
                }
                let cj = centroid(&leftovers[j]);
                let d =
                    ((ci[0] - cj[0]).powi(2) + (ci[1] - cj[1]).powi(2) + (ci[2] - cj[2]).powi(2))
                        .sqrt();
                if partner.is_none_or(|(_, pd)| d < pd) {
                    partner = Some((j, d));
                }
            }
            let Some((j, _)) = partner else { continue };
            // Every vertex of each rim must be near the other rim — that is
            // what distinguishes the two edges of one carved strip from two
            // unrelated holes.
            if mutual_gap(&leftovers[i], &leftovers[j])
                .max(mutual_gap(&leftovers[j], &leftovers[i]))
                > ZIP_MAX_RIM_GAP
            {
                continue;
            }
            let mut band: Vec<u32> = Vec::new();
            zip_loop_pair(&leftovers[i], &leftovers[j], &pos, &mut band);
            if !patch_continues_surface(&band, &edge_normal, &pos, false) {
                continue;
            }
            used[i] = true;
            used[j] = true;
            new_indices.extend(band);
        }
    }

    if new_indices.is_empty() {
        return 0;
    }
    let added = new_indices.len() / 3;
    mesh.indices.extend_from_slice(&new_indices);
    if !mesh.face_kinds.is_empty() {
        mesh.face_kinds
            .extend(std::iter::repeat_n(FaceKindTag::Unknown as u8, added));
    }
    // Patch triangles belong to no BRep face; tag them so `face_ids` stays
    // one-per-triangle (it silently drifted here before, which mis-mapped
    // every later triangle to the wrong face).
    if !mesh.face_ids.is_empty() {
        mesh.face_ids
            .extend(std::iter::repeat_n(FACE_ID_UNKNOWN, added));
    }
    added
}

/// Largest distance (mm) any vertex of one hole rim may sit from the other
/// rim for the two to be zipped as one band. Carved strips are one to two
/// triangle rings wide; unrelated holes sit whole features apart.
const ZIP_MAX_RIM_GAP: f64 = 2.5;

/// Zip two hole rims into a band. Both loops arrive in patch direction
/// (each consecutive pair is a directed edge the surface is missing), so
/// every band triangle that consumes a rim edge uses it in that direction,
/// and the alternating advance emits the shared diagonals once in each
/// direction — the band is manifold by construction.
fn zip_loop_pair(a: &[u32], b: &[u32], pos: &dyn Fn(u32) -> [f64; 3], out: &mut Vec<u32>) {
    let (na, nb) = (a.len(), b.len());
    let d2 = |p: [f64; 3], q: [f64; 3]| {
        (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)
    };
    // Start B at its vertex nearest A's start.
    let p0 = pos(a[0]);
    let j0 = (0..nb)
        .min_by(|&x, &y| d2(pos(b[x]), p0).total_cmp(&d2(pos(b[y]), p0)))
        .unwrap_or(0);
    let (mut i, mut j) = (0usize, 0usize);
    while i < na || j < nb {
        let av = a[i % na];
        let bv = b[(j0 + j) % nb];
        let advance_a = if i >= na {
            false
        } else if j >= nb {
            true
        } else {
            let an = pos(a[(i + 1) % na]);
            let bn = pos(b[(j0 + j + 1) % nb]);
            d2(an, pos(bv)) <= d2(bn, pos(av))
        };
        if advance_a {
            let an = a[(i + 1) % na];
            out.extend_from_slice(&[av, an, bv]);
            i += 1;
        } else {
            let bn = b[(j0 + j + 1) % nb];
            out.extend_from_slice(&[bv, bn, av]);
            j += 1;
        }
    }
}

/// Remove redundant surface patches — connected triangle clusters whose
/// removal leaves every edge they border still shared by at least two
/// triangles.
///
/// The split/classify pass can keep two coincident covers of the same
/// region (each operand's fragment of a seam lune survives its own
/// classification), or a zero-thickness fin standing on an edge the real
/// surface already closes. Both show up as edges used by more than two
/// triangles, and both are exactly the defects slicers report as
/// non-manifold and "repair" by fusing cavities shut.
///
/// Patches are triangle clusters connected across cleanly-paired edges
/// (position-quantized use count of exactly two), so a redundant cover is
/// its own patch — its rim is all overused edges. Peeling ascending by
/// area removes the sliver of a doubled pair first; its partner then no
/// longer qualifies (its rim would drop below two uses), so exactly one
/// cover survives. The edge ledger is updated after every removal, which
/// makes the pass order-safe, and a patch is never removed unless every
/// rim edge stays closed — so the mesh cannot gain open edges here.
pub fn prune_redundant_patches(mesh: &mut TriangleMesh) {
    let ntri = mesh.indices.len() / 3;
    if ntri == 0 {
        return;
    }
    let q = |x: f32| (x as f64 * 1e5).round() as i64;
    let vkey = |i: u32| {
        let k = i as usize * 3;
        (
            q(mesh.vertices[k]),
            q(mesh.vertices[k + 1]),
            q(mesh.vertices[k + 2]),
        )
    };
    type EdgeKey = ((i64, i64, i64), (i64, i64, i64));
    // Each entry is (canonical edge, direction sign) so the ledger can
    // track the directed net alongside the use count — a same-winding
    // double cover shows up only in the net.
    let tri_edges = |t: usize, indices: &[u32]| -> [Option<(EdgeKey, i64)>; 3] {
        let tri = &indices[t * 3..t * 3 + 3];
        let mut out = [None; 3];
        for k in 0..3 {
            let (a, b) = (vkey(tri[k]), vkey(tri[(k + 1) % 3]));
            if a != b {
                out[k] = Some(if a < b { ((a, b), 1) } else { ((b, a), -1) });
            }
        }
        out
    };
    let mut uses: std::collections::HashMap<EdgeKey, (usize, i64)> =
        std::collections::HashMap::new();
    for t in 0..ntri {
        for (e, s) in tri_edges(t, &mesh.indices).into_iter().flatten() {
            let entry = uses.entry(e).or_default();
            entry.0 += 1;
            entry.1 += s;
        }
    }
    if !uses.values().any(|&(n, net)| n > 2 || net != 0) {
        return;
    }

    // Group triangles into patches across cleanly-paired edges.
    let mut edge_tris: std::collections::HashMap<EdgeKey, Vec<usize>> =
        std::collections::HashMap::new();
    for t in 0..ntri {
        for (e, _) in tri_edges(t, &mesh.indices).into_iter().flatten() {
            edge_tris.entry(e).or_default().push(t);
        }
    }
    let mut patch = vec![usize::MAX; ntri];
    let mut n_patches = 0usize;
    for seed in 0..ntri {
        if patch[seed] != usize::MAX {
            continue;
        }
        let id = n_patches;
        n_patches += 1;
        let mut stack = vec![seed];
        patch[seed] = id;
        while let Some(t) = stack.pop() {
            for (e, _) in tri_edges(t, &mesh.indices).into_iter().flatten() {
                if uses.get(&e).copied() != Some((2, 0)) {
                    continue;
                }
                for &n in &edge_tris[&e] {
                    if patch[n] == usize::MAX {
                        patch[n] = id;
                        stack.push(n);
                    }
                }
            }
        }
    }
    if n_patches < 2 {
        return;
    }

    let area_of = |t: usize| -> f64 {
        let p = |k: usize| {
            let i = mesh.indices[t * 3 + k] as usize * 3;
            [
                mesh.vertices[i] as f64,
                mesh.vertices[i + 1] as f64,
                mesh.vertices[i + 2] as f64,
            ]
        };
        let (a, b, c) = (p(0), p(1), p(2));
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
    };
    let mut patch_tris: Vec<Vec<usize>> = vec![Vec::new(); n_patches];
    let mut patch_area = vec![0.0_f64; n_patches];
    for t in 0..ntri {
        patch_tris[patch[t]].push(t);
        patch_area[patch[t]] += area_of(t);
    }
    let mut order: Vec<usize> = (0..n_patches).collect();
    order.sort_by(|&a, &b| patch_area[a].total_cmp(&patch_area[b]));
    // The largest patch is the surface proper; never a candidate. And a
    // redundant cover, fin or membrane is a sliver against the whole
    // surface — a patch carrying a real share of the area is a body in
    // its own right (two solids united along a knife edge form two
    // patches, both legitimate), so cap candidates at a twentieth of the
    // total area.
    order.pop();
    let total_area: f64 = patch_area.iter().sum();
    order.retain(|&pid| patch_area[pid] <= 0.05 * total_area);

    let mut removed = vec![false; n_patches];
    for pid in order {
        // Per-edge usage inside this patch.
        let mut mine: std::collections::HashMap<EdgeKey, (usize, i64)> =
            std::collections::HashMap::new();
        for &t in &patch_tris[pid] {
            for (e, s) in tri_edges(t, &mesh.indices).into_iter().flatten() {
                let entry = mine.entry(e).or_default();
                entry.0 += 1;
                entry.1 += s;
            }
        }
        // Redundant iff every edge the patch touches stays at ≥2 uses (or
        // vanishes) without it, and at least one of them is defective now
        // — overused, or direction-imbalanced (a same-winding double
        // cover). A patch whose rim is already clean is real surface.
        let mut any_defective = false;
        let removable = mine.iter().all(|(e, &(m, _))| {
            let (total, net) = uses.get(e).copied().unwrap_or((0, 0));
            if total > 2 || net != 0 {
                any_defective = true;
            }
            // An edge may vanish with the patch only when the patch held
            // BOTH of its sides (m == total >= 2). Allowing a lone open
            // rim edge (total == m == 1) to vanish lets every
            // crack-bounded face qualify, and the peel then cascades
            // through an entire mid-pipeline tessellation.
            (total == m && m >= 2) || total - m >= 2
        });
        if !removable || !any_defective {
            continue;
        }
        removed[pid] = true;
        for (e, (m, s)) in mine {
            if let Some(n) = uses.get_mut(&e) {
                n.0 -= m;
                n.1 -= s;
            }
        }
    }
    if !removed.iter().any(|&r| r) {
        return;
    }
    let mut indices = Vec::with_capacity(mesh.indices.len());
    let mut kinds = Vec::new();
    let mut ids = Vec::new();
    let ids_tagged = mesh.face_ids.len() * 3 == mesh.indices.len();
    let tagged = mesh.face_kinds.len() == ntri;
    for t in 0..ntri {
        if !removed[patch[t]] {
            indices.extend_from_slice(&mesh.indices[t * 3..t * 3 + 3]);
            if tagged {
                kinds.push(mesh.face_kinds[t]);
            }
            if ids_tagged {
                ids.push(mesh.face_ids[t]);
            }
        }
    }
    mesh.indices = indices;
    if ids_tagged {
        mesh.face_ids = ids;
    }
    if tagged {
        mesh.face_kinds = kinds;
    }
}

/// Carve-and-refill: the closer of last resort for defects the gentler
/// passes cannot reach — overused fins, slit rails meeting at branch
/// vertices, mismatched trims around a rim corner.
///
/// Every triangle touching a defective edge (and, on retry, its
/// vertex-neighborhood rings) is deleted; the deletion turns each defect
/// cluster into an ordinary hole whose boundary *does* chain into closed
/// loops, and those are refilled with the minimum-area triangulation. The
/// patch is local — triangles away from defects are untouched — and the
/// result is kept only when the defective-edge count strictly drops (kept
/// outright when it reaches zero).
fn refill_defective_neighborhoods(mesh: &mut TriangleMesh) {
    let before = defective_edge_count(mesh);
    if before == 0 {
        return;
    }
    let snapshot = mesh.clone();
    let mut best: Option<(usize, TriangleMesh)> = None;
    for rings in 0..3 {
        let mut m = snapshot.clone();
        // Direction-aware: a same-winding double cover pairs cleanly in
        // undirected counts but must be carved out all the same.
        let mut counts: std::collections::HashMap<(u32, u32), (u32, i32)> =
            std::collections::HashMap::new();
        for t in m.indices.chunks(3) {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if a == b {
                    continue;
                }
                let e = counts.entry((a.min(b), a.max(b))).or_default();
                e.0 += 1;
                e.1 += if a < b { 1 } else { -1 };
            }
        }
        let defective: std::collections::HashSet<(u32, u32)> = counts
            .iter()
            .filter(|&(_, &(n, net))| n != 2 || net != 0)
            .map(|(&e, _)| e)
            .collect();
        let ntri = m.indices.len() / 3;
        let mut del = vec![false; ntri];
        let mut doomed_verts: std::collections::HashSet<u32> = std::collections::HashSet::new();
        for (t, tri) in m.indices.chunks(3).enumerate() {
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                if defective.contains(&(a.min(b), a.max(b))) {
                    del[t] = true;
                    doomed_verts.extend([tri[0], tri[1], tri[2]]);
                    break;
                }
            }
        }
        for _ in 0..rings {
            let mut next: std::collections::HashSet<u32> = doomed_verts.clone();
            for (t, tri) in m.indices.chunks(3).enumerate() {
                if !del[t] && tri.iter().any(|v| doomed_verts.contains(v)) {
                    del[t] = true;
                    next.extend([tri[0], tri[1], tri[2]]);
                }
            }
            doomed_verts = next;
        }
        let mut indices = Vec::with_capacity(m.indices.len());
        let mut kinds = Vec::with_capacity(m.face_kinds.len());
        let mut ids = Vec::new();
        let ids_tagged = m.face_ids.len() * 3 == m.indices.len();
        let tagged = !m.face_kinds.is_empty();
        for (t, tri) in m.indices.chunks(3).enumerate() {
            if !del[t] {
                indices.extend_from_slice(tri);
                if tagged {
                    kinds.push(m.face_kinds[t]);
                }
                if ids_tagged {
                    ids.push(m.face_ids[t]);
                }
            }
        }
        m.indices = indices;
        if ids_tagged {
            m.face_ids = ids;
        }
        m.face_kinds = kinds;
        fill_closed_boundary_loops(&mut m, 256, Some(2.0), true);
        let after = defective_edge_count(&m);
        if after == 0 {
            *mesh = m;
            return;
        }
        if best.as_ref().is_none_or(|(b, _)| after < *b) {
            best = Some((after, m));
        }
    }
    if let Some((after, m)) = best {
        if after < before {
            *mesh = m;
        }
    }
}

/// Collapse mesh vertices that share a position to 3 decimal places.
/// Indices are rewritten; positions kept from the first occurrence.
/// Normals of the winning vertex are kept as-is — downstream smoothing is
/// unchanged. Triangles whose three corners collapse to fewer than three
/// distinct vertices are dropped (degenerate after weld).
fn weld_coincident_vertices(mesh: &mut TriangleMesh) {
    weld_face_seams(mesh, &[], false);
}

// A circular array may outgrow the structured grid. The general
// trimmed mesher still copies the boundary vertices from the same
// loops as the walls. Coarse welding can fuse two different rims.
fn shared_trim_seams(topo: &Topology, interiors: &[std::ops::Range<usize>]) -> bool {
    // Paired sketch rails share exact stations even across a sub-cell arc.
    if topo.split_arc_opening {
        return true;
    }
    edge_samples::bore_grid(topo) || topo.trimmed_patch.is_some_and(|id| {
        !interiors.is_empty()
            || (topo.trim_stations.is_empty() && topo.faces[id].inner_loops.len() >= 4)
    })
}

// Ranges are in merge order. A patch interior cannot participate in
// a face seam, even if its inset falls inside a corner's weld cell.
fn weld_face_seams(mesh: &mut TriangleMesh, interiors: &[std::ops::Range<usize>], shared: bool) {
    let n = mesh.num_vertices();
    if n == 0 {
        return;
    }
    // The shared graph grid evaluates both twins at identical stations.
    // Keep the outer side and the moving rim distinct even in one cell.
    // Otherwise retain the 0.001 mm spatial hash to absorb float
    // drift between cylindrical surfaces and sampled arcs.
    let scale = if shared { 1e8 } else { 1000. };
    let key = |i: usize| -> [i64; 3] {
        [
            (mesh.vertices[3 * i] as f64 * scale).round() as i64,
            (mesh.vertices[3 * i + 1] as f64 * scale).round() as i64,
            (mesh.vertices[3 * i + 2] as f64 * scale).round() as i64,
        ]
    };
    // The welded output copies one normal per surviving vertex, so the input
    // must carry either no normals or exactly one per vertex. A partial buffer
    // (e.g. an empty-normal face merged into a normal-bearing one) would
    // otherwise produce `normals.len() < 3 * vertices` — a silent mismatch and
    // an out-of-bounds hazard for parallel-buffer consumers, and only in
    // release builds where merge's check is gone. Recompute from geometry so
    // weld only ever sees an empty-or-complete buffer.
    if !mesh.normals.is_empty() && mesh.normals.len() != mesh.vertices.len() {
        mesh.normals = computed_vertex_normals(&mesh.vertices, &mesh.indices);
    }
    let copy_normals = !mesh.normals.is_empty();

    let mut remap: Vec<u32> = vec![u32::MAX; n];
    let mut dedup: std::collections::HashMap<[i64; 3], u32> = std::collections::HashMap::new();
    let mut new_vertices: Vec<f32> = Vec::with_capacity(mesh.vertices.len());
    let mut new_normals: Vec<f32> = Vec::with_capacity(mesh.normals.len());
    let mut ranges = interiors.iter().peekable();
    for (i, remap_i) in remap.iter_mut().enumerate() {
        while ranges.peek().is_some_and(|r| i >= r.end) {
            ranges.next();
        }
        let mut append = || {
            let new_i = (new_vertices.len() / 3) as u32;
            new_vertices.extend_from_slice(&mesh.vertices[3 * i..3 * i + 3]);
            // `copy_normals` guarantees `normals.len() == vertices.len()`, so
            // `3 * i + 3 <= normals.len()` for every `i < n` — no underrun.
            if copy_normals {
                new_normals.extend_from_slice(&mesh.normals[3 * i..3 * i + 3]);
            }
            new_i
        };
        *remap_i = if ranges.peek().is_some_and(|r| r.contains(&i)) {
            append()
        } else {
            *dedup.entry(key(i)).or_insert_with(append)
        };
    }
    let mut new_indices: Vec<u32> = Vec::with_capacity(mesh.indices.len());
    let had_face_kinds = mesh.face_kinds.len() == mesh.indices.len() / 3;
    let mut new_face_kinds: Vec<u8> = if had_face_kinds {
        Vec::with_capacity(mesh.face_kinds.len())
    } else {
        Vec::new()
    };
    let had_face_ids = mesh.face_ids.len() == mesh.indices.len() / 3;
    let mut new_face_ids: Vec<u32> = if had_face_ids {
        Vec::with_capacity(mesh.face_ids.len())
    } else {
        Vec::new()
    };
    let tri_count = mesh.indices.len() / 3;
    for t in 0..tri_count {
        let a = remap[mesh.indices[3 * t] as usize];
        let b = remap[mesh.indices[3 * t + 1] as usize];
        let c = remap[mesh.indices[3 * t + 2] as usize];
        if a == b || b == c || c == a {
            continue; // degenerate after weld — drop
        }
        new_indices.extend_from_slice(&[a, b, c]);
        if had_face_kinds {
            new_face_kinds.push(mesh.face_kinds[t]);
        }
        if had_face_ids {
            new_face_ids.push(mesh.face_ids[t]);
        }
    }
    mesh.vertices = new_vertices;
    mesh.normals = new_normals;
    mesh.indices = new_indices;
    if had_face_kinds {
        mesh.face_kinds = new_face_kinds;
    }
    if had_face_ids {
        mesh.face_ids = new_face_ids;
    }

    // Invariant restated for release builds: the welded mesh carries either no
    // normals or exactly one per vertex. The recompute above makes this hold;
    // this assert documents it and trips loudly if a future edit regresses it.
    assert!(
        mesh.normals.is_empty() || mesh.normals.len() == mesh.vertices.len(),
        "weld produced {} normals for {} vertices",
        mesh.normals.len(),
        mesh.vertices.len()
    );
}

/// Close any boundary loop with at most `max_verts` vertices that
/// touches a position from `sphere_keys` (a set of quantized positions
/// of verts that came from Sphere faces) by fanning triangles from its
/// centroid.
///
/// Gating on sphere-origin positions makes this selective to convex
/// fillet vertex-blend armpit gaps (which are always adjacent to a
/// sphere patch). Plate-with-hole / counterbore cutouts don't produce
/// sphere faces, so their boundary loops are never touched even if
/// they happen to have ≤ max_verts corners.
fn fill_tiny_boundary_loops(
    mesh: &mut TriangleMesh,
    max_verts: usize,
    sphere_keys: &std::collections::HashSet<[i64; 3]>,
) {
    if sphere_keys.is_empty() {
        return;
    }

    // Undirected boundary loops are reliable. For each loop, check the
    // existing adjacent triangle's vertex normals — use their average
    // as the outward reference and flip the fan winding if needed.
    use std::collections::{HashMap, HashSet};
    let loops = mesh.boundary_loops();
    if loops.is_empty() {
        return;
    }

    // Solid centroid — average of all mesh vertex positions. Used as a
    // robust outward reference: (loop_centroid - solid_centroid) is the
    // outward direction at the loop.
    let vert_count = mesh.num_vertices();
    let mut scx = 0.0_f32;
    let mut scy = 0.0_f32;
    let mut scz = 0.0_f32;
    for vi in 0..vert_count {
        scx += mesh.vertices[3 * vi];
        scy += mesh.vertices[3 * vi + 1];
        scz += mesh.vertices[3 * vi + 2];
    }
    if vert_count > 0 {
        scx /= vert_count as f32;
        scy /= vert_count as f32;
        scz /= vert_count as f32;
    }

    // Map each directed boundary edge (a, b) to the third corner of
    // its adjacent triangle (there's exactly one). We use this third
    // corner's outward-normal side as the "outside" reference.
    let tri_count = mesh.indices.len() / 3;
    let mut dir_counts: HashMap<(u32, u32), u32> = HashMap::new();
    let mut tri_third: HashMap<(u32, u32), u32> = HashMap::new();
    for t in 0..tri_count {
        let a = mesh.indices[3 * t];
        let b = mesh.indices[3 * t + 1];
        let c = mesh.indices[3 * t + 2];
        for &(x, y, z) in &[(a, b, c), (b, c, a), (c, a, b)] {
            *dir_counts.entry((x, y)).or_insert(0) += 1;
            tri_third.entry((x, y)).or_insert(z);
        }
    }
    let is_boundary = |a: u32, b: u32| -> bool {
        let fwd = dir_counts.get(&(a, b)).copied().unwrap_or(0);
        let bwd = dir_counts.get(&(b, a)).copied().unwrap_or(0);
        fwd + bwd == 1
    };
    let _ = is_boundary;
    let _ = HashSet::<u32>::new();

    for loop_verts in &loops {
        let n = loop_verts.len();
        // Skip 3-vert loops: those are the sphere vertex-blend patch
        // triangles themselves — already a single face of the shell,
        // just topologically isolated (all 3 edges unshared). They
        // render fine as-is. Fan-filling them creates a coplanar
        // double cover that causes z-fighting.
        if !(4..=max_verts).contains(&n) {
            continue;
        }
        let positions: Vec<[f32; 3]> = loop_verts
            .iter()
            .map(|&v| {
                [
                    mesh.vertices[3 * v as usize],
                    mesh.vertices[3 * v as usize + 1],
                    mesh.vertices[3 * v as usize + 2],
                ]
            })
            .collect();
        let touches_sphere = positions.iter().any(|p| {
            let q = [
                (p[0] as f64 * 1000.0).round() as i64,
                (p[1] as f64 * 1000.0).round() as i64,
                (p[2] as f64 * 1000.0).round() as i64,
            ];
            sphere_keys.contains(&q)
        });
        if !touches_sphere {
            continue;
        }

        let mut cx = 0.0_f32;
        let mut cy = 0.0_f32;
        let mut cz = 0.0_f32;
        for p in &positions {
            cx += p[0];
            cy += p[1];
            cz += p[2];
        }
        cx /= n as f32;
        cy /= n as f32;
        cz /= n as f32;

        let mut max_r2 = 0.0_f32;
        for p in &positions {
            let dx = p[0] - cx;
            let dy = p[1] - cy;
            let dz = p[2] - cz;
            let r2 = dx * dx + dy * dy + dz * dz;
            if r2 > max_r2 {
                max_r2 = r2;
            }
        }
        let mut total_edge = 0.0_f32;
        for i in 0..n {
            let a = positions[i];
            let b = positions[(i + 1) % n];
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let dz = b[2] - a[2];
            total_edge += (dx * dx + dy * dy + dz * dz).sqrt();
        }
        let avg_edge = total_edge / n as f32;
        if max_r2.sqrt() > avg_edge * 6.0 {
            continue;
        }

        let mut nx = 0.0_f32;
        let mut ny = 0.0_f32;
        let mut nz = 0.0_f32;
        for i in 0..n {
            let a = positions[i];
            let b = positions[(i + 1) % n];
            let ex = a[0] - cx;
            let ey = a[1] - cy;
            let ez = a[2] - cz;
            let fx = b[0] - cx;
            let fy = b[1] - cy;
            let fz = b[2] - cz;
            nx += ey * fz - ez * fy;
            ny += ez * fx - ex * fz;
            nz += ex * fy - ey * fx;
        }
        let nlen = (nx * nx + ny * ny + nz * nz).sqrt();
        if nlen < 1e-6 {
            continue;
        }

        // Each edge of the loop may come from a different adjacent
        // face with its own outward-CCW direction, so we make the
        // winding choice per-edge rather than once for the whole fan.
        // Record whether `(a, b)` or `(b, a)` is the existing boundary
        // direction for each edge so we can emit the fan triangle with
        // the opposite direction — that way the fan's CCW normal
        // aligns with the adjacent existing triangle's outward CCW.
        let mut edge_dirs: Vec<bool> = Vec::with_capacity(n); // true if (a,b) matches existing
        for i in 0..n {
            let a = loop_verts[i];
            let b = loop_verts[(i + 1) % n];
            let fwd = dir_counts.get(&(a, b)).copied().unwrap_or(0);
            let bwd = dir_counts.get(&(b, a)).copied().unwrap_or(0);
            edge_dirs.push(fwd >= bwd);
        }

        // Robust outward reference: direction from the solid centroid
        // to the loop centroid. Works for any convex-ish solid and
        // doesn't depend on local face tessellation winding, which
        // can be counter-intuitive near fillet blends.
        let mut outward = [cx - scx, cy - scy, cz - scz];
        let olen0 =
            (outward[0] * outward[0] + outward[1] * outward[1] + outward[2] * outward[2]).sqrt();
        if olen0 > 1e-6 {
            outward[0] /= olen0;
            outward[1] /= olen0;
            outward[2] /= olen0;
        }

        // Average the adjacent boundary triangles' VERTEX normals at
        // a, b so cx shades consistently with its neighbours.
        let mut cx_vnormal = [0.0_f32; 3];
        let mut adj_count = 0usize;
        for i in 0..n {
            let a = loop_verts[i];
            let b = loop_verts[(i + 1) % n];
            let (ea, eb, ec) = if let Some(&c) = tri_third.get(&(a, b)) {
                (a, b, c)
            } else if let Some(&c) = tri_third.get(&(b, a)) {
                (b, a, c)
            } else {
                continue;
            };
            let pa = [
                mesh.vertices[3 * ea as usize],
                mesh.vertices[3 * ea as usize + 1],
                mesh.vertices[3 * ea as usize + 2],
            ];
            let pb = [
                mesh.vertices[3 * eb as usize],
                mesh.vertices[3 * eb as usize + 1],
                mesh.vertices[3 * eb as usize + 2],
            ];
            let pc = [
                mesh.vertices[3 * ec as usize],
                mesh.vertices[3 * ec as usize + 1],
                mesh.vertices[3 * ec as usize + 2],
            ];
            let _ = (pa, pb, pc);

            if mesh.normals.len() >= 3 * ea as usize + 3 {
                cx_vnormal[0] += mesh.normals[3 * ea as usize];
                cx_vnormal[1] += mesh.normals[3 * ea as usize + 1];
                cx_vnormal[2] += mesh.normals[3 * ea as usize + 2];
                cx_vnormal[0] += mesh.normals[3 * eb as usize];
                cx_vnormal[1] += mesh.normals[3 * eb as usize + 1];
                cx_vnormal[2] += mesh.normals[3 * eb as usize + 2];
            }
            adj_count += 1;
        }
        let vnlen = (cx_vnormal[0] * cx_vnormal[0]
            + cx_vnormal[1] * cx_vnormal[1]
            + cx_vnormal[2] * cx_vnormal[2])
            .sqrt();
        if vnlen > 1e-6 {
            cx_vnormal[0] /= vnlen;
            cx_vnormal[1] /= vnlen;
            cx_vnormal[2] /= vnlen;
        } else {
            cx_vnormal = outward;
        }
        let _ = adj_count;

        // Offset the centroid outward by a tiny amount so fan
        // triangles avoid exact degeneracies (e.g. when the loop
        // centroid sits on the V_axial column of an armpit hex).
        // Kept small to avoid visible "fins" protruding from the
        // filleted surface — big offsets made the fan look like
        // spikes sticking out of each junction.
        let offset_scale = avg_edge * 0.05;
        let cx_idx = (mesh.vertices.len() / 3) as u32;
        mesh.vertices.extend_from_slice(&[
            cx + outward[0] * offset_scale,
            cy + outward[1] * offset_scale,
            cz + outward[2] * offset_scale,
        ]);
        mesh.normals.extend_from_slice(&cx_vnormal);

        // Emit each fan triangle with winding chosen so its CCW face
        // normal points roughly outward (away from the solid
        // centroid). For each edge we compute both candidate CCW
        // normals — (cx, a, b) and (cx, b, a) — and pick whichever
        // has a larger dot product with the LOCAL outward direction
        // (fan-triangle-centroid − solid-centroid). This is stable
        // even for non-planar loops where edges come from different
        // adjacent faces with different local outward senses.
        let cx_pos = [
            mesh.vertices[3 * cx_idx as usize],
            mesh.vertices[3 * cx_idx as usize + 1],
            mesh.vertices[3 * cx_idx as usize + 2],
        ];
        for i in 0..n {
            let a = loop_verts[i];
            let b = loop_verts[(i + 1) % n];
            let pa = [
                mesh.vertices[3 * a as usize],
                mesh.vertices[3 * a as usize + 1],
                mesh.vertices[3 * a as usize + 2],
            ];
            let pb = [
                mesh.vertices[3 * b as usize],
                mesh.vertices[3 * b as usize + 1],
                mesh.vertices[3 * b as usize + 2],
            ];
            // Triangle centroid (cx + a + b) / 3.
            let tri_cx = (cx_pos[0] + pa[0] + pb[0]) / 3.0;
            let tri_cy = (cx_pos[1] + pa[1] + pb[1]) / 3.0;
            let tri_cz = (cx_pos[2] + pa[2] + pb[2]) / 3.0;
            let local_outward = [tri_cx - scx, tri_cy - scy, tri_cz - scz];

            // Fan CCW normal for (cx, a, b): (pa - cx) × (pb - cx).
            let e1 = [pa[0] - cx_pos[0], pa[1] - cx_pos[1], pa[2] - cx_pos[2]];
            let e2 = [pb[0] - cx_pos[0], pb[1] - cx_pos[1], pb[2] - cx_pos[2]];
            let fan_n = [
                e1[1] * e2[2] - e1[2] * e2[1],
                e1[2] * e2[0] - e1[0] * e2[2],
                e1[0] * e2[1] - e1[1] * e2[0],
            ];
            let dot = fan_n[0] * local_outward[0]
                + fan_n[1] * local_outward[1]
                + fan_n[2] * local_outward[2];
            if dot >= 0.0 {
                mesh.indices.extend_from_slice(&[cx_idx, a, b]);
            } else {
                mesh.indices.extend_from_slice(&[cx_idx, b, a]);
            }
            if !mesh.face_kinds.is_empty() {
                mesh.face_kinds.push(FaceKindTag::FanFill as u8);
            }
            // Fill triangles belong to no face: they bridge between them.
            if !mesh.face_ids.is_empty() {
                mesh.face_ids.push(FACE_ID_UNKNOWN);
            }
        }
    }
}

/// An angular sample uses the first point and an interior witness on
/// the same rim. The signed witness angle is unambiguous even when the
/// two meridians nearly coincide, or the cone's axis is reversed.
#[derive(Clone, Copy)]
struct RimSample {
    start: solidgrad_topo::VertexId,
    witness: solidgrad_topo::VertexId,
    fraction: f64,
}

impl RimSample {
    fn point(self, topo: &Topology, geom: &GeometryStore) -> Option<Point3> {
        let turn = topo.partial_turn.as_ref()?;
        let &(carrier, station) = turn.stations.get(&self.witness)?;
        let surface = geom.surfaces[topo.faces[carrier].surface_index].as_ref();
        let (origin, axis) = frozen::face_frame(surface).axis_line()?;
        let p = topo.vertices[self.start].point;
        let center = origin + axis * (p - origin).dot(axis);
        let r = p - center;
        let q = topo.vertices[self.witness].point - center;
        let theta = axis.dot(r.cross(q)).atan2(r.dot(q)) * (self.fraction / station);
        Some(center + r * theta.cos() + axis.cross(r) * theta.sin())
    }
}

/// Tessellate each pair of shared angular rails in lockstep. A rail on
/// the axis reduces to one vertex, including at a pointed cone.
fn partial_strip(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    params: &TessellationParams,
    mut capture: Option<(&mut Vec<Point3>, &mut Vec<Option<RimSample>>)>,
    mut rulings: Option<&mut Vec<StripSample>>,
) -> Option<TriangleMesh> {
    let turn = topo.partial_turn.as_ref()?;
    let [a, b] = turn.strips.get(&id)?;
    // A single subdivision count for the entire profile keeps adjacent
    // strips watertight even when adaptive refinement depends on radius.
    let &(carrier, _) = turn.stations.values().next()?;
    let surface = geom.surfaces[topo.faces[carrier].surface_index].as_ref();
    let (origin, axis) = frozen::face_frame(surface).axis_line()?;
    let radius = turn.strips.values().flatten().map(|rail| {
        (topo.vertices[rail[0]].point - origin).cross(axis).norm()
    }).fold(0.0, f64::max);
    let count = params.circle_segments_for_radius(radius) as usize;
    let face = &topo.faces[id];
    let support = geom.surfaces[face.surface_index].as_ref();
    let mut mesh = TriangleMesh::new();
    let mut points = Vec::new();
    let mut add = |points: &mut Vec<Point3>, p: Point3, recipe: Option<RimSample>| {
        let uv = frozen::invert_uv(support, &p).unwrap_or(Point2::new(0., 0.));
        let normal = *support.normal(uv);
        let n = if face.orientation == Orientation::Reversed { -normal } else { normal };
        let index = points.len() as u32;
        points.push(p);
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals.extend([n.x as f32, n.y as f32, n.z as f32]);
        if let Some((_, recipes)) = capture.as_mut() {
            recipes.push(recipe);
        }
        index
    };
    let mut rail = |ids: &[solidgrad_topo::VertexId]| -> Option<Vec<u32>> {
        let steps = ids.len() - 1;
        let collapsed = ids[0] == ids[steps];
        let mut indices = Vec::with_capacity(count + 1);
        for j in 0..=count {
            let (p, recipe) = if (j * steps) % count == 0 {
                (topo.vertices[ids[j * steps / count]].point, None)
            } else {
                let rim = RimSample {
                    start: ids[0],
                    witness: ids[steps / 4],
                    fraction: j as f64 / count as f64,
                };
                (rim.point(topo, geom)?, Some(rim))
            };
            let index = add(&mut points, p, recipe);
            indices.push(index);
            if collapsed {
                indices.resize(count + 1, index);
                break;
            }
        }
        Some(indices)
    };
    let (left, right) = (rail(a)?, rail(b)?);
    if !face.inner_loops.is_empty() {
        // A boolean may preserve the entire sector outline but pierce
        // its planar cap. Reuse the sampled wall rails, including their
        // material recipes. Only the inner loops use the boolean grid.
        let plane = support.as_any().downcast_ref::<solidgrad_geom::Plane>()?;
        let project = |ring: &[Point3]| -> Vec<(f64, f64)> {
            ring.iter().map(|p| {
                let uv = plane.project(p);
                (uv.x, uv.y)
            }).collect()
        };
        let mut order: Vec<_> = left.iter().chain(right.iter().rev()).copied().collect();
        order.dedup();
        let outer: Vec<_> = order.iter().map(|&i| points[i as usize]).collect();
        let holes: Vec<_> = face.inner_loops.iter()
            .map(|&l| loop_points(topo, geom, l, params))
            .collect();
        let uv: Vec<_> = holes.iter().map(|ring| project(ring)).collect();
        if holes.iter().any(|ring| ring.len() < 3) {
            return None;
        }
        let cap = earcut_polygon_with_holes(
            &project(&outer), &uv, &outer, &holes, face.orientation == Orientation::Reversed,
        )?;
        for p in holes.into_iter().flatten() {
            order.push(add(&mut points, p, None));
        }
        mesh.indices.extend(cap.indices.iter().map(|&i| order[i as usize]));
        if let Some((buf, _)) = capture {
            buf.extend(points);
        }
        return Some(mesh);
    }
    let height = if matches!(support.surface_type(), SurfaceKind::Cylinder | SurfaceKind::Cone) {
        params.height_segments.max(1) as usize
    } else {
        1
    };
    let mut previous = Vec::new();
    for j in 0..=count {
        let (start, end) = (left[j], right[j]);
        let mut column = Vec::with_capacity(height + 1);
        column.push(start);
        for k in 1..height {
            let index = if j == 0 || j == count {
                // Keep a single edge against each planar meridian. Collapse
                // this column to a fan rooted at the non-apex endpoint.
                if left[0] == left[count] { end } else { start }
            } else {
                let t = k as f64 / height as f64;
                let p = points[start as usize];
                let q = points[end as usize];
                let mid = add(&mut points, p + (q - p) * t, None);
                if let Some(samples) = rulings.as_mut() {
                    samples.push(StripSample::Generator(mid, start, end, t));
                }
                mid
            };
            column.push(index);
        }
        column.push(end);
        for (u, v) in previous.windows(2).zip(column.windows(2)) {
            let mut triangle = |a, b, c| {
                if a != b && b != c && a != c {
                    mesh.indices.extend([a, b, c]);
                }
            };
            triangle(u[0], v[0], v[1]);
            triangle(u[0], v[1], u[1]);
        }
        previous = column;
    }
    if let Some((buf, _)) = capture {
        align_winding_to_normals_precise(&mut mesh, &points);
        buf.extend(points);
    } else {
        align_winding_to_normals_precise(&mut mesh, &points);
    }
    Some(mesh)
}

/// Tessellate a single B-rep face.
fn tessellate_face(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
) -> TriangleMesh {
    if let Some(mesh) = partial_strip(topo, geom, face_id, params, None, None) {
        return mesh;
    }
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    let reversed = face.orientation == Orientation::Reversed;

    match surface.surface_type() {
        SurfaceKind::Plane => {
            tessellate_planar_face_with_geom(topo, geom, face_id, params, reversed)
        }
        SurfaceKind::Cylinder => tessellate_cylindrical_face(topo, geom, face_id, params, reversed),
        SurfaceKind::Sphere => tessellate_spherical_face(topo, geom, face_id, params, reversed),
        SurfaceKind::Cone => tessellate_conical_face(topo, geom, face_id, params, reversed),
        SurfaceKind::Bilinear => tessellate_bilinear_face(topo, geom, face_id, params, reversed),
        SurfaceKind::Torus => tessellate_toroidal_face(topo, geom, face_id, params, reversed),
        SurfaceKind::BSpline => tessellate_bspline_face(topo, geom, face_id, params, reversed),
    }
}

/// Tessellate a planar face. Producers (primitives + booleans) wind the
/// loop consistent with the surface's stored normal; `Orientation::Reversed`
/// flips the effective face normal without touching loop ordering — so the
/// volume integrator and renderer see the normal the topology intends.
fn tessellate_planar_face_with_geom(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    planar_face_grid(topo, geom, face_id, params, reversed, None)
}

// Frozen capture must never reconstruct planar samples by rounding the
// display mesh back to f64. Keep each emitted vertex in the same order
// as the f32 buffer, including fan rotations and hole winding changes.
fn planar_face_grid(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    let surface_normal = surface.normal(Point2::new(0.0, 0.0));

    // Boundary from the shared edge samples: a rim this cap shares with a
    // curved wall carries the wall's arc points, not just the chord.
    let outer_verts: Vec<_> = loop_points(topo, geom, face.outer_loop, params);

    if outer_verts.len() < 3 {
        return TriangleMesh::new();
    }

    // A sewn cavity floor may already wind outward in its cutter
    // frame. Cutting a second hole changes the triangulation path but
    // preserves the orientation of the outer ring. Both paths project
    // relative to that ring, so determine the flip before dispatch.
    let flip = reversed && newell_normal(&outer_verts).dot(*surface_normal.as_ref()) >= 0.;
    let mut mesh = if let Some(mesh) =
        opening::planar(topo, face_id, &outer_verts, flip, precise.as_deref_mut())
    {
        mesh
    } else if !face.inner_loops.is_empty() {
        tessellate_planar_face_with_holes(topo, geom, face_id, params, flip, precise)
    } else if topo
        .partial_turn
        .as_ref()
        .is_some_and(|s| s.strips.is_empty())
        && (outer_verts[1] - outer_verts[0]).norm() > 1e-12
        && newell_normal(&outer_verts).norm() > 1e-12
    {
        // A diagonal nearly tangent to a cut can invert under a small
        // parameter edit. Improve interior edges in the exact cap frame
        // before freezing. Keep all sampled boundary vertices unchanged.
        let n = newell_normal(&outer_verts).normalize();
        let u = (outer_verts[1] - outer_verts[0]).normalize();
        let v = n.cross(u);
        let uv: Vec<_> = outer_verts.iter().map(|p| {
            let d = *p - outer_verts[0];
            (d.dot(u), d.dot(v))
        }).collect();
        let candidate = earcut_polygon_with_holes(&uv, &[], &outer_verts, &[], false)
            .and_then(|mut m| {
                if m.num_vertices() != uv.len() || m.indices.len() != 3 * (uv.len() - 2) {
                    return None;
                }
                let mut tris: Vec<_> = m.indices.chunks_exact(3)
                    .map(|t| [t[0], t[1], t[2]]).collect();
                delaunay_flip(&mut tris, &uv, &std::collections::HashSet::new());
                if flip {
                    for triangle in &mut tris {
                        triangle.swap(1, 2);
                    }
                }
                m.indices = tris.into_iter().flatten().collect();
                planar_triangulation_is_sound(&outer_verts, &m, 0).then_some(m)
            });
        if let Some(m) = candidate {
            if let Some(out) = precise {
                out.extend_from_slice(&outer_verts);
            }
            m
        } else {
            tessellate_planar_face_core(&outer_verts, flip, precise, topo.rounded_box)
        }
    } else {
        // On a circular tube end, all rim chords are equal by design.
        // Selecting the longest one changes the fan under roundoff.
        // Anchor at the first material station only when the whole
        // boundary consists of section edges on intact wall panels.
        let tube_end = topo.loop_half_edges(face.outer_loop).all(|edge| {
            topo.bezier_side(edge).is_some_and(|(id, side, _)| {
                side % 2 == 0 && topo.faces[id].helical_panel
            })
        });
        // With certified cavity walls, a planar face without holes
        // is either a blind disk or an intact convex stock face. The
        // opposite rounded cap also needs a stable fan under tilt.
        let fixed = tube_end || topo.rounded_box || topo.transverse_drill.is_some()
            || !topo.plate_segments.is_empty();
        tessellate_planar_face_core(&outer_verts, flip, precise, fixed)
    };

    let face_normal = if reversed {
        -surface_normal
    } else {
        surface_normal
    };
    let (nx, ny, nz) = (
        face_normal.x as f32,
        face_normal.y as f32,
        face_normal.z as f32,
    );
    for _ in 0..mesh.num_vertices() {
        mesh.normals.extend_from_slice(&[nx, ny, nz]);
    }

    mesh
}

/// Flip any triangle whose winding disagrees with its own vertex normals.
///
/// The normals come straight from the surface and the face orientation; the
/// winding comes from loop order and per-path conventions (fan centre, ear
/// clipping, the apex-first cone fan), which a foreign STEP loop can defeat.
/// Downstream consumers (back-face culling, signed volume) read the winding,
/// so make it agree with the normals the tessellator already trusts.
fn align_winding_to_normals(mesh: &mut TriangleMesh) {
    if mesh.normals.len() != mesh.vertices.len() {
        return;
    }
    let p = |m: &TriangleMesh, i: u32| {
        let j = i as usize * 3;
        Vec3::new(
            m.vertices[j] as f64,
            m.vertices[j + 1] as f64,
            m.vertices[j + 2] as f64,
        )
    };
    let n = |m: &TriangleMesh, i: u32| {
        let j = i as usize * 3;
        Vec3::new(
            m.normals[j] as f64,
            m.normals[j + 1] as f64,
            m.normals[j + 2] as f64,
        )
    };
    for t in 0..mesh.indices.len() / 3 {
        let (a, b, c) = (
            mesh.indices[3 * t],
            mesh.indices[3 * t + 1],
            mesh.indices[3 * t + 2],
        );
        let winding = (p(mesh, b) - p(mesh, a)).cross(p(mesh, c) - p(mesh, a));
        let normal = n(mesh, a) + n(mesh, b) + n(mesh, c);
        if winding.dot(normal) < 0.0 {
            mesh.indices.swap(3 * t + 1, 3 * t + 2);
        }
    }
}

/// Same as [`align_winding_to_normals`], but evaluates triangle winding from
/// binary64 positions so distant coordinates do not collapse under `f32`
/// quantization.
fn align_winding_to_normals_precise(mesh: &mut TriangleMesh, points: &[Point3]) {
    if mesh.normals.len() != mesh.vertices.len() || points.len() * 3 != mesh.vertices.len() {
        align_winding_to_normals(mesh);
        return;
    }
    let n = |m: &TriangleMesh, i: u32| {
        let j = i as usize * 3;
        Vec3::new(
            m.normals[j] as f64,
            m.normals[j + 1] as f64,
            m.normals[j + 2] as f64,
        )
    };
    for t in 0..mesh.indices.len() / 3 {
        let (a, b, c) = (
            mesh.indices[3 * t],
            mesh.indices[3 * t + 1],
            mesh.indices[3 * t + 2],
        );
        let (pa, pb, pc) = (points[a as usize], points[b as usize], points[c as usize]);
        let winding = (pb - pa).cross(pc - pa);
        let normal = n(mesh, a) + n(mesh, b) + n(mesh, c);
        if winding.dot(normal) < 0.0 {
            mesh.indices.swap(3 * t + 1, 3 * t + 2);
        }
    }
}

/// Core tessellation logic for a planar polygon without holes.
fn tessellate_planar_face_core(
    outer_verts: &[Point3],
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
    fixed_anchor: bool,
) -> TriangleMesh {
    // Remove duplicate neighbours once so the fan, clipping and exact
    // position buffers have the same indexing even at repeated corners.
    let n = outer_verts.len();
    if n < 3 {
        return TriangleMesh::new();
    }
    if (0..n).any(|i| outer_verts[i] == outer_verts[(i + 1) % n]) {
        let distinct: Vec<_> = (0..n)
            .filter(|&i| outer_verts[i] != outer_verts[(i + 1) % n])
            .map(|i| outer_verts[i])
            .collect();
        return tessellate_planar_face_core(&distinct, reversed, precise, fixed_anchor);
    }
    let (mesh, offset) = tessellate_planar_face_fan_or_clip(outer_verts, reversed, fixed_anchor);
    let finish = |mesh: TriangleMesh, offset: usize| {
        if let Some(out) = precise {
            if mesh.num_vertices() == n {
                out.extend_from_slice(&outer_verts[offset..]);
                out.extend_from_slice(&outer_verts[..offset]);
            }
        }
        mesh
    };
    // A boundary with collinear vertices (a straight side that a neighbour
    // splits and this face does not — every merged coplanar face has them)
    // defeats both paths above: a fan from a vertex on that side, or the
    // last triangle of an ear clip, spans three collinear points. The
    // zero-area triangle is not harmless: its long edge doubles the two
    // short ones, which shows up as an over-used or folded edge once the
    // solid is welded. Earcut with the dropped boundary points re-inserted
    // triangulates the same ring with no such triangle; it is consulted
    // only when the first answer is defective.
    if planar_triangulation_is_sound(outer_verts, &mesh, offset) {
        return finish(mesh, offset);
    }
    let normal = newell_normal(outer_verts);
    let Some(e1) = outer_verts
        .windows(2)
        .map(|w| w[1] - w[0])
        .find(|e| e.norm() > 1e-12)
    else {
        return finish(mesh, offset);
    };
    if normal.norm() < 1e-12 {
        return finish(mesh, offset);
    }
    let u_axis = e1.normalize();
    let v_axis = normal.cross(e1).normalize();
    let origin = outer_verts[0];
    let uv: Vec<(f64, f64)> = outer_verts
        .iter()
        .map(|p| {
            let d = *p - origin;
            (d.dot(u_axis), d.dot(v_axis))
        })
        .collect();
    match earcut_polygon_with_holes(&uv, &[], outer_verts, &[], reversed) {
        Some(alt) if planar_triangulation_is_sound(outer_verts, &alt, 0) => finish(alt, 0),
        _ => finish(mesh, offset),
    }
}

/// Whether `mesh` triangulates the ring `verts` with no zero-area triangle
/// and no lost or doubled area.
fn planar_triangulation_is_sound(verts: &[Point3], mesh: &TriangleMesh, offset: usize) -> bool {
    let polygon_area = 0.5 * newell_normal(verts).norm();
    // A triangulation of a simple ring that adds no vertices has exactly
    // n − 2 triangles; fewer means boundary vertices were dropped (an ear
    // clip that stalled on a collinear run), and the neighbours across
    // that side then have nothing to weld to.
    if polygon_area <= 0.0 || mesh.indices.len() / 3 != verts.len().saturating_sub(2) {
        return false;
    }
    let p = |i: u32| verts[(offset + i as usize) % verts.len()];
    let scale = polygon_area.sqrt();
    let mut total = 0.0;
    for t in mesh.indices.chunks(3) {
        let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
        let area = 0.5 * (b - a).cross(c - a).norm();
        // Height over the longest side: a sliver thinner than 1e-7 of the
        // face's size is three collinear points.
        let longest = (b - a).norm().max((c - b).norm()).max((a - c).norm());
        if longest <= 0.0 || 2.0 * area / longest < 1e-7 * scale {
            return false;
        }
        total += area;
    }
    (total - polygon_area).abs() <= polygon_area * 1e-5
}

/// Fan triangulation where one vertex sees the whole ring, ear clipping
/// otherwise.
fn tessellate_planar_face_fan_or_clip(
    outer_verts: &[Point3],
    reversed: bool,
    fixed_anchor: bool,
) -> (TriangleMesh, usize) {
    // Find the best fan center vertex index.
    // For faces with curved boundaries (like quarter disks), we need to pick a vertex
    // that's at the junction of straight edges, not on the curved portion.
    // Heuristic: find a vertex where consecutive edges form a significant angle (corner vertex).
    // Returns None if the polygon is too concave for fan triangulation.
    // Rounded box caps and the two intact caps of a transversely
    // drilled cylinder are convex. Tie-breaking by arc chord length
    // would change their triangulation during rigid motion.
    let anchor = if fixed_anchor { Some(0) } else { find_best_fan_center(outer_verts) };
    match anchor {
        Some(fan_center) => {
            // Fan triangulation from the chosen vertex
            let mut mesh = TriangleMesh::new();
            let n = outer_verts.len();

            // Add all vertices (rotated so fan_center is at index 0)
            for i in 0..n {
                let v = &outer_verts[(fan_center + i) % n];
                mesh.vertices.push(v.x as f32);
                mesh.vertices.push(v.y as f32);
                mesh.vertices.push(v.z as f32);
            }

            // Fan triangulation from vertex 0 (which is now the best fan center)
            for i in 1..(n - 1) {
                if reversed {
                    mesh.indices.push(0);
                    mesh.indices.push((i + 1) as u32);
                    mesh.indices.push(i as u32);
                } else {
                    mesh.indices.push(0);
                    mesh.indices.push(i as u32);
                    mesh.indices.push((i + 1) as u32);
                }
            }

            // Validate the fan: on a concave polygon the heuristic can pick
            // a center whose fan folds outside the boundary and cancels
            // area (an annular-sector cap loses its inner-arc bulge, ~25%
            // of the face). Compare unsigned fan area to the polygon's
            // signed (shoelace) area and reroute through ear clipping on
            // mismatch.
            let mut signed = Vec3::zeros();
            for i in 1..n - 1 {
                let e1 = outer_verts[i] - outer_verts[0];
                let e2 = outer_verts[i + 1] - outer_verts[0];
                signed += e1.cross(e2);
            }
            let polygon_area = 0.5 * signed.norm();
            let mut fan_area = 0.0;
            for t in mesh.indices.chunks(3) {
                let p = |i: u32| outer_verts[(fan_center + i as usize) % n];
                fan_area += 0.5 * (p(t[1]) - p(t[0])).cross(p(t[2]) - p(t[0])).norm();
            }
            if (fan_area - polygon_area).abs() > polygon_area.max(1e-12) * 1e-6 {
                return (tessellate_concave_polygon(outer_verts, reversed), 0);
            }

            (mesh, fan_center)
        }
        None => {
            // Polygon is too concave for fan triangulation - use ear clipping
            (tessellate_concave_polygon(outer_verts, reversed), 0)
        }
    }
}

/// Tessellate a concave polygon using ear clipping algorithm.
/// This is the fallback when fan triangulation cannot produce valid triangles.
fn tessellate_concave_polygon(verts: &[Point3], reversed: bool) -> TriangleMesh {
    // Coincident consecutive vertices (a repeated corner, e.g. a micro edge
    // collapsed by vertex merging) give a zero-length first edge, which the
    // plane fit below reads as a fully degenerate polygon.
    let n = verts.len();
    if (0..n).any(|i| verts[i] == verts[(i + 1) % n]) {
        let deduped: Vec<Point3> = (0..n)
            .filter(|&i| verts[i] != verts[(i + 1) % n])
            .map(|i| verts[i])
            .collect();
        return tessellate_concave_polygon(&deduped, reversed);
    }
    if n < 3 {
        return TriangleMesh::new();
    }

    // Build 2D projection for ear clipping. The frame's normal must follow
    // the loop's winding, so take it from Newell's area-weighted sum, not
    // from the first corner: a cross product of the first two edges flips
    // sign whenever vertex 0 sits on a reflex stretch, and the triangles
    // then wind into the solid. A quarter of an annulus (a ring cap cut by
    // two section planes) starts on its inner arc half the time — three of
    // the six quarter-ring caps of a sectioned can came out inside-out.
    // `tessellate_planar_face_with_holes` already does this.
    let e1 = verts[1] - verts[0];
    let mut face_normal = newell_normal(verts);
    if face_normal.norm() < 1e-12 {
        face_normal = e1.cross(verts[2] - verts[0]);
        for v in &verts[3..] {
            if face_normal.norm() > 1e-12 {
                break;
            }
            face_normal = e1.cross(*v - verts[0]);
        }
    }

    if face_normal.norm() < 1e-12 {
        // Degenerate polygon - all points collinear
        return TriangleMesh::new();
    }

    let u_axis = e1.normalize();
    let v_axis = face_normal.cross(e1).normalize();
    let origin = verts[0];

    // Project 3D points to 2D
    let verts_2d: Vec<(f64, f64)> = verts
        .iter()
        .map(|p| {
            let d = *p - origin;
            (d.dot(u_axis), d.dot(v_axis))
        })
        .collect();

    // Large concave polygons (e.g. 1000+-vertex chip-layer island caps)
    // make the O(n³) ear-clip loop below impractical; earcut is near-linear.
    if n > EARCUT_VERTEX_THRESHOLD {
        if let Some(mesh) = earcut_polygon_with_holes(&verts_2d, &[], verts, &[], reversed) {
            return mesh;
        }
        // earcut failed — fall through to the ear-clip path below.
    }

    // Build mesh with all 3D vertices
    let mut mesh = TriangleMesh::new();
    for v in verts {
        mesh.vertices.push(v.x as f32);
        mesh.vertices.push(v.y as f32);
        mesh.vertices.push(v.z as f32);
    }

    // Run ear clipping on the 2D projection
    let indices: Vec<usize> = (0..n).collect();
    ear_clip_triangulate(&verts_2d, &indices, &mut mesh.indices, reversed);

    mesh
}

/// Find the best vertex to use as a fan triangulation center.
/// Returns Some(index) if a valid fan center is found, None if the polygon is too concave.
///
/// For simple convex polygons, any vertex works. But for polygons with curved
/// sections (like quarter disks), we should pick a "corner" vertex where two
/// straight edges meet, not a vertex on the curved portion.
///
/// CRITICAL: For concave polygons, we must verify that fan triangulation from
/// the chosen vertex produces correctly-wound triangles. If a vertex is in a
/// concave region, its fan triangles may flip.
fn find_best_fan_center(verts: &[Point3]) -> Option<usize> {
    let n = verts.len();
    if n <= 4 {
        return Some(0); // Simple polygons are fine with vertex 0
    }

    // Use the polygon plane, even for vertical or distant faces.
    let normal = newell_normal(verts);
    if normal.norm() < 1e-12 {
        return None;
    }
    let normal = normal.normalize();

    // Helper: check if a fan center produces valid triangles
    // A valid fan center is one where ALL fan triangles have the same winding as the polygon
    let is_valid_fan_center = |center_idx: usize| -> bool {
        let center = &verts[center_idx];
        for i in 1..(n - 1) {
            let v1_idx = (center_idx + i) % n;
            let v2_idx = (center_idx + i + 1) % n;
            let v1 = &verts[v1_idx];
            let v2 = &verts[v2_idx];
            if (*v1 - *center).cross(*v2 - *center).dot(normal) < -1e-10 {
                return false; // This fan center produces a flipped triangle
            }
        }
        true
    };

    // First, find candidates with good geometry (sharp angles, long edges).
    // Track each vertex's score uncertainty from world-coordinate quantization
    // so symmetric caps translated far from the origin keep their tie group.
    let world = verts.iter().fold(0.0_f64, |m, p| {
        m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
    });
    let dp = 4.0 * f64::EPSILON * world;
    let mut candidates: Vec<(usize, f64, f64)> = Vec::new();

    let mut corners = [0; 4];
    let mut corner_count = 0;
    let mut equiangular_octagon = n == 8;
    for i in 0..n {
        let prev = &verts[(i + n - 1) % n];
        let curr = &verts[i];
        let next = &verts[(i + 1) % n];

        // Vectors from current to neighbors
        let to_prev = *prev - *curr;
        let to_next = *next - *curr;

        let len_prev = to_prev.norm();
        let len_next = to_next.norm();

        if len_prev < 1e-10 || len_next < 1e-10 {
            continue;
        }

        // Compute angle using dot product
        let cos_angle = to_prev.dot(to_next) / (len_prev * len_next);
        equiangular_octagon = equiangular_octagon
            && (cos_angle + std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-10
            && to_next.cross(to_prev).dot(normal) > 0.;
        if corner_count <= 4 && cos_angle > -1. + 1e-13 {
            if corner_count < 4 {
                corners[corner_count] = i;
            }
            corner_count += 1;
        }
        let angle = to_prev.cross(to_next).norm().atan2(to_prev.dot(to_next));

        // Also consider edge lengths - prefer vertices adjacent to longer edges
        // (curved portions tend to have many short edges)
        let denom = len_prev + len_next + 0.001;
        let edge_factor = 1.0 / denom;

        // Score: lower is better. Prefer sharp angles with longer adjacent edges.
        // Sharp angle = small angle value, so we want to minimize (angle * edge_factor).
        let score = angle * edge_factor;
        let tie_rel = (2.0 * dp / (len_prev.min(len_next) * angle.max(1e-6))
            + 4.0 * dp / denom)
            .clamp(1e-10, 1e-4);

        candidates.push((i, score, tie_rel));
    }

    // Four parallel chamfers leave two equiangular octagons. Ranking
    // their corners by length swaps the fan when the stock crosses a
    // square or when roundoff breaks a tie. Use the first loop vertex.
    // The caller still checks coverage and rejects slivers.
    if equiangular_octagon && candidates.len() == n && is_valid_fan_center(0) {
        return Some(0);
    }

    // A quad with one subdivided straight edge has two equally good
    // anchors on the opposite edge. Tiny pose changes can swap their
    // scores and reorder the entire fan. Pick by loop order instead.
    // The winding and area checks still guard against invalid fans.
    if corner_count == 4 && candidates.len() == n {
        for i in 0..4 {
            let span = (corners[(i + 1) % 4] + n - corners[i]) % n;
            if span == n - 3 {
                let opposite = corners[(i + 2) % 4];
                if is_valid_fan_center(opposite) {
                    return Some(opposite);
                }
            }
        }
    }

    // Sort candidates by score (lower is better)
    candidates.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));

    // Symmetric line/arc caps have several equally good junctions.
    // Rotation or distant translation perturbs their measured angles by a few
    // ulps. Group ties against the best valid score using its quantization
    // uncertainty, never in the sort comparator (a pairwise tolerance would
    // not define a total order).
    if let Some(pos) = candidates.iter().position(|&(idx, _, _)| is_valid_fan_center(idx)) {
        let (idx, best, tie_rel) = candidates[pos];
        let tied = candidates[pos..]
            .iter()
            .take_while(|&&(_, score, _)| score <= best * (1. + tie_rel))
            .filter(|&&(i, _, _)| is_valid_fan_center(i))
            .map(|&(i, _, _)| i)
            .min();
        return Some(tied.unwrap_or(idx));
    }

    // If no candidate is valid, try all vertices as a fallback
    // No valid fan center exists (polygon is too concave for fan triangulation)
    (0..n).find(|&i| is_valid_fan_center(i))
}

/// Tessellate a bilinear surface face using the surface's normal method.
/// This enables smooth shading when corner normals are provided.
fn tessellate_bilinear_face(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    bilinear_face_grid(topo, geom, face_id, params, reversed, None)
}

fn bilinear_face_grid(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    let Some(patch) = surface.as_any().downcast_ref::<BilinearSurface>() else {
        return TriangleMesh::new();
    };

    // All four edges are lines. A regular UV grid subdivides these edges
    // without telling the adjacent face (often a planar sweep cap), leaving
    // T-junctions. Refine the interior only. Sweeps already have one patch
    // per profile edge per path interval, not one per full circle.
    let mut n = params.height_segments.max(2);
    if patch.corner_normals.is_none() {
        // A single ruled panel is bounded by line segments. Use a quarter
        // of the circumference budget per direction, plus the two insets.
        n = n.max(params.circle_segments.div_ceil(4) + 2);
    }
    if let Some(tol) = params.chord_tolerance.filter(|&t| t > 0.0) {
        // Only the mixed term of a bilinear map contributes interpolation
        // error. In an interior cell its maximum is |mixed| * du * dv / 4.
        let mixed = ((patch.p11 - patch.p10) - (patch.p01 - patch.p00)).norm();
        let required = (0.5 * (mixed / tol).sqrt()).ceil() as u32;
        n = n.max(required.saturating_add(2).min(ADAPTIVE_SEG_CEIL));
    }
    // Reflection symmetry pairs the equal and opposite signed volume
    // errors of the two diagonals of each bilinear cell. Keep an even
    // grid and center the fans on each side.
    n = n.saturating_add(n % 2);

    inset_grid(patch, n, reversed, precise, None)
}

// An even interior lattice plus four boundary fans. Keeping edge
// endpoints unsplit lets planar neighbors retain their own triangulation.
fn inset_grid(
    patch: &dyn solidgrad_geom::Surface,
    n: u32,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
    coords: Option<&mut Vec<Point2>>,
) -> TriangleMesh {
    padded_grid(patch, n, reversed, precise, coords, 1.0 / (n as f64).powi(2), None)
}

fn padded_grid(
    patch: &dyn solidgrad_geom::Surface,
    n: u32,
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
    mut coords: Option<&mut Vec<Point2>>,
    inset: f64,
    margins: Option<[f64; 4]>,
) -> TriangleMesh {
    let ((u0, u1), (v0, v1)) = patch.domain();
    let mut mesh = TriangleMesh::new();
    let mut sample = |u, v| {
        let uv = Point2::new(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v);
        let pt = patch.evaluate(uv);
        let normal = patch.normal(uv);
        let sign = if reversed { -1.0 } else { 1.0 };
        if let Some(points) = precise.as_mut() {
            points.push(pt);
        }
        if let Some(uvs) = coords.as_mut() {
            uvs.push(uv);
        }
        mesh.vertices.extend([pt.x as f32, pt.y as f32, pt.z as f32]);
        mesh.normals.extend([
            (sign * normal.x) as f32,
            (sign * normal.y) as f32,
            (sign * normal.z) as f32,
        ]);
    };
    sample(0.0, 0.0);
    sample(1.0, 0.0);
    sample(1.0, 1.0);
    sample(0.0, 1.0);

    // Keep the long boundary triangles thin so their error also decreases
    // quadratically. At minimum resolution all four share the patch center.
    let last = n - 2;
    // Only the outermost rows can move independently. Interior cells
    // retain the spacing used to locate the rectangular opening.
    let coord = |i: u32, axis: usize| {
        if last == 0 {
            return 0.5;
        }
        if let Some(m) = margins {
            if i == 0 {
                return m[axis];
            }
            if i == last {
                return 1. - m[axis + 2];
            }
        }
        inset + (1.0 - 2.0 * inset) * i as f64 / last as f64
    };
    for j in 0..=last {
        for i in 0..=last {
            sample(coord(i, 0), coord(j, 1));
        }
    }

    let index = |i, j| 4 + j * (last + 1) + i;
    let mut triangle = |a, b, c| {
        mesh.indices.extend(if reversed { [a, c, b] } else { [a, b, c] });
    };
    for j in 0..last {
        for i in 0..last {
            let a = index(i, j);
            let b = index(i + 1, j);
            let c = index(i + 1, j + 1);
            let d = index(i, j + 1);
            if (i + j) % 2 == 0 {
                triangle(a, b, d);
                triangle(b, c, d);
            } else {
                triangle(a, b, c);
                triangle(a, c, d);
            }
        }
    }
    for a in 0..4 {
        let b = (a + 1) % 4;
        let row = |i| match a {
            0 => index(i, 0),
            1 => index(last, i),
            2 => index(last - i, last),
            _ => index(0, last - i),
        };
        triangle(a, b, row(last / 2));
        for i in 0..last {
            triangle(if i < last / 2 { a } else { b }, row(i + 1), row(i));
        }
    }
    mesh
}

/// Newell's area-weighted normal of a closed polygon: its direction follows
/// the loop's winding (counter-clockwise about the result) regardless of
/// convexity or which vertex the loop starts at. Not normalized.
fn newell_normal(verts: &[Point3]) -> Vec3 {
    let mut n = Vec3::zeros();
    for tri in verts.windows(2).skip(1) {
        n += (tri[0] - verts[0]).cross(tri[1] - verts[0]);
    }
    n
}

/// Tessellate a planar face with inner loops (holes).
/// Uses a ring-based approach for better triangle quality: adds intermediate
/// Steiner points around each hole to prevent long thin triangles.
fn tessellate_planar_face_with_holes(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let face = &topo.faces[face_id];

    // Get outer loop vertices
    let mut outer_verts: Vec<Point3> = loop_points(topo, geom, face.outer_loop, params);

    if outer_verts.len() < 3 {
        return TriangleMesh::new();
    }

    // Get all inner loop vertices
    let mut inner_loops: Vec<Vec<Point3>> = Vec::new();
    for &inner_loop in &face.inner_loops {
        let inner_verts: Vec<Point3> = loop_points(topo, geom, inner_loop, params);
        if inner_verts.len() >= 3 {
            inner_loops.push(inner_verts);
        }
    }

    if inner_loops.is_empty() {
        // No valid inner loops, fall back to simple triangulation
        if let Some(out) = precise {
            out.extend_from_slice(&outer_verts);
        }
        return tessellate_simple_polygon(&outer_verts, reversed);
    }

    // Build a 2D projection for triangulation. The frame's normal must
    // follow the loop's winding: a cross product of the first two edges
    // flips sign whenever vertex 0 is a reflex corner (a notch in a foreign
    // STEP outline), and the CCW normalization below would then wind every
    // triangle into the solid. Newell's area-weighted normal has no such
    // dependence on where the loop starts.
    let face_normal = newell_normal(&outer_verts);
    if face_normal.norm() < 1e-12 {
        return TriangleMesh::new();
    }
    let Some(e1) = outer_verts
        .windows(2)
        .map(|w| w[1] - w[0])
        .find(|e| e.norm() > 1e-12)
    else {
        return TriangleMesh::new();
    };

    let u_axis = e1.normalize();
    let v_axis = face_normal.cross(e1).normalize();
    let origin = outer_verts[0];

    // Project 3D points to 2D
    let project = |p: &Point3| -> (f64, f64) {
        let d = *p - origin;
        (d.dot(u_axis), d.dot(v_axis))
    };

    // Project outer loop
    let mut outer_2d: Vec<(f64, f64)> = outer_verts.iter().map(&project).collect();

    // Project inner loops
    let mut inner_2d: Vec<Vec<(f64, f64)>> = inner_loops
        .iter()
        .map(|loop_verts| loop_verts.iter().map(&project).collect())
        .collect();

    // Normalize winding: outer loop must be CCW (positive area),
    // inner loops must be CW (negative area). STEP files may have
    // inconsistent winding depending on the exporter.
    let outer_area = polygon_area_2d(&outer_2d);
    if outer_area < 0.0 {
        outer_verts.reverse();
        outer_2d.reverse();
    }
    for (i, hole_2d) in inner_2d.iter_mut().enumerate() {
        let hole_area = polygon_area_2d(hole_2d);
        if hole_area > 0.0 {
            inner_loops[i].reverse();
            hole_2d.reverse();
        }
    }

    // Merge overlapping inner loops (e.g., semicircular arcs from STEP
    // that together form a full circle at the same position).
    merge_overlapping_holes(&mut inner_2d, &mut inner_loops);

    #[cfg(feature = "joined-bore-study")]
    if inner_2d.len() == 1 && face.inner_loops.len() == 1 {
        if let Some(mesh) = convex_ring::joined::triangulate(
            topo,
            geom,
            face.inner_loops[0],
            (&outer_2d, &outer_verts),
            (&inner_2d[0], &inner_loops[0]),
            reversed,
        ) {
            if let Some(out) = precise {
                out.extend_from_slice(&outer_verts);
                out.extend_from_slice(&inner_loops[0]);
            }
            return mesh;
        }
    }

    // A moving hole can change the bridge chosen by earcut. For a
    // verified rounded box use a common sweep of the two convex loops.
    // Both loops retain their original vertex buffers.
    if (topo.rounded_bore.is_some() || topo.bore_finish.is_some()) && inner_2d.len() == 2 {
        if let Some(mesh) = convex_ring::pair(
            &outer_2d, &inner_2d, &outer_verts, &inner_loops, reversed,
        ) {
            if let Some(out) = precise {
                out.extend_from_slice(&outer_verts);
                out.extend(inner_loops.iter().flatten().copied());
            }
            return mesh;
        }
    }
    if (topo.rounded_bore.is_some() || topo.bore_finish.is_some()) && inner_2d.len() == 1 {
        if let Some(mesh) = convex_ring::triangulate(
            &outer_2d, &inner_2d[0], &outer_verts, &inner_loops[0], reversed,
        ) {
            if let Some(out) = precise {
                out.extend_from_slice(&outer_verts);
                out.extend_from_slice(&inner_loops[0]);
            }
            return mesh;
        }
    }

    // Earcut first: it handles holes natively and — the property that
    // matters here — introduces NO vertices. The bridge + ear-clip path
    // below refines this face's OUTER ring (a Steiner point every 8mm),
    // and the neighbor across that ring has no way to know: the ring is
    // a shared edge, so every inserted point is a T-junction the weld
    // can't close. A bore through a plain box cracked exactly there.
    // Earcut is also near-linear, which is why the big multiply-
    // connected faces (chip-layer islands) were already routed here.
    if let Some(mut mesh) =
        earcut_polygon_with_holes(&outer_2d, &inner_2d, &outer_verts, &inner_loops, reversed)
    {
        // For independent bores the paired sweep can decline a
        // narrow gap or a larger pattern. Earcut may visit triangles in
        // a different order after a small edit. Retain each orientation
        // and every diagonal, but start at the smallest boundary index
        // before numbering the triangles and their split corners.
        // This also applies to the two nested circles of a shoulder.
        // Earcut can visit the same triangles in a different order even
        // when a rigid shift preserves the entire annulus.
        if !topo.plate_segments.is_empty()
            || (topo.rounded_bore.is_some() && inner_2d.len() == 2)
            || (topo.bore_finish.is_some() && inner_2d.len() >= 2)
        {
            let (triangles, _) = mesh.indices.as_chunks_mut::<3>();
            for tri in triangles.iter_mut() {
                if tri[1] < tri[0] && tri[1] < tri[2] {
                    tri.rotate_left(1);
                } else if tri[2] < tri[0] {
                    tri.rotate_left(2);
                }
            }
            triangles.sort_unstable();
        }
        if let Some(out) = precise {
            out.extend(
                outer_verts
                    .iter()
                    .chain(inner_loops.iter().flatten())
                    .copied(),
            );
        }
        return mesh;
    }
    // earcut failed — fall through to the bridge + ear-clip path below.

    // After merging overlapping arcs, use bridge+ear-clip directly.
    // The merged holes are well-shaped (no more overlapping semicircles),
    // so bridge construction works reliably.
    triangulate_polygon_with_holes(
        &outer_2d,
        &inner_2d,
        &outer_verts,
        &inner_loops,
        reversed,
        precise,
    )
}

/// Boundary-vertex count above which planar-face triangulation switches
/// from the bridge/ear-clip path to earcut. Small faces keep the existing
/// path (its Steiner-ring refinement yields nicer triangles); large faces
/// need earcut's near-linear running time.
// Trade-off: below this, the Steiner-ring path yields nicer, more uniform
// triangles (better shading on ordinary curved caps); above it, its O(n^2)
// refinement is too slow and earcut wins. 256 keeps a 32-segment arc cap
// with a few holes on the quality path while chip-scale polygons (GDS
// layers, thousands of vertices) take the fast path.
const EARCUT_VERTEX_THRESHOLD: usize = 256;

/// Triangulate a planar polygon with interior holes, purely in 2D.
///
/// `outer` is the boundary ring and `holes` the interior rings (either
/// winding — earcut normalizes internally). Returns index triples into the
/// combined vertex list (outer ring first, then each hole ring in order),
/// wound CCW in the 2D plane, or `None` when the polygon is degenerate or
/// earcut fails. No vertices are added or removed, so callers can pair the
/// resulting cap with lateral walls built from the same rings and stay
/// watertight.
pub fn triangulate_polygon_2d(
    outer: &[(f64, f64)],
    holes: &[Vec<(f64, f64)>],
) -> Option<Vec<[u32; 3]>> {
    if outer.len() < 3 {
        return None;
    }
    let total = outer.len() + holes.iter().map(Vec::len).sum::<usize>();
    let mut data: Vec<f64> = Vec::with_capacity(2 * total);
    let mut hole_starts: Vec<usize> = Vec::with_capacity(holes.len());
    for &(x, y) in outer {
        data.push(x);
        data.push(y);
    }
    for hole in holes {
        hole_starts.push(data.len() / 2);
        for &(x, y) in hole {
            data.push(x);
            data.push(y);
        }
    }
    let tris = earcutr::earcut(&data, &hole_starts, 2).ok()?;
    if tris.is_empty() {
        return None;
    }
    // Normalize the output winding to CCW via the TOTAL signed area of the
    // triangulation — immune to any individual degenerate triangle. A zero
    // (or non-finite) total means the input was fully degenerate (collinear
    // points earcut still triangulated into non-empty but zero-area output):
    // the winding is undefined, so reject rather than return a coin-flip
    // orientation the caller would pair with mis-wound walls.
    let mut area2 = 0.0;
    for t in tris.chunks(3) {
        let (ax, ay) = (data[2 * t[0]], data[2 * t[0] + 1]);
        let (bx, by) = (data[2 * t[1]], data[2 * t[1] + 1]);
        let (cx, cy) = (data[2 * t[2]], data[2 * t[2] + 1]);
        area2 += (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    }
    if !area2.is_finite() || area2 == 0.0 {
        return None;
    }
    let flip = area2 < 0.0;
    Some(
        tris.chunks(3)
            .map(|t| {
                if flip {
                    [t[0] as u32, t[2] as u32, t[1] as u32]
                } else {
                    [t[0] as u32, t[1] as u32, t[2] as u32]
                }
            })
            .collect(),
    )
}

/// A bridge from the outer ring can line up with a hole edge. Earcut
/// may use the middle vertex elsewhere but omit it from the bridge.
/// Match the whole exposed chain, including intermediate vertices
/// belonging to other holes. Never split a paired edge or change a ring.
fn conform_planar_bridges(tris: &mut Vec<[u32; 3]>, uv: &[(f64, f64)], lengths: &[usize]) {
    use std::collections::BTreeMap;
    let target = uv.len() + 2 * (lengths.len() - 1) - 2;
    let key = |a: u32, b: u32| (a.min(b), a.max(b));
    while tris.len() < target {
        // Count the required exterior use of each boundary edge as well.
        // Every edge of a complete triangulation then has two uses.
        let mut uses = BTreeMap::new();
        let mut base = 0;
        for &n in lengths {
            for i in 0..n {
                let edge = key((base + i) as u32, (base + (i + 1) % n) as u32);
                uses.insert(edge, 1);
            }
            base += n;
        }
        for tri in tris.iter() {
            for i in 0..3 {
                *uses.entry(key(tri[i], tri[(i + 1) % 3])).or_default() += 1;
            }
        }
        let open = |a, b| uses.get(&key(a, b)) == Some(&1);
        let mut split = None;
        'search: for (index, tri) in tris.iter().enumerate() {
            for i in 0..3 {
                let (a, b, c) = (tri[i], tri[(i + 1) % 3], tri[(i + 2) % 3]);
                if !open(a, b) {
                    continue;
                }
                let (x, y) = uv[a as usize];
                let (dx, dy) = (uv[b as usize].0 - x, uv[b as usize].1 - y);
                let len2 = dx * dx + dy * dy;
                // A long edge may face three or more short edges. Splitting
                // only at a vertex adjacent to both endpoints misses these
                // chains. Require an exposed edge for every subinterval and
                // two new uses for every spoke back to the opposite corner.
                let mut chain = vec![(0., a), (len2, b)];
                for (j, &(u, v)) in uv.iter().enumerate() {
                    let w = j as u32;
                    if w == a || w == b || w == c {
                        continue;
                    }
                    let along = (u - x) * dx + (v - y) * dy;
                    let cross = (u - x) * dy - (v - y) * dx;
                    if along > 0. && along < len2 && cross.abs() <= 1e-12 * len2 {
                        chain.push((along, w));
                    }
                }
                if chain.len() == 2 || chain.len() - 2 > target - tris.len() {
                    continue;
                }
                chain.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
                let winding = |u: u32, v: u32| {
                    let [(x, y), (p, q), (r, s)] = [u, v, c].map(|j| uv[j as usize]);
                    (p - x) * (s - y) - (q - y) * (r - x)
                };
                let sign = winding(a, b).signum();
                if chain.windows(2).all(|pair| {
                    let [(s, u), (t, v)] = [pair[0], pair[1]];
                    s < t && open(u, v) && winding(u, v) * sign > 0.
                        && (u == a || !uses.contains_key(&key(u, c)))
                }) {
                    split = Some((index, chain, c));
                    break 'search;
                }
            }
        }
        let Some((index, chain, c)) = split else { break };
        tris[index] = [chain[0].1, chain[1].1, c];
        tris.extend(chain[1..].windows(2).map(|p| [p[0].1, p[1].1, c]));
    }
}

/// Triangulate a projected planar polygon (with optional holes) via earcut.
///
/// `outer_2d`/`inner_2d` are the projected loops; `outer_3d`/`inner_3d` the
/// corresponding 3D vertices in identical order. No vertices are added or
/// removed, so the cap stays watertight against adjacent lateral faces.
fn earcut_polygon_with_holes(
    outer_2d: &[(f64, f64)],
    inner_2d: &[Vec<(f64, f64)>],
    outer_3d: &[Point3],
    inner_3d: &[Vec<Point3>],
    reversed: bool,
) -> Option<TriangleMesh> {
    let mut mesh = TriangleMesh::new();

    let mut data: Vec<f64> = Vec::with_capacity(2 * (outer_2d.len() + inner_2d.len() * 4));
    let mut hole_starts: Vec<usize> = Vec::with_capacity(inner_2d.len());
    for &(x, y) in outer_2d {
        data.push(x);
        data.push(y);
    }
    for hole in inner_2d {
        hole_starts.push(data.len() / 2);
        for &(x, y) in hole {
            data.push(x);
            data.push(y);
        }
    }

    for v in outer_3d.iter().chain(inner_3d.iter().flatten()) {
        mesh.vertices.push(v.x as f32);
        mesh.vertices.push(v.y as f32);
        mesh.vertices.push(v.z as f32);
    }

    if let Some(tris) = trim_ring::cap(outer_2d, inner_2d).or_else(|| {
        if inner_2d.is_empty() || mesh.num_vertices() > u64::BITS as usize {
            return None;
        }
        planar_cap::triangulate(outer_2d, inner_2d, &mesh.vertices, newell_normal(outer_3d))
    }) {
        for [a, b, c] in tris {
            mesh.indices.extend(if reversed { [a, c, b] } else { [a, b, c] });
        }
        return Some(mesh);
    }

    // A failed or empty triangulation must NOT silently produce a capless
    // (non-watertight) solid — signal the caller to fall back to the
    // bridge/ear-clip path instead.
    let tris = earcutr::earcut(&data, &hole_starts, 2).ok()?;
    if tris.is_empty() {
        return None;
    }
    // Earcut filters collinear points out of its rings, so a T-vertex on a
    // straight side — where a neighbouring face was split and this one was
    // not (a notch corner landing mid-edge of a holed block face) — came
    // back as one long edge the neighbour's two edges cannot weld to.
    let mut tris: Vec<[u32; 3]> = tris
        .chunks(3)
        .map(|t| [t[0] as u32, t[1] as u32, t[2] as u32])
        .collect();
    let uv: Vec<(f64, f64)> = data.chunks(2).map(|c| (c[0], c[1])).collect();
    let loop_lens: Vec<usize> = std::iter::once(outer_2d.len())
        .chain(inner_2d.iter().map(Vec::len))
        .collect();
    reinsert_dropped_boundary(&mut tris, &uv, &loop_lens);
    if !inner_2d.is_empty() {
        conform_planar_bridges(&mut tris, &uv, &loop_lens);
    }

    // earcut's output triangles are uniformly wound; measure that winding
    // from the TOTAL signed area of the output (immune to any individual
    // degenerate triangle and to assumptions about which ring the first
    // triangle came from) and normalize to the same convention as
    // `ear_clip_triangulate` (CCW in the projected frame unless `reversed`).
    // For a single bore, limit the change to nested convex rims.
    // A concave Boolean trim can carry extra stations from intersecting
    // walls. Retain its existing bridge connectivity unless degenerate.
    let convex = |rim: &[(f64, f64)]| {
        let mut sign = 0.0;
        for i in 0..rim.len() {
            let a = rim[i];
            let b = rim[(i + 1) % rim.len()];
            let c = rim[(i + 2) % rim.len()];
            let turn = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
            if turn * sign < 0.0 {
                return false;
            }
            if turn != 0.0 {
                sign = turn.signum();
            }
        }
        sign != 0.0
    };
    let holes = match inner_2d {
        [] => false,
        [bore] => convex(outer_2d) && convex(bore),
        _ => true,
    };
    let mut area2 = 0.0;
    let mut collinear = false;
    for t in &tris {
        let t = t.map(|i| i as usize);
        let (ax, ay) = (data[2 * t[0]], data[2 * t[0] + 1]);
        let (bx, by) = (data[2 * t[1]], data[2 * t[1] + 1]);
        let (cx, cy) = (data[2 * t[2]], data[2 * t[2] + 1]);
        let det = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
        area2 += det;
        if !holes {
            // A slot that reaches the rim leaves no hole but its straight
            // sides may still carry intermediate vertices from a cavity.
            // Treat roundoff slivers on either type of cap identically.
            let scale = (bx - ax).abs().max((by - ay).abs())
                .max((cx - ax).abs()).max((cy - ay).abs());
            collinear |= det.abs() <= 1e-12 * scale * scale;
        }
    }
    let mut flip = (area2 > 0.0) == reversed;
    if holes || collinear {
        // Even one bore can leave a diagonal nearly tangent to its rim.
        // A small radius edit with frozen indices can invert that triangle.
        // Several holes also admit flat bridges between aligned stations.
        // Lawson flips use CCW coordinates and only touch interior edges
        // (two incident triangles), preserving every sampled boundary.
        if area2 < 0.0 {
            for tri in &mut tris {
                tri.swap(1, 2);
            }
        }
        delaunay_flip_core(&mut tris, &uv, &std::collections::HashSet::new(), None, holes);
        if holes {
            repair_flat_bridges(&mut tris, &uv);
        }
        flip = reversed;
    }

    for t in &tris {
        if flip {
            mesh.indices.extend([t[0], t[2], t[1]]);
        } else {
            mesh.indices.extend([t[0], t[1], t[2]]);
        }
    }

    Some(mesh)
}

/// Merge inner loops that overlap (e.g., two semicircular arcs forming a full circle).
/// Loops are merged when their centroids are closer than the sum of their average radii.
fn merge_overlapping_holes(inner_2d: &mut Vec<Vec<(f64, f64)>>, inner_3d: &mut Vec<Vec<Point3>>) {
    loop {
        let mut merge_pair = None;
        'search: for i in 0..inner_2d.len() {
            let ci = centroid_2d(&inner_2d[i]);
            let ri = avg_radius_2d(&inner_2d[i], ci);
            #[allow(clippy::needless_range_loop)]
            for j in (i + 1)..inner_2d.len() {
                let cj = centroid_2d(&inner_2d[j]);
                let rj = avg_radius_2d(&inner_2d[j], cj);
                let dist = ((ci.0 - cj.0).powi(2) + (ci.1 - cj.1).powi(2)).sqrt();
                // Only merge loops whose centroids are very close — i.e., they
                // represent split arcs (semicircles) of the same hole.
                if dist < ri.min(rj) * 0.5 {
                    merge_pair = Some((i, j));
                    break 'search;
                }
            }
        }

        let Some((i, j)) = merge_pair else { break };

        // Nested holes (one entirely inside the other — e.g. a chained
        // boolean whose new counterbore hole swallowed the previous cavity
        // hole) union to the OUTER hole; interleaving their vertices by
        // angle would fabricate a mongrel mid-radius boundary.
        {
            let ci = centroid_2d(&inner_2d[i]);
            let ri = avg_radius_2d(&inner_2d[i], ci);
            let cj = centroid_2d(&inner_2d[j]);
            let rj = avg_radius_2d(&inner_2d[j], cj);
            let dist = ((ci.0 - cj.0).powi(2) + (ci.1 - cj.1).powi(2)).sqrt();
            let (small, big, r_small, r_big) = if ri <= rj {
                (i, j, ri, rj)
            } else {
                (j, i, rj, ri)
            };
            if dist + r_small <= r_big * 1.001 {
                inner_2d.remove(small);
                inner_3d.remove(small);
                let _ = big;
                continue;
            }
        }

        // Merge loop j into loop i by combining vertices and sorting by angle
        let mut combined_2d = std::mem::take(&mut inner_2d[i]);
        combined_2d.extend_from_slice(&inner_2d[j]);
        let mut combined_3d = std::mem::take(&mut inner_3d[i]);
        combined_3d.extend_from_slice(&inner_3d[j]);

        // Compute combined centroid
        let c = centroid_2d(&combined_2d);

        // Sort by angle from centroid, removing near-duplicate angles
        let mut indexed: Vec<(f64, (f64, f64), Point3)> = combined_2d
            .iter()
            .zip(combined_3d.iter())
            .map(|(&p2, &p3)| {
                let angle = (p2.1 - c.1).atan2(p2.0 - c.0);
                (angle, p2, p3)
            })
            .collect();
        indexed.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

        // Remove near-duplicate angles (from shared seam vertices)
        let mut deduped_2d = Vec::new();
        let mut deduped_3d = Vec::new();
        for &(angle, p2, p3) in &indexed {
            if deduped_2d.is_empty() {
                deduped_2d.push(p2);
                deduped_3d.push(p3);
            } else {
                let last = *deduped_2d.last().unwrap();
                let dist = ((p2.0 - last.0).powi(2) + (p2.1 - last.1).powi(2)).sqrt();
                if dist > 0.01 {
                    deduped_2d.push(p2);
                    deduped_3d.push(p3);
                }
            }
            let _ = angle;
        }
        // Also check wrap-around duplicate
        if deduped_2d.len() > 1 {
            let first = deduped_2d[0];
            let last = *deduped_2d.last().unwrap();
            if ((first.0 - last.0).powi(2) + (first.1 - last.1).powi(2)).sqrt() < 0.01 {
                deduped_2d.pop();
                deduped_3d.pop();
            }
        }

        // Ensure merged loop has CW winding (negative area = hole)
        if polygon_area_2d(&deduped_2d) > 0.0 {
            deduped_2d.reverse();
            deduped_3d.reverse();
        }

        inner_2d[i] = deduped_2d;
        inner_3d[i] = deduped_3d;

        // Remove the merged loop
        inner_2d.remove(j);
        inner_3d.remove(j);
    }
}

fn centroid_2d(pts: &[(f64, f64)]) -> (f64, f64) {
    let n = pts.len() as f64;
    pts.iter()
        .fold((0.0, 0.0), |a, p| (a.0 + p.0 / n, a.1 + p.1 / n))
}

fn avg_radius_2d(pts: &[(f64, f64)], c: (f64, f64)) -> f64 {
    let n = pts.len() as f64;
    pts.iter()
        .map(|p| ((p.0 - c.0).powi(2) + (p.1 - c.1).powi(2)).sqrt())
        .sum::<f64>()
        / n
}

/// Compute signed area of a 2D polygon.
fn polygon_area_2d(pts: &[(f64, f64)]) -> f64 {
    let mut area = 0.0;
    let n = pts.len();
    for i in 0..n {
        let j = (i + 1) % n;
        area += pts[i].0 * pts[j].1 - pts[j].0 * pts[i].1;
    }
    area / 2.0
}

/// Add Steiner points to the outer polygon to improve triangulation quality.
///
/// This function:
/// 1. Subdivides long outer edges into smaller segments (max ~20 units)
/// 2. Adds additional points near each hole centroid
///
/// This prevents very long bridges that cause thin, degenerate triangles.
fn refine_outer_polygon_for_holes(
    outer_2d: &[(f64, f64)],
    outer_3d: &[Point3],
    inner_2d: &[Vec<(f64, f64)>],
) -> (Vec<(f64, f64)>, Vec<Point3>) {
    if outer_2d.len() < 3 {
        return (outer_2d.to_vec(), outer_3d.to_vec());
    }

    // Maximum edge length before subdivision.
    // Using a small value to ensure good quality triangles near holes.
    const MAX_EDGE_LENGTH: f64 = 8.0;

    // First pass: subdivide long edges
    let mut result_2d: Vec<(f64, f64)> = Vec::new();
    let mut result_3d: Vec<Point3> = Vec::new();

    for i in 0..outer_2d.len() {
        let j = (i + 1) % outer_2d.len();
        let a_2d = outer_2d[i];
        let b_2d = outer_2d[j];
        let a_3d = outer_3d[i];
        let b_3d = outer_3d[j];

        // Add the start vertex
        result_2d.push(a_2d);
        result_3d.push(a_3d);

        // Calculate edge length
        let edge_len = ((b_2d.0 - a_2d.0).powi(2) + (b_2d.1 - a_2d.1).powi(2)).sqrt();

        // If edge is long, subdivide it
        if edge_len > MAX_EDGE_LENGTH {
            let num_segments = (edge_len / MAX_EDGE_LENGTH).ceil() as usize;
            for k in 1..num_segments {
                let t = k as f64 / num_segments as f64;
                let new_2d = (
                    a_2d.0 + t * (b_2d.0 - a_2d.0),
                    a_2d.1 + t * (b_2d.1 - a_2d.1),
                );
                let new_3d = Point3::new(
                    a_3d.x + t * (b_3d.x - a_3d.x),
                    a_3d.y + t * (b_3d.y - a_3d.y),
                    a_3d.z + t * (b_3d.z - a_3d.z),
                );
                result_2d.push(new_2d);
                result_3d.push(new_3d);
            }
        }
    }

    // If no holes, we're done with just edge subdivision
    if inner_2d.is_empty() {
        return (result_2d, result_3d);
    }

    // Second pass: add points near each hole centroid
    // Collect insertion points: (edge_index, t_param, 2d_point, 3d_point)
    let mut insertions: Vec<(usize, f64, (f64, f64), Point3)> = Vec::new();

    for hole in inner_2d {
        if hole.is_empty() {
            continue;
        }

        // Find centroid of hole
        let centroid: (f64, f64) = hole
            .iter()
            .fold((0.0, 0.0), |acc, p| (acc.0 + p.0, acc.1 + p.1));
        let n = hole.len() as f64;
        let centroid = (centroid.0 / n, centroid.1 / n);

        // Find closest point on outer polygon edges to the hole centroid
        let mut best_edge = 0;
        let mut best_t = 0.5;
        let mut best_dist = f64::INFINITY;

        for i in 0..result_2d.len() {
            let j = (i + 1) % result_2d.len();
            let a = result_2d[i];
            let b = result_2d[j];

            // Project centroid onto edge a-b
            let ab = (b.0 - a.0, b.1 - a.1);
            let len2 = ab.0 * ab.0 + ab.1 * ab.1;
            if len2 < 1e-12 {
                continue;
            }

            let ap = (centroid.0 - a.0, centroid.1 - a.1);
            let t = (ap.0 * ab.0 + ap.1 * ab.1) / len2;

            // Only consider points on the edge interior (not at endpoints)
            if t <= 0.1 || t >= 0.9 {
                continue;
            }

            let proj = (a.0 + t * ab.0, a.1 + t * ab.1);
            let dist = ((centroid.0 - proj.0).powi(2) + (centroid.1 - proj.1).powi(2)).sqrt();

            if dist < best_dist {
                best_dist = dist;
                best_edge = i;
                best_t = t;
            }
        }

        // Check if the best point is significantly closer than existing vertices
        let mut min_vertex_dist = f64::INFINITY;
        for &v in &result_2d {
            let d = ((centroid.0 - v.0).powi(2) + (centroid.1 - v.1).powi(2)).sqrt();
            min_vertex_dist = min_vertex_dist.min(d);
        }

        // Only add if the edge point is at least 30% closer than any existing vertex
        if best_dist < min_vertex_dist * 0.7 && best_dist < f64::INFINITY {
            let j = (best_edge + 1) % result_2d.len();
            let a_2d = result_2d[best_edge];
            let b_2d = result_2d[j];
            let new_2d = (
                a_2d.0 + best_t * (b_2d.0 - a_2d.0),
                a_2d.1 + best_t * (b_2d.1 - a_2d.1),
            );

            let a_3d = result_3d[best_edge];
            let b_3d = result_3d[j];
            let new_3d = Point3::new(
                a_3d.x + best_t * (b_3d.x - a_3d.x),
                a_3d.y + best_t * (b_3d.y - a_3d.y),
                a_3d.z + best_t * (b_3d.z - a_3d.z),
            );

            insertions.push((best_edge, best_t, new_2d, new_3d));
        }
    }

    if insertions.is_empty() {
        return (result_2d, result_3d);
    }

    // Sort insertions by edge index (descending) then by t (descending within same edge)
    insertions.sort_by(|a, b| {
        if a.0 != b.0 {
            b.0.cmp(&a.0)
        } else {
            b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal)
        }
    });

    for (edge_idx, _, pt_2d, pt_3d) in insertions {
        result_2d.insert(edge_idx + 1, pt_2d);
        result_3d.insert(edge_idx + 1, pt_3d);
    }

    (result_2d, result_3d)
}

/// Triangulate a polygon with holes using ear-clipping with bridge construction.
fn triangulate_polygon_with_holes(
    outer_2d: &[(f64, f64)],
    inner_2d: &[Vec<(f64, f64)>],
    outer_3d: &[Point3],
    inner_3d: &[Vec<Point3>],
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let mut mesh = TriangleMesh::new();

    // First, refine the outer polygon by adding Steiner points near each hole.
    // This prevents very long bridges that cause thin triangles.
    let (refined_outer_2d, refined_outer_3d) =
        refine_outer_polygon_for_holes(outer_2d, outer_3d, inner_2d);

    // Collect all vertices
    let mut all_verts_3d: Vec<Point3> = refined_outer_3d.clone();
    let mut all_verts_2d: Vec<(f64, f64)> = refined_outer_2d.clone();

    // Track where each inner loop starts
    let mut inner_starts: Vec<usize> = Vec::new();
    for (inner_loop_3d, inner_loop_2d) in inner_3d.iter().zip(inner_2d.iter()) {
        inner_starts.push(all_verts_3d.len());
        all_verts_3d.extend_from_slice(inner_loop_3d);
        all_verts_2d.extend_from_slice(inner_loop_2d);
    }

    if let Some(out) = precise {
        out.extend_from_slice(&all_verts_3d);
    }
    // Add all vertices to mesh
    for v in &all_verts_3d {
        mesh.vertices.push(v.x as f32);
        mesh.vertices.push(v.y as f32);
        mesh.vertices.push(v.z as f32);
    }

    // Build a merged polygon by bridging outer to each inner loop.
    // Sort holes by the angle of their centroid relative to the outer polygon
    // centroid. This prevents bridges from crossing when holes are spread
    // around a circle (e.g., bolt patterns on cylinder caps).
    let outer_centroid = {
        let n = refined_outer_2d.len() as f64;
        let (sx, sy) = refined_outer_2d
            .iter()
            .fold((0.0, 0.0), |(sx, sy), &(x, y)| (sx + x, sy + y));
        (sx / n, sy / n)
    };
    let mut hole_order: Vec<usize> = (0..inner_starts.len()).collect();
    hole_order.sort_by(|&a, &b| {
        let ca = {
            let n = inner_2d[a].len() as f64;
            let (sx, sy) = inner_2d[a]
                .iter()
                .fold((0.0, 0.0), |(sx, sy), &(x, y)| (sx + x, sy + y));
            (sx / n, sy / n)
        };
        let cb = {
            let n = inner_2d[b].len() as f64;
            let (sx, sy) = inner_2d[b]
                .iter()
                .fold((0.0, 0.0), |(sx, sy), &(x, y)| (sx + x, sy + y));
            (sx / n, sy / n)
        };
        let angle_a = (ca.1 - outer_centroid.1).atan2(ca.0 - outer_centroid.0);
        let angle_b = (cb.1 - outer_centroid.1).atan2(cb.0 - outer_centroid.0);
        angle_a
            .partial_cmp(&angle_b)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut poly_indices: Vec<usize> = (0..refined_outer_2d.len()).collect();

    // Track which vertices have been used as bridge endpoints
    let mut used_bridge_vertices: std::collections::HashSet<usize> =
        std::collections::HashSet::new();

    for &hole_idx in &hole_order {
        let inner_start = inner_starts[hole_idx];
        let inner_len = inner_2d[hole_idx].len();

        // Find the pair of (outer vertex, inner vertex) with minimum distance
        // Avoid vertices already used as bridge endpoints
        let mut candidates: Vec<(f64, usize, usize)> = Vec::new(); // (dist, inner_idx, outer_poly_idx)

        for i in 0..inner_len {
            let inner_pt = all_verts_2d[inner_start + i];
            for (j, &outer_idx) in poly_indices.iter().enumerate() {
                let outer_pt = all_verts_2d[outer_idx];
                let dist = (outer_pt.0 - inner_pt.0).powi(2) + (outer_pt.1 - inner_pt.1).powi(2);
                candidates.push((dist, i, j));
            }
        }

        // Sort by distance
        candidates.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

        // Find the best candidate that doesn't reuse a bridge vertex
        let mut best_inner = 0;
        let mut best_outer_idx = 0;

        for (_, inner_idx, outer_poly_idx) in &candidates {
            let outer_vertex_idx = poly_indices[*outer_poly_idx];
            // For the first hole, allow any vertex. For subsequent holes,
            // prefer vertices that haven't been used, but fall back if needed.
            if !used_bridge_vertices.contains(&outer_vertex_idx) || hole_idx == 0 {
                best_inner = *inner_idx;
                best_outer_idx = *outer_poly_idx;
                used_bridge_vertices.insert(outer_vertex_idx);
                break;
            }
        }

        // If all vertices are used (shouldn't happen with reasonable input), use closest anyway
        if candidates.is_empty() {
            continue;
        }

        let rightmost_inner = best_inner;

        // Insert bridge: outer -> hole -> back to outer
        let inner_global_start = inner_start;
        let hole_indices: Vec<usize> = (0..inner_len)
            .map(|i| inner_global_start + ((rightmost_inner + i) % inner_len))
            .collect();

        // Insert after best_outer_idx:
        // poly[0..=best_outer_idx] + hole_indices + [hole_indices[0], poly[best_outer_idx]] + poly[best_outer_idx+1..]
        // Simplified: insert hole loop with bridge vertices
        let bridge_outer = poly_indices[best_outer_idx];
        let bridge_inner = hole_indices[0];

        let mut new_poly = Vec::new();
        new_poly.extend_from_slice(&poly_indices[..=best_outer_idx]);
        new_poly.extend_from_slice(&hole_indices);
        new_poly.push(bridge_inner);
        new_poly.push(bridge_outer);
        new_poly.extend_from_slice(&poly_indices[best_outer_idx + 1..]);

        poly_indices = new_poly;
    }

    // Now triangulate the merged polygon using ear clipping
    ear_clip_triangulate(&all_verts_2d, &poly_indices, &mut mesh.indices, reversed);

    mesh
}

/// Simple ear-clipping triangulation for a polygon (defined by indices into a vertex array).
fn ear_clip_triangulate(
    verts_2d: &[(f64, f64)],
    indices: &[usize],
    out_indices: &mut Vec<u32>,
    reversed: bool,
) {
    if indices.len() < 3 {
        return;
    }

    let mut remaining: Vec<usize> = indices.to_vec();

    // The polygon's winding in this 2D projection is a property of the
    // input, not of the face-orientation flag: the projection basis is
    // derived from the first corner's cross product, which points opposite
    // the loop normal whenever that corner is reflex. Detect the actual
    // winding by shoelace sign; `reversed` only controls the emitted
    // triangle order. (Mixing the two made ear detection reject every
    // genuinely convex corner of a clockwise-projected polygon, silently
    // dropping area.)
    let mut shoelace = 0.0;
    for k in 0..remaining.len() {
        let p = verts_2d[remaining[k]];
        let q = verts_2d[remaining[(k + 1) % remaining.len()]];
        shoelace += p.0 * q.1 - q.0 * p.1;
    }
    let winding_ccw = shoelace >= 0.0;

    while remaining.len() > 3 {
        let n = remaining.len();
        let mut found_ear = false;

        for i in 0..n {
            let prev = (i + n - 1) % n;
            let next = (i + 1) % n;

            let a = verts_2d[remaining[prev]];
            let b = verts_2d[remaining[i]];
            let c = verts_2d[remaining[next]];

            // Check if this is a convex vertex (ear candidate)
            let cross = (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0);
            let is_convex = if winding_ccw {
                cross > 0.0
            } else {
                cross < 0.0
            };

            if !is_convex {
                continue;
            }

            // Check if any other vertex is inside this triangle
            let mut is_ear = true;
            for j in 0..n {
                if j == prev || j == i || j == next {
                    continue;
                }
                let p = verts_2d[remaining[j]];
                if point_in_triangle_2d(p, a, b, c) {
                    is_ear = false;
                    break;
                }
            }

            // Check that the ear diagonal (a→c) doesn't cross any polygon edge
            if is_ear {
                for j in 0..n {
                    let j_next = (j + 1) % n;
                    if j == prev || j_next == prev || j == next || j_next == next {
                        continue;
                    }
                    let p1 = verts_2d[remaining[j]];
                    let p2 = verts_2d[remaining[j_next]];
                    if segments_intersect(a, c, p1, p2) {
                        is_ear = false;
                        break;
                    }
                }
            }

            if is_ear {
                if reversed {
                    out_indices.push(remaining[prev] as u32);
                    out_indices.push(remaining[next] as u32);
                    out_indices.push(remaining[i] as u32);
                } else {
                    out_indices.push(remaining[prev] as u32);
                    out_indices.push(remaining[i] as u32);
                    out_indices.push(remaining[next] as u32);
                }
                remaining.remove(i);
                found_ear = true;
                break;
            }
        }

        if !found_ear {
            break;
        }
    }

    // Final triangle
    if remaining.len() == 3 {
        if reversed {
            out_indices.push(remaining[0] as u32);
            out_indices.push(remaining[2] as u32);
            out_indices.push(remaining[1] as u32);
        } else {
            out_indices.push(remaining[0] as u32);
            out_indices.push(remaining[1] as u32);
            out_indices.push(remaining[2] as u32);
        }
    }
}

/// Check if a point is inside a triangle in 2D using barycentric coordinates.
fn point_in_triangle_2d(p: (f64, f64), a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> bool {
    let v0 = (c.0 - a.0, c.1 - a.1);
    let v1 = (b.0 - a.0, b.1 - a.1);
    let v2 = (p.0 - a.0, p.1 - a.1);

    let dot00 = v0.0 * v0.0 + v0.1 * v0.1;
    let dot01 = v0.0 * v1.0 + v0.1 * v1.1;
    let dot02 = v0.0 * v2.0 + v0.1 * v2.1;
    let dot11 = v1.0 * v1.0 + v1.1 * v1.1;
    let dot12 = v1.0 * v2.0 + v1.1 * v2.1;

    let inv_denom = 1.0 / (dot00 * dot11 - dot01 * dot01);
    let u = (dot11 * dot02 - dot01 * dot12) * inv_denom;
    let v = (dot00 * dot12 - dot01 * dot02) * inv_denom;

    // Use small epsilon to avoid boundary issues
    let eps = 1e-10;
    u > eps && v > eps && (u + v) < 1.0 - eps
}

/// Check if two line segments (a1→a2) and (b1→b2) properly intersect.
/// Returns true only for proper crossings (not shared endpoints or collinear overlap).
fn segments_intersect(a1: (f64, f64), a2: (f64, f64), b1: (f64, f64), b2: (f64, f64)) -> bool {
    let d1 = (a2.0 - a1.0, a2.1 - a1.1);
    let d2 = (b2.0 - b1.0, b2.1 - b1.1);
    let denom = d1.0 * d2.1 - d1.1 * d2.0;
    if denom.abs() < 1e-12 {
        return false; // Parallel or collinear
    }
    let d = (b1.0 - a1.0, b1.1 - a1.1);
    let t = (d.0 * d2.1 - d.1 * d2.0) / denom;
    let u = (d.0 * d1.1 - d.1 * d1.0) / denom;
    // Proper intersection: both parameters strictly in (0, 1)
    let eps = 1e-8;
    t > eps && t < 1.0 - eps && u > eps && u < 1.0 - eps
}

/// Point-in-polygon test using ray casting (winding number).
fn point_in_polygon_2d(px: f64, py: f64, polygon: &[(f64, f64)]) -> bool {
    let n = polygon.len();
    if n < 3 {
        return false;
    }
    let mut crossings = 0;
    for i in 0..n {
        let j = (i + 1) % n;
        let (ax, ay) = polygon[i];
        let (bx, by) = polygon[j];
        // Check if the horizontal ray from (px, py) going right crosses edge (a, b)
        if (ay <= py && by > py) || (by <= py && ay > py) {
            let t = (py - ay) / (by - ay);
            let x_intersect = ax + t * (bx - ax);
            if px < x_intersect {
                crossings += 1;
            }
        }
    }
    crossings % 2 == 1
}

/// Triangulate a planar polygon with holes using Delaunay triangulation
/// Bowyer-Watson incremental Delaunay triangulation.
/// Returns triangle indices into the input point array.
fn bowyer_watson_2d(points: &[(f64, f64)]) -> Vec<(usize, usize, usize)> {
    if points.len() < 3 {
        return Vec::new();
    }

    // Compute bounding box
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for &(x, y) in points {
        min_x = min_x.min(x);
        min_y = min_y.min(y);
        max_x = max_x.max(x);
        max_y = max_y.max(y);
    }
    let dx = max_x - min_x;
    let dy = max_y - min_y;
    let d = dx.max(dy).max(1e-6);
    let cx = (min_x + max_x) / 2.0;
    let cy = (min_y + max_y) / 2.0;

    // Super-triangle vertices (indices: n, n+1, n+2)
    let n = points.len();
    let margin = 10.0 * d;
    let super_verts = [
        (cx - margin, cy - margin),
        (cx + margin, cy - margin),
        (cx, cy + margin),
    ];

    // All vertices: original points + super-triangle
    let mut all_pts: Vec<(f64, f64)> = points.to_vec();
    all_pts.extend_from_slice(&super_verts);

    // Start with the super-triangle
    let mut tris: Vec<(usize, usize, usize)> = vec![(n, n + 1, n + 2)];

    // Insert each point
    for pi in 0..n {
        let (px, py) = all_pts[pi];

        // Find triangles whose circumcircle contains this point
        let mut bad_tris: Vec<usize> = Vec::new();
        for (ti, &(a, b, c)) in tris.iter().enumerate() {
            if in_circumcircle(px, py, all_pts[a], all_pts[b], all_pts[c]) {
                bad_tris.push(ti);
            }
        }

        // Find boundary edges of the hole (edges not shared between bad triangles)
        let mut edge_count: std::collections::HashMap<(usize, usize), usize> =
            std::collections::HashMap::new();
        for &ti in &bad_tris {
            let (a, b, c) = tris[ti];
            for &(e1, e2) in &[(a, b), (b, c), (c, a)] {
                let key = if e1 < e2 { (e1, e2) } else { (e2, e1) };
                *edge_count.entry(key).or_insert(0) += 1;
            }
        }
        let boundary_edges: Vec<(usize, usize)> = edge_count
            .into_iter()
            .filter(|&(_, count)| count == 1)
            .map(|(edge, _)| edge)
            .collect();

        // Remove bad triangles (in reverse order to preserve indices)
        bad_tris.sort_unstable();
        for &ti in bad_tris.iter().rev() {
            tris.swap_remove(ti);
        }

        // Create new triangles connecting the point to boundary edges
        for &(e1, e2) in &boundary_edges {
            tris.push((pi, e1, e2));
        }
    }

    // Remove triangles that reference super-triangle vertices
    tris.retain(|&(a, b, c)| a < n && b < n && c < n);

    // Ensure consistent winding (CCW)
    tris.iter_mut().for_each(|(a, b, c)| {
        let (ax, ay) = all_pts[*a];
        let (bx, by) = all_pts[*b];
        let (cx, cy) = all_pts[*c];
        let cross = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
        if cross < 0.0 {
            std::mem::swap(b, c);
        }
    });

    tris
}

/// Check if point (px, py) is inside the circumcircle of triangle (a, b, c).
fn in_circumcircle(px: f64, py: f64, a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> bool {
    // Using the determinant method
    let ax = a.0 - px;
    let ay = a.1 - py;
    let bx = b.0 - px;
    let by = b.1 - py;
    let cx = c.0 - px;
    let cy = c.1 - py;

    let det = ax * (by * (cx * cx + cy * cy) - cy * (bx * bx + by * by))
        - bx * (ay * (cx * cx + cy * cy) - cy * (ax * ax + ay * ay))
        + cx * (ay * (bx * bx + by * by) - by * (ax * ax + ay * ay));

    // For CCW triangle, det > 0 means inside circumcircle
    // Ensure the triangle is CCW first
    let tri_cross = (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0);
    if tri_cross > 0.0 {
        det > 0.0
    } else {
        det < 0.0
    }
}

/// Specialized triangulation for circular caps with holes.
/// Uses concentric ring Steiner points + Delaunay + post-filtering.
/// This avoids the co-circular degeneracy of pure boundary-point Delaunay
/// and the large-triangle problem of bridge+ear-clip.
#[allow(clippy::too_many_arguments)]
fn triangulate_circular_cap_with_holes(
    center: Point3,
    radius: f64,
    x_dir: Vec3,
    y_dir: Vec3,
    outer_2d: &[(f64, f64)],
    inner_2d: &[Vec<(f64, f64)>],
    outer_3d: &[Point3],
    inner_3d: &[Vec<Point3>],
    reversed: bool,
) -> TriangleMesh {
    let mut all_2d: Vec<(f64, f64)> = outer_2d.to_vec();
    let mut all_3d: Vec<Point3> = outer_3d.to_vec();

    // Add inner loop points
    for (loop_2d, loop_3d) in inner_2d.iter().zip(inner_3d.iter()) {
        all_2d.extend_from_slice(loop_2d);
        all_3d.extend_from_slice(loop_3d);
    }

    // Add concentric ring Steiner points to break up large triangles.
    // These interior points give Delaunay proper non-co-circular vertices.
    let num_rings = 3;
    let pts_per_ring = 16;
    for ring in 1..=num_rings {
        let r_frac = ring as f64 / (num_rings + 1) as f64;
        let ring_r = radius * r_frac;
        for j in 0..pts_per_ring {
            let theta = 2.0 * PI * (j as f64 + 0.5 * ring as f64) / pts_per_ring as f64;
            let (sin_t, cos_t) = theta.sin_cos();
            let pt_2d = (ring_r * cos_t, ring_r * sin_t);

            // Skip if inside any hole
            let mut in_hole = false;
            for hole in inner_2d {
                if point_in_polygon_2d(pt_2d.0, pt_2d.1, hole) {
                    in_hole = true;
                    break;
                }
            }
            // Also skip if too close to any hole boundary (to avoid
            // near-degenerate tris). Distance to the hole's EDGES, not just
            // its vertices: a ring can land exactly on a hole's circle (a
            // revolved annulus with its hole at half the cap radius), and a
            // ring point on the arc between two coarse hole vertices sits
            // outside the hole polygon yet on the rim the wall shares — the
            // cap then splits a rim edge the wall does not, opening a crack.
            if !in_hole {
                let seg_dist = |(ax, ay): (f64, f64), (bx, by): (f64, f64)| {
                    let (dx, dy) = (bx - ax, by - ay);
                    let l2 = dx * dx + dy * dy;
                    let t = if l2 > 0.0 {
                        (((pt_2d.0 - ax) * dx + (pt_2d.1 - ay) * dy) / l2).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    ((pt_2d.0 - ax - t * dx).powi(2) + (pt_2d.1 - ay - t * dy).powi(2)).sqrt()
                };
                // Clearance scales with the edge: a coarse hole's chord
                // sags well inside its circle, so a fixed margin still
                // admits ring points on the arc beyond it.
                in_hole = inner_2d.iter().any(|hole| {
                    (0..hole.len()).any(|k| {
                        let (a, b) = (hole[k], hole[(k + 1) % hole.len()]);
                        let half = 0.5 * ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt();
                        seg_dist(a, b) < (radius * 0.02).max(half)
                    })
                });
            }

            if !in_hole {
                all_2d.push(pt_2d);
                let pt_3d = center + pt_2d.0 * x_dir + pt_2d.1 * y_dir;
                all_3d.push(pt_3d);
            }
        }
    }

    // Also add center point
    let center_2d = (0.0, 0.0);
    let mut center_in_hole = false;
    for hole in inner_2d {
        if point_in_polygon_2d(0.0, 0.0, hole) {
            center_in_hole = true;
            break;
        }
    }
    if !center_in_hole {
        all_2d.push(center_2d);
        all_3d.push(center);
    }

    // Perturb points slightly for Delaunay robustness
    let perturbed: Vec<(f64, f64)> = all_2d
        .iter()
        .enumerate()
        .map(|(i, &(x, y))| {
            let eps = 1e-8;
            let angle = i as f64 * 2.654_435_769;
            (x + eps * angle.sin(), y + eps * angle.cos())
        })
        .collect();

    let triangles = bowyer_watson_2d(&perturbed);

    // Build mesh
    let mut mesh = TriangleMesh::new();
    for v in &all_3d {
        mesh.vertices.push(v.x as f32);
        mesh.vertices.push(v.y as f32);
        mesh.vertices.push(v.z as f32);
    }

    // Collect constrained edges (hole boundaries)
    let mut constrained_edges: Vec<((f64, f64), (f64, f64))> = Vec::new();
    for hole in inner_2d {
        for i in 0..hole.len() {
            let j = (i + 1) % hole.len();
            constrained_edges.push((hole[i], hole[j]));
        }
    }

    // Filter triangles
    for &(i, j, k) in &triangles {
        let (a, b, c) = (all_2d[i], all_2d[j], all_2d[k]);
        let cx = (a.0 + b.0 + c.0) / 3.0;
        let cy = (a.1 + b.1 + c.1) / 3.0;

        // Must be inside outer polygon
        if !point_in_polygon_2d(cx, cy, outer_2d) {
            continue;
        }

        // Must not be inside any hole
        let mut in_hole = false;
        for hole in inner_2d {
            if point_in_polygon_2d(cx, cy, hole) {
                in_hole = true;
                break;
            }
        }
        if in_hole {
            continue;
        }

        // Check no edge crosses a hole boundary
        let tri_edges = [(a, b), (b, c), (c, a)];
        let mut crosses = false;
        'check: for &(e1, e2) in &tri_edges {
            for &(h1, h2) in &constrained_edges {
                if segments_intersect(e1, e2, h1, h2) {
                    crosses = true;
                    break 'check;
                }
            }
        }
        if crosses {
            continue;
        }

        if reversed {
            mesh.indices.push(i as u32);
            mesh.indices.push(k as u32);
            mesh.indices.push(j as u32);
        } else {
            mesh.indices.push(i as u32);
            mesh.indices.push(j as u32);
            mesh.indices.push(k as u32);
        }
    }

    mesh
}

/// Simple fan triangulation for a convex polygon.
fn tessellate_simple_polygon(verts: &[Point3], reversed: bool) -> TriangleMesh {
    let mut mesh = TriangleMesh::new();

    for v in verts {
        mesh.vertices.push(v.x as f32);
        mesh.vertices.push(v.y as f32);
        mesh.vertices.push(v.z as f32);
    }

    for i in 1..(verts.len() - 1) {
        if reversed {
            mesh.indices.push(0);
            mesh.indices.push((i + 1) as u32);
            mesh.indices.push(i as u32);
        } else {
            mesh.indices.push(0);
            mesh.indices.push(i as u32);
            mesh.indices.push((i + 1) as u32);
        }
    }

    mesh
}

/// Vertices of OTHER faces that sit on this cylindrical face's end
/// circles, in loop order per ring.
///
/// A cylinder a boolean left whole keeps its 2-vertex seam loop, so it
/// has no record of how the faces it meets sampled the shared circle.
/// Those faces store it as an inner (hole) loop and tessellate it
/// verbatim; picking the ring up from them lets the cylinder anchor its
/// u-schedule on the same points. Only vertices within tolerance of the
/// surface AND of one of the two end planes qualify, so unrelated
/// geometry that happens to share the infinite cylinder is excluded.
fn end_ring_anchor_points(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    cyl: &solidgrad_geom::CylinderSurface,
    seam: &[Point3],
) -> Vec<Point3> {
    if seam.len() < 2 {
        return Vec::new();
    }
    let axis = *cyl.axis.as_ref();
    let radius = cyl.radius.abs();
    if radius < 1e-9 {
        return Vec::new();
    }
    let v_of = |p: &Point3| (*p - cyl.center).dot(axis);
    let radial_err = |p: &Point3| {
        let d = *p - cyl.center;
        ((d - axis * d.dot(axis)).norm() - radius).abs()
    };
    let (mut v_lo, mut v_hi) = (f64::MAX, f64::MIN);
    for p in seam {
        let v = v_of(p);
        v_lo = v_lo.min(v);
        v_hi = v_hi.max(v);
    }
    if (v_hi - v_lo).abs() < 1e-12 {
        return Vec::new();
    }
    let tol = (radius * 1e-6).max(1e-9);
    let mut out = Vec::new();
    for (other_id, other) in &topo.faces {
        if other_id == face_id {
            continue;
        }
        // Only a face bounded BY this circle can own the ring; skip
        // anything on this same cylinder to avoid pulling in a twin
        // strip's own sampling.
        if geom.surfaces[other.surface_index].surface_type() == SurfaceKind::Cylinder {
            continue;
        }
        let loops = std::iter::once(other.outer_loop).chain(other.inner_loops.iter().copied());
        for loop_id in loops {
            for he in topo.loop_half_edges(loop_id) {
                let p = topo.vertices[topo.half_edges[he].origin].point;
                if radial_err(&p) > tol {
                    continue;
                }
                let v = v_of(&p);
                if (v - v_lo).abs() <= tol || (v - v_hi).abs() <= tol {
                    out.push(p);
                }
            }
        }
    }
    out
}

/// Tessellate a cylindrical face (lateral surface of a cylinder).
fn tessellate_cylindrical_face(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    if let Some((chart, _, _)) = solidgrad_primitives::TorusBand::from_solid(topo, geom) {
        return axial_grid::cylinder_strip(chart, params);
    }
    cylindrical_face_grid(topo, geom, face_id, params, reversed, None, None, None)
}

/// Capture can retain the analytic grid points before display conversion.
/// Ruled strips have their own precise points. Other fallbacks leave
/// the optional output empty.
fn cylindrical_face_grid(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
    mut rulings: Option<&mut Vec<StripSample>>,
    material_strip: Option<&mut bool>,
) -> TriangleMesh {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    // `n_circ` is the lower bound; once we extract the cylinder's actual
    // radius below, `circle_segments_for_radius` may raise it so that the
    // chord/angular tolerance is respected.
    let mut n_circ = params.circle_segments.max(3) as usize;
    let n_height = params.height_segments.max(1) as usize;

    // Determine the v (height) parameter range by projecting seam vertices
    // onto the cylinder axis. This works correctly after any transform.
    let mut verts: Vec<_> = loop_points(topo, geom, face.outer_loop, params);

    // A full-circle wall (a bore, or any cylinder a boolean left whole)
    // keeps the analytic 2-vertex seam loop, which carries no ring — so
    // it cannot anchor on the sampling its neighbors chose. The faces
    // that close it off DO carry that ring, as the hole loop the split
    // gave them, and they tessellate it verbatim. Borrow those vertices
    // as anchors: they lie on this cylinder's own end circles, so the
    // schedule below reproduces them exactly and the seam welds instead
    // of zippering open against an evenly-spaced schedule of its own.
    let borrowed_ring = if verts.len() <= 2 {
        surface
            .as_any()
            .downcast_ref::<solidgrad_geom::CylinderSurface>()
            .map(|cyl| end_ring_anchor_points(topo, geom, face_id, cyl, &verts))
            .unwrap_or_default()
    } else {
        Vec::new()
    };

    // Ruled two-chain strip: a blend face whose end rings are angle-paired
    // sample curves but not necessarily planar (a miter-trimmed fillet
    // cylinder ends on a slanted intersection curve). The rectangular
    // (u, v) grid below assumes constant-v ends and would overshoot the
    // slanted trim; the ruled path connects the two chains column by
    // column using the loop's own points verbatim, so the boundary welds
    // exactly with both the planar neighbors and the twin blend.
    if let Some(cyl) = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::CylinderSurface>()
    {
        let target_segments = params.circle_segments_for_radius(cyl.radius.abs().max(1e-6));
        // A sewn strip's loop can start in the middle of a rail. Start
        // just after a generator so both monotone runs remain complete.
        if topo.partial_turn.is_some() && verts.len() >= 4 {
            let axial = |i: usize| {
                let d = verts[(i + 1) % verts.len()] - verts[i];
                d.cross(*cyl.axis.as_ref()).norm() < 1e-9
            };
            if let Some(i) = (0..verts.len()).find(|&i| {
                axial((i + verts.len() - 1) % verts.len()) && !axial(i)
            }) {
                verts.rotate_left(i);
            }
        }
        // The graph cutter pairs every roof station with the same
        // generator on the base, even when this is the only opening.
        // Limit the curved-rail rule to the wall owning the entire rim.
        let graph_bore = topo.trimmed_patch.is_some_and(|roof| {
            topo.faces[roof].inner_loops.iter().any(|&rim| {
                topo.loop_half_edges(rim).all(|edge| {
                    topo.half_edges[edge].twin.is_some_and(|twin| {
                        topo.half_edges[twin].loop_id == Some(face.outer_loop)
                    })
                })
            })
        });
        let perp_caps = perpendicular_planar_caps(topo, geom, face_id, cyl);
        if let Some(mesh) = tessellate_ruled_two_chain(
            cyl,
            &verts,
            reversed,
            target_segments,
            params.height_segments,
            topo.partial_turn.is_some(),
            topo.crossing_drills().is_some_and(|pair| pair.contains(&face.surface_index)),
            topo.drill_pairs().find_map(|[stock, tool]| {
                if face.surface_index != stock {
                    return None;
                }
                let drill = geom.surfaces[tool].as_any().downcast_ref()?;
                solidgrad_geom::TransverseGuide::new(cyl, drill)
            }),
            topo.shallow_drill,
            topo.fixed_blind,
            graph_bore,
            perp_caps,
            topo.follows_rounded_stock(face.surface_index),
            precise.as_deref_mut(),
            // Clipped turns retain moving angular stations on their
            // rails. Interior columns must follow both endpoints, as
            // they do for tangent torus sectors on rounded extrusions.
            rulings.as_deref_mut().filter(|_| {
                if topo.partial_turn.is_some() || topo.transverse_drill.is_some() {
                    return true;
                }
                topo.loop_half_edges(face.outer_loop).any(|he| {
                    topo.half_edges[he].twin
                        .and_then(|t| topo.half_edges[t].loop_id)
                        .and_then(|l| topo.loops[l].face)
                        .is_some_and(|f| {
                            let side = &topo.faces[f];
                            match geom.surfaces[side.surface_index].surface_type() {
                                // A planar rim translates with height or
                                // cavity depth. Its interior rows must
                                // interpolate both moving endpoints too.
                                SurfaceKind::Plane | SurfaceKind::Torus => true,
                                // A sequence of horizontal cuts can leave
                                // an entire strip bounded only by pieces
                                // of its own cylinder. Its end rings still
                                // follow the moving intersection planes.
                                SurfaceKind::Cylinder if side.surface_index == face.surface_index => true,
                                SurfaceKind::Sphere => topo.loop_half_edges(side.outer_loop).any(|e| {
                                    topo.half_edges[e].twin
                                        .and_then(|t| topo.half_edges[t].loop_id)
                                        .and_then(|l| topo.loops[l].face)
                                        .is_some_and(|id| geom.surfaces[topo.faces[id].surface_index]
                                            .surface_type() == SurfaceKind::Torus)
                                }),
                                _ => false,
                            }
                        })
                })
            }),
        ) {
            return mesh;
        }
        if let Some(points) = precise.as_mut() {
            points.clear();
        }
        // Narrow boolean leftovers (corner slivers a fraction of a degree
        // wide) can collapse to a single unique angle under the grid path's
        // 0.01 rad dedup, which then mistakes them for a FULL cylinder and
        // paints a 2π band. Any small-angular-span loop is near-planar —
        // fan-triangulate it verbatim instead.
        if let Some(mesh) = tessellate_small_arc_fan(cyl, &verts, reversed, precise.as_deref_mut()) {
            if let Some(samples) = rulings.as_mut() {
                samples.push(StripSample::CylinderFan);
            }
            return mesh;
        }
    }
    if let Some(mesh) = periodic::strip(
        topo,
        geom,
        face_id,
        params,
        reversed,
        precise.as_deref_mut(),
        None,
    ) {
        if let Some(active) = material_strip {
            *active = true;
        }
        return mesh;
    }
    if let Some(mesh) = tessellate_revolved_trimmed(topo, geom, face_id, params, reversed) {
        return mesh;
    }

    verts.extend(borrowed_ring);
    // A seamless full-circle wall from a foreign STEP file (Onshape writes
    // these) is bounded by two circular loops — one ring per end, no seam
    // edge. The outer loop alone sits at a single height, which would give
    // a zero-height band; the other end ring lives in the hole loop.
    for &inner in &face.inner_loops {
        verts.extend(loop_points(topo, geom, inner, params));
    }
    let verts = verts;

    let mut radius = None;
    let mut u_min = 0.0;
    let mut u_max = 2.0 * PI;
    let mut unique_angles: Vec<f64> = Vec::new();
    let mut angles: Vec<f64> = Vec::new();
    let mut u_tol = 1e-7_f64;
    let mut world = 0.0_f64;
    let (v_min, v_max) = if let Some(cyl) = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::CylinderSurface>()
    {
        let r = cyl.radius.abs().max(1e-6);
        radius = Some(r);
        n_circ = (params.circle_segments_for_radius(r) as usize).max(3);
        world = cyl
            .center
            .x
            .abs()
            .max(cyl.center.y.abs())
            .max(cyl.center.z.abs());
        u_tol = (16.0 * f64::EPSILON * world / r).min(1e-5).max(1e-7);
        // Project vertices onto axis to get v parameter and compute U angles
        let mut vmin = f64::MAX;
        let mut vmax = f64::MIN;

        // Compute U (angle) for each vertex to find the angular range
        let ref_dir = cyl.ref_dir.as_ref();
        let y_dir = cyl.axis.as_ref().cross(ref_dir);

        let seam_snap = 1e-12_f64.max((16.0 * f64::EPSILON * world / r).min(1e-5));
        for pt in &verts {
            let d = *pt - cyl.center;
            let v = d.dot(cyl.axis.as_ref());
            vmin = vmin.min(v);
            vmax = vmax.max(v);

            // Compute angle for this vertex
            let dot_y = d.dot(y_dir);
            let dot_ref = d.dot(ref_dir);
            let u = dot_y.atan2(dot_ref);
            // Normalize to [0, 2π). Snap -0.0, tiny negatives, and values
            // within binary64 angular roundoff of 0/2π to exactly 0 so the
            // seam column never jumps from index 0 to the end of the ring.
            let u_normalized = if u.abs() < seam_snap || (u - 2.0 * PI).abs() < seam_snap {
                0.0
            } else if u < 0.0 {
                u + 2.0 * PI
            } else {
                u
            };

            angles.push(u_normalized);
        }

        // Determine U range from the face vertices
        // For a partial face, we need to find the angular extent
        // Get unique angles (vertices at same angle but different heights)
        for &a in &angles {
            // Tolerance must stay below the closest split-vertex spacing a
            // boolean can produce (a cap-slit crossing can sit a few mrad
            // from a frozen-ring grid point); a coarse 0.01 rad dedup here
            // silently drops that column and cracks the seam against the
            // neighboring cap, which renders its polyline verbatim.
            if !unique_angles.iter().any(|&ua| {
                let du = (ua - a).abs();
                du.min(2.0 * PI - du) < u_tol
            }) {
                unique_angles.push(a);
            }
        }

        // Sort unique angles and check if they cover the full circle
        unique_angles.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

        // Detect full cylinder: check if vertices are distributed around
        // the entire circle by looking at the largest angular gap.
        // For a full cylinder with arc-sampled edges, vertices are evenly
        // spaced and no gap exceeds ~40°. For a partial cylinder, the
        // "missing" section creates a gap > 90°.
        let is_full = if unique_angles.len() <= 1 {
            true
        } else {
            let mut max_gap = 0.0f64;
            for i in 0..unique_angles.len() - 1 {
                let gap = unique_angles[i + 1] - unique_angles[i];
                max_gap = max_gap.max(gap);
            }
            // Wrap-around gap from last angle back to first + 2π
            let wrap_gap = 2.0 * PI - (unique_angles[unique_angles.len() - 1] - unique_angles[0]);
            max_gap = max_gap.max(wrap_gap);
            max_gap < PI / 2.0
        };

        if is_full {
            u_min = 0.0;
            u_max = 2.0 * PI;
        } else {
            // Determine angular direction from loop vertex order
            let mut first_dir = 0.0;
            for i in 0..angles.len() {
                let a1 = angles[i];
                let a2 = angles[(i + 1) % angles.len()];
                let mut diff = a2 - a1;
                if diff > PI {
                    diff -= 2.0 * PI;
                } else if diff < -PI {
                    diff += 2.0 * PI;
                }
                if diff.abs() > 0.1 {
                    first_dir = diff;
                    break;
                }
            }

            // The face occupies the complement of the largest angular gap
            // between consecutive unique vertex angles. Considering ALL
            // gaps (not just the wrap-around one) handles faces that
            // straddle the u = 0 seam with the seam point itself among
            // the vertices — e.g. the concave (clockwise-arc) lateral
            // face of an extruded annular sector, whose ref_dir anchors
            // u = 0 at one end while the remaining samples descend from
            // 2π. The previous min/max heuristic collapsed such faces to
            // the last sliver before the seam.
            let n_u = unique_angles.len();
            let wrap_gap = 2.0 * PI - (unique_angles[n_u - 1] - unique_angles[0]);
            let mut gap_idx = n_u - 1; // wrap-around gap → contiguous face
            let mut max_gap = wrap_gap;
            for i in 0..n_u - 1 {
                let gap = unique_angles[i + 1] - unique_angles[i];
                if gap > max_gap {
                    max_gap = gap;
                    gap_idx = i;
                }
            }
            // Preserve the old ambiguity tie-break: with only two unique
            // angles the two gaps can be indistinguishable — fall back to
            // the loop winding direction (clockwise ⇒ crosses the seam).
            if n_u == 2 {
                let direct_gap = unique_angles[1] - unique_angles[0];
                if (wrap_gap - direct_gap).abs() <= 0.1 {
                    gap_idx = if first_dir < 0.0 { 0 } else { n_u - 1 };
                }
            }

            if gap_idx == n_u - 1 {
                // Empty region crosses the seam → face is contiguous.
                u_min = unique_angles[0];
                u_max = unique_angles[n_u - 1];
            } else {
                // Face crosses the seam: it runs from just after the gap
                // around through 2π to just before it.
                u_min = unique_angles[gap_idx + 1];
                u_max = unique_angles[gap_idx] + 2.0 * PI;
            }
        }

        (vmin, vmax)
    } else {
        // Fallback: use z coordinates, full angle
        let z_min = verts.iter().map(|v| v.z).fold(f64::MAX, f64::min);
        let z_max = verts.iter().map(|v| v.z).fold(f64::MIN, f64::max);
        (z_min, z_max)
    };

    let height = v_max - v_min;
    let u_range = u_max - u_min;

    // Compute the u-sample schedule for the grid. For a partial face
    // (e.g. one arc-extrude cylinder per arc of a kidney profile) we
    // anchor samples at every unique_angle on the face's outer loop so
    // the lateral-face tessellation shares its boundary vertices with
    // adjacent cap-face vertices at the exact same 3D points. Between
    // consecutive anchor angles we subdivide to maintain the density
    // the caller asked for (n_circ samples around a full 2π), keeping
    // boolean-cut cylinder meshes from going coarse. Full cylinders
    // keep the original evenly-spaced schedule.
    let mut u_samples: Vec<f64> = Vec::new();
    let is_partial = u_range < 2.0 * PI - 0.01;
    if !is_partial && unique_angles.len() >= 3 {
        // Full circle with anchors of its own (a bore that borrowed the
        // ring its end faces carry). Walk the anchors and close the loop
        // by repeating the first one a turn later — spanning only
        // first→last leaves the wrap-around wedge as a hole.
        let mut anchors = unique_angles.clone();
        anchors.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        anchors.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        u_samples = anchors.clone();
        u_samples.push(anchors[0] + 2.0 * PI);
    } else if is_partial && unique_angles.len() >= 2 {
        // Map unique angles into the (possibly wrap-extended) u range.
        let offset = if u_max > 2.0 * PI { 2.0 * PI } else { 0.0 };
        let mut anchors: Vec<f64> = Vec::new();
        for a in &unique_angles {
            let adj = if *a < u_min - 1e-6 { *a + offset } else { *a };
            if adj >= u_min - 1e-6 && adj <= u_max + 1e-6 {
                anchors.push(adj.clamp(u_min, u_max));
            }
        }
        anchors.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        anchors.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        if anchors.first().map(|&x| x - u_min > 1e-6).unwrap_or(true) {
            anchors.insert(0, u_min);
        }
        if anchors.last().map(|&x| u_max - x > 1e-6).unwrap_or(true) {
            anchors.push(u_max);
        }

        // Subdivide each anchor-to-anchor segment to maintain the
        // caller's requested density across the full 2π circle — but
        // only when the native anchor spacing is coarser than the
        // target. Arc-extruded cylinder faces carry dense anchors along
        // the bottom/top arcs (one per tessellation segment of the
        // source arc); introducing subdivision samples there just
        // creates new mid-edge vertices that aren't present on the cap
        // boundary, breaking the weld at the cap-lateral seam. Faces
        // with sparse anchors (e.g. a boolean-cut cylinder strip with
        // only two endpoints) still get subdivided so the shell
        // doesn't go visibly coarse.
        let target_density = n_circ as f64 / (2.0 * PI);
        let mean_span = u_range / ((anchors.len() - 1) as f64).max(1.0);
        let anchor_density_ratio = if mean_span > 1e-12 {
            (1.0 / mean_span) / target_density
        } else {
            0.0
        };
        // Even anchors that are almost-but-not-quite at target density
        // are still preferable to subdividing, since the cap tessellation
        // can only match samples at the anchor positions (anything in
        // between creates an unweldable mid-edge vertex). Only subdivide
        // when anchors are clearly sparse (e.g. a 2-vertex boolean-cut
        // strip) rather than merely 5-10% below target.
        let anchors_are_dense = anchor_density_ratio >= 0.5;
        let span_slack = (8.0 * f64::EPSILON * world * target_density
            / radius.unwrap_or(1.0).max(1e-6))
            .clamp(1e-9, 1e-3);
        u_samples.push(anchors[0]);
        for w in anchors.windows(2) {
            let span = w[1] - w[0];
            let subdivs = if anchors_are_dense {
                1
            } else {
                // Epsilon-tolerant ceil — must agree with the sphere-cap
                // boundary densifier when a blend arc angle lands exactly
                // on an integer segment count (see
                // tessellate_small_spherical_cap).
                (((span * target_density) - span_slack).ceil() as usize).max(1)
            };
            for i in 1..=subdivs {
                u_samples.push(w[0] + span * (i as f64 / subdivs as f64));
            }
        }
    }
    if u_samples.len() < 2 {
        // Evenly-spaced fallback (full cylinder or loop with <2 unique angles).
        let effective_n_circ = if is_partial {
            let fraction = u_range / (2.0 * PI);
            let span_slack = (8.0 * f64::EPSILON * world * n_circ as f64
                / (2.0 * PI * radius.unwrap_or(1.0).max(1e-6)))
                .clamp(1e-9, 1e-3);
            (n_circ as f64 * fraction - span_slack).ceil().max(2.0) as usize
        } else {
            n_circ
        };
        u_samples = (0..=effective_n_circ)
            .map(|i| u_min + u_range * (i as f64 / effective_n_circ as f64))
            .collect();
    }
    let effective_n_circ = u_samples.len() - 1;

    // n_height stays at the caller's value (default 1). A cylinder is
    // ruled in the v direction — no curvature, no shading benefit from
    // intermediate v samples. The prior formula drove n_height from
    // `2π·radius / n_circ`, which varies per cylinder: adjacent arc-
    // extrude cylinders with different radii ended up with different
    // n_height → different v samples along their shared vertical seam
    // → the weld stage couldn't collapse the duplicate seam vertices,
    // leaving a long strip hole in the middle of the pork-chop. Keeping
    // n_height = 1 gives every cylinder the same {v_min, v_max} pair
    // along the seam, which always welds.
    let _ = radius;

    let mut mesh = TriangleMesh::new();

    // Per-column v schedule. Interior columns carry the uniform rows; a
    // column that a loop vertex sits on also carries that vertex's v.
    // Booleans push the vertices they mint on a neighboring face onto
    // this face's rails (T-junction conformity). A rail is a straight
    // ruling of the cylinder, so those points are exactly on the
    // surface — but a uniform grid skips them and leaves a crack against
    // the neighbor face that does carry them.
    let base_rows: Vec<f64> = (0..=n_height)
        .map(|j| v_min + height * (j as f64 / n_height as f64))
        .collect();
    let mut columns: Vec<Vec<f64>> = vec![base_rows; u_samples.len()];
    // The straight end rails of a partial cylindrical strip are shared
    // with adjacent faces (often a plane). Only use topology vertices on
    // those rails. Adding uniform rows there creates one-sided T-junctions
    // in the frozen mesh. The loop walk below restores any real splits.
    if is_partial && n_height > 1 {
        columns[0] = vec![v_min, v_max];
        columns[effective_n_circ] = vec![v_min, v_max];
    }
    let v_tol = (16.0 * f64::EPSILON * world)
        .min(0.01 * height.abs())
        .max(height.abs() * 1e-9)
        .max(1e-9);
    let col_u_tol = 1e-6_f64.max(u_tol);
    let cyl_ref = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::CylinderSurface>();
    if let Some(cyl) = cyl_ref {
        let ref_dir = cyl.ref_dir.as_ref();
        let y_dir = cyl.axis.as_ref().cross(ref_dir);
        for pt in &verts {
            let d = *pt - cyl.center;
            let v = d.dot(cyl.axis.as_ref());
            if v <= v_min + v_tol || v >= v_max - v_tol {
                continue;
            }
            let u = d.dot(y_dir).atan2(d.dot(ref_dir)).rem_euclid(2.0 * PI);
            for (i, u_raw) in u_samples.iter().enumerate() {
                let du = (u - u_raw.rem_euclid(2.0 * PI)).abs();
                if du.min(2.0 * PI - du) < col_u_tol {
                    columns[i].push(v);
                    break;
                }
            }
        }
        for col in columns.iter_mut() {
            col.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            col.dedup_by(|a, b| (*a - *b).abs() <= v_tol);
        }
    }

    // At large world coordinates where binary64 evaluation roundoff can exceed
    // exact-grid tolerances, snap boundary/split grid nodes back to their exact
    // originating loop point so topology vertices and shared edge stations stay
    // bit-identical across adjacent faces without loosening weld tolerances.
    let pin_tol = cyl_ref
        .filter(|_| precise.is_some() && 64.0 * f64::EPSILON * world >= 1e-10)
        .map(|cyl| {
            let r = cyl.radius.abs().max(1e-6);
            let step = r * (2.0 * PI / effective_n_circ.max(3) as f64);
            (16.0 * f64::EPSILON * world).min(0.25 * step)
        });

    // Generate vertices column by column, recording each column's start.
    let mut col_start: Vec<u32> = Vec::with_capacity(u_samples.len());
    for (i, u_raw) in u_samples.iter().enumerate() {
        col_start.push((mesh.vertices.len() / 3) as u32);
        if let Some(samples) = rulings.as_mut() {
            let a = col_start[i];
            let b = a + columns[i].len() as u32 - 1;
            let interior = columns[i].len().saturating_sub(2);
            for (j, &v) in columns[i].iter().enumerate().skip(1).take(interior) {
                samples.push(StripSample::Generator(a + j as u32, a, b, (v - v_min) / height));
            }
        }
        // Normalize u to [0, 2π) for surface evaluation
        let u_eval = u_raw.rem_euclid(2.0 * PI);
        for &v in &columns[i] {
            let uv = Point2::new(u_eval, v);
            let mut pt = surface.evaluate(uv);
            if let (Some(cyl), Some(limit)) = (cyl_ref, pin_tol) {
                let axis = cyl.axis.as_ref();
                let mut matched: Option<Point3> = None;
                let mut ambiguous = false;
                for (k, &vp) in verts.iter().enumerate() {
                    let du = (angles[k] - u_eval).abs();
                    if du.min(2.0 * PI - du) > col_u_tol {
                        continue;
                    }
                    let vv = (vp - cyl.center).dot(axis);
                    if (vv - v).abs() > v_tol || (vp - pt).norm() > limit {
                        continue;
                    }
                    if let Some(prev) = matched {
                        if prev != vp {
                            ambiguous = true;
                            break;
                        }
                    } else {
                        matched = Some(vp);
                    }
                }
                if !ambiguous {
                    if let Some(vp) = matched {
                        pt = vp;
                    }
                }
            }
            if let Some(points) = precise.as_mut() {
                points.push(pt);
            }
            let normal = *surface.normal(uv);
            mesh.vertices.push(pt.x as f32);
            mesh.vertices.push(pt.y as f32);
            mesh.vertices.push(pt.z as f32);
            let (nx, ny, nz) = if reversed {
                (-normal.x as f32, -normal.y as f32, -normal.z as f32)
            } else {
                (normal.x as f32, normal.y as f32, normal.z as f32)
            };
            mesh.normals.extend_from_slice(&[nx, ny, nz]);
        }
    }

    // Stitch consecutive columns as a triangle strip walked by v, so
    // columns with different row counts still mesh without cracks.
    for i in 0..effective_n_circ {
        let (a, b) = (&columns[i], &columns[i + 1]);
        let (sa, sb) = (col_start[i], col_start[i + 1]);
        let (mut ia, mut ib) = (0usize, 0usize);
        while ia + 1 < a.len() || ib + 1 < b.len() {
            let advance_a = if ia + 1 >= a.len() {
                false
            } else if ib + 1 >= b.len() {
                true
            } else {
                a[ia + 1] <= b[ib + 1]
            };
            let (t0, t1, t2) = if advance_a {
                let t = (sa + ia as u32, sb + ib as u32, sa + ia as u32 + 1);
                ia += 1;
                t
            } else {
                let t = (sb + ib as u32, sb + ib as u32 + 1, sa + ia as u32);
                ib += 1;
                t
            };
            if reversed {
                mesh.indices.extend_from_slice(&[t0, t2, t1]);
            } else {
                mesh.indices.extend_from_slice(&[t0, t1, t2]);
            }
        }
    }

    mesh
}

/// Fan-triangulate a cylinder face whose loop spans a tiny angular arc
/// (boolean sliver leftovers). Over such a span the surface deviates from
/// a plane by less than the chord sagitta at the span, so using the loop
/// polygon verbatim is exact to well below tessellation tolerance — and
/// avoids the grid path's full-cylinder misdetection when all vertex
/// angles dedup into one bucket. Returns `None` for spans above ~11°.
fn tessellate_small_arc_fan(
    cyl: &solidgrad_geom::CylinderSurface,
    verts: &[Point3],
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    if verts.len() < 3 {
        return None;
    }
    let axis = *cyl.axis.as_ref();
    let ref_dir = *cyl.ref_dir.as_ref();
    let y_dir = axis.cross(ref_dir);
    let angle_of = |p: &Point3| -> f64 {
        let d = *p - cyl.center;
        d.dot(y_dir).atan2(d.dot(ref_dir))
    };
    // Max pairwise wrapped angular distance.
    let angles: Vec<f64> = verts.iter().map(angle_of).collect();
    let mut span = 0.0f64;
    for i in 0..angles.len() {
        for j in i + 1..angles.len() {
            let mut d = (angles[i] - angles[j]).rem_euclid(2.0 * PI);
            if d > PI {
                d = 2.0 * PI - d;
            }
            span = span.max(d);
        }
    }
    if span > PI / 16.0 {
        return None;
    }
    // Drop consecutive duplicate positions; need a real polygon.
    let mut poly: Vec<Point3> = Vec::with_capacity(verts.len());
    for p in verts {
        if poly
            .last()
            .is_none_or(|q: &Point3| (*p - *q).norm() > 1e-12)
        {
            poly.push(*p);
        }
    }
    while poly.len() >= 2 && (poly[0] - *poly.last().unwrap()).norm() <= 1e-12 {
        poly.pop();
    }
    if poly.len() < 3 {
        return None;
    }

    let radial_normal = |p: &Point3| -> Vec3 {
        let d = *p - cyl.center;
        let radial = d - axis * d.dot(axis);
        let n = radial.norm();
        if n < 1e-12 {
            axis
        } else {
            radial / n
        }
    };

    let centroid = Point3::from(poly.iter().map(|p| p.to_vec()).sum::<Vec3>() / poly.len() as f64);
    let mut mesh = TriangleMesh::new();
    if let Some(out) = precise {
        out.push(centroid);
        out.extend_from_slice(&poly);
    }
    for p in std::iter::once(&centroid).chain(poly.iter()) {
        mesh.vertices
            .extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
        let n = radial_normal(p);
        let (nx, ny, nz) = if reversed {
            (-n.x as f32, -n.y as f32, -n.z as f32)
        } else {
            (n.x as f32, n.y as f32, n.z as f32)
        };
        mesh.normals.extend_from_slice(&[nx, ny, nz]);
    }
    let n = poly.len() as u32;
    for i in 0..n {
        mesh.indices.extend_from_slice(&[0, 1 + i, 1 + (i + 1) % n]);
    }

    // Match triangle winding to the (possibly reversed) outward radial.
    for t in mesh.indices.clone().chunks(3) {
        let p = |i: u32| {
            let b = i as usize * 3;
            Point3::new(
                mesh.vertices[b] as f64,
                mesh.vertices[b + 1] as f64,
                mesh.vertices[b + 2] as f64,
            )
        };
        let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
        let nrm = (b - a).cross(c - a);
        if nrm.norm() < 1e-12 {
            continue;
        }
        let mut outward = radial_normal(&centroid);
        if reversed {
            outward = -outward;
        }
        if nrm.dot(outward) < 0.0 {
            for tri in mesh.indices.chunks_mut(3) {
                tri.swap(1, 2);
            }
        }
        break;
    }
    Some(mesh)
}

/// Orient a cylinder strip so triangle normals agree with the (possibly
/// reversed) outward radial direction, by an area-weighted vote over EVERY
/// triangle. Judging by the first non-degenerate triangle alone flipped
/// whole faces: a strip whose rail ends in a slanted connector and a
/// vertical step (the pinch at a crossing cylinder's saddle u-extreme)
/// opens with a folded sliver whose normal points inward, and the strip
/// below a tee's saddle rendered inside-out — every edge open, the union a
/// third of its volume light.
fn orient_strip_outward(
    mesh: &mut TriangleMesh,
    points: &[Point3],
    radial_normal: &dyn Fn(&Point3) -> Vec3,
    reversed: bool,
) {
    let mut vote = 0.0f64;
    for t in mesh.indices.chunks(3) {
        let [a, b, c] = [t[0], t[1], t[2]].map(|i| points[i as usize]);
        let centroid = a + ((b - a) + (c - a)) / 3.;
        vote += (b - a).cross(c - a).dot(radial_normal(&centroid));
    }
    if reversed {
        vote = -vote;
    }
    if vote < 0.0 {
        for tri in mesh.indices.chunks_mut(3) {
            tri.swap(1, 2);
        }
    }
}

/// Ruled tessellation of a cylinder face bounded by two sample chains (a
/// fillet blend or boolean band whose ends may be slanted/wavy cut curves).
///
/// Detection: the loop must decompose into exactly two monotonic runs of
/// cylinder angle (one ascending, one descending — i.e. bottom chain out,
/// top chain back), covering matching angular ranges (within one column,
/// so a pinch column collapsed to a single shared vertex still parses),
/// and at least one chain must be non-planar in `v` — constant-`v`
/// rectangles keep the existing grid path unchanged. Returns `None` when
/// any condition fails.
///
/// Each loop vertex is used verbatim at its own angle (no surface
/// re-evaluation), so the strip's boundary welds exactly against
/// neighboring faces and the twin blend sharing the cut curve; where one
/// chain lacks a column present in the other, its value is interpolated
/// between its own adjacent points.
/// Whether a cylindrical face's outer loop consists of two contiguous rails on
/// distinct planar caps perpendicular to `cyl.axis`, joined by two single
/// non-cap (generator or seam) half-edges.
///
/// Uses translation-invariant surface directions (`Plane::normal_dir × cyl.axis`)
/// and B-rep twin adjacency, so world-coordinate roundoff at large translations
/// cannot misclassify constant-`v` rails as non-flat.
fn perpendicular_planar_caps(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    cyl: &solidgrad_geom::CylinderSurface,
) -> bool {
    let face = &topo.faces[face_id];
    if !face.inner_loops.is_empty() {
        return false;
    }
    let axis = *cyl.axis.as_ref();
    let mut n_gaps = 0u8;
    let mut cap_a: Option<FaceId> = None;
    let mut cap_b: Option<FaceId> = None;
    let mut len_a = 0usize;
    let mut len_b = 0usize;
    for he in topo.loop_half_edges(face.outer_loop) {
        let Some(twin) = topo.half_edges.get(he).and_then(|h| h.twin) else {
            return false;
        };
        let Some(peer) = topo
            .half_edges
            .get(twin)
            .and_then(|h| h.loop_id)
            .and_then(|l| topo.loops.get(l))
            .and_then(|l| l.face)
        else {
            return false;
        };
        let Some(peer_face) = topo.faces.get(peer) else {
            return false;
        };
        let Some(surface) = geom.surfaces.get(peer_face.surface_index) else {
            return false;
        };
        let any = surface.as_any();
        let is_const_v_cap = any
            .downcast_ref::<solidgrad_geom::Plane>()
            .is_some_and(|p| p.normal_dir.as_ref().cross(axis).norm() < 1e-9)
            || any
                .downcast_ref::<solidgrad_geom::ConeSurface>()
                .is_some_and(|c| c.axis.as_ref().cross(axis).norm() < 1e-9)
            || any.downcast_ref::<solidgrad_geom::TorusSurface>().is_some_and(|t| {
                t.axis.as_ref().cross(axis).norm() < 1e-9
                    || (t.axis.as_ref().dot(axis).abs() < 1e-9
                        && (t.minor_radius - cyl.radius).abs() < 1e-8)
            })
            || any
                .downcast_ref::<solidgrad_geom::SphereSurface>()
                .is_some_and(|s| (s.radius - cyl.radius).abs() < 1e-8);
        let cap = is_const_v_cap.then_some(peer);
        match cap {
            None => {
                if n_gaps == 2 {
                    return false;
                }
                n_gaps += 1;
            }
            Some(c) if n_gaps == 1 => {
                if *cap_a.get_or_insert(c) != c {
                    return false;
                }
                len_a += 1;
            }
            Some(c) => {
                if *cap_b.get_or_insert(c) != c {
                    return false;
                }
                len_b += 1;
            }
        }
    }
    n_gaps == 2 && len_a > 0 && len_b > 0 && cap_a != cap_b
}

fn tessellate_ruled_two_chain(
    cyl: &solidgrad_geom::CylinderSurface,
    verts: &[Point3],
    reversed: bool,
    target_segments: u32,
    height_rows: u32,
    aligned_columns: bool,
    crossing_wall: bool,
    guide: Option<solidgrad_geom::TransverseGuide>,
    shallow: bool,
    fixed_blind: bool,
    graph_bore: bool,
    perp_caps: bool,
    rounded_box: bool,
    precise: Option<&mut Vec<Point3>>,
    rulings: Option<&mut Vec<StripSample>>,
) -> Option<TriangleMesh> {
    let l = verts.len();
    if l < 4 {
        return None;
    }

    let axis = *cyl.axis.as_ref();
    let ref_dir = *cyl.ref_dir.as_ref();
    let y_dir = axis.cross(ref_dir);
    let angle_v = |p: &Point3| -> (f64, f64) {
        let d = *p - cyl.center;
        let v = d.dot(axis);
        let u = d.dot(y_dir).atan2(d.dot(ref_dir));
        (u, v)
    };

    // Unwrap loop angles into a continuous sequence and split into
    // monotonic runs. Zero-Δu steps (seam edges, pinch columns) extend the
    // current run.
    let uvs: Vec<(f64, f64)> = verts.iter().map(angle_v).collect();
    let mut unwrapped: Vec<f64> = Vec::with_capacity(l);
    unwrapped.push(uvs[0].0);
    for uv in uvs.iter().skip(1) {
        let prev = *unwrapped.last().unwrap();
        let mut du = (uv.0 - prev).rem_euclid(2.0 * PI);
        if du > PI {
            du -= 2.0 * PI;
        }
        unwrapped.push(prev + du);
    }
    const RUN_EPS: f64 = 1e-9;
    // Steps this small carry no direction: a vertex a neighbouring face
    // T-inserted sits up to chord sag off this cylinder, a few µrad off the
    // column it shares (mirrors `SPIKE_U` in solidgrad-booleans' band
    // parser, which must accept the same loops).
    const SPIKE_U: f64 = 1e-5;
    // On a verified shallow stock strip, the cap and the extremum
    // of the opening are actual stations. Their angular separation
    // can be smaller than the chord-sag allowance above. Preserve
    // its sign when assigning the two rails, including the side panel.
    let direction_eps = if shallow && guide.is_some() { RUN_EPS } else { SPIKE_U };
    // Run boundaries: indices where the direction of travel flips.
    let mut dirs: Vec<i8> = Vec::with_capacity(l - 1);
    for i in 0..l - 1 {
        let du = unwrapped[i + 1] - unwrapped[i];
        dirs.push(if du > direction_eps {
            1
        } else if du < -direction_eps {
            -1
        } else {
            0
        });
    }
    // Collapse zeros into the neighboring run direction.
    let mut run_dir = 0i8;
    let mut flips: Vec<usize> = Vec::new(); // index where a new run starts
    for (i, &d) in dirs.iter().enumerate() {
        if d == 0 {
            continue;
        }
        if run_dir == 0 {
            run_dir = d;
        } else if d != run_dir {
            flips.push(i);
            run_dir = d;
        }
    }
    // Exactly one flip → two runs (the loop closure provides the second
    // flip implicitly). Also require the loop to start at a run boundary
    // modulo zero-steps — if not, rotate the loop so it does.
    if flips.len() != 1 || run_dir == 0 {
        return None;
    }
    // Zero-Δu connector steps before the flip (the vertical edge joining
    // the chains at a shared column, or a collapsed pinch) belong to the
    // second chain; walk the boundary back over them so both chains keep
    // their full angular range.
    let mut split_at = flips[0] + 1; // first vertex of the second run
    while split_at > 1 && (unwrapped[split_at - 1] - unwrapped[split_at - 2]).abs() <= direction_eps {
        split_at -= 1;
    }
    // Above a drill the loop starts on the curved rim. The first
    // cap station extends past the trim extremum, so the angular
    // turn includes that station on the wrong rail. Keep the whole
    // flat cap together to avoid triangles wholly in its plane.
    if guide.is_some() && split_at > 2 && split_at < l
        && uvs[split_at - 1..].iter().all(|q| (q.1 - uvs[split_at].1).abs() < 1e-9)
        && (uvs[split_at - 2].1 - uvs[split_at].1).abs() > 1e-9
    {
        split_at -= 1;
    }
    let chain1: Vec<(f64, f64)> = (0..split_at).map(|i| (unwrapped[i], uvs[i].1)).collect();
    let chain2: Vec<(f64, f64)> = (split_at..l).map(|i| (unwrapped[i], uvs[i].1)).collect();
    if chain1.len() < 2 || chain2.len() < 2 {
        return None;
    }
    // Normalize both chains to ascending u. chain2 walked back, so its
    // unwrapped coordinates descend; reverse it.
    let mut chain_a = chain1;
    let mut chain_b = chain2;
    if chain_a[0].0 > chain_a[chain_a.len() - 1].0 {
        chain_a.reverse();
    }
    if chain_b[0].0 > chain_b[chain_b.len() - 1].0 {
        chain_b.reverse();
    }
    // The two chains' unwrapped frames can be offset by 2π (the second run
    // unwraps continuing from the first); align chain_b's range onto
    // chain_a's by shifting whole turns.
    let shift = ((chain_a[0].0 - chain_b[0].0) / (2.0 * PI)).round() * 2.0 * PI;
    for p in &mut chain_b {
        p.0 += shift;
    }
    let (a0, a1) = (chain_a[0].0, chain_a[chain_a.len() - 1].0);
    let (b0, b1) = (chain_b[0].0, chain_b[chain_b.len() - 1].0);
    // Ranges must agree within roughly one column spacing (a pinch column
    // collapsed into a single shared vertex shortens one chain by a step).
    let span = (a1 - a0).max(b1 - b0);
    if span < RUN_EPS {
        return None;
    }
    // Local refinement around a narrow ligament reduces the mean
    // interval, even at the other end where the partition can still
    // span a full coarse cap chord. The density and winding checks
    // below continue to apply to both rails.
    let transverse_stock = guide.is_some();
    let max_step = if transverse_stock {
        chain_a
            .windows(2)
            .chain(chain_b.windows(2))
            .map(|w| w[1].0 - w[0].0)
            .fold(0.0f64, f64::max)
    } else {
        span / (chain_a.len().min(chain_b.len()) as f64 - 1.0).max(1.0)
    };
    let range_tol = (1.5 * max_step).max(1e-6);
    if (a0 - b0).abs() > range_tol || (a1 - b1).abs() > range_tol {
        return None;
    }

    // Allow one nanometre of tangential mismatch on rounded rims,
    // increasing with the coordinate ulp, up to the same angular
    // limit used above for connector steps. Preserve both rims.
    let world = cyl
        .center
        .x
        .abs()
        .max(cyl.center.y.abs())
        .max(cyl.center.z.abs());
    let linear = (16.0 * f64::EPSILON * world).clamp(1e-6, 1e-5);
    let paired_tol = (linear / cyl.radius.abs().max(1e-12)).clamp(1e-7, SPIKE_U);
    // When topology proves both rails lie on distinct planes perpendicular to
    // the cylinder axis, allow world-coordinate roundoff in axial `v` (still
    // strictly below 1% of wall height). Unproven rails retain the 1e-9 floor.
    let height = (chain_a[0].1 - chain_b[0].1).abs();
    let v_tol = if perp_caps {
        (16.0 * f64::EPSILON * world).min(0.01 * height).max(1e-9)
    } else {
        1e-9
    };

    // Constant-v on both chains → rectangle → grid path.
    let spread = |c: &[(f64, f64)]| {
        let (mn, mx) = c
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), p| (a.min(p.1), b.max(p.1)));
        mx - mn
    };
    // Constant-v SPARSE chains are true rectangles — the grid path renders
    // those smoother (height subdivision, adaptive n). But a DENSE
    // constant-v two-chain loop is a frozen boundary (canonical polyline
    // rings from the boolean pipeline); it must render verbatim or the
    // shell can't conform with the neighboring caps.
    // A narrow clipped sector may have just one chord on each rail.
    // Keep aligned columns at the requested density. A centroid fan
    // would introduce a sample at a moving angle with no rail witness.
    let short_strip = aligned_columns
        && chain_a.len() == chain_b.len()
        && chain_a
            .iter()
            .zip(&chain_b)
            .all(|(a, b)| (a.0 - b.0).abs() <= RUN_EPS)
        && chain_a
            .windows(2)
            .all(|p| p[1].0 - p[0].0 <= 2.0 * PI / target_segments.max(3) as f64 + RUN_EPS);
    if !short_strip
        && spread(&chain_a) < v_tol
        && spread(&chain_b) < v_tol
        && (chain_a.len() <= 4 || chain_b.len() <= 4)
    {
        return None;
    }

    // Union column grid over the overlapping range; each chain contributes
    // its own vertices verbatim and chord-interpolates elsewhere.
    let mut grid: Vec<f64> = chain_a.iter().map(|p| p.0).collect();
    grid.extend(chain_b.iter().map(|p| p.0));
    grid.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    grid.dedup_by(|x, y| (*x - *y).abs() < RUN_EPS);

    // This path reuses the loop's own samples verbatim, which is right
    // only when the loop already carries them at tessellation density.
    // A boolean that splits a neighboring face pushes its new vertices
    // onto this face's END COLUMN; those repeat the rail's last u, so
    // they collapse under the dedup above and the strip can end up a
    // single flat quad spanning the whole blend — the arc gone, the
    // volume with it. Such a loop goes to the grid path, which anchors
    // columns on the arc, subdivides to density, and splits the end
    // columns at their own loop vertices. A miter-trimmed blend (the
    // reason this path exists) has no repeated u and is unaffected.
    let repeats_u = |c: &[(f64, f64)]| c.windows(2).any(|w| (w[1].0 - w[0].0).abs() <= RUN_EPS);
    if repeats_u(&chain_a) || repeats_u(&chain_b) {
        let span_total = (grid[grid.len() - 1] - grid[0]).abs();
        let needed = ((target_segments.max(3) as f64) * span_total / (2.0 * PI)).ceil() as usize;
        if grid.len() - 1 < needed.div_ceil(2) {
            return None;
        }
    }

    let mut mesh = TriangleMesh::new();
    let radial_normal = |p: &Point3| -> Vec3 {
        let d = *p - cyl.center;
        let radial = d - axis * d.dot(axis);
        let n = radial.norm();
        if n < 1e-12 {
            axis
        } else {
            radial / n
        }
    };
    // Original 3D points per chain, ascending-u order to match chain_a/b.
    let pts_of = |start: usize, len: usize, reversed_run: bool| -> Vec<Point3> {
        let mut v: Vec<Point3> = (start..start + len).map(|i| verts[i]).collect();
        if reversed_run {
            v.reverse();
        }
        v
    };
    let a_was_reversed = unwrapped[0] > unwrapped[split_at - 1];
    let b_was_reversed = unwrapped[split_at] > unwrapped[l - 1];
    let pts_a = pts_of(0, split_at, a_was_reversed);
    let pts_b = pts_of(split_at, l - split_at, b_was_reversed);

    // Verbatim rendering is only correct when the loop already carries its
    // arcs at tessellation density. Frozen boolean boundaries do (they are
    // sampled on the sag-bounded canonical grid); sparse sketch/extrude
    // arcs do not — rendering those verbatim loses real volume, so they
    // keep the refining grid path (whose cracks against neighbors are the
    // pre-existing sparse-loop behavior, not a regression).
    {
        // Angle-PAIRED chains (same u columns on both rails — the
        // miter-trimmed blend strips this path was built for) are verbatim-
        // safe at any density: their rails ARE the neighboring faces'
        // curves. Only unpaired chains need the density gate, where
        // verbatim rendering of a sparse rail would lose real volume.
        let u_pair_tol = if perp_caps { paired_tol } else { RUN_EPS.max(1e-7) };
        let paired = chain_a.len() == chain_b.len()
            && chain_a
                .iter()
                .zip(chain_b.iter())
                .all(|(a, b)| (a.0 - b.0).abs() <= u_pair_tol);
        let sag_step = 2.0
            * (1.0 - 5e-3 / cyl.radius.abs().max(1e-6))
                .clamp(-1.0, 1.0)
                .acos();
        let target_step = 2.0 * PI / (target_segments.max(3) as f64);
        // Paired rails (miter-trimmed blend strips whose rails ARE the
        // neighbors' curves) get generous slack — refusing them cracks the
        // blend against its planar neighbors. Unpaired rails must be near
        // render density or verbatim rendering loses real volume (sparse
        // arc-extrusion walls keep the refining grid path).
        let allowed = if paired {
            sag_step.max(target_step) * 3.0
        } else {
            sag_step.max(target_step) * 1.05
        };
        let max_du = |c: &[(f64, f64)]| {
            c.windows(2)
                .map(|w| (w[1].0 - w[0].0).abs())
                .fold(0.0f64, f64::max)
        };
        if max_du(&chain_a) > allowed || max_du(&chain_b) > allowed {
            return None;
        }
    }

    // Zipper triangulation between the two rails, using ONLY the loop's own
    // vertices. The previous column-grid approach interpolated the opposite
    // rail wherever one chain carried a vertex the other lacked (a partial
    // wall split, a pinch column) — inventing a point ON the boundary rail
    // that the neighboring face never emits, i.e. a mesh-level T-junction
    // and a guaranteed seam crack. Marching two pointers and always
    // connecting existing vertices keeps both rails verbatim, so whatever
    // topology conforms to also welds in the mesh.
    // A distant strip can collapse to one f32 display point even when
    // every ruling is distinct. Vote on winding before rounding.
    let mut scratch = Vec::new();
    let points = precise.unwrap_or(&mut scratch);
    let mut push_vert = |p: &Point3| -> u32 {
        let idx = (mesh.vertices.len() / 3) as u32;
        points.push(*p);
        mesh.vertices
            .extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
        let n = radial_normal(p);
        let (nx, ny, nz) = if reversed {
            (-n.x as f32, -n.y as f32, -n.z as f32)
        } else {
            (n.x as f32, n.y as f32, n.z as f32)
        };
        mesh.normals.extend_from_slice(&[nx, ny, nz]);
        idx
    };
    // Paired constant-height rails — a plain rectangle in (u, v) whose rims
    // carry shared arc samples (a fillet blend between two corner spheres)
    // — get the requested height subdivision, as the grid path would have
    // given them. Columns at equal u on a cylinder are rulings, so the row
    // points interpolate exactly onto the surface; the rails stay verbatim.
    let flat = |c: &[(f64, f64)]| c.iter().all(|p| (p.1 - c[0].1).abs() < v_tol);
    let rows = height_rows.max(1) as usize;
    let paired_flat = pts_a.len() == pts_b.len()
        && chain_a.len() == chain_b.len()
        // A periodic wall in a trimmed graph has matching
        // generators even on a curved roof. Interpolate both moving
        // endpoints so the row count survives edits through zero lift.
        && (graph_bore || (flat(&chain_a) && flat(&chain_b)))
        && chain_a
            .iter()
            .zip(chain_b.iter())
            .all(|(a, b)| (a.0 - b.0).abs() <= paired_tol);
    if rows > 1 && paired_flat {
        // Keep the straight generators at the ends of an open strip
        // unsplit, just like the grid path. Its planar neighbours use
        // one edge. A closed strip has no such boundary.
        let open = (pts_a[0] - pts_a[pts_a.len() - 1]).norm() > 1e-9;
        // Keep both shared quarter arcs and both straight generators
        // untouched. Place the middle samples halfway between consecutive
        // azimuths. The resulting triangles follow curvature more closely
        // than two rows using identical chords, with one extra vertex.
        if rounded_box && open && rows == 2 {
            let lo: Vec<_> = pts_a.iter().map(&mut push_vert).collect();
            let hi: Vec<_> = pts_b.iter().map(&mut push_vert).collect();
            let mut prev = None;
            for i in 0..lo.len() - 1 {
                let ray = (radial_normal(&pts_a[i]) + radial_normal(&pts_a[i+1])).normalize();
                let mid = push_vert(&(cyl.center + ray * cyl.radius));
                mesh.indices.extend([lo[i], lo[i+1], mid, hi[i], mid, hi[i+1]]);
                if let Some(last) = prev {
                    mesh.indices.extend([last, lo[i], mid, last, mid, hi[i]]);
                } else {
                    mesh.indices.extend([lo[i], mid, hi[i]]);
                }
                prev = Some(mid);
            }
            let j = lo.len()-1;
            mesh.indices.extend([lo[j], hi[j], prev?]);
            orient_strip_outward(&mut mesh, points, &radial_normal, reversed);
            return Some(mesh);
        }
        let mut grid_rows: Vec<Vec<u32>> = Vec::with_capacity(rows + 1);
        for k in 0..=rows {
            let t = k as f64 / rows as f64;
            let row = pts_a
                .iter()
                .zip(pts_b.iter())
                .enumerate()
                .map(|(i, (a, b))| {
                    if open && k > 0 && k < rows && (i == 0 || i + 1 == pts_a.len()) {
                        return grid_rows[0][i];
                    }
                    let p = if k == 0 {
                        *a
                    } else if k == rows {
                        *b
                    } else {
                        *a + (*b - *a) * t
                    };
                    push_vert(&p)
                })
                .collect();
            grid_rows.push(row);
        }
        if let Some(samples) = rulings {
            for k in 1..rows {
                for i in 0..grid_rows[k].len() {
                    let (a, mid, b) = (grid_rows[0][i], grid_rows[k][i], grid_rows[rows][i]);
                    if mid != a && mid != b {
                        samples.push(StripSample::Generator(mid, a, b, k as f64 / rows as f64));
                    }
                }
            }
        }
        for k in 0..rows {
            let (lo, hi) = (&grid_rows[k], &grid_rows[k + 1]);
            for c in 0..lo.len() - 1 {
                if lo[c] != hi[c] {
                    mesh.indices.extend_from_slice(&[lo[c], lo[c + 1], hi[c]]);
                }
                if lo[c + 1] != hi[c + 1] {
                    mesh.indices
                        .extend_from_slice(&[lo[c + 1], hi[c + 1], hi[c]]);
                }
            }
        }
        orient_strip_outward(&mut mesh, points, &radial_normal, reversed);
        return Some(mesh);
    }
    let ia: Vec<u32> = pts_a.iter().map(&mut push_vert).collect();
    let ib: Vec<u32> = pts_b.iter().map(&mut push_vert).collect();
    // The zipper is only a triangulation while every triangle it emits
    // winds the same way in the unrolled (arc length, height) plane. That
    // holds for rails of moderate slope, not for one that turns vertical:
    // the wall below a cross bore is bounded above by the bore's lower
    // half-ellipse, whose limbs run along the rulings, and a rim vertex
    // just inside the limb gets fanned to limb samples it cannot see —
    // overlapping, inside-out slivers (black facets beside the open-fusor
    // gauge port). Such a strip is left to the general trimmed path.
    let radius = cyl.radius.abs();
    let signed_area = |p: (f64, f64), q: (f64, f64), r: (f64, f64)| {
        radius * ((q.0 - p.0) * (r.1 - p.1) - (r.0 - p.0) * (q.1 - p.1))
    };
    // On a clipped sector the floor and cap can have different angular
    // grids. Compare the midpoints of the two candidate intervals so the
    // shorter diagonal wins in the unrolled strip. Comparing only the next
    // endpoints flips nonplanar quads when the two grids cross at a sample.
    let refined = |c: &[(f64, f64)]| {
        // A bisected interval is half its neighbour's width. Compare
        // intervals on the cap itself, independently of the drill.
        flat(c) && c.windows(3).any(|w| {
            let a = w[1].0 - w[0].0;
            let b = w[2].0 - w[1].0;
            a.min(b) < 0.75 * a.max(b)
        })
    };
    // The partition uses the widest opening in the refinement level.
    // Order diagonals once per level. Keep the actual angles for all geometry
    // and orientation tests, including the winding guard below.
    let graded = guide.and_then(|g| {
        let cap = if refined(&chain_a) {
            &chain_a
        } else if refined(&chain_b) {
            &chain_b
        } else {
            return None;
        };
        let pitch = cap.windows(2).map(|w| w[1].0 - w[0].0)
            .filter(|du| *du > RUN_EPS).reduce(f64::min)?;
        Some(g.midpoint(pitch))
    });
    let ordering = graded.or_else(|| {
        let g = guide?;
        let (cap, trim) = match (flat(&chain_a), flat(&chain_b)) {
            (true, false) => (&chain_a, [b0, b1]),
            (false, true) => (&chain_b, [a0, a1]),
            _ => return None,
        };
        let n = cap.len();
        let start = 0.5 * (cap[0].0 + cap[1].0);
        let end = 0.5 * (cap[n - 1].0 + cap[n - 2].0);
        g.bracket(start, end, trim)
    });
    let project_a = ordering.filter(|_| !flat(&chain_a));
    let project_b = ordering.filter(|_| !flat(&chain_b));
    let midpoint = |chain: &[(f64, f64)], i: usize, guide: Option<solidgrad_geom::TransverseGuide>| {
        let u = |i: usize| guide.map_or(chain[i].0, |g| g.order(chain[i].0));
        u(i) + u(i + 1)
    };
    let advance_first = |i: usize, j: usize| {
        // At the outermost cap intervals the physical tip determines
        // which triangles can see the steep end of the opposite rail.
        // With a fixed cap grid, use the bracket at the tips too.
        // Switching back to physical angles there can flip diagonals
        // on a lateral edit. The visibility pass below still checks folds.
        if !fixed_blind && graded.is_none() && ordering.is_some() {
            let (k, n) = if project_a.is_some() { (j, chain_b.len()) } else { (i, chain_a.len()) };
            if k == 0 || k + 2 == n {
                return midpoint(&chain_a, i, None) <= midpoint(&chain_b, j, None) + 2. * RUN_EPS;
            }
        }
        // A moving drill station can cross a cap station even in
        // the middle of a strip. At a centered cut the seam of the
        // stock is aligned with the highest and lowest drill samples.
        // Compare interval centers on uniform caps too. Graded caps
        // keep using the reference geometry for this comparison.
        // The mutual trim can pass a station on the outer opening
        // at a regular, centered two-ring crossing.
        if aligned_columns || transverse_stock || crossing_wall {
            midpoint(&chain_a, i, project_a) <= midpoint(&chain_b, j, project_b) + 2.0 * RUN_EPS
        } else if perp_caps && paired_flat {
            // Every column on the two perpendicular planar caps is paired
            // within `paired_tol`. Step in column order so world-coordinate
            // roundoff in `u` cannot flip diagonals on a single-row wall.
            i <= j
        } else {
            // Paired generators have equal longitudes. An edit can
            // reverse their last-bit order without moving the column.
            chain_a[i + 1].0 <= chain_b[j + 1].0 + RUN_EPS
        }
    };
    // On a cylinder split by a hollow stock, either end generator
    // may carry the two cavity heights. Keep the opposite zipper
    // vertex off that generator until all its subedges are connected.
    let aligned_columns = aligned_columns || repeats_u(&chain_a) || repeats_u(&chain_b);
    let (mut most_positive, mut most_negative) = (0.0f64, 0.0f64);
    let (mut i, mut j) = (0usize, 0usize);
    // A fixed diagonal can span several cap pitches as the drill tip
    // travels across the level. On the locally refined part of the
    // cap, bisect interior cross edges on the cylinder in (u, v).
    // Only the fixed cap intervals decide which edges to subdivide.
    // Leave the rest of the strip and both end edges untouched.
    let cap_first = flat(&chain_a);
    let cap = if cap_first { &chain_a } else { &chain_b };
    // A shallow pocket has little volume change on a radius edit.
    // Tangential motion across long stock triangles can dominate it.
    // Bisect every interior cross edge between the cap and opening
    // on those strips, retaining the original boundary on both rails.
    let full_strip = shallow && ordering.is_some() && graded.is_none();
    let bisect = (graded.is_some() || full_strip) && (cap_first != flat(&chain_b));
    let coarse = cap.windows(2).map(|w| w[1].0 - w[0].0).fold(0.0, f64::max);
    let local = |k: usize| {
        (k > 0 && cap[k].0 - cap[k - 1].0 < 0.75 * coarse)
            || (k + 1 < cap.len() && cap[k + 1].0 - cap[k].0 < 0.75 * coarse)
    };
    let mut previous = None;
    let mut interior = Vec::new();
    while i + 1 < ia.len() || j + 1 < ib.len() {
        let advance_a = if i + 1 >= ia.len() {
            false
        } else if j + 1 >= ib.len() {
            true
        } else if aligned_columns && i == 0 && j == 0
            && (chain_a[0].0 - chain_b[0].0).abs() <= RUN_EPS
        {
            // An end generator can contain a floor vertex. Step off
            // its column on the opposite rail before fanning to it.
            if (chain_b[1].0 - chain_b[0].0).abs() <= RUN_EPS {
                true
            } else if (chain_a[1].0 - chain_a[0].0).abs() <= RUN_EPS {
                false
            } else {
                advance_first(0, 0)
            }
        } else if aligned_columns && (a1 - b1).abs() <= RUN_EPS
            && (chain_a[i + 1].0 - a1).abs() <= RUN_EPS
            && (chain_b[j + 1].0 - b1).abs() <= RUN_EPS
        {
            // At the far end complete the split column first, with
            // the opposite vertex still one column inside the strip.
            (chain_a[i].0 - a1).abs() <= RUN_EPS ||
                ((chain_b[j].0 - b1).abs() > RUN_EPS && j + 2 == ib.len())
        } else {
            advance_first(i, j)
        };
        let (a, b, c, area) = if advance_a {
            i += 1;
            (ia[i - 1], ia[i], ib[j], signed_area(chain_a[i - 1], chain_a[i], chain_b[j]))
        } else {
            j += 1;
            (ib[j - 1], ib[j], ia[i], signed_area(chain_a[i], chain_b[j], chain_b[j - 1]))
        };
        if bisect {
            let next = if (i + 1 == ia.len() && j + 1 == ib.len())
                || (!full_strip && !local(if cap_first { i } else { j }))
            {
                None
            } else {
                let (p, q) = (pts_a[i], pts_b[j]);
                let mid = p + (q - p) * 0.5;
                let center = cyl.center + axis * (mid - cyl.center).dot(axis);
                let node = push_vert(&(center + radial_normal(&mid) * radius));
                interior.push(StripSample::HelixMidpoint(node, ia[i], ib[j]));
                Some(node)
            };
            // The old cross edge is a-c, the new one b-c. Never split
            // a terminal edge shared with a neighbouring stock patch.
            let mut emit = |x, y, z| {
                mesh.indices.extend(if advance_a { [x, y, z] } else { [x, z, y] });
            };
            match (previous, next) {
                (Some(m), Some(n)) => {
                    emit(a, b, n);
                    emit(a, n, m);
                    emit(m, n, c);
                }
                (Some(m), None) => {
                    emit(a, b, m);
                    emit(m, b, c);
                }
                (None, Some(n)) => {
                    emit(a, b, n);
                    emit(a, n, c);
                }
                (None, None) => emit(a, b, c),
            }
            previous = next;
        } else {
            mesh.indices.extend(if advance_a { [a, b, c] } else { [c, b, a] });
        }
        most_positive = most_positive.max(area);
        most_negative = most_negative.min(area);
    }
    let _ = grid;
    // Rounding-level areas of either sign are collinear runs, not folds.
    // A steep rim close to a flat cap may hide the preferred
    // diagonal. Keep both boundary chains verbatim. For each rim
    // segment find the rightmost visible cap station from which the
    // remaining segments can still be triangulated in order.
    let folded = most_positive.min(-most_negative) > 1e-9 * most_positive.max(-most_negative);
    if folded && graded.is_none() && ordering.is_some() {
        // Visibility can force a different triangulation near a stock
        // end. Discard all midpoint recipes and samples before using
        // the original rails. No unused vertices may enter the plan.
        if !interior.is_empty() {
            let n = ia.len() + ib.len();
            mesh.vertices.truncate(3 * n);
            mesh.normals.truncate(3 * n);
            points.truncate(points.len() - interior.len());
            interior.clear();
        }
        let (trim, it, ic) = if cap_first {
            (&chain_b, &ib, &ia)
        } else {
            (&chain_a, &ia, &ib)
        };
        let side = (trim[0].1 - cap[0].1).signum();
        if !trim.iter().all(|p| (p.1 - cap[0].1) * side > 0.) {
            return None;
        }
        let visible = |i: usize, j: usize| {
            if signed_area(trim[i], trim[i + 1], cap[j]) * side >= 0. {
                return false;
            }
            let [a, b, c] = [it[i], it[i + 1], ic[j]].map(|k| points[k as usize]);
            let normal = (b - a).cross(c - a) * -side;
            [a, b, c].iter().all(|p| normal.dot(radial_normal(p)) > 0.)
        };
        let mut limit = vec![0; trim.len() - 1];
        let mut j = cap.len() - 1;
        for i in (0..limit.len()).rev() {
            while !visible(i, j) {
                j = j.checked_sub(1)?;
            }
            limit[i] = j;
        }
        // Keep the preferred ordering wherever feasible. There is
        // always a visible choice at limit[i] by construction.
        mesh.indices.clear();
        let mut j = 0;
        for (i, last) in limit.into_iter().enumerate() {
            let prefer_cap = |j| {
                if cap_first {
                    advance_first(j, i)
                } else {
                    !advance_first(i, j)
                }
            };
            while j < last && (prefer_cap(j) || !visible(i, j)) {
                mesh.indices.extend([ic[j], ic[j + 1], it[i]]);
                j += 1;
            }
            mesh.indices.extend([it[i], ic[j], it[i + 1]]);
        }
        while j + 1 < ic.len() {
            mesh.indices.extend([ic[j], ic[j + 1], *it.last()?]);
            j += 1;
        }
    } else if folded {
        return None;
    }

    if let Some(samples) = rulings {
        samples.extend(interior);
    }
    orient_strip_outward(&mut mesh, points, &radial_normal, reversed);

    Some(mesh)
}

/// Neighbour-owned points on this spherical face's boundary arcs.
///
/// Where a fillet blend meets its corner sphere, the shared boundary is
/// a GREAT circle of that sphere. A boolean samples that arc densely on
/// the cylinder side (its split writes the samples into the cylinder's
/// loop) but leaves the sphere patch holding only its corner vertices,
/// so the two sides tessellate the same arc at different densities and
/// the seam zippers open. Walk each boundary edge and pull in any vertex
/// that lies on the great arc between its endpoints — an exact test, so
/// unrelated geometry can't be swept in.
fn sphere_boundary_with_neighbors(
    topo: &Topology,
    sphere: &solidgrad_geom::SphereSurface,
    loop_verts: &[Point3],
) -> Vec<Point3> {
    let center = sphere.center;
    let radius = sphere.radius.abs();
    if radius < 1e-9 || loop_verts.len() < 3 {
        return loop_verts.to_vec();
    }
    let tol = (radius * 1e-6).max(1e-9);
    let ang_tol = (tol / radius).max(1e-9);

    let candidates: Vec<Point3> = {
        let mut seen: Vec<Point3> = Vec::new();
        for (_, he) in &topo.half_edges {
            if he.loop_id.is_none() {
                continue;
            }
            let p = topo.vertices[he.origin].point;
            if ((p - center).norm() - radius).abs() > tol {
                continue;
            }
            if !seen.iter().any(|q| (*q - p).norm() <= tol) {
                seen.push(p);
            }
        }
        seen
    };
    if candidates.is_empty() {
        return loop_verts.to_vec();
    }

    let mut out: Vec<Point3> = Vec::with_capacity(loop_verts.len());
    for i in 0..loop_verts.len() {
        let a = loop_verts[i];
        let b = loop_verts[(i + 1) % loop_verts.len()];
        out.push(a);
        let (da, db) = (a - center, b - center);
        let n = da.cross(db);
        if n.norm() < 1e-12 {
            continue;
        }
        let n = n.normalize();
        let (ua, ub) = (da.normalize(), db.normalize());
        let total = ua.dot(ub).clamp(-1.0, 1.0).acos();
        if total < ang_tol {
            continue;
        }
        let mut hits: Vec<(f64, Point3)> = Vec::new();
        for p in &candidates {
            let dp = *p - center;
            if dp.dot(n).abs() > tol {
                continue; // off the great circle's plane
            }
            let up = dp.normalize();
            let ta = ua.dot(up).clamp(-1.0, 1.0).acos();
            let tb = up.dot(ub).clamp(-1.0, 1.0).acos();
            if (ta + tb - total).abs() > ang_tol * 10.0 || ta <= ang_tol || tb <= ang_tol {
                continue; // not strictly between a and b on this arc
            }
            hits.push((ta, *p));
        }
        hits.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));
        for (_, p) in hits {
            out.push(p);
        }
    }
    out
}

/// A latitude grid preserves the material fraction between the trimmed
/// meridians. This also keeps fixed-angle corners stable under resizing
/// instead of independently remeshing their interior at each radius.
fn rolling_corner_grid(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[id];
    let s = geom.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<solidgrad_geom::SphereSurface>()?;
    if topo.loop_len(face.outer_loop) != 3 || !face.inner_loops.is_empty() {
        return None;
    }
    let axis = *s.axis.as_ref();
    let mut equator = Vec::new();
    let mut pole = None;
    let sphere_ang_tol = (16.0 * f64::EPSILON * s.center.coords().norm() / s.radius.abs().max(1e-6))
        .min(1e-5)
        .max(1e-9);
    for he in topo.loop_half_edges(face.outer_loop) {
        let twin = topo.half_edges[he].twin?;
        let other = topo.loops[topo.half_edges[twin].loop_id?].face?;
        let surface = geom.surfaces[topo.faces[other].surface_index].as_ref();
        let p = topo.vertices[topo.half_edges[he].origin].point;
        let q = topo.vertices[topo.half_edge_dest(he)].point;
        if !s.contact_arc(surface, p, q) {
            return None;
        }
        let dir = (p - s.center).normalize();
        if dir.dot(axis).abs() < sphere_ang_tol {
            equator.push(dir);
        } else if dir.cross(axis).norm() < sphere_ang_tol {
            pole = Some(dir);
        } else {
            return None;
        }
    }
    let &[x, end] = equator.as_slice() else {
        return None;
    };
    let z = pole?;
    let theta = x.cross(end).norm().atan2(x.dot(end));
    if theta < 1e-7 || theta > PI - 1e-7 {
        return None;
    }
    let y = (end - x * x.dot(end)).normalize();
    let n = params.circle_segments_for_radius(s.radius);
    let col_slack = (8.0 * f64::EPSILON * s.center.coords().norm() * n as f64
        / (2.0 * PI * s.radius.abs().max(1e-6)))
        .clamp(1e-9, 1e-3);
    let cols = (theta * n as f64 / (2. * PI) - col_slack).ceil().max(1.) as usize;
    let rows = n.div_ceil(4) as usize;
    let mut mesh = TriangleMesh::new();
    let mut scratch = Vec::new();
    let points = precise.unwrap_or(&mut scratch);
    let mut add = |d: Vec3| {
        let p = s.center + d * s.radius;
        points.push(p);
        let normal = if reversed { -d } else { d };
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals
            .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
    };
    add(z);
    for j in 1..=rows {
        let phi = PI * 0.5 * j as f64 / rows as f64;
        for i in 0..=cols {
            let u = theta * i as f64 / cols as f64;
            add(z * phi.cos() + (x * u.cos() + y * u.sin()) * phi.sin());
            if i == 0 {
                continue;
            }
            let b = (1 + (j - 1) * (cols + 1) + i) as u32;
            if j == 1 {
                mesh.indices.extend([0, b - 1, b]);
            } else {
                let a = b - (cols + 1) as u32;
                mesh.indices.extend([a - 1, b - 1, b, a - 1, b, a]);
            }
        }
    }
    orient_strip_outward(
        &mut mesh,
        points,
        &|p| (*p - s.center).normalize(),
        reversed,
    );
    Some(mesh)
}

/// Tessellate a spherical face.
/// Uses a single vertex at each pole to avoid normal computation artifacts.
/// For split caps (from boolean operations), uses boundary-aware tessellation.
fn tessellate_spherical_face(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    spherical_face_grid(topo, geom, face_id, params, reversed, None)
}

// A full sphere has two degenerate pole edges and a repeated meridian.
// A trimmed spherical quadrilateral must keep its own frame.
fn is_sphere_seam(topo: &Topology, face_id: FaceId) -> bool {
    let face = &topo.faces[face_id];
    let ring = face.outer_loop;
    face.inner_loops.is_empty()
        && topo.loop_len(ring) == 4
        && topo.loop_half_edges(ring).all(|he| {
            topo.half_edges[he]
                .twin
                .and_then(|t| topo.half_edges[t].loop_id)
                == Some(ring)
        })
}

fn spherical_face_grid(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];

    if let Some(mesh) = rolling_corner_grid(topo, geom, face_id, params, reversed, precise.as_deref_mut()) {
        return mesh;
    }

    // Count edges in the face loop to detect split caps
    let loop_verts: Vec<Point3> = loop_points(topo, geom, face.outer_loop, params);

    // A patch with holes (a sphere a box trims on several sides: each
    // disjoint cut circle punches one) has no single pole to ring from.
    if !face.inner_loops.is_empty() {
        if let Some(sph) = surface
            .as_any()
            .downcast_ref::<solidgrad_geom::SphereSurface>()
        {
            let mut loops = vec![loop_verts.clone()];
            for &l in &face.inner_loops {
                loops.push(loop_points(topo, geom, l, params));
            }
            if let Some(mesh) = tessellate_spherical_region(sph, &loops, params, reversed) {
                return mesh;
            }
        }
    }

    // A normal closed-sphere B-rep has exactly 4 edges (seam cycle).
    // Faces with 3 or >4 loop vertices are partial spherical caps —
    // either boolean-split caps or fillet vertex-blend patches — and
    // should be tessellated as a bounded cap, not a full sphere.
    if loop_verts.len() == 3 || loop_verts.len() > 4 {
        // Adopt whatever the neighbours sampled on the shared arcs
        // before tessellating, so both sides of every seam agree.
        let enriched = match surface
            .as_any()
            .downcast_ref::<solidgrad_geom::SphereSurface>()
        {
            Some(sph) => sphere_boundary_with_neighbors(topo, sph, &loop_verts),
            None => loop_verts.clone(),
        };
        return tessellate_spherical_cap(surface.as_ref(), &enriched, params, reversed);
    }

    // An untrimmed sphere is invariant to frame rotation. Use the same
    // world-space grid for fresh captures as for transported samples.
    let canonical;
    let surface: &dyn solidgrad_geom::Surface = match surface
        .as_any()
        .downcast_ref::<solidgrad_geom::SphereSurface>(
    ) {
        Some(s) if is_sphere_seam(topo, face_id) => {
            canonical = solidgrad_geom::SphereSurface::with_center(s.center, s.radius);
            &canonical
        }
        _ => surface.as_ref(),
    };
    let sphere_radius = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::SphereSurface>()
        .map(|s| s.radius.abs().max(1e-6));
    let (n_lon, n_lat) = if let Some(r) = sphere_radius {
        (
            params.circle_segments_for_radius(r) as usize,
            params.latitude_segments_for_radius(r) as usize,
        )
    } else {
        (
            params.circle_segments as usize,
            params.latitude_segments as usize,
        )
    };

    // On a closed sphere the longest edge spans both coordinates.
    // Its central angle is at most hypot(du, dv). Budget half the
    // squared angle to each direction after sizing the base circle.
    let (n_lon, n_lat) = if is_sphere_seam(topo, face_id)
        && (params.chord_tolerance.is_some() || params.angular_tolerance.is_some())
    {
        let n = (n_lon as f64 * std::f64::consts::SQRT_2).ceil() as usize;
        let n = n.min(EXPLICIT_SEG_CEIL as usize);
        (n, n_lat.max(n.div_ceil(2)))
    } else {
        (n_lon, n_lat)
    };

    let mut mesh = TriangleMesh::new();

    // Helper to push a normal
    let push_normal = |mesh: &mut TriangleMesh, normal: Vec3, reversed: bool| {
        let (nx, ny, nz) = if reversed {
            (-normal.x as f32, -normal.y as f32, -normal.z as f32)
        } else {
            (normal.x as f32, normal.y as f32, normal.z as f32)
        };
        mesh.normals.extend_from_slice(&[nx, ny, nz]);
    };

    // South pole - single vertex (index 0)
    let south_uv = Point2::new(0.0, -PI / 2.0);
    let south = surface.evaluate(south_uv);
    if let Some(points) = precise.as_mut() {
        points.push(south);
    }
    mesh.vertices.push(south.x as f32);
    mesh.vertices.push(south.y as f32);
    mesh.vertices.push(south.z as f32);
    push_normal(&mut mesh, *surface.normal(south_uv), reversed);

    // Middle latitude bands (j = 1 to n_lat - 1)
    for j in 1..n_lat {
        let v = -PI / 2.0 + PI * (j as f64 / n_lat as f64);
        for i in 0..=n_lon {
            let u = 2.0 * PI * (i as f64 / n_lon as f64);
            let uv = Point2::new(u, v);
            let pt = surface.evaluate(uv);
            if let Some(points) = precise.as_mut() {
                points.push(pt);
            }
            mesh.vertices.push(pt.x as f32);
            mesh.vertices.push(pt.y as f32);
            mesh.vertices.push(pt.z as f32);
            push_normal(&mut mesh, *surface.normal(uv), reversed);
        }
    }

    // North pole - single vertex (last index)
    let north_uv = Point2::new(0.0, PI / 2.0);
    let north = surface.evaluate(north_uv);
    if let Some(points) = precise.as_mut() {
        points.push(north);
    }
    mesh.vertices.push(north.x as f32);
    mesh.vertices.push(north.y as f32);
    mesh.vertices.push(north.z as f32);
    push_normal(&mut mesh, *surface.normal(north_uv), reversed);

    let south_idx = 0u32;
    let north_idx = mesh.num_vertices() as u32 - 1;
    let stride = (n_lon + 1) as u32;

    // South pole triangles (fan from south pole to first latitude band)
    let first_band_start = 1u32;
    for i in 0..n_lon {
        let v1 = first_band_start + i as u32;
        let v2 = first_band_start + (i + 1) as u32;
        if reversed {
            mesh.indices.extend_from_slice(&[south_idx, v1, v2]);
        } else {
            mesh.indices.extend_from_slice(&[south_idx, v2, v1]);
        }
    }

    // Middle bands (quads between latitude bands)
    for j in 0..(n_lat - 2) {
        let band_start = 1 + j as u32 * stride;
        let next_band_start = band_start + stride;
        for i in 0..n_lon {
            let bl = band_start + i as u32;
            let br = band_start + (i + 1) as u32;
            let tl = next_band_start + i as u32;
            let tr = next_band_start + (i + 1) as u32;

            if reversed {
                mesh.indices.extend_from_slice(&[bl, tl, br]);
                mesh.indices.extend_from_slice(&[br, tl, tr]);
            } else {
                mesh.indices.extend_from_slice(&[bl, br, tl]);
                mesh.indices.extend_from_slice(&[br, tr, tl]);
            }
        }
    }

    // North pole triangles (fan from last latitude band to north pole)
    let last_band_start = 1 + (n_lat - 2) as u32 * stride;
    for i in 0..n_lon {
        let v1 = last_band_start + i as u32;
        let v2 = last_band_start + (i + 1) as u32;
        if reversed {
            mesh.indices.extend_from_slice(&[north_idx, v2, v1]);
        } else {
            mesh.indices.extend_from_slice(&[north_idx, v1, v2]);
        }
    }

    mesh
}

/// Lawson flips toward the planar Delaunay triangulation of `tris` (CCW
/// in `uv`), never flipping a `boundary` edge or creating an inverted
/// triangle.
fn delaunay_flip(
    tris: &mut [[u32; 3]],
    uv: &[(f64, f64)],
    boundary: &std::collections::HashSet<(u32, u32)>,
) {
    delaunay_flip_core(tris, uv, boundary, None, false);
}

/// [`delaunay_flip`] for a stereographic chart of a sphere, with the
/// in-circle test asked of the sphere itself.
///
/// The chart's disc through `a b c` is the cap their plane cuts off on the
/// side AWAY from the projection pole, so `d` is inside the circumcircle
/// exactly when the plane separates it from the pole (`pole`, a point on
/// the sphere) — a test on well-conditioned 3-D coordinates. The
/// planar test is the same statement (the projection maps circles to
/// circles) but its tolerance scales with the quad's planar extent, and a
/// chart centred on a pinprick hole is thousands of units across at the rim
/// with the whole rest of the sphere inside a few dozen: every quad that
/// touches the rim fell under the tolerance and was never flipped, leaving
/// rim vertices wired to points on the far side of the ball.
fn delaunay_flip_on_sphere(
    tris: &mut [[u32; 3]],
    uv: &[(f64, f64)],
    boundary: &std::collections::HashSet<(u32, u32)>,
    pts: &[Point3],
    pole: Point3,
) {
    delaunay_flip_core(tris, uv, boundary, Some((pts, pole)), false);
}

fn delaunay_flip_core(
    tris: &mut [[u32; 3]],
    uv: &[(f64, f64)],
    boundary: &std::collections::HashSet<(u32, u32)>,
    sphere: Option<(&[Point3], Point3)>,
    breadth_first: bool,
) {
    use std::collections::HashMap;
    let key = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };
    let orient = |t: &[u32; 3]| -> f64 {
        let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
        (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
    };
    let in_circle = |a: (f64, f64), b: (f64, f64), c: (f64, f64), d: (f64, f64)| -> f64 {
        let (adx, ady) = (a.0 - d.0, a.1 - d.1);
        let (bdx, bdy) = (b.0 - d.0, b.1 - d.1);
        let (cdx, cdy) = (c.0 - d.0, c.1 - d.1);
        (adx * adx + ady * ady) * (bdx * cdy - cdx * bdy)
            - (bdx * bdx + bdy * bdy) * (adx * cdy - cdx * ady)
            + (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady)
    };
    // Edge → incident triangles, kept up to date across flips, and a work
    // stack of edges to (re)check. Rebuilding the map once per sweep cost
    // O(sweeps × edges): a bisected 20k-triangle B-spline face needs ~100
    // sweeps to settle, which made a 385-face FreeCAD part take minutes.
    // The stack only revisits the four edges around each flip.
    let mut edges: HashMap<(u32, u32), Vec<usize>> = HashMap::with_capacity(tris.len() * 2);
    for (t, tri) in tris.iter().enumerate() {
        for k in 0..3 {
            edges
                .entry(key(tri[k], tri[(k + 1) % 3]))
                .or_default()
                .push(t);
        }
    }
    let mut stack: Vec<(u32, u32)> = edges.keys().copied().collect();
    stack.sort_unstable(); // deterministic result regardless of hash order
    // With densely sampled rings, exhausting a depth-first
    // budget near one ring can leave another ring's original earcut
    // bridges untouched. Process the initial edges before revisits.
    let mut work = std::collections::VecDeque::from(stack);
    let mut budget = 50 * tris.len() + 1000;
    while let Some(e) = work.pop_back() {
        if budget == 0 {
            break;
        }
        budget -= 1;
        let Some(ts) = edges.get(&e) else { continue };
        if ts.len() != 2 || boundary.contains(&e) {
            continue;
        }
        let (i0, i1) = (ts[0], ts[1]);
        let (t0, t1) = (tris[i0], tris[i1]);
        // t0 = (a, b, c) CCW with the shared edge a→b; d opposite in t1.
        let Some(r) = (0..3).find(|&k| key(t0[k], t0[(k + 1) % 3]) == e) else {
            continue;
        };
        let (a, b, c) = (t0[r], t0[(r + 1) % 3], t0[(r + 2) % 3]);
        let Some(&d) = t1.iter().find(|&&v| v != a && v != b) else {
            continue;
        };
        let p = |v: u32| uv[v as usize];
        // The tolerance must not depend on which diagonal is current, or
        // four co-circular points (every cell of the seed grid) flip back
        // and forth. Scale by the quad's extent, which both diagonals share.
        let scale = {
            let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
            for q in [p(a), p(b), p(c), p(d)] {
                lo = [lo[0].min(q.0), lo[1].min(q.1)];
                hi = [hi[0].max(q.0), hi[1].max(q.1)];
            }
            ((hi[0] - lo[0]) + (hi[1] - lo[1])).powi(4).max(1e-300)
        };
        let wants_flip = match sphere {
            Some((pts, pole)) => {
                let (a3, b3, c3, d3) = (
                    pts[a as usize],
                    pts[b as usize],
                    pts[c as usize],
                    pts[d as usize],
                );
                let mut n = (b3 - a3).cross(c3 - a3);
                if n.dot(pole - a3) > 0.0 {
                    n = -n;
                }
                let reach = (pole - a3).norm();
                // Across the plane from the pole by more than rounding,
                // relative to the triangle and the ball — the same either
                // way round, so four co-circular points do not flip back
                // and forth.
                n.dot(d3 - a3) > 1e-10 * n.norm() * reach
            }
            None => in_circle(p(a), p(b), p(c), p(d)) > 1e-10 * scale,
        };
        if !wants_flip {
            continue;
        }
        let n0 = [c, a, d];
        let n1 = [d, b, c];
        // Strictly convex quads only, with a floor relative to the quad:
        // when `a` (or `b`) sits ON the segment c–d — a bisection midpoint
        // on the edge it halved — the new triangle is collinear, and its
        // signed area is rounding noise that passes a bare `> 0` test half
        // the time. Lifted onto a cylinder those zero-area triangles get
        // arbitrary normals (black facets, "folded" edges on the open-fusor
        // chamber wall around its port holes).
        let min_area = 1e-9 * scale.sqrt();
        if orient(&n0) <= min_area || orient(&n1) <= min_area {
            continue;
        }
        tris[i0] = n0;
        tris[i1] = n1;
        // Re-point the adjacency: a-b disappears, c-d appears; b-c moves
        // from t0 to t1 and a-d from t1 to t0.
        edges.remove(&e);
        edges.insert(key(c, d), vec![i0, i1]);
        if let Some(v) = edges.get_mut(&key(b, c)) {
            for t in v.iter_mut() {
                if *t == i0 {
                    *t = i1;
                }
            }
        }
        if let Some(v) = edges.get_mut(&key(a, d)) {
            for t in v.iter_mut() {
                if *t == i1 {
                    *t = i0;
                }
            }
        }
        for edge in [key(a, c), key(b, c), key(a, d), key(b, d)] {
            if breadth_first {
                work.push_front(edge);
            } else {
                work.push_back(edge);
            }
        }
    }
}

/// Dense hole arrays can exhaust the Lawson quality budget with
/// collinear bridges still present. Repair those independently of that
/// budget without changing boundary edges or adding vertices.
fn repair_flat_bridges(tris: &mut [[u32; 3]], uv: &[(f64, f64)]) {
    let flat = tris.iter().any(|tri| {
        let [a, b, c] = tri.map(|i| uv[i as usize]);
        let scale = (b.0 - a.0)
            .abs()
            .max((b.1 - a.1).abs())
            .max((c.0 - a.0).abs())
            .max((c.1 - a.1).abs());
        ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)).abs() <= 1e-12 * scale * scale
    });
    if flat {
        flip_sliver_triangles(tris, uv, &std::collections::HashSet::new(), true);
    }
}

/// Flip away sliver triangles (CCW in `uv`) by their longest edge.
///
/// Along a straight run of boundary samples (an iso-parameter edge) earcut
/// may keep every sample yet still connect two non-neighbours, leaving a
/// sliver whose long side runs along the boundary. That side counts as
/// interior, so bisection would split it — exactly onto the sample already
/// sitting there, duplicating it. Flipping the long side over to the
/// opposite vertex removes the sliver. A collinear run of k samples is a
/// fan of k slivers, and each pass can only peel the one next to a proper
/// triangle, hence the generous pass budget. Boundary edges never flip.
fn flip_sliver_triangles(
    tris: &mut [[u32; 3]],
    uv: &[(f64, f64)],
    boundary: &std::collections::HashSet<(u32, u32)>,
    flat_only: bool,
) {
    let relative_height = if flat_only { 1e-12 } else { 1e-3 };
    use std::collections::HashMap;
    let key = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };
    let p = |v: u32| uv[v as usize];
    let orient = |a: u32, b: u32, c: u32| {
        let (a, b, c) = (p(a), p(b), p(c));
        (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
    };
    let len2 = |a: u32, b: u32| {
        let (a, b) = (p(a), p(b));
        (a.0 - b.0).powi(2) + (a.1 - b.1).powi(2)
    };
    for _ in 0..256 {
        let mut edges: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        for (t, tri) in tris.iter().enumerate() {
            for k in 0..3 {
                edges
                    .entry(key(tri[k], tri[(k + 1) % 3]))
                    .or_default()
                    .push(t);
            }
        }
        let mut touched = vec![false; tris.len()];
        let mut changed = false;
        for t in 0..tris.len() {
            if touched[t] {
                continue;
            }
            let tri = tris[t];
            let r = (0..3)
                .max_by(|&i, &j| {
                    len2(tri[i], tri[(i + 1) % 3])
                        .partial_cmp(&len2(tri[j], tri[(j + 1) % 3]))
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .unwrap_or(0);
            let (a, b, c) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
            let l2 = len2(a, b);
            if l2 == 0.0 || orient(a, b, c).abs() > relative_height * l2 {
                continue;
            }
            let e = key(a, b);
            if boundary.contains(&e) {
                continue;
            }
            let Some(&o) = edges.get(&e).and_then(|ts| ts.iter().find(|&&o| o != t)) else {
                continue;
            };
            if touched[o] {
                continue;
            }
            let Some(&d) = tris[o].iter().find(|&&v| v != a && v != b) else {
                continue;
            };
            if flat_only && edges.contains_key(&key(c, d)) {
                continue;
            }
            let floor = if flat_only { 1e-12 * l2 } else { 0.0 };
            let ok = |t: [u32; 3]| orient(t[0], t[1], t[2]) > floor;
            let (n0, n1) = if ok([a, c, d]) && ok([c, b, d]) {
                ([a, c, d], [c, b, d])
            } else if ok([a, d, c]) && ok([c, d, b]) {
                ([a, d, c], [c, d, b])
            } else {
                continue;
            };
            tris[t] = n0;
            tris[o] = n1;
            touched[t] = true;
            touched[o] = true;
            changed = true;
        }
        if !changed {
            break;
        }
    }
}

/// Put back the boundary vertices earcut dropped.
///
/// Earcut filters collinear points out of its input polygon, so a straight
/// run of boundary samples comes back as one long triangle edge from the
/// first to the last. On a B-spline face that is the norm, not the
/// exception: an edge lying on an iso-parameter line (a seam, an end
/// circle) maps to a straight parameter-space segment. The neighbour face
/// still has every sample, so the dropped ones were open T-junctions; and
/// bisecting the long edge put vertices back ON the boundary line, whose
/// lifted triangles lay flat across the end cap (measured: 226 mm² of
/// inside-out area on one shaft patch).
///
/// Each dropped vertex lies on the edge joining its nearest kept loop
/// neighbours; the one triangle on that edge is split at it, in loop order.
fn reinsert_dropped_boundary(tris: &mut Vec<[u32; 3]>, uv: &[(f64, f64)], loop_lens: &[usize]) {
    let n_total: usize = loop_lens.iter().sum();
    let mut used = vec![false; n_total];
    for t in tris.iter() {
        for &v in t {
            if (v as usize) < n_total {
                used[v as usize] = true;
            }
        }
    }
    let mut base = 0usize;
    for &n in loop_lens {
        let idx = |i: usize| (base + i % n) as u32;
        // Start the walk at a kept vertex so every gap has both ends.
        if let Some(start) = (0..n).find(|&i| used[base + i]) {
            let mut prev = idx(start);
            let mut i = 1;
            while i <= n {
                let v = idx(start + i);
                if used[v as usize] {
                    prev = v;
                    i += 1;
                    continue;
                }
                // Next kept vertex after this gap.
                let Some(k) = (i + 1..=n).find(|&k| used[idx(start + k) as usize]) else {
                    break;
                };
                let next = idx(start + k);
                // Only a vertex lying ON prev–next was dropped for being
                // collinear; earcut also drops spikes (collinear but past an
                // end), and splitting the edge at one of those would fold.
                let (pa, pb, pv) = (uv[prev as usize], uv[next as usize], uv[v as usize]);
                let (dx, dy) = (pb.0 - pa.0, pb.1 - pa.1);
                let l2 = dx * dx + dy * dy;
                let t = ((pv.0 - pa.0) * dx + (pv.1 - pa.1) * dy) / l2.max(1e-300);
                let off = ((pv.0 - pa.0) * dy - (pv.1 - pa.1) * dx).abs() / l2.sqrt().max(1e-300);
                if !(t > 1e-9 && t < 1.0 - 1e-9 && off <= 1e-6 * l2.sqrt()) {
                    prev = v;
                    i += 1;
                    continue;
                }
                // The triangle holding edge prev–next (either direction).
                let Some(t) = tris.iter().position(|t| {
                    (0..3).any(|r| {
                        let (x, y) = (t[r], t[(r + 1) % 3]);
                        (x == prev && y == next) || (x == next && y == prev)
                    })
                }) else {
                    prev = v;
                    i += 1;
                    continue;
                };
                let tri = tris[t];
                let r = (0..3)
                    .find(|&r| {
                        let (x, y) = (tri[r], tri[(r + 1) % 3]);
                        (x == prev && y == next) || (x == next && y == prev)
                    })
                    .unwrap_or(0);
                let (x, y, z) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
                tris[t] = [x, v, z];
                tris.push([v, y, z]);
                used[v as usize] = true;
                prev = v;
                i += 1;
            }
        }
        base += n;
    }
}

/// The stereographic projection pole for a spherical patch whose outer loop
/// is `outer`: a direction strictly OUTSIDE the patch, as far from its
/// boundary as can be found.
///
/// The loop's area vector (`guess`, pointing away from the patch) is the
/// natural choice and is right for a round hole. For an L-shaped or sliver
/// hole it is not: the area vector of such a loop points somewhere the hole
/// is not, i.e. into the patch, and a pole inside the patch sends the
/// patch's own interior to infinity — the planar refinement then halves the
/// same runaway edge forever (five torture cases hung on it).
///
/// So candidates — the guess, the boundary's mean direction, and points
/// stepped just across each boundary edge — are tested by winding number:
/// seen along a pole in the hole, with its antipode in the patch, the loop
/// winds exactly once clockwise. Among those that pass, the one with the
/// most clearance from the boundary wins. When nothing passes — a patch
/// under a hemisphere, whose antipodes are all outside it too — the guess
/// stands, as it always did.
fn region_projection_pole(center: Point3, outer: &[Point3], guess: Vec3) -> Vec3 {
    let units: Vec<Vec3> = outer.iter().map(|p| (*p - center).normalize()).collect();
    let winding = |q: Vec3| -> i32 {
        let e1 = if q.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0).cross(q).normalize()
        } else {
            Vec3::new(0.0, 1.0, 0.0).cross(q).normalize()
        };
        let e2 = q.cross(e1);
        let angle = |u: &Vec3| u.dot(e2).atan2(u.dot(e1));
        let mut total = 0.0;
        for i in 0..units.len() {
            let mut d = angle(&units[(i + 1) % units.len()]) - angle(&units[i]);
            while d > PI {
                d -= 2.0 * PI;
            }
            while d <= -PI {
                d += 2.0 * PI;
            }
            total += d;
        }
        (total / (2.0 * PI)).round() as i32
    };
    let clearance = |q: Vec3| -> f64 {
        units
            .iter()
            .map(|u| u.dot(q).clamp(-1.0, 1.0).acos())
            .fold(f64::INFINITY, f64::min)
    };
    let mut candidates: Vec<Vec3> = vec![guess];
    let mean: Vec3 = units.iter().fold(Vec3::zeros(), |acc, u| acc + *u);
    if mean.norm() > 1e-9 {
        candidates.push(mean.normalize());
    }
    for i in 0..units.len() {
        let (a, b) = (units[i], units[(i + 1) % units.len()]);
        let across = a.cross(b);
        let (len, mid) = (across.norm(), a + b);
        if len < 1e-12 || mid.norm() < 1e-12 {
            continue;
        }
        // The patch lies to the left of a → b; step right, by fractions
        // of the edge's own angular length.
        let (out, mid) = (-across / len, mid.normalize());
        let span = len.clamp(0.0, 1.0).asin();
        for f in [1.0, 0.5, 0.2] {
            candidates.push((mid * (f * span).cos() + out * (f * span).sin()).normalize());
        }
    }
    candidates
        .into_iter()
        .filter(|q| q.norm() > 0.5 && winding(*q) == -1)
        .map(|q| (clearance(q), q))
        .filter(|(c, _)| *c > 1e-6)
        .max_by(|x, y| x.0.total_cmp(&y.0))
        .map_or(guess, |(_, q)| q)
}

/// Tessellate a spherical patch bounded by `loops` (outer first, then
/// holes), keeping every boundary vertex exactly as given so the patch
/// welds to its neighbours.
///
/// Stereographic projection from the pole opposite the outer loop's
/// solid-angle direction (a point outside the patch) turns the patch into a
/// planar polygon with holes. Earcut triangulates that without adding
/// vertices, but its ears and fans are useless on a curved surface — a
/// boundary ear lies in the cut circle's plane, tilted far off the
/// sphere's normal. So the planar mesh is refined where it stays a valid
/// embedding: interior edges whose LIFTED length exceeds the boundary
/// spacing are bisected in the plane (both neighbours at once, keeping the
/// mesh conforming), then edges are flipped to Delaunay. Stereographic
/// projection maps circles to circles, so planar Delaunay is spherical
/// Delaunay. Boundary edges are never touched. `None` when the projection
/// or triangulation degenerates, leaving the caller its old path.
fn tessellate_spherical_region(
    sphere: &solidgrad_geom::SphereSurface,
    loops: &[Vec<Point3>],
    params: &TessellationParams,
    reversed: bool,
) -> Option<TriangleMesh> {
    use std::collections::{HashMap, HashSet};
    let center = sphere.center;
    let radius = sphere.radius.abs();
    let outer = loops.first()?;
    if radius < 1e-9 || outer.len() < 3 {
        return None;
    }
    let mut sa = Vec3::zeros();
    for i in 0..outer.len() {
        sa += (outer[i] - center).cross(outer[(i + 1) % outer.len()] - center);
    }
    if sa.norm() < 1e-9 * radius * radius {
        return None;
    }
    let q = region_projection_pole(center, outer, -sa.normalize());
    let e1 = if q.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0).cross(q).normalize()
    } else {
        Vec3::new(0.0, 1.0, 0.0).cross(q).normalize()
    };
    let e2 = q.cross(e1);
    let project = |p: &Point3| -> (f64, f64) {
        let u = (*p - center).normalize();
        let d = (1.0 - u.dot(q)).max(1e-12);
        (u.dot(e1) / d, u.dot(e2) / d)
    };
    let lift = |(x, y): (f64, f64)| -> Point3 {
        let s = x * x + y * y;
        center + radius * ((2.0 * x * e1 + 2.0 * y * e2 + (s - 1.0) * q) / (s + 1.0))
    };

    let mut pts: Vec<Point3> = loops.iter().flatten().copied().collect();
    let mut uv: Vec<(f64, f64)> = pts.iter().map(project).collect();
    let outer_2d: Vec<(f64, f64)> = uv[..outer.len()].to_vec();
    let mut holes_2d: Vec<Vec<(f64, f64)>> = Vec::new();
    let mut base = outer.len();
    for l in &loops[1..] {
        holes_2d.push(uv[base..base + l.len()].to_vec());
        base += l.len();
    }
    let mut tris: Vec<[u32; 3]> = triangulate_polygon_2d(&outer_2d, &holes_2d)?;
    if tris.is_empty() {
        return None;
    }
    let orient = |uv: &[(f64, f64)], t: &[u32; 3]| -> f64 {
        let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
        (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
    };
    for t in &mut tris {
        if orient(&uv, t) < 0.0 {
            t.swap(1, 2);
        }
    }

    let key = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };
    let mut boundary: HashSet<(u32, u32)> = HashSet::new();
    let mut base = 0u32;
    for l in loops {
        let n = l.len() as u32;
        for i in 0..n {
            boundary.insert(key(base + i, base + (i + 1) % n));
        }
        base += n;
    }
    let edge_map = |tris: &[[u32; 3]]| -> HashMap<(u32, u32), Vec<usize>> {
        let mut m: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        for (t, tri) in tris.iter().enumerate() {
            for k in 0..3 {
                m.entry(key(tri[k], tri[(k + 1) % 3])).or_default().push(t);
            }
        }
        m
    };

    // Target edge length: a little under the circumferential spacing this
    // sphere gets. At the full spacing a 32-segment box∩sphere ran 0.5%
    // short of the closed-form volume from interior chord sag alone; the
    // ring-based cap path is denser than this still.
    let n_lon = params.circle_segments_for_radius(radius).max(8) as f64;
    let target = 0.6 * 2.0 * PI * radius / n_lon;

    // Seed the interior with an even spread of sphere points (a Fibonacci
    // lattice at the target spacing), each inserted into the planar
    // triangle containing it. Bisection alone gets there too, but cascades
    // into fans around every boundary vertex at several times the count.
    let n_boundary = pts.len();
    let spacing_area = 0.5 * 3f64.sqrt() * target * target;
    let n_fib = ((4.0 * PI * radius * radius) / spacing_area).ceil() as usize;
    if n_fib <= 200_000 {
        let golden = PI * (3.0 - 5f64.sqrt());
        let flip_every = (n_fib / 64).max(32);
        let mut inserted = 0usize;
        // Insert from the chart's rim inward — nearest the projection pole
        // first. Each seed then lands in a triangle of about its own scale.
        // In lattice order (down the lattice's own axis) a hole off that
        // axis gets every seed dropped into the same few giant rim
        // triangles, and the needle fans that leaves take more flips to
        // untangle than the passes below are allowed.
        let mut seeds: Vec<Point3> = (0..n_fib)
            .map(|k| {
                let z = 1.0 - 2.0 * (k as f64 + 0.5) / n_fib as f64;
                let rho = (1.0 - z * z).max(0.0).sqrt();
                let (st, ct) = (golden * k as f64).sin_cos();
                center + radius * Vec3::new(rho * ct, rho * st, z)
            })
            .collect();
        seeds.sort_by(|a, b| (*b - center).dot(q).total_cmp(&(*a - center).dot(q)));
        for p in seeds {
            if pts[..n_boundary]
                .iter()
                .any(|b| (*b - p).norm() < 0.6 * target)
            {
                continue;
            }
            let w = project(&p);
            let Some(t) = tris.iter().position(|t| {
                let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
                let o = |p: (f64, f64), q: (f64, f64)| {
                    (q.0 - p.0) * (w.1 - p.1) - (q.1 - p.1) * (w.0 - p.0)
                };
                // Strictly inside, clear of the edges: a seed a rounding
                // error inside an edge splits off a zero-area triangle.
                let clear = 1e-6 * ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0));
                o(a, b) > clear && o(b, c) > clear && o(c, a) > clear
            }) else {
                continue;
            };
            let [a, b, c] = tris[t];
            let m = pts.len() as u32;
            pts.push(p);
            uv.push(w);
            tris[t] = [a, b, m];
            tris.push([b, c, m]);
            tris.push([c, a, m]);
            // Restore Delaunay as the seeds go in, a batch at a time. One
            // pass at the end has a work budget linear in the mesh, which
            // is plenty when each seed lands in a triangle of its own
            // scale. On a chart centred on a pinprick hole every seed lands
            // in one of a few giant rim triangles, the unflipped mesh is
            // all needles, and untangling it at the end takes quadratically
            // many flips: the pass ran out and left edges spanning the ball.
            inserted += 1;
            if inserted.is_multiple_of(flip_every) {
                delaunay_flip_on_sphere(&mut tris, &uv, &boundary, &pts, center + radius * q);
            }
        }
        delaunay_flip_on_sphere(&mut tris, &uv, &boundary, &pts, center + radius * q);
    }

    // Conforming longest-edge bisection of interior edges, in the plane.
    let max_tris = 200_000;
    // Each round bisects every long edge it can reach, so a sane chart
    // settles in a handful; the bound is for a chart that is not.
    for _ in 0..64 {
        let edges = edge_map(&tris);
        let mut long: Vec<((u32, u32), f64)> = edges
            .iter()
            .filter(|(e, ts)| ts.len() == 2 && !boundary.contains(e))
            .map(|(e, _)| (*e, (pts[e.0 as usize] - pts[e.1 as usize]).norm()))
            .filter(|(_, len)| *len > 1.5 * target)
            .collect();
        if long.is_empty() || tris.len() > max_tris {
            break;
        }
        long.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let mut touched = vec![false; tris.len()];
        for ((a, b), _) in long {
            let ts = &edges[&(a, b)];
            if ts.iter().any(|&t| touched[t]) {
                continue;
            }
            let (ua, ub) = (uv[a as usize], uv[b as usize]);
            // Bisect ON THE SPHERE. The chart is stretched by 1/ρ² toward
            // a hole of angular radius ρ, so the planar midpoint of an edge
            // that starts at a pinprick hole's rim lifts to a point still
            // at the rim: the edge is no shorter and the next round bisects
            // it again. The spherical midpoint halves it wherever it is.
            // It sits slightly off the straight planar edge, so it is taken
            // only while both neighbours stay counter-clockwise in the
            // plane around it; otherwise the planar midpoint, which always
            // does.
            let on_sphere = {
                let dir = (pts[a as usize] - center) + (pts[b as usize] - center);
                (dir.norm() > 1e-9 * radius).then(|| center + radius * dir.normalize())
            };
            let planar = (0.5 * (ua.0 + ub.0), 0.5 * (ua.1 + ub.1));
            let keeps_ccw = |w: (f64, f64)| {
                let area = |p: (f64, f64), q: (f64, f64), r: (f64, f64)| {
                    (q.0 - p.0) * (r.1 - p.1) - (q.1 - p.1) * (r.0 - p.0)
                };
                ts.iter().all(|&t| {
                    let tri = tris[t];
                    let r = (0..3)
                        .find(|&k| key(tri[k], tri[(k + 1) % 3]) == (a, b))
                        .unwrap_or(0);
                    let (x, y, z) = (
                        uv[tri[r] as usize],
                        uv[tri[(r + 1) % 3] as usize],
                        uv[tri[(r + 2) % 3] as usize],
                    );
                    let whole = area(x, y, z);
                    area(x, w, z) > 1e-9 * whole && area(w, y, z) > 1e-9 * whole
                })
            };
            let (mid, mid3) = match on_sphere.map(|p| (project(&p), p)) {
                Some((w, p)) if keeps_ccw(w) => (w, p),
                _ => (planar, lift(planar)),
            };
            let m = pts.len() as u32;
            uv.push(mid);
            pts.push(mid3);
            for &t in ts {
                touched[t] = true;
                let tri = tris[t];
                let r = (0..3)
                    .find(|&k| key(tri[k], tri[(k + 1) % 3]) == (a, b))
                    .unwrap_or(0);
                let (x, y, z) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
                tris[t] = [x, m, z];
                tris.push([m, y, z]);
                touched.push(true);
            }
        }
    }

    delaunay_flip_on_sphere(&mut tris, &uv, &boundary, &pts, center + radius * q);

    // All triangles are CCW in the plane; one lifted triangle decides
    // whether that is outward on the sphere.
    let (big, _) = tris
        .iter()
        .map(|t| (t, orient(&uv, t)))
        .fold(
            (&tris[0], f64::MIN),
            |acc, x| if x.1 > acc.1 { x } else { acc },
        );
    let (a, b, c) = (
        pts[big[0] as usize],
        pts[big[1] as usize],
        pts[big[2] as usize],
    );
    let ccw_is_outward = (b - a).cross(c - a).dot(a - center) > 0.0;
    let flip = ccw_is_outward == reversed;

    let mut mesh = TriangleMesh::new();
    for p in &pts {
        mesh.vertices
            .extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
        let n = (*p - center).normalize();
        let n = if reversed { -n } else { n };
        mesh.normals
            .extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
    }
    for t in &tris {
        if flip {
            mesh.indices.extend_from_slice(&[t[0], t[2], t[1]]);
        } else {
            mesh.indices.extend_from_slice(t);
        }
    }
    Some(mesh)
}

/// Tessellate a spherical cap defined by a boundary loop.
/// Used for split faces from boolean operations.
fn tessellate_spherical_cap(
    surface: &dyn solidgrad_geom::Surface,
    loop_verts: &[Point3],
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    use solidgrad_geom::SphereSurface;

    let mesh = TriangleMesh::new();

    if loop_verts.len() < 3 {
        return mesh;
    }

    // Get sphere center and radius
    let (center, radius) = if let Some(sphere) = surface.as_any().downcast_ref::<SphereSurface>() {
        (sphere.center, sphere.radius)
    } else {
        // Fallback: estimate center from boundary
        let centroid: Point3 = loop_verts.iter().fold(Point3::origin(), |acc, p| {
            Point3::new(acc.x + p.x, acc.y + p.y, acc.z + p.z)
        });
        let n = loop_verts.len() as f64;
        let centroid = Point3::new(centroid.x / n, centroid.y / n, centroid.z / n);
        let r = (loop_verts[0] - centroid).norm();
        (centroid, r)
    };

    // Direction to the cap pole, derived from the loop winding's
    // solid-angle integrand. For a closed loop on a sphere, summing
    // (p_i - c) × (p_{i+1} - c) over consecutive vertices yields a
    // vector along the spherical cap's axis pointing toward the bounded
    // cap's pole. This is robust to the two split caps sharing an
    // identical boundary centroid (the previous `boundary_centroid -
    // center` formulation collapsed both caps to the same direction).
    let mut sa_normal = Vec3::zeros();
    for i in 0..loop_verts.len() {
        let j = (i + 1) % loop_verts.len();
        let a = loop_verts[i] - center;
        let b = loop_verts[j] - center;
        sa_normal += a.cross(b);
    }
    let sa_len = sa_normal.norm();
    let cap_dir = if sa_len > 1e-12 {
        sa_normal / sa_len
    } else {
        // Degenerate: fall back to the boundary centroid direction.
        let boundary_centroid: Point3 = loop_verts.iter().fold(Point3::origin(), |acc, p| {
            Point3::new(acc.x + p.x, acc.y + p.y, acc.z + p.z)
        });
        let n = loop_verts.len() as f64;
        let boundary_centroid = Point3::new(
            boundary_centroid.x / n,
            boundary_centroid.y / n,
            boundary_centroid.z / n,
        );
        (boundary_centroid - center).normalize()
    };

    // Compute angle from cap direction to each boundary vertex
    let boundary_angles: Vec<f64> = loop_verts
        .iter()
        .map(|p| {
            let v = (*p - center).normalize();
            v.dot(cap_dir).clamp(-1.0, 1.0).acos()
        })
        .collect();

    let min_angle = boundary_angles
        .iter()
        .cloned()
        .fold(f64::INFINITY, f64::min);
    let avg_angle = boundary_angles.iter().sum::<f64>() / boundary_angles.len() as f64;

    // Use the small-cap path whenever the boundary stays clear of the
    // antipode of the cap pole (phi < ~0.85·π, ≈153°). The small-cap
    // slerp `(cap_dir·sin((1-t)·phi) + b_dir·sin(t·phi))/sin(phi)` is
    // numerically robust through this range, including the hemispherical
    // phi = π/2 case where the previous `> π/2` threshold flipped on
    // floating-point noise. The large-cap path is reserved for caps
    // that genuinely wrap toward the antipode (e.g. big-sphere minus
    // small-bite from a Difference op).
    let is_large_cap = avg_angle > 0.85 * PI;

    if is_large_cap {
        // A cap that wraps toward the antipode — a ball with a bite out of
        // it, or a rod's root — is a general spherical region with one
        // boundary loop. The region tessellator keeps the boundary exactly
        // as given and follows the tessellation parameters. The ring-based
        // path below has a fixed 8 × 32 lattice whatever the radius or
        // segment count, stitched to the boundary by nearest angle, which
        // leaves gaps once the boundary is denser than its ring (a rod's
        // 89-point seam: 136 open edges and a ball 16% under volume).
        // It is the fallback, for a loop the region tessellator declines.
        if let Some(sphere) = surface.as_any().downcast_ref::<SphereSurface>() {
            if let Some(mesh) =
                tessellate_spherical_region(sphere, &[loop_verts.to_vec()], params, reversed)
            {
                return mesh;
            }
        }
        // `tessellate_large_spherical_cap` was written under the legacy
        // convention where `cap_dir` points to the boundary side and
        // `anti_pole = -cap_dir` is the cap interior pole. Our winding
        // -derived `cap_dir` points to the cap interior, so flip it (and
        // recompute the min angle in the flipped frame) for that path.
        let flipped_cap_dir = -cap_dir;
        let min_angle_flipped = loop_verts
            .iter()
            .map(|p| {
                let v = (*p - center).normalize();
                v.dot(flipped_cap_dir).clamp(-1.0, 1.0).acos()
            })
            .fold(f64::INFINITY, f64::min);
        tessellate_large_spherical_cap(
            loop_verts,
            center,
            radius,
            flipped_cap_dir,
            min_angle_flipped,
            reversed,
        )
    } else {
        let _ = min_angle;
        tessellate_small_spherical_cap(loop_verts, center, radius, cap_dir, params, reversed)
    }
}

/// Tessellate a small spherical cap with latitude rings between the cap
/// pole and the boundary loop. A 3-vertex boundary (cube-corner fillet
/// blend) used to fan to a single triangle per pair, producing the
/// visible 3-facet "diamond" at every corner. The ring-based path
/// gives a smooth dome and stitches to the boundary the same way the
/// large-cap path does.
fn tessellate_small_spherical_cap(
    loop_verts: &[Point3],
    center: Point3,
    radius: f64,
    cap_dir: solidgrad_math::Vec3,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    let mut mesh = TriangleMesh::new();

    let sphere_normal = |pt: Point3| -> Vec3 {
        let n = (pt - center).normalize();
        if reversed {
            -n
        } else {
            n
        }
    };

    // Densify the boundary along great-circle arcs so the sphere's
    // boundary samples match the adjacent cylinder fillets' v-arc
    // cap samples 3D-point-for-3D-point. When the kernel welds
    // identical positions, the cylinder/sphere seam disappears and
    // computeVertexNormals averages cleanly across the boundary.
    //
    // `samples_per_arc` follows `circle_segments`: a 90° great-circle
    // (cube case) gets `circle_segments / 4` segments, which is the
    // same density a cylinder fillet uses around its 90° v-arc cap.
    // Only a pristine analytic patch (the 3- or 4-vertex fillet corner
    // blend, whose neighbours are equally coarse and follow the same
    // formula) is densified. A boundary that already carries neighbour
    // samples must be used verbatim: densifying it inserts points no
    // neighbour has, and on the cut-circle stretches the great-arc
    // interpolation bulges off the true boundary as well.
    let dense_loop_verts: Vec<Point3> = if (3..=4).contains(&loop_verts.len()) {
        let n = loop_verts.len();
        let mut out: Vec<Point3> = Vec::new();
        for i in 0..n {
            let p_i = loop_verts[i];
            let p_j = loop_verts[(i + 1) % n];
            let v_i = (p_i - center).normalize();
            let v_j = (p_j - center).normalize();
            let cos_theta = v_i.dot(v_j).clamp(-1.0, 1.0);
            let theta = cos_theta.acos();
            // Per-arc sample count scales with the arc angle so a 90°
            // boundary gets ~circle_segments/4, a 180° boundary
            // ~circle_segments/2, etc.
            // Epsilon-tolerant ceil: a 135° arc at 32 segments lands
            // exactly on 12.0, and float jitter must not round this side
            // to 13 while the adjacent cylinder blend rounds to 12 (the
            // resulting sample-count mismatch cracks the weld along the
            // shared boundary arc).
            let segments = ((params.circle_segments as f64) * theta / (2.0 * PI) - 1e-9)
                .ceil()
                .max(1.0) as usize;
            out.push(p_i);
            if theta < 1e-9 {
                continue;
            }
            let v_perp_raw = v_j - v_i * cos_theta;
            let v_perp_len = v_perp_raw.norm();
            if v_perp_len < 1e-9 {
                continue;
            }
            let v_perp = v_perp_raw / v_perp_len;
            for k in 1..segments {
                let alpha = k as f64 * theta / segments as f64;
                let dir = v_i * alpha.cos() + v_perp * alpha.sin();
                out.push(center + radius * dir);
            }
        }
        out
    } else {
        loop_verts.to_vec()
    };
    let loop_verts = dense_loop_verts.as_slice();
    let boundary_count = loop_verts.len();

    // Cap pole — the outermost point of the cap along cap_dir.
    let pole = center + radius * cap_dir;
    mesh.vertices.push(pole.x as f32);
    mesh.vertices.push(pole.y as f32);
    mesh.vertices.push(pole.z as f32);
    let n = sphere_normal(pole);
    mesh.normals
        .extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);

    // Boundary-shaped rings: each interior ring has the SAME topology
    // as the boundary loop — vertex i of every ring is the slerp of
    // the corresponding boundary vertex toward the pole. This means
    // the boundary's wavy "spherical-triangle" shape (3 great-circle
    // arcs that dip closer to the pole between the trim points) is
    // preserved at every depth, so the band stitch between adjacent
    // rings is a clean quad strip with no angle-match slivers.
    //
    // It's the same idea Catia/NX use for their N-sided patches:
    // walk the cap inward following the boundary's parameterization
    // instead of imposing a constant-latitude grid that has to be
    // reconciled with the outline.
    let n_rings = ((params.latitude_segments as usize) / 2).max(3);

    // Boundary directions and their angular distance from the pole.
    let boundary_dirs: Vec<solidgrad_math::Vec3> = loop_verts
        .iter()
        .map(|p| (*p - center).normalize())
        .collect();
    let boundary_phis: Vec<f64> = boundary_dirs
        .iter()
        .map(|d| d.dot(cap_dir).clamp(-1.0, 1.0).acos())
        .collect();

    let pole_idx = 0u32;
    let stride = boundary_count as u32;

    // Generate `n_rings` interior rings + the boundary itself as the
    // outermost ring (so `n_rings + 1` total rings of `boundary_count`
    // vertices each, after the pole). Ring r ∈ [1, n_rings] sits at
    // fraction r / n_rings along the slerp from pole to boundary.
    for ring in 1..=n_rings {
        let t = ring as f64 / n_rings as f64;
        for (i, &b_dir) in boundary_dirs.iter().enumerate() {
            let dir = if t >= 1.0 {
                // Last ring IS the boundary — use the exact boundary
                // position so weld/normal-smoothing match the cylinder.
                b_dir
            } else {
                // Slerp(pole, boundary_i, t).
                let phi = boundary_phis[i];
                if phi < 1e-9 {
                    cap_dir
                } else {
                    let s = phi.sin();
                    (cap_dir * ((1.0 - t) * phi).sin() + b_dir * (t * phi).sin()) / s
                }
            };
            let pt = if t >= 1.0 {
                loop_verts[i]
            } else {
                center + radius * dir
            };
            mesh.vertices.push(pt.x as f32);
            mesh.vertices.push(pt.y as f32);
            mesh.vertices.push(pt.z as f32);
            let n = sphere_normal(pt);
            mesh.normals
                .extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
        }
    }

    let first_ring_start = 1u32;

    // Pole fan to the first interior ring.
    for i in 0..boundary_count {
        let v1 = first_ring_start + i as u32;
        let v2 = first_ring_start + ((i + 1) % boundary_count) as u32;
        if reversed {
            mesh.indices.extend_from_slice(&[pole_idx, v2, v1]);
        } else {
            mesh.indices.extend_from_slice(&[pole_idx, v1, v2]);
        }
    }

    // Bands between consecutive rings (last band lands on the
    // boundary, since the boundary IS the last ring).
    for ring in 0..(n_rings - 1) {
        let ring_start = 1 + ring as u32 * stride;
        let next_ring_start = ring_start + stride;
        for i in 0..boundary_count {
            let i_next = (i + 1) % boundary_count;
            let bl = ring_start + i as u32;
            let br = ring_start + i_next as u32;
            let tl = next_ring_start + i as u32;
            let tr = next_ring_start + i_next as u32;
            if reversed {
                mesh.indices.extend_from_slice(&[bl, tr, tl]);
                mesh.indices.extend_from_slice(&[bl, br, tr]);
            } else {
                mesh.indices.extend_from_slice(&[bl, tl, tr]);
                mesh.indices.extend_from_slice(&[bl, tr, br]);
            }
        }
    }

    mesh
}

/// Tessellate a large spherical cap using latitude rings with boundary stitching.
fn tessellate_large_spherical_cap(
    loop_verts: &[Point3],
    center: Point3,
    radius: f64,
    cap_dir: solidgrad_math::Vec3,
    min_angle: f64,
    reversed: bool,
) -> TriangleMesh {
    let mut mesh = TriangleMesh::new();

    // Helper to compute sphere normal at a point
    let sphere_normal = |pt: Point3| -> solidgrad_math::Vec3 {
        let n = (pt - center).normalize();
        if reversed {
            -n
        } else {
            n
        }
    };

    // Antipodal pole (opposite to cap center)
    let anti_pole = center - radius * cap_dir;
    mesh.vertices.push(anti_pole.x as f32);
    mesh.vertices.push(anti_pole.y as f32);
    mesh.vertices.push(anti_pole.z as f32);
    let n = sphere_normal(anti_pole);
    mesh.normals
        .extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);

    // Create local coordinate system for longitude
    let up = cap_dir;
    let right = if up.x.abs() < 0.9 {
        solidgrad_math::Vec3::new(1.0, 0.0, 0.0)
            .cross(up)
            .normalize()
    } else {
        solidgrad_math::Vec3::new(0.0, 1.0, 0.0)
            .cross(up)
            .normalize()
    };
    let forward = up.cross(right);

    // Number of rings between pole and boundary
    let n_rings = 8;
    let n_lon = 32;

    // Generate latitude rings from antipodal pole toward boundary
    let ring_stop = min_angle * 0.98;
    for ring in 1..=n_rings {
        let t = ring as f64 / (n_rings + 1) as f64;
        let angle_from_pole = PI - (PI - ring_stop) * (1.0 - t);
        let sin_a = angle_from_pole.sin();
        let cos_a = angle_from_pole.cos();

        for i in 0..=n_lon {
            let lon = 2.0 * PI * (i as f64 / n_lon as f64);
            let x = sin_a * lon.cos();
            let y = sin_a * lon.sin();
            let z = cos_a;

            let local = x * right + y * forward - z * up;
            let pt = center + radius * local;
            mesh.vertices.push(pt.x as f32);
            mesh.vertices.push(pt.y as f32);
            mesh.vertices.push(pt.z as f32);
            let n = sphere_normal(pt);
            mesh.normals
                .extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
        }
    }

    // Add boundary vertices
    let boundary_start = mesh.num_vertices();
    for p in loop_verts {
        mesh.vertices.push(p.x as f32);
        mesh.vertices.push(p.y as f32);
        mesh.vertices.push(p.z as f32);
        let n = sphere_normal(*p);
        mesh.normals
            .extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
    }

    let pole_idx = 0u32;
    let stride = (n_lon + 1) as u32;

    // Pole fan to first ring
    let first_ring_start = 1u32;
    for i in 0..n_lon {
        let v1 = first_ring_start + i as u32;
        let v2 = first_ring_start + (i + 1) as u32;
        if reversed {
            mesh.indices.extend_from_slice(&[pole_idx, v1, v2]);
        } else {
            mesh.indices.extend_from_slice(&[pole_idx, v2, v1]);
        }
    }

    // Bands between rings
    for ring in 0..(n_rings - 1) {
        let ring_start = 1 + ring as u32 * stride;
        let next_ring_start = ring_start + stride;
        for i in 0..n_lon {
            let bl = ring_start + i as u32;
            let br = ring_start + (i + 1) as u32;
            let tl = next_ring_start + i as u32;
            let tr = next_ring_start + (i + 1) as u32;
            if reversed {
                mesh.indices.extend_from_slice(&[bl, br, tl]);
                mesh.indices.extend_from_slice(&[br, tr, tl]);
            } else {
                mesh.indices.extend_from_slice(&[bl, tl, br]);
                mesh.indices.extend_from_slice(&[br, tl, tr]);
            }
        }
    }

    // Stitch last ring to boundary
    let last_ring_start = 1 + (n_rings - 1) as u32 * stride;
    let boundary_start = boundary_start as u32;
    let boundary_len = loop_verts.len();

    let last_ring_angles: Vec<f64> = (0..=n_lon)
        .map(|i| 2.0 * PI * (i as f64 / n_lon as f64))
        .collect();

    let boundary_angles: Vec<f64> = loop_verts
        .iter()
        .map(|p| {
            let v = (*p - center).normalize();
            let x = v.dot(right);
            let y = v.dot(forward);
            y.atan2(x).rem_euclid(2.0 * PI)
        })
        .collect();

    stitch_ring_to_boundary(
        &mut mesh,
        last_ring_start,
        n_lon,
        &last_ring_angles,
        boundary_start,
        boundary_len,
        &boundary_angles,
        reversed,
    );

    mesh
}

/// Stitch a latitude ring to an arbitrary boundary loop.
#[allow(clippy::too_many_arguments)]
fn stitch_ring_to_boundary(
    mesh: &mut TriangleMesh,
    ring_start: u32,
    ring_len: usize,
    ring_angles: &[f64],
    boundary_start: u32,
    boundary_len: usize,
    boundary_angles: &[f64],
    reversed: bool,
) {
    // For each ring edge, connect to nearest boundary vertex
    for i in 0..ring_len {
        let ring_curr = ring_start + i as u32;
        let ring_next = ring_start + ((i + 1) % (ring_len + 1)) as u32;

        let ring_angle = (ring_angles[i] + ring_angles[(i + 1) % (ring_len + 1)]) / 2.0;
        let mut closest_boundary = 0usize;
        let mut closest_dist = f64::INFINITY;
        for (j, &ba) in boundary_angles.iter().enumerate() {
            let dist = (ba - ring_angle)
                .abs()
                .min(2.0 * PI - (ba - ring_angle).abs());
            if dist < closest_dist {
                closest_dist = dist;
                closest_boundary = j;
            }
        }
        let boundary_idx = boundary_start + closest_boundary as u32;

        if reversed {
            mesh.indices
                .extend_from_slice(&[ring_curr, boundary_idx, ring_next]);
        } else {
            mesh.indices
                .extend_from_slice(&[ring_curr, ring_next, boundary_idx]);
        }
    }

    // For each boundary edge, connect to nearest ring vertex
    for i in 0..boundary_len {
        let b_curr = boundary_start + i as u32;
        let b_next = boundary_start + ((i + 1) % boundary_len) as u32;

        let b_angle = (boundary_angles[i] + boundary_angles[(i + 1) % boundary_len]) / 2.0;
        let mut closest_ring = 0usize;
        let mut closest_dist = f64::INFINITY;
        for (j, &ra) in ring_angles.iter().enumerate().take(ring_len + 1) {
            let dist = (ra - b_angle).abs().min(2.0 * PI - (ra - b_angle).abs());
            if dist < closest_dist {
                closest_dist = dist;
                closest_ring = j;
            }
        }
        let ring_idx = ring_start + closest_ring as u32;

        if reversed {
            mesh.indices.extend_from_slice(&[b_curr, ring_idx, b_next]);
        } else {
            mesh.indices.extend_from_slice(&[b_curr, b_next, ring_idx]);
        }
    }
}

// Local node, endpoints on the two rails and position between them.
enum StripSample {
    Generator(u32, u32, u32, f64),
    HelixMidpoint(u32, u32, u32),
    CylinderFan,
}

/// Tessellate a conical face (lateral surface of a cone/frustum).
fn tessellate_conical_face(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    conical_face_grid(topo, geom, face_id, params, reversed, None, None)
}

fn conical_face_grid(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
    rulings: Option<&mut Vec<StripSample>>,
) -> TriangleMesh {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    let params = &cone_strip::rim_params(topo, geom, *params);
    let mut n_circ = params.circle_segments as usize;
    let n_height = params.height_segments.max(1) as usize;

    // Get seam vertices to determine the cone extent
    let verts: Vec<_> = loop_points(topo, geom, face.outer_loop, params);

    // Extract cone geometry for axis-aware parameterization
    let (axis, apex, ref_dir, half_angle) = if let Some(cone) = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::ConeSurface>(
    ) {
        (
            *cone.axis.as_ref(),
            cone.apex,
            *cone.ref_dir.as_ref(),
            cone.half_angle,
        )
    } else {
        // Fallback: assume Z-axis cone at origin
        let z_min = verts.iter().map(|v| v.z).fold(f64::MAX, f64::min);
        let z_max = verts.iter().map(|v| v.z).fold(f64::MIN, f64::max);
        let r_min = verts
            .iter()
            .filter(|v| (v.z - z_min).abs() < 1e-6)
            .map(|v| (v.x * v.x + v.y * v.y).sqrt())
            .next()
            .unwrap_or(0.0);
        return tessellate_cone_direct(&verts, z_min, z_max, r_min, n_circ, n_height, reversed);
    };

    // Sector faces (from boolean ruling splits) carry dense two-rim loops
    // spanning less than a full turn; render them verbatim from the loop so
    // the rim vertices conform with the neighboring caps. Full lateral faces
    // and v-sub-bands (degenerate seam loops) fall through to the grid path.
    if let Some(cone) = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::ConeSurface>()
    {
        // Adaptive caps and their conical wall must share the same rays.
        // The strip validates its trim stations and accounts for the
        // requested resolution when building the shared grid.
        if let Some(mesh) = cone_strip::strip(
            topo, geom, face_id, cone, params, reversed, precise.as_deref_mut(),
        ) {
            return mesh;
        }
        // Use the rail positions directly for analytic quarter arcs.
        // A round trip through f32 would perturb their azimuth.
        // Certified bore chamfers share both rings with the wall and
        // cap. Preserve the same f64 points through a rigid placement.
        let rails = precise.as_deref_mut().filter(|_| {
            topo.drilled_chain.is_some()
                || topo.bore_finishes().any(|[_, _, band]| band == topo.faces[face_id].surface_index)
        });
        if let Some(mesh) = tessellate_cone_sector_two_chain(cone, &verts, reversed, rails) {
            return mesh;
        }
    }
    if let Some(mesh) = tessellate_revolved_trimmed(topo, geom, face_id, params, reversed) {
        return mesh;
    }

    // Project vertices onto axis to get v parameter range (distance from apex).
    // A seamless frustum from a foreign STEP file is bounded by two circular
    // loops — one ring per end, no seam — so the other end lives in the hole
    // loop; the outer loop alone would give a zero-height band.
    let inner_verts: Vec<_> = face
        .inner_loops
        .iter()
        .flat_map(|&l| loop_points(topo, geom, l, params))
        .collect();
    let mut v_min = f64::MAX;
    let mut v_max = f64::MIN;
    for pt in verts.iter().chain(&inner_verts) {
        let d = pt - apex;
        let v = d.dot(axis) / half_angle.cos();
        v_min = v_min.min(v);
        v_max = v_max.max(v);
    }
    // A single closed ring with no holes can only bound the tip side of the
    // cone (the other side is unbounded): a drill-point face whose apex
    // VERTEX_LOOP carries no edges. Run the band to the apex.
    if face.inner_loops.is_empty()
        && verts.len() > 2
        && (v_max - v_min).abs() <= 1e-9 * v_max.abs().max(v_min.abs()).max(1.0)
    {
        v_min = v_min.min(0.0);
        v_max = v_max.max(0.0);
    }

    // Pick the widest ring's radius for adaptive sampling so the base of
    // a wide frustum doesn't end up as faceted as its tip.
    let max_radius = v_max.abs().max(v_min.abs()) * half_angle.sin().abs();
    if max_radius > 1e-9 {
        n_circ = (params.circle_segments_for_radius(max_radius) as usize).max(3);
    }

    // Keep the angular grid centered on the local axis rather than
    // subtracting two nearly equal apex-scale coordinates.
    let local = surface.as_any().downcast_ref::<solidgrad_geom::ConeSurface>()
        .and_then(|cone| frozen::local_cone_center(topo, face_id, cone));
    let y_dir = axis.cross(ref_dir);
    let mut mesh = TriangleMesh::new();
    let mut rows: Vec<Vec<u32>> = Vec::new();
    let mut scratch_pts = Vec::new();
    let pts_buf = precise.unwrap_or(&mut scratch_pts);
    let pts_start = pts_buf.len();

    // Helper to push normal for cone surface
    let push_cone_normal = |mesh: &mut TriangleMesh,
                            u: f64,
                            ref_dir: Vec3,
                            y_dir: Vec3,
                            axis: Vec3,
                            half_angle: f64,
                            reversed: bool| {
        // Cone outward normal: radial direction rotated by (π/2 - half_angle) toward axis
        let radial = u.cos() * ref_dir + u.sin() * y_dir;
        let normal = half_angle.cos() * radial - half_angle.sin() * axis;
        let (nx, ny, nz) = if reversed {
            (-normal.x as f32, -normal.y as f32, -normal.z as f32)
        } else {
            (normal.x as f32, normal.y as f32, normal.z as f32)
        };
        mesh.normals.extend_from_slice(&[nx, ny, nz]);
    };

    for j in 0..=n_height {
        let t = j as f64 / n_height as f64;
        let v = v_min + (v_max - v_min) * t;
        let r = v * half_angle.sin();

        let mut row = Vec::new();

        if r.abs() < 1e-12 {
            // Apex point - use average normal (axis direction)
            let pt = apex + v * half_angle.cos() * axis;
            pts_buf.push(pt);
            let idx = mesh.num_vertices() as u32;
            mesh.vertices.push(pt.x as f32);
            mesh.vertices.push(pt.y as f32);
            mesh.vertices.push(pt.z as f32);
            // At apex, normal is along the axis (degenerate point)
            let (nx, ny, nz) = if reversed {
                (axis.x as f32, axis.y as f32, axis.z as f32)
            } else {
                (-axis.x as f32, -axis.y as f32, -axis.z as f32)
            };
            mesh.normals.extend_from_slice(&[nx, ny, nz]);
            row.push(idx);
        } else {
            let center = apex + v * half_angle.cos() * axis;
            let center = local.map_or(center, |o| o + axis * (center - o).dot(axis));
            for i in 0..=n_circ {
                let u = 2.0 * PI * (i as f64 / n_circ as f64);
                let pt = center + r * (u.cos() * ref_dir + u.sin() * y_dir);
                pts_buf.push(pt);
                let idx = mesh.num_vertices() as u32;
                mesh.vertices.push(pt.x as f32);
                mesh.vertices.push(pt.y as f32);
                mesh.vertices.push(pt.z as f32);
                push_cone_normal(&mut mesh, u, ref_dir, y_dir, axis, half_angle, reversed);
                row.push(idx);
            }
        }

        rows.push(row);
    }

    if let Some(samples) = rulings {
        let endpoint = |row: &[u32], i: usize| row[if row.len() == 1 { 0 } else { i }];
        for j in 1..n_height {
            for (i, &node) in rows[j].iter().enumerate() {
                samples.push(StripSample::Generator(
                    node,
                    endpoint(&rows[0], i),
                    endpoint(&rows[n_height], i),
                    j as f64 / n_height as f64,
                ));
            }
        }
    }

    // Generate triangles between adjacent rows
    for j in 0..n_height {
        let bot = &rows[j];
        let top = &rows[j + 1];

        if bot.len() == 1 {
            let apex_idx = bot[0];
            for i in 0..(top.len() - 1) {
                if reversed {
                    mesh.indices
                        .extend_from_slice(&[apex_idx, top[i + 1], top[i]]);
                } else {
                    mesh.indices
                        .extend_from_slice(&[apex_idx, top[i], top[i + 1]]);
                }
            }
        } else if top.len() == 1 {
            let apex_idx = top[0];
            for i in 0..(bot.len() - 1) {
                if reversed {
                    mesh.indices
                        .extend_from_slice(&[bot[i], apex_idx, bot[i + 1]]);
                } else {
                    mesh.indices
                        .extend_from_slice(&[bot[i], bot[i + 1], apex_idx]);
                }
            }
        } else {
            for i in 0..n_circ {
                let bl = bot[i];
                let br = bot[i + 1];
                let tl = top[i];
                let tr = top[i + 1];
                if reversed {
                    mesh.indices.extend_from_slice(&[bl, tl, br]);
                    mesh.indices.extend_from_slice(&[br, tl, tr]);
                } else {
                    mesh.indices.extend_from_slice(&[bl, br, tl]);
                    mesh.indices.extend_from_slice(&[br, tr, tl]);
                }
            }
        }
    }

    align_winding_to_normals_precise(&mut mesh, &pts_buf[pts_start..]);
    mesh
}

/// Tessellate a conical sector face bounded by two constant-v rim chains
/// and two rulings — the shape produced by the boolean ruling splitter.
///
/// Renders the loop's own vertices verbatim (zipper triangulation between
/// the two rims) so both rims conform vertex-for-vertex with the
/// neighboring cap faces. Returns `None` for any loop that is not a plain
/// two-rim sector (full seam loops, wavy boundaries, apex fans), which
/// then falls through to the full-circumference grid path.
fn tessellate_cone_sector_two_chain(
    cone: &solidgrad_geom::ConeSurface,
    verts: &[Point3],
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let l = verts.len();
    if l < 4 {
        return None;
    }

    let axis = *cone.axis.as_ref();
    let ref_dir = *cone.ref_dir.as_ref();
    let y_dir = axis.cross(ref_dir);
    let ca = cone.half_angle.cos();
    let sa = cone.half_angle.sin();

    let uv_of = |p: &Point3| -> Option<(f64, f64)> {
        let d = *p - cone.apex;
        let v = d.dot(axis) / ca;
        let d_perp = d - d.dot(axis) * axis;
        if d_perp.norm() < 1e-9 {
            return None; // apex — not a sector loop
        }
        let u = d_perp.dot(y_dir).atan2(d_perp.dot(ref_dir));
        Some((u, v))
    };
    let uvs: Vec<(f64, f64)> = verts.iter().map(uv_of).collect::<Option<Vec<_>>>()?;

    let v_min = uvs.iter().map(|p| p.1).fold(f64::MAX, f64::min);
    let v_max = uvs.iter().map(|p| p.1).fold(f64::MIN, f64::max);
    if v_max - v_min < 1e-9 {
        return None;
    }
    const V_TOL: f64 = 1e-6;
    // Every vertex must sit on one of the two rims.
    if uvs
        .iter()
        .any(|p| (p.1 - v_min).abs() >= V_TOL && (p.1 - v_max).abs() >= V_TOL)
    {
        return None;
    }
    let on_bottom: Vec<bool> = uvs.iter().map(|p| (p.1 - v_min).abs() < V_TOL).collect();

    // Exactly one contiguous bottom run and one top run in the cyclic loop.
    let transitions = (0..l)
        .filter(|&i| on_bottom[i] != on_bottom[(i + 1) % l])
        .count();
    if transitions != 2 {
        return None;
    }
    // Rotate so the loop starts at the bottom run's first vertex.
    let start = (0..l)
        .find(|&i| on_bottom[i] && !on_bottom[(i + l - 1) % l])
        .unwrap_or(0);
    let idx = |k: usize| (start + k) % l;
    let n_bot = (0..l).take_while(|&k| on_bottom[idx(k)]).count();
    let bot_idx: Vec<usize> = (0..n_bot).map(idx).collect();
    let top_idx: Vec<usize> = (n_bot..l).map(idx).collect();
    if bot_idx.len() < 2 || top_idx.len() < 2 {
        return None;
    }

    // Unwrap u along each chain by continuity.
    let unwrap_chain = |ids: &[usize]| -> Vec<f64> {
        let mut out = Vec::with_capacity(ids.len());
        out.push(uvs[ids[0]].0);
        for &i in &ids[1..] {
            let prev: f64 = *out.last().unwrap();
            let mut du = (uvs[i].0 - prev).rem_euclid(2.0 * PI);
            if du > PI {
                du -= 2.0 * PI;
            }
            out.push(prev + du);
        }
        out
    };
    let mut bot_u = unwrap_chain(&bot_idx);
    let mut top_u = unwrap_chain(&top_idx);
    let mut bot_ids = bot_idx.clone();
    let mut top_ids = top_idx.clone();
    // Normalize both chains to ascending u (loop order has the top chain
    // descending).
    if bot_u.first() > bot_u.last() {
        bot_u.reverse();
        bot_ids.reverse();
    }
    if top_u.first() > top_u.last() {
        top_u.reverse();
        top_ids.reverse();
    }
    // Align top chain's unwrapped frame onto the bottom's.
    let shift = ((bot_u[0] - top_u[0]) / (2.0 * PI)).round() * 2.0 * PI;
    for u in &mut top_u {
        *u += shift;
    }
    // Corner columns must agree (rulings are vertical in uv).
    // Full frozen bands walk the whole turn (span == 2π, with the seam
    // vertex duplicated at both chain ends); anything beyond that is not a
    // band loop.
    let span = (bot_u[bot_u.len() - 1] - bot_u[0]).max(top_u[top_u.len() - 1] - top_u[0]);
    if !(1e-9..=2.0 * PI + 1e-3).contains(&span) {
        return None;
    }
    let tol = 1e-6_f64.max(span * 1e-9);
    if (bot_u[0] - top_u[0]).abs() > tol
        || (bot_u[bot_u.len() - 1] - top_u[top_u.len() - 1]).abs() > tol
    {
        return None;
    }

    // Emit vertices (each rail verbatim) with cone normals.
    let mut mesh = TriangleMesh::new();
    let mut push_vert = |p: &Point3, u: f64| -> u32 {
        if let Some(rail) = precise.as_mut() {
            rail.push(*p);
        }
        let i = (mesh.vertices.len() / 3) as u32;
        mesh.vertices
            .extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
        let radial = u.cos() * ref_dir + u.sin() * y_dir;
        let n = ca * radial - sa * axis;
        let (nx, ny, nz) = if reversed {
            (-n.x as f32, -n.y as f32, -n.z as f32)
        } else {
            (n.x as f32, n.y as f32, n.z as f32)
        };
        mesh.normals.extend_from_slice(&[nx, ny, nz]);
        i
    };
    let bot_m: Vec<u32> = bot_ids
        .iter()
        .zip(&bot_u)
        .map(|(&i, &u)| push_vert(&verts[i], u))
        .collect();
    let top_m: Vec<u32> = top_ids
        .iter()
        .zip(&top_u)
        .map(|(&i, &u)| push_vert(&verts[i], u))
        .collect();

    // When the rails share angular stations, the generator pairs
    // determine the diagonal. Independent projections can move either
    // endpoint ahead by a few ulps during an otherwise smooth edit.
    let world = cone.apex.coords().norm();
    let r_min = (v_min.abs().min(v_max.abs()) * sa).max(1e-6);
    let pair_u_tol = (16.0 * f64::EPSILON * world / r_min).min(1e-6).max(1e-11);
    let paired = bot_u.len() == top_u.len()
        && bot_u.iter().zip(&top_u).all(|(a, b)| (a - b).abs() < pair_u_tol);
    // Zipper triangulation marching by ascending u, using only the loop's
    // own vertices (no interpolation → no T-junctions against neighbors).
    let (mut i, mut j) = (0usize, 0usize);
    while i < bot_m.len() - 1 || j < top_m.len() - 1 {
        let advance_bottom = if paired {
            i == j
        } else if j == top_m.len() - 1 {
            true
        } else if i == bot_m.len() - 1 {
            false
        } else {
            bot_u[i + 1] <= top_u[j + 1]
        };
        // Quad convention (bl, br, tl, tr) → (bl, br, tl), (br, tr, tl);
        // zipper equivalents keep the same orientation.
        let tri = if advance_bottom {
            [bot_m[i], bot_m[i + 1], top_m[j]]
        } else {
            [bot_m[i], top_m[j + 1], top_m[j]]
        };
        if reversed {
            mesh.indices.extend_from_slice(&[tri[0], tri[2], tri[1]]);
        } else {
            mesh.indices.extend_from_slice(&tri);
        }
        if advance_bottom {
            i += 1;
        } else {
            j += 1;
        }
    }

    Some(mesh)
}

/// Fallback cone tessellation using direct z-axis coordinates.
fn tessellate_cone_direct(
    verts: &[Point3],
    z_min: f64,
    z_max: f64,
    r_at_zmin: f64,
    n_circ: usize,
    n_height: usize,
    reversed: bool,
) -> TriangleMesh {
    let r_at_zmax = verts
        .iter()
        .filter(|v| (v.z - z_max).abs() < 1e-6)
        .map(|v| (v.x * v.x + v.y * v.y).sqrt())
        .next()
        .unwrap_or(0.0);

    let mut mesh = TriangleMesh::new();
    let mut rows: Vec<Vec<u32>> = Vec::new();

    for j in 0..=n_height {
        let t = j as f64 / n_height as f64;
        let z = z_min + (z_max - z_min) * t;
        let r = r_at_zmin + (r_at_zmax - r_at_zmin) * t;

        let mut row = Vec::new();
        if r < 1e-12 {
            let idx = mesh.num_vertices() as u32;
            mesh.vertices.extend_from_slice(&[0.0f32, 0.0f32, z as f32]);
            row.push(idx);
        } else {
            for i in 0..=n_circ {
                let u = 2.0 * PI * (i as f64 / n_circ as f64);
                let idx = mesh.num_vertices() as u32;
                mesh.vertices.extend_from_slice(&[
                    (r * u.cos()) as f32,
                    (r * u.sin()) as f32,
                    z as f32,
                ]);
                row.push(idx);
            }
        }
        rows.push(row);
    }

    for j in 0..n_height {
        let bot = &rows[j];
        let top = &rows[j + 1];
        if bot.len() == 1 {
            let a = bot[0];
            for i in 0..(top.len() - 1) {
                if reversed {
                    mesh.indices.extend_from_slice(&[a, top[i + 1], top[i]]);
                } else {
                    mesh.indices.extend_from_slice(&[a, top[i], top[i + 1]]);
                }
            }
        } else if top.len() == 1 {
            let a = top[0];
            for i in 0..(bot.len() - 1) {
                if reversed {
                    mesh.indices.extend_from_slice(&[bot[i], a, bot[i + 1]]);
                } else {
                    mesh.indices.extend_from_slice(&[bot[i], bot[i + 1], a]);
                }
            }
        } else {
            for i in 0..n_circ {
                let bl = bot[i];
                let br = bot[i + 1];
                let tl = top[i];
                let tr = top[i + 1];
                if reversed {
                    mesh.indices.extend_from_slice(&[bl, tl, br]);
                    mesh.indices.extend_from_slice(&[br, tl, tr]);
                } else {
                    mesh.indices.extend_from_slice(&[bl, br, tl]);
                    mesh.indices.extend_from_slice(&[br, tr, tl]);
                }
            }
        }
    }

    mesh
}
/// Invert a point onto a torus's `(u, v)` parameters.
///
/// `u` runs around the major axis (along a filleted edge), `v` around the
/// tube (across the blend). Shared by the toroidal tessellators so the
/// grid path and the two-chain path agree on what a loop vertex's
/// parameters are.
fn torus_uv(torus: &solidgrad_geom::TorusSurface, pt: &Point3) -> (f64, f64) {
    let y = torus.axis.as_ref().cross(torus.ref_dir.as_ref());
    let d = *pt - torus.center;
    let ru = d.dot(torus.ref_dir.as_ref());
    let yu = d.dot(y);
    let u = yu.atan2(ru);
    let u = if u < 0.0 { u + 2.0 * PI } else { u };
    let tube_dir = *torus.ref_dir.as_ref() * u.cos() + y * u.sin();
    let in_tube_plane = d - tube_dir * torus.major_radius;
    let cv = in_tube_plane.dot(tube_dir);
    let sv = in_tube_plane.dot(torus.axis.as_ref());
    let v = sv.atan2(cv);
    let v = if v < 0.0 { v + 2.0 * PI } else { v };
    (u, v)
}

/// Tessellate a toroidal face by ruling between the two boundary chains
/// that run along `u`, exactly as [`tessellate_ruled_two_chain`] does for
/// cylinders.
///
/// This is what makes fillet blend patches weld. The grid path below
/// samples an invented uniform `u` schedule derived only from the loop's
/// *range*, so it drops vertices onto the rails that the neighbouring
/// plane and cylinder faces don't have — every patch becomes an island.
/// (Before torus faces reached a toroidal tessellator at all they meshed
/// to nothing, which hid this: an arc-profile fillet's 96 blend patches
/// contributed 6173mm of open boundary against a 276mm tolerance.)
/// Here the `u` columns come from the loop's own vertices, so the rails
/// reproduce the neighbours' sampling exactly; only `v` — which runs
/// across the blend, interior to the patch — is subdivided for smoothness.
fn tessellate_torus_two_chain(
    torus: &solidgrad_geom::TorusSurface,
    verts: &[Point3],
    reversed: bool,
    n_v: usize,
    mut precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    // Which vertex the loop happens to start at decides whether both
    // rails come out contiguous: a rail that spans the loop *closure* is
    // split in half by any linear scan, and the patch is rejected. Rather
    // than reason about which rotation is the right one, try them all —
    // a blend patch's loop is four vertices.
    let l = verts.len();
    for rot in 0..l {
        let rotated: Vec<Point3> = (0..l).map(|i| verts[(rot + i) % l]).collect();
        if let Some(mesh) = torus_two_chain_rotated(torus, &rotated, reversed, n_v, precise.as_deref_mut()) {
            return Some(mesh);
        }
    }
    None
}

/// One rotation attempt for [`tessellate_torus_two_chain`].
fn torus_two_chain_rotated(
    torus: &solidgrad_geom::TorusSurface,
    verts: &[Point3],
    reversed: bool,
    n_v: usize,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let l = verts.len();
    if l < 4 {
        return None;
    }
    let uvs: Vec<(f64, f64)> = verts.iter().map(|p| torus_uv(torus, p)).collect();

    // Unwrap u into a continuous sequence so a patch straddling the u=0
    // seam doesn't read as a 2π jump.
    let mut unwrapped: Vec<f64> = Vec::with_capacity(l);
    unwrapped.push(uvs[0].0);
    for uv in uvs.iter().skip(1) {
        let prev = *unwrapped.last().unwrap();
        let mut du = (uv.0 - prev).rem_euclid(2.0 * PI);
        if du > PI {
            du -= 2.0 * PI;
        }
        unwrapped.push(prev + du);
    }

    const RUN_EPS: f64 = 1e-9;
    // Split the loop into two runs monotonic in u — the two rails.
    let mut run_dir = 0i8;
    let mut flips: Vec<usize> = Vec::new();
    for i in 0..l - 1 {
        let du = unwrapped[i + 1] - unwrapped[i];
        let d = if du > RUN_EPS {
            1
        } else if du < -RUN_EPS {
            -1
        } else {
            continue;
        };
        if run_dir == 0 {
            run_dir = d;
        } else if d != run_dir {
            flips.push(i);
            run_dir = d;
        }
    }
    if flips.len() != 1 || run_dir == 0 {
        return None;
    }
    // Zero-Δu connector steps (the end edge joining the rails) belong to
    // the second chain.
    let mut split_at = flips[0] + 1;
    while split_at > 1 && (unwrapped[split_at - 1] - unwrapped[split_at - 2]).abs() <= RUN_EPS {
        split_at -= 1;
    }

    // Keep each chain's original 3D points alongside its parameters: the
    // rails must be emitted verbatim, not re-evaluated, or they'd drift
    // off the neighbour's vertices by rounding.
    let at = |i: usize| (unwrapped[i], uvs[i].1, verts[i]);
    let mut chain_a: Vec<(f64, f64, Point3)> = (0..split_at).map(at).collect();
    let mut chain_b: Vec<(f64, f64, Point3)> = (split_at..l).map(at).collect();
    // Where the two rails meet at a shared corner instead of being joined
    // by a connector edge, the disjoint split leaves one side with a
    // single vertex. Such a patch is still perfectly ruled — the rails
    // just share their endpoints — so hand the short side those corners
    // rather than rejecting it. (These are the patches next to a spherical
    // vertex blend; three of the 96 in an arc-profile fillet.)
    if chain_b.len() < 2 {
        chain_b = std::iter::once(at(split_at - 1))
            .chain((split_at..l).map(at))
            .chain(std::iter::once({
                // Close onto the first vertex, carrying its u forward a
                // whole turn so the chain stays monotonic after unwrap.
                let (u, v, p) = at(0);
                (
                    u + 2.0 * PI * ((unwrapped[l - 1] - u) / (2.0 * PI)).round(),
                    v,
                    p,
                )
            }))
            .collect();
    }
    if chain_a.len() < 2 {
        chain_a = ((0..split_at).map(at))
            .chain(std::iter::once(at(split_at)))
            .collect();
    }
    if chain_a.len() < 2 || chain_b.len() < 2 {
        return None;
    }
    if chain_a[0].0 > chain_a[chain_a.len() - 1].0 {
        chain_a.reverse();
    }
    if chain_b[0].0 > chain_b[chain_b.len() - 1].0 {
        chain_b.reverse();
    }
    // Align the chains' unwrapped frames, which can differ by whole turns.
    let shift = ((chain_a[0].0 - chain_b[0].0) / (2.0 * PI)).round() * 2.0 * PI;
    for p in &mut chain_b {
        p.0 += shift;
    }
    let (a0, a1) = (chain_a[0].0, chain_a[chain_a.len() - 1].0);
    let (b0, b1) = (chain_b[0].0, chain_b[chain_b.len() - 1].0);
    let span = (a1 - a0).max(b1 - b0);
    if span < RUN_EPS {
        return None;
    }
    let max_step = span / (chain_a.len().min(chain_b.len()) as f64 - 1.0).max(1.0);
    let range_tol = (1.5 * max_step).max(1e-6);
    if (a0 - b0).abs() > range_tol || (a1 - b1).abs() > range_tol {
        return None;
    }

    // Columns. When both rails carry the same number of vertices — the
    // ordinary blend patch, and any patch whose neighbours subdivided both
    // rails alike — pair them index-for-index and use the loop's points
    // verbatim. Building a *union* grid instead would invent a column
    // wherever the two rails' u values differ slightly (they routinely do,
    // by a hundredth of a radian), and every invented column is a vertex
    // the neighbouring face does not have — i.e. a crack. Only when the
    // rails genuinely differ in length do we fall back to the union grid
    // and interpolate the shorter one.
    let paired: Option<Vec<(Point3, Point3, f64, f64)>> = if chain_a.len() == chain_b.len() {
        Some(
            chain_a
                .iter()
                .zip(chain_b.iter())
                .map(|(a, b)| (a.2, b.2, a.1, b.1))
                .collect(),
        )
    } else {
        None
    };

    let mut grid: Vec<f64> = chain_a.iter().map(|p| p.0).collect();
    grid.extend(chain_b.iter().map(|p| p.0));
    grid.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    grid.dedup_by(|x, y| (*x - *y).abs() < RUN_EPS);
    if grid.len() < 2 && paired.is_none() {
        return None;
    }

    // Sample a chain at u: reuse its own point when u is one of its
    // vertices, otherwise interpolate v and evaluate on the surface.
    let sample = |chain: &[(f64, f64, Point3)], u: f64| -> (f64, Option<Point3>) {
        for p in chain {
            if (p.0 - u).abs() < RUN_EPS {
                return (p.1, Some(p.2));
            }
        }
        let first = chain[0];
        let last = chain[chain.len() - 1];
        if u <= first.0 {
            return (first.1, None);
        }
        if u >= last.0 {
            return (last.1, None);
        }
        for w in chain.windows(2) {
            if u >= w[0].0 && u <= w[1].0 {
                let t = (u - w[0].0) / (w[1].0 - w[0].0).max(RUN_EPS);
                // v is an angle: interpolate the short way round.
                let mut dv = w[1].1 - w[0].1;
                if dv > PI {
                    dv -= 2.0 * PI;
                } else if dv < -PI {
                    dv += 2.0 * PI;
                }
                return (w[0].1 + dv * t, None);
            }
        }
        (last.1, None)
    };

    let n_v = n_v.max(1);
    let columns: Vec<(f64, f64, Option<Point3>, Option<Point3>)> = match &paired {
        Some(cols) => cols
            .iter()
            .map(|(pa, pb, va, vb)| (*va, *vb, Some(*pa), Some(*pb)))
            .collect(),
        None => grid
            .iter()
            .map(|&u| {
                let (v_a, p_a) = sample(&chain_a, u);
                let (v_b, p_b) = sample(&chain_b, u);
                (v_a, v_b, p_a, p_b)
            })
            .collect(),
    };
    let n_cols = columns.len();
    if n_cols < 2 {
        return None;
    }

    let mut mesh = TriangleMesh::new();
    let mut scratch = Vec::new();
    let points = precise.unwrap_or(&mut scratch);
    let start = points.len();
    for &(v_a, v_b, p_a, p_b) in &columns {
        // The column's u comes from whichever rail point we have; both
        // rails share it to within the dedup tolerance.
        let u = p_a.or(p_b).map(|p| torus_uv(torus, &p).0).unwrap_or(v_a);
        // Cross-tube sweep, the short way round.
        let mut dv = v_b - v_a;
        if dv > PI {
            dv -= 2.0 * PI;
        } else if dv < -PI {
            dv += 2.0 * PI;
        }
        for j in 0..=n_v {
            let t = j as f64 / n_v as f64;
            let v = v_a + dv * t;
            // Pin the rails to the loop's own points where we have them.
            let pt = if j == 0 {
                p_a.unwrap_or_else(|| torus.evaluate(Point2::new(u, v)))
            } else if j == n_v {
                p_b.unwrap_or_else(|| torus.evaluate(Point2::new(u, v)))
            } else {
                torus.evaluate(Point2::new(u, v))
            };
            points.push(pt);
            let normal = *torus.normal(Point2::new(u, v));
            mesh.vertices
                .extend_from_slice(&[pt.x as f32, pt.y as f32, pt.z as f32]);
            let (nx, ny, nz) = if reversed {
                (-normal.x as f32, -normal.y as f32, -normal.z as f32)
            } else {
                (normal.x as f32, normal.y as f32, normal.z as f32)
            };
            mesh.normals.extend_from_slice(&[nx, ny, nz]);
        }
    }

    let out = torus_grid_indices(torus, mesh, &points[start..], n_cols, n_v, reversed);
    if out.is_none() {
        points.truncate(start);
    }
    out
}

fn torus_grid_indices(
    torus: &solidgrad_geom::TorusSurface,
    mut mesh: TriangleMesh,
    points: &[Point3],
    n_cols: usize,
    n_v: usize,
    reversed: bool,
) -> Option<TriangleMesh> {
    let stride = (n_v + 1) as u32;
    for i in 0..n_cols - 1 {
        for j in 0..n_v {
            let bl = i as u32 * stride + j as u32;
            let tl = bl + 1;
            let br = bl + stride;
            let tr = br + 1;
            // Same orientation test the grid path uses: compare the raw
            // quad normal against the analytic outward normal and emit the
            // winding this face actually wants. Use binary64 positions so
            // distant coordinates do not collapse under f32 quantization.
            let (pbl, pbr, ptl, ptr) = (
                points[bl as usize],
                points[br as usize],
                points[tl as usize],
                points[tr as usize],
            );
            let e = pbr - pbl;
            let f = ptl - pbl;
            let n = e.cross(f);
            let mid = pbl + (ptr - pbl) * 0.5;
            let (mu, mv) = torus_uv(torus, &mid);
            let outward = *torus.normal(Point2::new(mu, mv));
            let dot = n.dot(outward);
            let want_reversed = if reversed { dot > 0.0 } else { dot < 0.0 };
            if want_reversed {
                mesh.indices.extend_from_slice(&[bl, tl, br, br, tl, tr]);
            } else {
                mesh.indices.extend_from_slice(&[bl, br, tl, br, tr, tl]);
            }
        }
    }
    if mesh.indices.is_empty() {
        return None;
    }
    Some(mesh)
}

/// Tessellate a toroidal face.
///
/// Uses UV grid sampling similar to sphere tessellation.
fn tessellate_toroidal_face(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    toroidal_face_grid(topo, geom, face_id, params, reversed, None)
}

fn toroidal_face_grid(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    mut precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    if topo.drilled_chain.is_some_and(|x| (x.base..x.base + 8).contains(&face.surface_index)) {
        // The exterior quarter of a tube stays regular even when the
        // unused inner part would fold through the axis.
        if let Some(torus) = surface.as_any().downcast_ref::<solidgrad_geom::TorusSurface>() {
            let steps = |r| params.circle_segments_for_radius(r).div_ceil(4).max(1) as usize;
            let nu = steps(torus.major_radius + torus.minor_radius);
            let stations = topo.drilled_chain.and_then(|chain| {
                edge_samples::plate_corner(topo, geom, face.surface_index - chain.base, nu)
            });
            let columns = stations.as_ref().map_or(nu + 1, |(_, angles)| angles.len());
            let nv = steps(torus.minor_radius);
            let world = torus.center.coords().norm();
            let pin = (64.0 * f64::EPSILON * world >= 1e-10).then(|| {
                let boundary = edge_samples::loop_points(topo, geom, face.outer_loop, params);
                let min_r = torus.minor_radius.abs().min(torus.major_radius.abs().max(torus.minor_radius.abs()));
                let step = min_r * (0.5 * PI / nu.max(nv).max(1) as f64);
                let limit = (16.0 * f64::EPSILON * world).min(0.25 * step);
                (boundary, limit)
            });
            let mut mesh = TriangleMesh::new();
            let mut scratch = Vec::new();
            let points = precise.unwrap_or(&mut scratch);
            let start = points.len();
            for i in 0..columns {
                let u = stations.as_ref().map_or_else(
                    || 0.5 * PI * i as f64 / nu as f64,
                    |(_, angles)| angles[i],
                );
                for j in 0..=nv {
                    let uv = Point2::new(u, 0.5 * PI * j as f64 / nv as f64);
                    let mut p = surface.evaluate(uv);
                    if i == 0 || i + 1 == columns || j == 0 || j == nv {
                        if let Some((ref boundary, limit)) = pin {
                            let mut matched: Option<Point3> = None;
                            let mut ambiguous = false;
                            for &bp in boundary {
                                if (bp - p).norm() <= limit {
                                    if let Some(prev) = matched {
                                        if prev != bp {
                                            ambiguous = true;
                                            break;
                                        }
                                    } else {
                                        matched = Some(bp);
                                    }
                                }
                            }
                            if !ambiguous {
                                if let Some(bp) = matched {
                                    p = bp;
                                }
                            }
                        }
                    }
                    let n = *surface.normal(uv) * if reversed { -1. } else { 1. };
                    points.push(p);
                    mesh.vertices.extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
                    mesh.normals.extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
                }
            }
            return torus_grid_indices(torus, mesh, &points[start..], columns, nv, reversed).unwrap_or_default();
        }
    }
    // Use the wider of the major and tube radii to size the segmentation.
    // A small fillet torus (tiny tube) doesn't need many around-the-major-
    // axis samples; the major arc is the dominant curvature.
    let torus_radius = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::TorusSurface>()
        .map(|t| t.major_radius.abs().max(t.minor_radius.abs()).max(1e-6));
    let n_circ = if let Some(r) = torus_radius {
        (params.circle_segments_for_radius(r) as usize).max(3)
    } else {
        params.circle_segments.max(3) as usize
    };

    // A full-revolution torus band (a revolved fillet arc) is bounded like
    // a primitive cylinder wall: two rim circles, each a single closed
    // half-edge on its seam vertex, joined by a seam edge — four half-edges
    // on two distinct vertices, both at the same u. Its patch is the whole
    // u turn and the short v arc between the two rims; neither the
    // two-chain rails nor the loop's own (zero) u span describe it.
    // A clipped torus can retain more than half the tube. The cutting
    // support resolves the branch even at diametrically opposite endpoints.
    let section = solidgrad_primitives::TorusBand::from_solid(topo, geom);
    let seam_band = if let Some((chart, _, _)) = section {
        Some((0., 2. * PI, chart.uv(0., -1.).y, chart.uv(0., 1.).y))
    } else {
        surface
            .as_any()
            .downcast_ref::<solidgrad_geom::TorusSurface>()
            .and_then(|torus| torus_seam_band_range(topo, face, torus))
    };

    // Prefer the two-chain path: it takes its u columns from the loop
    // itself, so the rails weld with the neighbouring plane and cylinder
    // faces. Falls through to the grid path for loops it can't split into
    // two u-monotonic rails (a full untrimmed donut, whose four boundary
    // half-edges all sit on one seam vertex).
    if let Some(torus) = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::TorusSurface>()
    {
        let finished_rim = topo.bore_finishes().any(|[_, _, band]| band == face.surface_index);
        let verts = if finished_rim {
            edge_samples::loop_points(topo, geom, face.outer_loop, params)
        } else {
            topo.loop_half_edges(face.outer_loop)
                .map(|he| topo.vertices[topo.half_edges[he].origin].point)
                .collect()
        };
        // Subdivision across the tube, scaled to how much of the tube this
        // face actually covers. A fillet blend is already split into
        // several faces along v, so each patch needs little or no interior
        // subdivision — and patches that share a v range derive the same
        // count, so the end edges they share stay welded.
        let uv: Vec<(f64, f64)> = verts.iter().map(|p| torus_uv(torus, p)).collect();
        // The rails use the short arc across the tube. In particular,
        // angles just below zero must not turn a quarter round into a
        // three-quarter sweep. Snap roundoff before rounding up so two
        // tangent patches share their meridian subdivision count.
        let v0 = uv.first().map_or(0.0, |p| p.1);
        let mut bounds = (0.0_f64, 0.0_f64);
        for &(_, v) in &uv {
            let dv = (v - v0 + PI).rem_euclid(2.0 * PI) - PI;
            bounds = (bounds.0.min(dv), bounds.1.max(dv));
        }
        let v_span = bounds.1 - bounds.0;
        let n_full = params.circle_segments_for_radius(torus.minor_radius.abs().max(1e-6)) as f64;
        let v_slack = (8.0 * f64::EPSILON * torus.center.coords().norm() * n_full
            / (2.0 * PI * torus.minor_radius.abs().max(1e-6)))
            .clamp(1e-9, 1e-3);
        let n_v = ((n_full * v_span / (2.0 * PI) - v_slack).ceil() as usize).max(1);
        // The volume removed at a rounded bore is a small difference
        // of two swept areas. Resolve its quarter arc to at least 16
        // intervals to limit the relative bias in the setback derivative.
        let n_v = if finished_rim {
            n_v.max(16)
        } else {
            n_v
        };
        let two_chain = if seam_band.is_none() {
            rim::grid(topo, geom, face_id, n_v, reversed, precise.as_deref_mut()).or_else(|| {
                tessellate_torus_two_chain(torus, &verts, reversed, n_v, precise.as_deref_mut())
            })
        } else {
            None
        };
        if let Some(mesh) = two_chain {
            return mesh;
        }
    }

    let mut mesh = TriangleMesh::new();

    // Derive the face's actual u/v range from its outer loop vertices
    // instead of tessellating the entire torus donut. A plane↔cylinder
    // fillet torus blend only covers a small rectangular patch in (u, v)
    // space — rendering the full 2π×2π domain produced the overhanging
    // ring we saw in the pork-chop render that poked 4 units above the
    // top cap and below the bottom cap. Falls back to the full domain
    // when the face doesn't expose a `TorusSurface` we can invert.
    let ((default_u_min, default_u_max), (default_v_min, default_v_max)) = surface.domain();
    let (u_min, u_max, v_min, v_max) = if let Some(range) = seam_band {
        range
    } else if let Some(torus) = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::TorusSurface>()
    {
        let verts: Vec<_> = topo
            .loop_half_edges(face.outer_loop)
            .map(|he| topo.vertices[topo.half_edges[he].origin].point)
            .collect();
        let y = torus.axis.as_ref().cross(torus.ref_dir.as_ref());
        let mut us = Vec::new();
        let mut vs = Vec::new();
        for pt in &verts {
            let d = *pt - torus.center;
            // u: angle around torus major axis from ref_dir → y
            let ru = d.dot(torus.ref_dir.as_ref());
            let yu = d.dot(y);
            let u = yu.atan2(ru);
            let u = if u < 0.0 { u + 2.0 * PI } else { u };
            // v: angle around tube. project d onto (tube_center_dir, axis) plane.
            let tube_dir = *torus.ref_dir.as_ref() * u.cos() + y * u.sin();
            let in_tube_plane = d - tube_dir * torus.major_radius;
            let cv = in_tube_plane.dot(tube_dir);
            let sv = in_tube_plane.dot(torus.axis.as_ref());
            let v = sv.atan2(cv);
            let v = if v < 0.0 { v + 2.0 * PI } else { v };
            us.push(u);
            vs.push(v);
        }
        if us.len() >= 2 {
            us.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            vs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let (u_lo, u_hi) = (us[0], us[us.len() - 1]);
            let (v_lo, v_hi) = (vs[0], vs[vs.len() - 1]);
            // A full (untrimmed) torus — e.g. `make_torus` — has one seam
            // vertex shared by all four boundary half-edges, so the loop
            // spans zero in (u, v). Fall back to the whole donut domain
            // rather than collapsing to a degenerate point. (Trimmed
            // fillet-blend patches span a real rectangle and keep their
            // derived range.)
            if (u_hi - u_lo) < 1e-9 || (v_hi - v_lo) < 1e-9 {
                (default_u_min, default_u_max, default_v_min, default_v_max)
            } else {
                (u_lo, u_hi, v_lo, v_hi)
            }
        } else {
            (default_u_min, default_u_max, default_v_min, default_v_max)
        }
    } else {
        (default_u_min, default_u_max, default_v_min, default_v_max)
    };

    // Scale n_u / n_v by the fraction of the full torus the face covers.
    let u_frac = (u_max - u_min) / (2.0 * PI);
    let v_frac = (v_max - v_min) / (2.0 * PI);
    // A full torus loses a factor sinc(2π/n) on each of two
    // independent circles. Scale both counts by sqrt(2) to match
    // the leading relative volume error of one polygonal cylinder.
    // Preserve the quadrant extrema and leave trimmed rails alone.
    let n_circ = if torus_radius.is_some()
        && seam_band.is_none()
        && face.inner_loops.is_empty()
        && topo.loop_len(face.outer_loop) == 4
        && topo
            .loop_half_edges(face.outer_loop)
            .map(|he| topo.half_edges[he].origin)
            .all(|id| id == topo.half_edges[topo.loops[face.outer_loop].half_edge].origin)
    {
        // Diagonal edges span both angles. Let the full grid apply
        // the sqrt(2) factor after capping the base circle, as on the
        // sphere. A closed torus has no shared boundary to resample.
        let adaptive = params.chord_tolerance.is_some() || params.angular_tolerance.is_some();
        let n_circ = if adaptive {
            let t = surface
                .as_any()
                .downcast_ref::<solidgrad_geom::TorusSurface>()
                .unwrap();
            // The two radial sag bounds add: (R + r) + r.
            let radius = t.major_radius.abs() * 0.5 + t.minor_radius.abs();
            n_circ.max(params.circle_segments_for_radius(radius) as usize)
        } else {
            n_circ
        };
        let limit = if adaptive || params.circle_segments > ADAPTIVE_SEG_CEIL {
            EXPLICIT_SEG_CEIL
        } else {
            ADAPTIVE_SEG_CEIL
        };
        (4 * (n_circ as f64 * std::f64::consts::SQRT_2 / 4.).ceil() as usize).min(limit as usize)
    } else {
        n_circ
    };
    let (n_u, n_v) = if let Some((chart, _, _)) = section {
        let grid = axial_grid::Grid::new(chart, params);
        (grid.columns as usize, grid.rows as usize)
    } else {
        (((n_circ as f64 * u_frac).ceil() as usize).max(2),
         ((n_circ as f64 * v_frac).ceil() as usize).max(2))
    };

    // Generate grid of vertices with analytical normals
    for j in 0..=n_v {
        let v = v_min + (v_max - v_min) * (j as f64 / n_v as f64);
        for i in 0..=n_u {
            let u = u_min + (u_max - u_min) * (i as f64 / n_u as f64);
            let uv = Point2::new(u, v);
            let pt = surface.evaluate(uv);
            if let Some(points) = precise.as_mut() {
                points.push(pt);
            }
            let normal = *surface.normal(uv);
            mesh.vertices.push(pt.x as f32);
            mesh.vertices.push(pt.y as f32);
            mesh.vertices.push(pt.z as f32);
            let (nx, ny, nz) = if reversed {
                (-normal.x as f32, -normal.y as f32, -normal.z as f32)
            } else {
                (normal.x as f32, normal.y as f32, normal.z as f32)
            };
            mesh.normals.extend_from_slice(&[nx, ny, nz]);
        }
    }

    // Generate triangles with per-quad winding consistency: compare
    // each quad's candidate CCW normal (from its own (bl, br, tl)
    // vertex order in the generated mesh) against the torus surface's
    // analytical outward normal at the quad's (u, v) midpoint. Flip
    // the winding when they disagree. Needed for plane-cyl blend-torus
    // faces near armpit junctions, where the torus's (u, v)
    // parameterization winds CCW-inward in some u-ranges after trim
    // snapping — the vertex normals are already outward (set from
    // `surface.normal(uv)` in the loop above), but the face winding
    // Three.js's `computeVertexNormals` derives for rendering would
    // point the opposite way.
    let torus_ref = surface
        .as_any()
        .downcast_ref::<solidgrad_geom::TorusSurface>();
    let stride = (n_u + 1) as u32;
    for j in 0..n_v {
        for i in 0..n_u {
            let bl = j as u32 * stride + i as u32;
            let br = bl + 1;
            let tl = bl + stride;
            let tr = tl + 1;

            let mut flip = false;
            if let Some(torus) = torus_ref {
                let du = (u_max - u_min) / n_u as f64;
                let dv = (v_max - v_min) / n_v as f64;
                let u_mid = u_min + du * (i as f64 + 0.5);
                let v_mid = v_min + dv * (j as f64 + 0.5);
                let p_bl_x = mesh.vertices[3 * bl as usize] as f64;
                let p_bl_y = mesh.vertices[3 * bl as usize + 1] as f64;
                let p_bl_z = mesh.vertices[3 * bl as usize + 2] as f64;
                let p_br_x = mesh.vertices[3 * br as usize] as f64;
                let p_br_y = mesh.vertices[3 * br as usize + 1] as f64;
                let p_br_z = mesh.vertices[3 * br as usize + 2] as f64;
                let p_tl_x = mesh.vertices[3 * tl as usize] as f64;
                let p_tl_y = mesh.vertices[3 * tl as usize + 1] as f64;
                let p_tl_z = mesh.vertices[3 * tl as usize + 2] as f64;
                let ex = p_br_x - p_bl_x;
                let ey = p_br_y - p_bl_y;
                let ez = p_br_z - p_bl_z;
                let fx = p_tl_x - p_bl_x;
                let fy = p_tl_y - p_bl_y;
                let fz = p_tl_z - p_bl_z;
                let nx = ey * fz - ez * fy;
                let ny = ez * fx - ex * fz;
                let nz = ex * fy - ey * fx;
                let outward = *torus.normal(Point2::new(u_mid, v_mid));
                let dot = nx * outward.x + ny * outward.y + nz * outward.z;
                if reversed {
                    flip = dot > 0.0;
                } else {
                    flip = dot < 0.0;
                }
            }

            // `flip` is already the *absolute* answer — it was computed
            // against the orientation this face wants (outward for a
            // Forward face, inward for a Reversed one, i.e. a cavity).
            // XOR-ing `reversed` back in would apply the correction twice
            // and wind every cavity torus outward, which makes a subtracted
            // torus *add* its volume instead of removing it. Fall back to
            // the raw `reversed` only when there was no TorusSurface to
            // compare against.
            let effective_reversed = if torus_ref.is_some() { flip } else { reversed };
            if effective_reversed {
                mesh.indices.extend_from_slice(&[bl, tl, br, br, tl, tr]);
            } else {
                mesh.indices.extend_from_slice(&[bl, br, tl, br, tr, tl]);
            }
        }
    }

    mesh
}

/// `(u_min, u_max, v_min, v_max)` for a full-revolution torus band — a
/// face whose outer loop is four half-edges on exactly two distinct
/// vertices that share a u (see `tessellate_toroidal_face`). The v range
/// runs the short way between the two rims (a blend arc is always under
/// half a turn). `None` for any other loop.
fn torus_seam_band_range(
    topo: &Topology,
    face: &solidgrad_topo::Face,
    torus: &solidgrad_geom::TorusSurface,
) -> Option<(f64, f64, f64, f64)> {
    if !face.inner_loops.is_empty() {
        return None;
    }
    let verts: Vec<Point3> = topo
        .loop_half_edges(face.outer_loop)
        .map(|he| topo.vertices[topo.half_edges[he].origin].point)
        .collect();
    if verts.len() != 4 {
        return None;
    }
    let tol = 1e-9 * (torus.major_radius.abs() + torus.minor_radius.abs()).max(1.0);
    let mut distinct: Vec<Point3> = Vec::new();
    for p in &verts {
        if !distinct.iter().any(|q| (q - p).norm() < tol) {
            distinct.push(*p);
        }
    }
    if distinct.len() != 2 {
        return None;
    }
    let (ua, va) = torus_uv(torus, &distinct[0]);
    let (ub, vb) = torus_uv(torus, &distinct[1]);
    let mut du = (ub - ua).rem_euclid(2.0 * PI);
    if du > PI {
        du -= 2.0 * PI;
    }
    if du.abs() > 1e-6 {
        return None;
    }
    let mut dv = (vb - va).rem_euclid(2.0 * PI);
    if dv > PI {
        dv -= 2.0 * PI;
    }
    if dv.abs() < 1e-9 {
        return None;
    }
    let (v_lo, v_hi) = if dv > 0.0 {
        (va, va + dv)
    } else {
        (va + dv, va)
    };
    Some((ua, ua + 2.0 * PI, v_lo, v_hi))
}

/// Tessellate a trimmed face of any parametric surface inside its boundary
/// loops (B-spline/NURBS faces, and analytic faces whose trim the analytic
/// paths cannot represent). `domain` is the parameter box to search: the
/// surface's own for bounded surfaces, a box around the loops for unbounded
/// ones (a cylinder's v runs to ±1e10).
///
/// Each loop vertex is inverted to the surface's (u, v); the resulting
/// parameter-space polygon (outer + holes) is earcut, seeded with interior
/// grid points, refined by conforming bisection of interior edges that are
/// long or sag off the surface, and flipped toward Delaunay — the same
/// scheme as [`tessellate_spherical_region`], with surface inversion in
/// place of the stereographic projection. Every boundary vertex is kept
/// exactly, so the patch welds to its neighbours.
///
/// `None` when the loops do not invert cleanly onto the surface (a loop
/// crossing a periodic seam, a vertex off the surface) or the parameter
/// polygon is degenerate, leaving the caller its untrimmed fallback.
fn tessellate_trimmed_region(
    surface: &dyn solidgrad_geom::Surface,
    domain: ((f64, f64), (f64, f64)),
    loops: &[Vec<Point3>],
    params: &TessellationParams,
    reversed: bool,
) -> Option<TriangleMesh> {
    use std::collections::{HashMap, HashSet};
    let outer = loops.first()?;
    if outer.len() < 3 {
        return None;
    }
    let ((u0, u1), (v0, v1)) = domain;
    if !(u1 > u0 && v1 > v0) {
        return None;
    }

    // Size of the face, from its boundary.
    let (mut lo, mut hi) = (outer[0], outer[0]);
    for p in loops.iter().flatten() {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    let diag = (hi - lo).norm();
    if diag.is_nan() || diag <= 1e-9 {
        return None;
    }
    // Relative to the face, with an absolute floor: STEP writers place
    // boundary vertices to their modelling tolerance (~1e-3 mm), so a
    // millimetre-sized face cannot demand sub-micron inversion.
    let tol = (1e-4 * diag).max(1e-3);

    let grid = solidgrad_geom::surface_sample_grid(surface, domain, 24);

    // Work in parameter space scaled to (roughly) model units: a patch whose
    // u spans 0.01 while v spans 1 is wildly anisotropic, and Delaunay flips
    // in raw (u, v) then keep re-creating edges that are long in 3D — the
    // bisection never converges. Scale each axis by the mean |∂S| along it.
    let mean_len = |f: &dyn Fn(Point2) -> Vec3| {
        grid.iter().map(|g| f(g.0).norm()).sum::<f64>() / grid.len() as f64
    };
    let ku = mean_len(&|w| surface.d_du(w)).max(1e-12);
    let kv = mean_len(&|w| surface.d_dv(w)).max(1e-12);

    // Whether the surface closes on itself in u / v (a periodic seam).
    let closed_in = |axis: usize| -> bool {
        (0..=8).all(|i| {
            let t = i as f64 / 8.0;
            let (a, b) = if axis == 0 {
                let v = v0 + (v1 - v0) * t;
                (Point2::new(u0, v), Point2::new(u1, v))
            } else {
                let u = u0 + (u1 - u0) * t;
                (Point2::new(u, v0), Point2::new(u, v1))
            };
            (surface.evaluate(a) - surface.evaluate(b)).norm() <= 10.0 * tol
        })
    };
    let closed = (closed_in(0), closed_in(1));

    // Invert every loop vertex into (scaled) parameter space.
    let mut raw: Vec<Vec<(Point3, (f64, f64))>> = Vec::with_capacity(loops.len());
    for l in loops {
        let mut guess: Option<Point2> = None;
        let mut l2 = Vec::with_capacity(l.len());
        for p in l {
            let (w, d) =
                solidgrad_geom::invert_surface_point(surface, domain, p, guess, &grid, tol);
            if d > 10.0 * tol {
                return None;
            }
            guess = Some(w);
            l2.push((*p, (w.x * ku, w.y * kv)));
        }
        // A straight model-space edge need not be straight in parameter
        // space (a rational patch, a skewed one): its two end samples alone
        // would trim along the wrong curve — 15% too much area on a weighted
        // patch. Where a segment's parameter midpoint lifts off the model
        // chord, follow the chord with inverted intermediate points. They
        // lie on the neighbour's edge, so the welder heals the T-junctions.
        let mut dense = Vec::with_capacity(l2.len());
        let n = l2.len();
        for i in 0..n {
            let (pa, wa) = l2[i];
            let (pb, wb) = l2[(i + 1) % n];
            dense.push((pa, wa));
            // A jump across half the domain is a periodic seam crossing
            // (unwrapped below), not a curved image of a straight edge.
            if (closed.0 && (wb.0 - wa.0).abs() > 0.5 * ku * (u1 - u0))
                || (closed.1 && (wb.1 - wa.1).abs() > 0.5 * kv * (v1 - v0))
            {
                continue;
            }
            let len = (pb - pa).norm();
            // Probe off-centre too: a symmetric distortion can put the
            // midpoint exactly on the chord.
            let off = [0.25, 0.5, 0.75]
                .iter()
                .map(|&t| {
                    let w = Point2::new(
                        (wa.0 + (wb.0 - wa.0) * t) / ku,
                        (wa.1 + (wb.1 - wa.1) * t) / kv,
                    );
                    (surface.evaluate(w) - (pa + (pb - pa) * t)).norm()
                })
                .fold(0.0f64, f64::max);
            if off <= (10.0 * tol).max(0.02 * len) {
                continue;
            }
            // Only a segment whose chord lies ON the surface is a straight
            // edge; a chord of a sampled curved edge sags off it and stays
            // as it is.
            let k = 16usize;
            let mut g = Some(Point2::new(wa.0 / ku, wa.1 / kv));
            let mut extra = Vec::with_capacity(k - 1);
            for j in 1..k {
                let p = pa + (pb - pa) * (j as f64 / k as f64);
                let (w, d) =
                    solidgrad_geom::invert_surface_point(surface, domain, &p, g, &grid, tol);
                if d > 0.1 * tol {
                    extra.clear();
                    break;
                }
                g = Some(w);
                extra.push((p, (w.x * ku, w.y * kv)));
            }
            dense.extend(extra);
        }
        raw.push(dense);
    }

    // Periodic seams. A surface closed in u (or v) — a revolved profile, a
    // tube — puts the seam inside faces: a loop that crosses it jumps a whole
    // period between neighbouring samples, and a band that runs all the way
    // round has two loops that each wind once. Unwrap each loop into a
    // continuous polyline; lifting wraps the parameter back into the domain.
    let period = (ku * (u1 - u0), kv * (v1 - v0));
    // Back to the surface's own parameters, wrapping across a closed seam.
    let unscale = |w: (f64, f64)| {
        let (mut u, mut v) = (w.0 / ku, w.1 / kv);
        if closed.0 {
            u = u0 + (u - u0).rem_euclid(u1 - u0);
        }
        if closed.1 {
            v = v0 + (v - v0).rem_euclid(v1 - v0);
        }
        Point2::new(u, v)
    };
    let mut winding: Vec<(i64, i64)> = Vec::with_capacity(raw.len());
    for l in &mut raw {
        let (mut su, mut sv) = (0.0, 0.0);
        let mut prev = l[0].1;
        for (k, item) in l.iter_mut().enumerate() {
            let (mut a, mut b) = item.1;
            if k > 0 {
                a += su;
                b += sv;
                if closed.0 && (a - prev.0).abs() > 0.5 * period.0 {
                    let s = -(a - prev.0).signum() * period.0;
                    su += s;
                    a += s;
                }
                if closed.1 && (b - prev.1).abs() > 0.5 * period.1 {
                    let s = -(b - prev.1).signum() * period.1;
                    sv += s;
                    b += s;
                }
            }
            item.1 = (a, b);
            prev = (a, b);
        }
        // Closing segment: the net shift back to the first vertex.
        let first = l[0].1;
        let wu = if closed.0 {
            ((prev.0 - first.0) / period.0).round() as i64
        } else {
            0
        };
        let wv = if closed.1 {
            ((prev.1 - first.1) / period.1).round() as i64
        } else {
            0
        };
        winding.push((wu, wv));
    }

    // Assemble the polygon loops. Non-winding loops stand as they are. Two
    // loops winding once in opposite senses bound a band: cut it along the
    // seam into one strip — the first loop's run, its start re-entered one
    // period on, then the second loop's run from the vertex nearest that
    // cut, back down to its own start minus the period.
    let winders: Vec<usize> = (0..raw.len()).filter(|&i| winding[i] != (0, 0)).collect();
    let mut final_loops: Vec<Vec<(Point3, (f64, f64))>> = Vec::with_capacity(raw.len());
    match winders.as_slice() {
        [] => final_loops = raw,
        &[ia, ib]
            if winding[ia].0 == -winding[ib].0
                && winding[ia].1 == -winding[ib].1
                && (winding[ia].0.abs() + winding[ia].1.abs()) == 1 =>
        {
            let (wu, wv) = winding[ia];
            let shift = (wu as f64 * period.0, wv as f64 * period.1);
            let a = &raw[ia];
            let b = &raw[ib];
            let mut strip: Vec<(Point3, (f64, f64))> = a.clone();
            let a0 = a[0];
            let cut = (a0.1 .0 + shift.0, a0.1 .1 + shift.1);
            strip.push((a0.0, cut));
            // B's vertex nearest the cut position along the seam's cross axis,
            // with B shifted so that vertex lands on the cut side.
            let across = |w: (f64, f64)| if wu != 0 { w.0 } else { w.1 };
            let per_across = if wu != 0 { period.0 } else { period.1 };
            let j = (0..b.len())
                .min_by(|&x, &y| {
                    let dx = (across(b[x].1) - across(cut)).rem_euclid(per_across);
                    let dy = (across(b[y].1) - across(cut)).rem_euclid(per_across);
                    let dx = dx.min(per_across - dx);
                    let dy = dy.min(per_across - dy);
                    dx.partial_cmp(&dy).unwrap_or(std::cmp::Ordering::Equal)
                })
                .unwrap_or(0);
            let k = ((across(cut) - across(b[j].1)) / per_across).round();
            let off = if wu != 0 {
                (k * period.0, 0.0)
            } else {
                (0.0, k * period.1)
            };
            // Re-run B from j, continuing its unwrapped walk past the end.
            let n = b.len();
            for step in 0..=n {
                let idx = (j + step) % n;
                let wrapped = j + step >= n;
                let (mut x, mut y) = b[idx].1;
                x += off.0 + if wrapped { -shift.0 } else { 0.0 };
                y += off.1 + if wrapped { -shift.1 } else { 0.0 };
                strip.push((b[idx].0, (x, y)));
            }
            final_loops.push(strip);
            for (i, l) in raw.into_iter().enumerate() {
                if i != ia && i != ib {
                    final_loops.push(l);
                }
            }
        }
        _ => {
            return None;
        }
    }

    let mut pts: Vec<Point3> = Vec::new();
    let mut uv: Vec<(f64, f64)> = Vec::new();
    let mut loops_2d: Vec<Vec<(f64, f64)>> = Vec::new();
    for l in &final_loops {
        loops_2d.push(l.iter().map(|x| x.1).collect());
        pts.extend(l.iter().map(|x| x.0));
        uv.extend(l.iter().map(|x| x.1));
    }

    // Fold-backs: three consecutive boundary vertices A, B, C with A (or C)
    // lying on the segment from B to the other one — the loop runs out
    // along an edge and straight back. Where a cross bore meets a cylinder
    // wall, the wall is partitioned by an edge from a rim vertex to the
    // bore sample at the limb, and the next bore sample sits 0.2 µm off
    // that edge. The triangle on such a triple is 76 mm long with no area
    // and no meaningful normal, and every consumer that reads facet normals
    // strokes a full-height crease along it (the line off the open-fusor
    // viewport bore). It is left out below; the neighbour across the long
    // edge then holds a vertex on an unsplit edge, which is exactly the
    // T-junction the whole-mesh stitch closes.
    let mut fold_backs: HashSet<[u32; 3]> = HashSet::new();
    {
        const ON_EDGE: f64 = 1e-3;
        let on_segment = |v: Point3, a: Point3, b: Point3| {
            let ab = b - a;
            let len = ab.norm();
            if len <= 4.0 * ON_EDGE {
                return false;
            }
            let along = (v - a).dot(ab) / len;
            along > ON_EDGE
                && along < len - ON_EDGE
                && (v - (a + ab * (along / len))).norm() <= ON_EDGE
        };
        let mut base = 0u32;
        for l in &final_loops {
            let n = l.len();
            for i in 0..n {
                let (ia, ib, ic) = ((i + n - 1) % n, i, (i + 1) % n);
                let (a, b, c) = (l[ia].0, l[ib].0, l[ic].0);
                if n > 3 && (on_segment(a, b, c) || on_segment(c, b, a)) {
                    let mut key = [base + ia as u32, base + ib as u32, base + ic as u32];
                    key.sort_unstable();
                    fold_backs.insert(key);
                }
            }
            base += n as u32;
        }
    }

    let mut tris: Vec<[u32; 3]> = triangulate_polygon_2d(&loops_2d[0], &loops_2d[1..])?;
    let orient = |uv: &[(f64, f64)], t: &[u32; 3]| -> f64 {
        let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
        (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
    };
    for t in &mut tris {
        if orient(&uv, t) < 0.0 {
            t.swap(1, 2);
        }
    }
    let loop_lens: Vec<usize> = loops_2d.iter().map(Vec::len).collect();
    reinsert_dropped_boundary(&mut tris, &uv, &loop_lens);
    // Earcut of a self-overlapping polygon still emits triangles; a genuine
    // trimmed region's triangulation covers exactly outer minus holes.
    let region_area = polygon_area_2d(&loops_2d[0]).abs()
        - loops_2d[1..]
            .iter()
            .map(|h| polygon_area_2d(h).abs())
            .sum::<f64>();
    // Unsigned: an inverted triangle must count against the check, not
    // cancel against its overlap.
    let tri_area: f64 = tris.iter().map(|t| 0.5 * orient(&uv, t).abs()).sum();
    if region_area.is_nan()
        || region_area <= 0.0
        || (tri_area - region_area).abs() > 1e-3 * region_area.max(1e-300)
    {
        return None;
    }

    let key = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };
    let mut boundary: HashSet<(u32, u32)> = HashSet::new();
    let mut base = 0u32;
    for l in &loops_2d {
        let n = l.len() as u32;
        for i in 0..n {
            boundary.insert(key(base + i, base + (i + 1) % n));
        }
        base += n;
    }
    let edge_map = |tris: &[[u32; 3]]| -> HashMap<(u32, u32), Vec<usize>> {
        let mut m: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        for (t, tri) in tris.iter().enumerate() {
            for k in 0..3 {
                m.entry(key(tri[k], tri[(k + 1) % 3])).or_default().push(t);
            }
        }
        m
    };
    let lift = |w: (f64, f64)| surface.evaluate(unscale(w));
    flip_sliver_triangles(&mut tris, &uv, &boundary, false);

    // Target edge length (triangle quality only — a flat stretch needs no
    // density) and sag; curvature is the angular criterion's job below.
    let segs = params.circle_segments.max(8) as f64;
    let target = diag / 16.0;
    let sag_tol = params
        .chord_tolerance
        .unwrap_or(f64::INFINITY)
        .min(diag / (8.0 * segs));
    // Angular criterion, matching what `circle_segments` buys a circle: an
    // edge spanning angle θ on radius r sags ≈ L·θ/8, so splitting when
    // sag > L·(2π/segs)/8 gives curved patches the density of a circle of
    // their own curvature — independent of how big the face is.
    let sag_per_len = 2.0 * PI / segs / 8.0;

    // Seed interior points on a parameter grid at roughly the target
    // spacing, keeping clear of the boundary.
    let n_boundary = pts.len();
    let (mut ulo, mut uhi, mut vlo, mut vhi) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for &(a, b) in &loops_2d[0] {
        ulo = ulo.min(a);
        uhi = uhi.max(a);
        vlo = vlo.min(b);
        vhi = vhi.max(b);
    }
    let len_u = (lift(((ulo + uhi) / 2.0, vlo)) - lift(((ulo + uhi) / 2.0, vhi))).norm()
        + (lift((ulo, (vlo + vhi) / 2.0)) - lift((uhi, (vlo + vhi) / 2.0))).norm();
    let k = ((len_u / 2.0 / target).ceil() as usize).clamp(2, 48);
    for j in 1..k {
        for i in 1..k {
            let w = (
                ulo + (uhi - ulo) * i as f64 / k as f64,
                vlo + (vhi - vlo) * j as f64 / k as f64,
            );
            let p = lift(w);
            if pts[..n_boundary]
                .iter()
                .any(|b| (*b - p).norm() < 0.5 * target)
            {
                continue;
            }
            let Some(t) = tris.iter().position(|t| {
                let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
                let o = |p: (f64, f64), q: (f64, f64)| {
                    (q.0 - p.0) * (w.1 - p.1) - (q.1 - p.1) * (w.0 - p.0)
                };
                // Strictly inside, clear of the edges: a seed a rounding
                // error inside an edge splits off a zero-area triangle.
                let clear = 1e-6 * ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0));
                o(a, b) > clear && o(b, c) > clear && o(c, a) > clear
            }) else {
                continue;
            };
            let [a, b, c] = tris[t];
            let m = pts.len() as u32;
            pts.push(p);
            uv.push(w);
            tris[t] = [a, b, m];
            tris.push([b, c, m]);
            tris.push([c, a, m]);
        }
    }
    delaunay_flip(&mut tris, &uv, &boundary);

    // Conforming bisection of interior edges that are long or sag. Each pass
    // at most halves the longest edges, so a bounded number of passes is
    // enough for any sane surface; the uv floor stops a sag that will not
    // shrink (a vertex inverted onto the wrong sheet of a folded patch) from
    // bisecting forever.
    // Budget the interior by the boundary. A long thin strip (a thread's
    // helical flank: 0.09 mm wide, several turns) is already resolved by
    // its boundary samples, but its sag test keeps failing across turns, so
    // a flat 20k cap let every such face hit it: 5.3M triangles and a
    // minute for a 385-face FreeCAD ball-nut mount. A big smooth patch with
    // a short boundary still gets the room a circle-density grid needs.
    let max_tris = (24 * n_boundary).clamp(2_000, 20_000);
    let uv_floor = 1e-4 * ((uhi - ulo).abs() + (vhi - vlo).abs());
    for _pass in 0..16 {
        let edges = edge_map(&tris);
        let mut split: Vec<((u32, u32), f64)> = edges
            .iter()
            .filter(|(e, ts)| ts.len() == 2 && !boundary.contains(e))
            // An edge that is the long side of a sliver lies along a
            // straight boundary run; its midpoint would land on a sample
            // already there.
            .filter(|(e, ts)| {
                let (ua, ub) = (uv[e.0 as usize], uv[e.1 as usize]);
                let l2 = (ua.0 - ub.0).powi(2) + (ua.1 - ub.1).powi(2);
                ts.iter().all(|&t| orient(&uv, &tris[t]).abs() > 1e-3 * l2)
            })
            .filter_map(|(e, _)| {
                let (pa, pb) = (pts[e.0 as usize], pts[e.1 as usize]);
                let len = (pa - pb).norm();
                let (ua, ub) = (uv[e.0 as usize], uv[e.1 as usize]);
                let mid = lift((0.5 * (ua.0 + ub.0), 0.5 * (ua.1 + ub.1)));
                let chord_mid = Point3::new(
                    0.5 * (pa.x + pb.x),
                    0.5 * (pa.y + pb.y),
                    0.5 * (pa.z + pb.z),
                );
                let sag = (mid - chord_mid).norm();
                let uv_len = (ua.0 - ub.0).abs() + (ua.1 - ub.1).abs();
                (uv_len > uv_floor
                    && (len > 1.5 * target || sag > sag_tol || sag > sag_per_len * len))
                    .then_some((*e, len))
            })
            .collect();
        if split.is_empty() || tris.len() > max_tris {
            break;
        }
        // Equal lengths must not inherit the randomized hash iteration order.
        split.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        let mut touched = vec![false; tris.len()];
        for ((a, b), _) in split {
            let ts = &edges[&(a, b)];
            if ts.iter().any(|&t| touched[t]) {
                continue;
            }
            let (ua, ub) = (uv[a as usize], uv[b as usize]);
            let mid = (0.5 * (ua.0 + ub.0), 0.5 * (ua.1 + ub.1));
            let m = pts.len() as u32;
            uv.push(mid);
            pts.push(lift(mid));
            for &t in ts {
                touched[t] = true;
                let tri = tris[t];
                let r = (0..3)
                    .find(|&k| key(tri[k], tri[(k + 1) % 3]) == (a, b))
                    .unwrap_or(0);
                let (x, y, z) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
                tris[t] = [x, m, z];
                tris.push([m, y, z]);
                touched.push(true);
            }
        }
    }
    // One Delaunay pass at the end, not one per bisection pass: each is a
    // full edge-map rebuild per sweep, and per pass they dominated (38 s for
    // this part at 128 segments).
    delaunay_flip(&mut tris, &uv, &boundary);

    // Triangles are CCW in (u, v); whether that winds along the surface's
    // reported normal is voted over every triangle, each sampled at its
    // centroid. One sample is not enough: a vertex on a collapsed (pole)
    // edge has ∂u × ∂v = 0, and the fallback normal there is arbitrary —
    // it flipped whole fillet patches inside out.
    let vote: f64 = tris
        .iter()
        .map(|t| {
            let (a, b, c) = (pts[t[0] as usize], pts[t[1] as usize], pts[t[2] as usize]);
            let (wa, wb, wc) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
            let w = ((wa.0 + wb.0 + wc.0) / 3.0, (wa.1 + wb.1 + wc.1) / 3.0);
            (b - a)
                .cross(c - a)
                .dot(surface.normal(unscale(w)).as_ref())
        })
        .sum();
    let ccw_along_normal = vote >= 0.0;
    let flip = ccw_along_normal == reversed;

    let mut mesh = TriangleMesh::new();
    for (p, w) in pts.iter().zip(&uv) {
        mesh.vertices
            .extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
        let n = *surface.normal(unscale(*w)).as_ref();
        let n = if reversed { -n } else { n };
        mesh.normals
            .extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
    }
    // Several parameter points can lift to one model point: a collapsed
    // (pole) boundary edge, a cone apex, the two copies of a band's seam
    // cut. Triangles spanning only such copies have no area, yet their
    // edges pile onto real ones — dozens of four-way "non-manifold" edges
    // that sent the export repair into a multi-second membrane search on a
    // mesh with nothing to repair. Merge coincident vertices and drop the
    // triangles that collapse.
    let mut canon: Vec<u32> = (0..pts.len() as u32).collect();
    {
        let q = |p: &Point3| {
            let s = 1e-9 * diag.max(1.0);
            [
                (p.x / s).round() as i64,
                (p.y / s).round() as i64,
                (p.z / s).round() as i64,
            ]
        };
        let mut first: HashMap<[i64; 3], u32> = HashMap::new();
        for (i, p) in pts.iter().enumerate() {
            canon[i] = *first.entry(q(p)).or_insert(i as u32);
        }
    }
    for t in &tris {
        let mut key = *t;
        key.sort_unstable();
        if fold_backs.contains(&key) {
            continue;
        }
        let [a, b, c] = t.map(|v| canon[v as usize]);
        if a == b || b == c || a == c {
            continue;
        }
        if flip {
            mesh.indices.extend_from_slice(&[a, c, b]);
        } else {
            mesh.indices.extend_from_slice(&[a, b, c]);
        }
    }
    Some(mesh)
}

/// A face's boundary loops as point lists (outer first, then holes with at
/// least three points), coincident neighbours merged.
fn face_loop_points(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
) -> Vec<Vec<Point3>> {
    let face = &topo.faces[face_id];
    let pts_of = |l| {
        let mut pts: Vec<Point3> = loop_points(topo, geom, l, params);
        // Coincident neighbours (a collapsed pole edge) are one polygon vertex.
        pts.dedup_by(|a, b| (*a - *b).norm() < 1e-12);
        while pts.len() > 1 && (pts[0] - pts[pts.len() - 1]).norm() < 1e-12 {
            pts.pop();
        }
        pts
    };
    std::iter::once(pts_of(face.outer_loop))
        .chain(
            face.inner_loops
                .iter()
                .map(|&l| pts_of(l))
                .filter(|l| l.len() >= 3),
        )
        .collect()
}

/// Generic trimmed tessellation for a cylinder or cone face whose boundary
/// the analytic grid paths cannot represent: a trim that is not at constant
/// height (an intersection curve, a blade edge), or — for a cone, whose grid
/// path only knows full turns — any face that does not go all the way round.
///
/// Those paths assume a rectangle in (angle, height); fed a SolidWorks
/// blade sliver they painted a full 360° band, doubling the face. `None`
/// leaves the caller its own path (always, for faces that do fit it).
fn tessellate_revolved_trimmed(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> Option<TriangleMesh> {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    let any = surface.as_any();
    // (point on axis, axis, height → v scale, is cone)
    let (origin, axis, v_scale, cone) =
        if let Some(c) = any.downcast_ref::<solidgrad_geom::CylinderSurface>() {
            (c.center, *c.axis.as_ref(), 1.0, false)
        } else {
            let c = any.downcast_ref::<solidgrad_geom::ConeSurface>()?;
            let cos = c.half_angle.cos();
            if cos.abs() < 1e-9 {
                return None;
            }
            (c.apex, *c.axis.as_ref(), 1.0 / cos, true)
        };
    let loops = face_loop_points(topo, geom, face_id, params);
    let all: Vec<Point3> = loops.iter().flatten().copied().collect();
    if loops.first().is_none_or(|l| l.len() < 3) {
        return None;
    }
    let heights: Vec<f64> = all.iter().map(|p| (*p - origin).dot(axis)).collect();
    let (h_lo, h_hi) = heights
        .iter()
        .fold((f64::MAX, f64::MIN), |(lo, hi), &h| (lo.min(h), hi.max(h)));
    let span = h_hi - h_lo;
    let tol = 1e-6 * span.abs().max(1.0);
    let wavy_trim = heights
        .iter()
        .any(|&h| (h - h_lo).abs() > tol && (h - h_hi).abs() > tol);
    // Angular coverage: the largest gap between the loop's vertex angles.
    let gap = {
        let r = perpendicular_unit(axis);
        let y = axis.cross(r);
        let mut ang: Vec<f64> = all
            .iter()
            .filter_map(|p| {
                let d = *p - origin;
                let d = d - axis * d.dot(axis);
                (d.norm() > 1e-9).then(|| d.dot(y).atan2(d.dot(r)))
            })
            .collect();
        ang.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let gap = ang
            .windows(2)
            .map(|w| w[1] - w[0])
            .fold(0.0f64, f64::max)
            .max(
                ang.first()
                    .zip(ang.last())
                    .map_or(2.0 * PI, |(a, b)| a + 2.0 * PI - b),
            );
        gap
    };
    let partial = gap > PI / 2.0;
    if !(wavy_trim || (cone && partial)) {
        return None;
    }
    let pad = 0.05 * span.abs().max(1e-6);
    let (v0, v1) = ((h_lo - pad) * v_scale, (h_hi + pad) * v_scale);
    let (v0, v1) = if v0 <= v1 { (v0, v1) } else { (v1, v0) };
    let mesh = tessellate_trimmed_region(
        surface.as_ref(),
        ((0.0, 2.0 * PI), (v0, v1)),
        &loops,
        params,
        reversed,
    )?;
    // A cylinder does have a partial-face grid path; it only goes wrong
    // when the trim cuts well inside the (angle, height) rectangle it
    // fills — a SolidWorks boss face read 3-14x its true area. A fillet
    // blend that nearly fills its rectangle keeps that path: its sphere /
    // torus corner neighbours sample the shared rims on the grid path's
    // schedule, not the loop's, and the trimmed mesh left them cracked
    // open (an arc-extrude fillet failed its validity check).
    // Every lookup past the face's own loops is fallible: the boolean
    // pipeline tessellates its operands between splitting and sewing, when
    // a neighbour's twin can still name the loop of a face the split
    // replaced (the open-fusor chamber panicked here on a dead face key).
    let blend_neighbour = std::iter::once(face.outer_loop)
        .chain(face.inner_loops.iter().copied())
        .flat_map(|l| topo.loop_half_edges(l))
        // `get`, not indexing: a boolean can leave a twin pointing at a
        // half-edge or loop it has since removed, and a lookup that only
        // asks "is my neighbour a blend" must not panic on that.
        .filter_map(|he| topo.half_edges[he].twin)
        .filter_map(|tw| topo.half_edges.get(tw)?.loop_id)
        .filter_map(|l| topo.loops.get(l)?.face)
        .filter_map(|f| topo.faces.get(f))
        .any(|f| {
            matches!(
                geom.surfaces[f.surface_index].surface_type(),
                SurfaceKind::Sphere | SurfaceKind::Torus
            )
        });
    if !cone && blend_neighbour {
        let radius = all
            .iter()
            .map(|p| {
                let d = *p - origin;
                (d - axis * d.dot(axis)).norm()
            })
            .fold(0.0f64, f64::max);
        let rect = radius * (2.0 * PI - gap).max(0.0) * span.abs();
        let p = |i: u32| {
            let k = i as usize * 3;
            Vec3::new(
                mesh.vertices[k] as f64,
                mesh.vertices[k + 1] as f64,
                mesh.vertices[k + 2] as f64,
            )
        };
        let area: f64 = mesh
            .indices
            .chunks(3)
            .map(|t| 0.5 * (p(t[1]) - p(t[0])).cross(p(t[2]) - p(t[0])).norm())
            .sum();
        if area > 0.8 * rect {
            return None;
        }
    }
    Some(mesh)
}

/// Any unit vector perpendicular to `v`.
fn perpendicular_unit(v: Vec3) -> Vec3 {
    let a = if v.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    (a - v * a.dot(v)).normalize()
}

// Test material coordinates against the finite chord, since even a
// straight edge need not have uniform speed in the patch parameter.
fn refine_patch_grid(
    patch: &dyn solidgrad_geom::Surface,
    mesh: &mut TriangleMesh,
    points: &mut Vec<Point3>,
    coords: &mut Vec<Point2>,
    tolerances: (Option<f64>, Option<f64>),
    reversed: bool,
    budget: usize,
) -> bool {
    let limit = tolerances.0.unwrap_or(f64::INFINITY);
    let min_cos = tolerances.1.map(|a| (0.5 * a.min(PI)).cos());
    // At coarse levels the budget only fits the current samples. At
    // the last doubling, spend the remaining vertices on shared edges.
    // Bound the number of passes on singular or extremely tight inputs.
    const MAX_PASSES: usize = 4;
    for pass in 0..=MAX_PASSES {
        let needs_split = |a: usize, b: usize| {
            let d = points[b] - points[a];
            let d2 = d.dot(d);
            if d2 <= 0. {
                return true;
            }
            // Corner fans can span half the domain even at high
            // resolution. Probe their long spokes more densely to
            // catch off-center peaks on nonuniform parameterizations.
            let divisions = if a < 4 { 20 } else { 4 };
            let sample = |t: f64| {
                let uv = coords[a] + (coords[b] - coords[a]) * t;
                let h = patch.evaluate(uv) - points[a];
                let offset = h - d * (h.dot(d) / d2).clamp(0., 1.);
                (offset.dot(offset), h)
            };
            let mut peak = 0.;
            let mut at = 0;
            for i in 1..divisions {
                let (sag2, h) = sample(i as f64 / divisions as f64);
                if sag2 > limit * limit {
                    return true;
                }
                if sag2 > peak {
                    peak = sag2;
                    at = i;
                }
                if let Some(c) = min_cos {
                    // Twice the angle between successive chords equals
                    // the angle subtended at center on a circular arc.
                    let other = d - h;
                    if h.dot(other) < c * h.norm() * other.norm() {
                        return true;
                    }
                }
            }
            // A peak close to the threshold can cross it between
            // samples. Search the bracket around the largest sample.
            // This remains a local estimate of curvature error.
            if peak > 0.9 * limit * limit {
                let mut lo = (at - 1) as f64 / divisions as f64;
                let mut hi = (at + 1) as f64 / divisions as f64;
                for _ in 0..16 {
                    let t = (hi - lo) / 3.;
                    let left = sample(lo + t).0;
                    let right = sample(hi - t).0;
                    if left.max(right) > limit * limit {
                        return true;
                    }
                    if left < right {
                        lo += t;
                    } else {
                        hi -= t;
                    }
                }
            }
            false
        };
        let mut split = std::collections::HashMap::new();
        let mut extra = Vec::new();
        for tri in mesh.indices.chunks_exact(3) {
            for i in 0..3 {
                let a = tri[i];
                let b = tri[(i + 1) % 3];
                // Visit each shared edge once. The outer boundary has
                // exactly the four straight edges between corner nodes.
                if a >= b || b < 4 || !needs_split(a as usize, b as usize) {
                    continue;
                }
                let id = points.len() + extra.len();
                if pass == MAX_PASSES || id >= budget {
                    return false;
                }
                split.insert((a, b), id as u32);
                let p = coords[a as usize];
                extra.push(p + (coords[b as usize] - p) * 0.5);
            }
        }
        if extra.is_empty() {
            return true;
        }
        for uv in extra {
            let p = patch.evaluate(uv);
            let n = patch.normal(uv);
            let n = if reversed { -n } else { n };
            mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
            mesh.normals.extend([n.x as f32, n.y as f32, n.z as f32]);
            points.push(p);
            coords.push(uv);
        }
        let mid = |a: u32, b: u32| split.get(&(a.min(b), a.max(b))).copied();
        let mut next = Vec::with_capacity(mesh.indices.len() + 6 * split.len());
        for &[a, b, c] in mesh.indices.as_chunks::<3>().0 {
            let m = [mid(a, b), mid(b, c), mid(c, a)];
            match m {
                [None, None, None] => next.extend([a, b, c]),
                [Some(x), Some(y), Some(z)] => next.extend([a, x, z, b, y, x, c, z, y, x, y, z]),
                _ => {
                    // Rotate cyclically so the exceptional edge is AB.
                    // In the two-split case the diagonal stays fixed in
                    // material space even when physical lengths change.
                    let one = m.iter().flatten().count() == 1;
                    let i = m.iter().position(|v| v.is_some() == one).unwrap();
                    let mut tri = [a, b, c];
                    tri.rotate_left(i);
                    let [a, b, c] = tri;
                    if one {
                        let x = m[i].unwrap();
                        next.extend([a, x, c, x, b, c]);
                    } else {
                        let y = m[(i + 1) % 3].unwrap();
                        let z = m[(i + 2) % 3].unwrap();
                        next.extend([a, b, y, a, y, z, y, c, z]);
                    }
                }
            }
        }
        mesh.indices = next;
    }
    false
}

mod axial_grid;
mod cone_strip;
mod opening;
mod periodic;
mod trim_ring;

// Keep the original tolerance for complete spline patches. Their four
// straight seams need only the corners, so they do not depend on the
// common segment count used to synchronize circular boundaries.
fn solid_inset_grid(
    brep: &BRepSolid,
    face_id: FaceId,
    params: &TessellationParams,
    start: usize,
    interiors: &mut Vec<std::ops::Range<usize>>,
) -> Option<TriangleMesh> {
    let face = &brep.topology.faces[face_id];
    if face.bezier_grid.is_some()
        || brep.geometry.surfaces[face.surface_index].surface_type() != SurfaceKind::BSpline
    {
        return None;
    }
    let mesh = whole_spline_grid(
        &brep.topology,
        &brep.geometry,
        face_id,
        params,
        face.orientation == Orientation::Reversed,
        None,
        None,
    )?;
    // The outer corners come first. A rectangular opening adds all
    // its shared rim samples at the end, after the private grid points.
    let boundary: usize = face.inner_loops.iter().map(|&id| brep.topology.loop_len(id)).sum();
    // Shared outer samples immediately precede the rim.
    let shared = opening::outer_steps(&brep.topology, face_id, params).map_or(0, |n| 4 * (n - 1));
    interiors.push(start + 4..start + mesh.num_vertices() - boundary - shared);
    Some(mesh)
}

// Only a whole patch with exactly the four straight natural edges
// can use an inset grid. A native inner rectangle can reuse the grid
// outside the hole. Other trims continue through the general mesher.
fn whole_spline_grid(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    rays: Option<&mut Vec<frozen::RingRay>>,
    samples: Option<(&mut Vec<Point3>, &mut Vec<Point2>)>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[face_id];
    let surface = geom.surfaces[face.surface_index].as_ref();
    if topo.loop_len(face.outer_loop) != 4 || !surface.has_linear_boundary() {
        return None;
    }
    let vertices = if opening::outer_steps(topo, face_id, params).is_some() {
        // The opening grid emits the shared samples after its private nodes.
        topo.loop_vertices(face.outer_loop)
            .iter()
            .map(|&v| topo.vertices[v].point)
            .collect()
    } else {
        loop_points(topo, geom, face.outer_loop, params)
    };
    if vertices.len() != 4 {
        return None;
    }
    let ((u0, u1), (v0, v1)) = surface.domain();
    let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        .map(|(u,v)| surface.evaluate(Point2::new(u, v)));
    let matches = (0..4).any(|start| {
        let stride = if reversed { 3 } else { 1 };
        (0..4).all(|i| (vertices[(start + i * stride) % 4] - corners[i]).norm() < 1e-9)
    });
    if !matches {
        return None;
    }
    let mut n = opening::grid_steps(params);
    let chord = params.chord_tolerance.filter(|x| x.is_finite() && *x > 0.);
    let angle = params
        .angular_tolerance
        .filter(|x| x.is_finite() && *x > 0.);
    if !face.inner_loops.is_empty() {
        if chord.is_some() || angle.is_some() {
            return None;
        }
        // Circular rims carry no linear stations. A pair still
        // needs the shared two-window chart, not a single radial fan.
        if topo.trim_stations.is_empty() && face.inner_loops.len() == 1 {
            return trim_ring::rings(
                topo, geom, face_id, params, n as usize, reversed, rays, samples,
            );
        }
        return opening::opening_grid(topo, face_id, surface, n, reversed, rays, samples);
    }
    if chord.is_none() && angle.is_none() {
        let (points, coords) = samples.unzip();
        return Some(inset_grid(surface, n + 2, reversed, points, coords));
    }
    // The same grid is used by standard tessellation and frozen capture.
    // Trial buffers never append rejected levels to the caller's plan.
    let mut points = Vec::new();
    let mut coords = Vec::new();
    loop {
        points.clear();
        coords.clear();
        let mut mesh = inset_grid(
            surface,
            n + 2,
            reversed,
            Some(&mut points),
            Some(&mut coords),
        );
        // A failed local trial is discarded. The capped regular grid
        // remains the fallback if the requested tolerance cannot fit.
        let budget = if 2 * n > ADAPTIVE_SEG_CEIL {
            4 + (ADAPTIVE_SEG_CEIL as usize + 1).pow(2)
        } else {
            points.len()
        };
        if n >= ADAPTIVE_SEG_CEIL
            || refine_patch_grid(
                surface,
                &mut mesh,
                &mut points,
                &mut coords,
                (chord, angle),
                reversed,
                budget,
            )
        {
            if let Some((p, uv)) = samples {
                p.extend(points);
                uv.extend(coords);
            }
            return Some(mesh);
        }
        n = (2 * n).min(ADAPTIVE_SEG_CEIL);
    }
}

/// Tessellate a B-spline or NURBS face. Prefer known grids, then
/// triangulate the trimmed region, falling back to the full domain
/// only if the trimming loops cannot be mapped.
fn tessellate_bspline_face(
    topo: &Topology,
    geom: &GeometryStore,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
) -> TriangleMesh {
    let face = &topo.faces[face_id];
    let surface = &geom.surfaces[face.surface_index];
    if let Some(grid) = face.bezier_grid {
        return spline_grid(
            surface.as_ref(),
            patch_steps(grid, params, face.helical_panel),
            reversed,
            face.helical_panel,
            None,
        );
    }

    if let Some(mesh) = whole_spline_grid(topo, geom, face_id, params, reversed, None, None) {
        return mesh;
    }
    if let Some(mesh) = periodic::cap(topo, geom, face_id, params, reversed, None, None) {
        return mesh;
    }
    if let Some(mesh) = periodic::strip(topo, geom, face_id, params, reversed, None, None) {
        return mesh;
    }
    let loops = face_loop_points(topo, geom, face_id, params);
    if let Some(mesh) =
        tessellate_trimmed_region(surface.as_ref(), surface.domain(), &loops, params, reversed)
    {
        return mesh;
    }

    // Use higher resolution for B-splines since they can be complex
    let n_u = (params.circle_segments * 2).max(16) as usize;
    let n_v = (params.circle_segments * 2).max(16) as usize;

    spline_grid(surface.as_ref(), [n_u, n_v], reversed, false, None)
}

fn patch_steps(
    grid: [(u32, u32); 2],
    params: &TessellationParams,
    helical: bool,
) -> [usize; 2] {
    let mut steps = grid.map(|(min, per_turn)| {
        params.circle_segments.div_ceil(per_turn).max(min).max(2) as usize
    });
    if helical {
        // The turns derivative is particularly sensitive to the path
        // chord angle. Sample each eighth turn one third more densely
        // and pair adjacent rows so their diagonal biases cancel.
        let path = params.circle_segments.div_ceil(6) as usize;
        steps[1] = steps[1].max(path).next_multiple_of(2);
    }
    steps
}

fn spline_grid(
    surface: &dyn solidgrad_geom::Surface,
    [n_u, n_v]: [usize; 2],
    reversed: bool,
    paired_rows: bool,
    mut samples: Option<(&mut Vec<Point3>, &mut Vec<Point2>)>,
) -> TriangleMesh {
    let mut mesh = TriangleMesh::new();

    // Get UV domain
    let ((u_min, u_max), (v_min, v_max)) = surface.domain();

    // Generate grid of vertices with normals
    for j in 0..=n_v {
        let v = v_min + (v_max - v_min) * (j as f64 / n_v as f64);
        for i in 0..=n_u {
            let u = u_min + (u_max - u_min) * (i as f64 / n_u as f64);
            let uv = Point2::new(u, v);
            let pt = surface.evaluate(uv);
            if let Some((positions, coords)) = &mut samples {
                positions.push(pt);
                coords.push(uv);
            }
            let normal = *surface.normal(uv);

            mesh.vertices.push(pt.x as f32);
            mesh.vertices.push(pt.y as f32);
            mesh.vertices.push(pt.z as f32);

            let (nx, ny, nz) = if reversed {
                (-normal.x as f32, -normal.y as f32, -normal.z as f32)
            } else {
                (normal.x as f32, normal.y as f32, normal.z as f32)
            };
            mesh.normals.push(nx);
            mesh.normals.push(ny);
            mesh.normals.push(nz);
        }
    }

    // Generate triangles
    let stride = (n_u + 1) as u32;
    for j in 0..n_v {
        for i in 0..n_u {
            let bl = j as u32 * stride + i as u32;
            let br = bl + 1;
            let tl = bl + stride;
            let tr = tl + 1;

            let indices = match (paired_rows && j % 2 == 1, reversed) {
                (false, false) => [bl, br, tl, br, tr, tl],
                (false, true) => [bl, tl, br, br, tl, tr],
                (true, false) => [bl, br, tr, bl, tr, tl],
                (true, true) => [bl, tr, br, bl, tl, tr],
            };
            mesh.indices.extend_from_slice(&indices);
        }
    }

    mesh
}

/// Tessellate a planar disk with arbitrary orientation.
/// `x_dir` and `y_dir` define the disk plane.
fn tessellate_disk_general(
    angles: Option<Vec<f64>>,
    center: Point3,
    radius: f64,
    x_dir: solidgrad_math::Vec3,
    y_dir: solidgrad_math::Vec3,
    segments: u32,
    flip: bool,
    mut precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let mut mesh = TriangleMesh::new();
    let n = angles.as_ref().map_or(segments as usize, Vec::len);

    // Center vertex
    if let Some(points) = precise.as_mut() {
        points.push(center);
    }
    mesh.vertices.push(center.x as f32);
    mesh.vertices.push(center.y as f32);
    mesh.vertices.push(center.z as f32);

    // Rim vertices
    for i in 0..=n {
        let u = angles.as_ref().map_or_else(
            || 2.0 * PI * (i as f64 / n as f64),
            |a| a[i % n],
        );
        let pt = center + radius * (u.cos() * x_dir + u.sin() * y_dir);
        if let Some(points) = precise.as_mut() {
            points.push(pt);
        }
        mesh.vertices.push(pt.x as f32);
        mesh.vertices.push(pt.y as f32);
        mesh.vertices.push(pt.z as f32);
    }

    // Fan triangles
    for i in 0..n {
        let v0 = 0u32;
        let v1 = (i + 1) as u32;
        let v2 = (i + 2) as u32;
        if flip {
            mesh.indices.extend_from_slice(&[v0, v2, v1]);
        } else {
            mesh.indices.extend_from_slice(&[v0, v1, v2]);
        }
    }

    mesh
}

/// Tessellate a planar disk (cap face) with a circular boundary.
/// Used for cylinder and cone caps.
pub fn tessellate_disk(
    center: Point3,
    radius: f64,
    z: f64,
    segments: u32,
    flip: bool,
) -> TriangleMesh {
    let mut mesh = TriangleMesh::new();
    let n = segments as usize;

    // Center vertex
    mesh.vertices.push(center.x as f32);
    mesh.vertices.push(center.y as f32);
    mesh.vertices.push(z as f32);

    // Rim vertices
    for i in 0..=n {
        let u = 2.0 * PI * (i as f64 / n as f64);
        mesh.vertices.push((radius * u.cos()) as f32);
        mesh.vertices.push((radius * u.sin()) as f32);
        mesh.vertices.push(z as f32);
    }

    // Fan triangles
    for i in 0..n {
        let v0 = 0u32; // center
        let v1 = (i + 1) as u32;
        let v2 = (i + 2) as u32;
        if flip {
            mesh.indices.extend_from_slice(&[v0, v2, v1]);
        } else {
            mesh.indices.extend_from_slice(&[v0, v1, v2]);
        }
    }

    mesh
}

/// Tessellate a degenerate circular cap face: a planar face whose outer
/// loop has ≤ 1 vertex (a full-circle edge anchored at one point), with or
/// without inner loops (holes). Apply the same resolution limits as
/// the wall, including for over-budget requests. Holes use the CDT path.
///
/// Shared by [`tessellate_brep`] and the frozen-tessellation capture, so
/// the two can never drift apart on this special case.
fn tessellate_degenerate_cap(
    brep: &BRepSolid,
    face_id: FaceId,
    params: &TessellationParams,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> TriangleMesh {
    let face = &brep.topology.faces[face_id];
    let params = &cone_strip::rim_params(&brep.topology, &brep.geometry, *params);
    // Degenerate cap face with ≤1 vertex — single degenerate edge
    // forming a full circle. Sample the circle into a proper polygon.
    let verts: Vec<_> = brep
        .topology
        .loop_half_edges(face.outer_loop)
        .map(|he| brep.topology.vertices[brep.topology.half_edges[he].origin].point)
        .collect();
    let Some(&v) = verts.first() else {
        return TriangleMesh::new();
    };
    let plane = &brep.geometry.surfaces[face.surface_index];
    let section = solidgrad_primitives::AxialTorus::from_solid(&brep.topology, &brep.geometry);
    let center = section.map_or_else(|| plane.evaluate(Point2::origin()), |(c, _, _)| c.center());
    let r = (v - center).norm();
    let x_dir = if r > 1e-12 {
        (v - center).normalize()
    } else {
        plane.d_du(Point2::origin()).normalize()
    };
    let normal = plane.normal(Point2::origin());
    let y_dir = normal.as_ref().cross(x_dir);
    let segments = params.circle_segments_for_radius(section.map_or(r, |(c, _, _)| {
        c.wall.major_radius + c.wall.minor_radius
    }));

    if face.inner_loops.is_empty() {
        return tessellate_disk_general(
            cone_strip::cap_angles(&brep.topology, &brep.geometry, face_id, params),
            center,
            r,
            x_dir,
            y_dir,
            segments,
            reversed,
            precise,
        );
    }

    // A complete revolved annulus has matching angular samples on
    // both walls. Join them directly so every vertex has an exact
    // moving source. Interior CDT points would otherwise be fixed to
    // a plane with no observable radial or tangential motion.
    if brep.topology.material_rims && face.inner_loops.len() == 1 && segments >= 3 {
        let t = &brep.topology;
        let first = t.loops[face.inner_loops[0]].half_edge;
        let inner = t.vertices[t.half_edges[first].origin].point - center;
        let ri = inner.norm();
        if ri > 1e-12 && ri < r && (inner - x_dir * ri).norm() < 1e-8
            && (section.is_some() || params.circle_segments_for_radius(ri) == segments)
        {
            let mut mesh = TriangleMesh::new();
            let mut precise = precise;
            let n = if reversed { -normal } else { normal };
            for i in 0..segments {
                let theta = std::f64::consts::TAU * i as f64 / segments as f64;
                let ray = theta.cos() * x_dir + theta.sin() * y_dir;
                for radius in [r, ri] {
                    let p = center + ray * radius;
                    if let Some(buf) = precise.as_mut() {
                        buf.push(p);
                    }
                    mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
                    mesh.normals.extend([n.x as f32, n.y as f32, n.z as f32]);
                }
                let a = i * 2;
                let b = (i + 1) % segments * 2;
                for [x, y, z] in [[a, b, a + 1], [a + 1, b, b + 1]] {
                    mesh.indices.extend(if reversed { [x, z, y] } else { [x, y, z] });
                }
            }
            return mesh;
        }
    }

    // Degenerate outer loop WITH inner loops (holes) —
    // e.g. a cylinder cap after boolean subtraction.
    // Sample the outer circle into a polygon and use
    // hole-aware CDT tessellation.
    let n = segments as usize;
    let mut outer_3d = Vec::with_capacity(n);
    for i in 0..n {
        let theta = 2.0 * PI * (i as f64) / (n as f64);
        let p = center + r * (theta.cos() * x_dir + theta.sin() * y_dir);
        outer_3d.push(p);
    }

    let u_axis = x_dir;
    let v_axis = y_dir;
    let project = |p: &Point3| -> (f64, f64) {
        let d = *p - center;
        (d.dot(u_axis), d.dot(v_axis))
    };

    let outer_2d: Vec<(f64, f64)> = outer_3d.iter().map(&project).collect();

    let mut inner_loops_3d: Vec<Vec<Point3>> = Vec::new();
    let mut inner_loops_2d: Vec<Vec<(f64, f64)>> = Vec::new();
    for &inner_loop in &face.inner_loops {
        let iv: Vec<Point3> = brep
            .topology
            .loop_half_edges(inner_loop)
            .map(|he| brep.topology.vertices[brep.topology.half_edges[he].origin].point)
            .collect();
        // A degenerate hole — one closed circle half-edge on its seam
        // vertex, as a revolved annulus carries — is a full circle about the
        // cap centre; sample it like the outer rim so it welds with the
        // wall that shares the rim at any tessellation density.
        // A twinless polygon hole whose vertices all sit on one circle about
        // the cap centre is that circle too: a full revolve builds its
        // annular caps this way (a fixed 32-gon hole the boolean splitters
        // expect), while the inner wall's rim is a full circle sampled at
        // the requested density. Resample it like the degenerate hole so
        // cap and wall meet at every count, not just at 32.
        let twinless = brep
            .topology
            .loop_half_edges(inner_loop)
            .all(|he| brep.topology.half_edges[he].twin.is_none());
        let on_one_circle = iv.len() >= 3 && {
            let r0 = (iv[0] - center).norm();
            iv.iter().all(|p| {
                ((*p - center).norm() - r0).abs() < 1e-6
                    && (*p - center).dot(normal.as_ref()).abs() < 1e-6
            })
        };
        let iv = if twinless && on_one_circle {
            vec![iv[0]]
        } else {
            iv
        };
        let iv = match iv.as_slice() {
            [p] => {
                let ri = (*p - center).norm();
                // (and never as large as the cap: an open-face shell's offset rim)
                if ri <= 1e-12 || ri >= r {
                    continue;
                }
                let hx = (*p - center).normalize();
                let hy = normal.as_ref().cross(hx);
                let n = params.circle_segments_for_radius(ri) as usize;
                (0..n)
                    .map(|i| {
                        let theta = 2.0 * PI * (i as f64) / (n as f64);
                        center + ri * (theta.cos() * hx + theta.sin() * hy)
                    })
                    .collect()
            }
            _ => iv,
        };
        if iv.len() >= 3 {
            let iv_2d: Vec<(f64, f64)> = iv.iter().map(&project).collect();
            inner_loops_3d.push(iv);
            inner_loops_2d.push(iv_2d);
        }
    }

    // Normalize winding: outer CCW, inner CW
    let outer_area = polygon_area_2d(&outer_2d);
    let (outer_2d, outer_3d) = if outer_area < 0.0 {
        let mut o2 = outer_2d;
        let mut o3 = outer_3d;
        o2.reverse();
        o3.reverse();
        (o2, o3)
    } else {
        (outer_2d, outer_3d)
    };
    for (i, hole_2d) in inner_loops_2d.iter_mut().enumerate() {
        let hole_area = polygon_area_2d(hole_2d);
        if hole_area > 0.0 {
            inner_loops_3d[i].reverse();
            hole_2d.reverse();
        }
    }

    merge_overlapping_holes(&mut inner_loops_2d, &mut inner_loops_3d);

    let mut face_mesh = triangulate_circular_cap_with_holes(
        center,
        r,
        x_dir,
        y_dir,
        &outer_2d,
        &inner_loops_2d,
        &outer_3d,
        &inner_loops_3d,
        reversed,
    );

    // Add planar normals
    let face_normal = if reversed { -normal } else { normal };
    let (nx, ny, nz) = (
        face_normal.x as f32,
        face_normal.y as f32,
        face_normal.z as f32,
    );
    for _ in 0..face_mesh.num_vertices() {
        face_mesh.normals.extend_from_slice(&[nx, ny, nz]);
    }

    face_mesh
}

/// Full tessellation of a B-rep solid, using `segments` as a quality hint.
///
/// This is the main entry point for converting a B-rep to a triangle mesh.
///
/// Output format:
/// - `vertices`: flat `Vec<f32>` of `[x, y, z, x, y, z, ...]`
/// - `indices`: flat `Vec<u32>` of triangle vertex indices
pub fn tessellate(brep: &BRepSolid, segments: u32) -> TriangleMesh {
    let params = TessellationParams::from_segments(segments);
    let faces = brep.topology.solid_faces(brep.solid_id);

    let mut mesh = TriangleMesh::new();

    for (face_ordinal, face_id) in faces.enumerate() {
        let face_ordinal = face_ordinal as u32;
        let pre_face_tris = mesh.indices.len() / 3;
        let face = &brep.topology.faces[face_id];
        let surface = &brep.geometry.surfaces[face.surface_index];
        let reversed = face.orientation == Orientation::Reversed;

        match surface.surface_type() {
            SurfaceKind::Plane => {
                // Use winding-aware tessellation to handle faces with mismatched loop winding
                let face_mesh = tessellate_planar_face_with_geom(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::Cylinder => {
                let face_mesh = tessellate_cylindrical_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);

                // Also tessellate the caps
                // (Caps are separate faces and will be handled as planar faces
                //  if they have enough vertices. But our cylinder caps only have
                //  1 vertex in the loop, so we generate disks directly.)
            }
            SurfaceKind::Sphere => {
                let face_mesh = tessellate_spherical_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::Cone => {
                let face_mesh = tessellate_conical_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::Torus => {
                let face_mesh = tessellate_toroidal_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            // Exhaustive on purpose: a `_ =>` arm here once routed these
            // to the planar fan, flattening curved faces to their boundary
            // polygon. A new SurfaceKind must fail to compile, not flatten.
            SurfaceKind::Bilinear => {
                let face_mesh = tessellate_bilinear_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::BSpline => {
                let face_mesh = tessellate_bspline_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
        }

        // Which face each triangle came from — the same tagging
        // `tessellate_brep` does, so both entry points produce pickable meshes.
        let post_face_tris = mesh.indices.len() / 3;
        // A face sub-mesh can arrive carrying more tags than triangles (its
        // own clean-up dropped triangles); resize rather than only grow, so
        // the per-triangle arrays stay in lockstep with `indices`.
        mesh.face_ids.resize(post_face_tris, FACE_ID_UNKNOWN);
        mesh.face_ids[pre_face_tris..post_face_tris].fill(face_ordinal);
    }

    mesh
}

/// Tessellate a B-rep solid with special handling for cap faces that
/// have degenerate (single-vertex) loops.
///
/// This is the primary tessellation function used by the facade crate.
pub fn tessellate_brep(brep: &BRepSolid, segments: u32) -> TriangleMesh {
    tessellate_brep_with(brep, TessellationParams::from_segments(segments))
}

/// Balance large empty regions between holes against the sampled rims.
/// Split only triangle interiors, leaving every seam and boundary intact.
/// This is a display refinement before tagging and welding. Frozen capture
/// retains the original nodes so a face-local UV never replaces a moving
/// material point when a parameter changes.
fn refine_cap_interior(mesh: &mut TriangleMesh, segments: u32) {
    let target = (mesh.num_triangles() / 4).min(2 * segments as usize);
    if target < 2 {
        return;
    }
    let points = |xyz: &[f32], tri: &[u32]| {
        [0, 1, 2].map(|k| {
            let j = 3 * tri[k] as usize;
            Vec3::new(xyz[j] as f64, xyz[j + 1] as f64, xyz[j + 2] as f64)
        })
    };
    let area = |[a, b, c]: [Vec3; 3]| (b - a).cross(c - a).norm() * 0.5;
    let total: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|t| area(points(&mesh.vertices, t)))
        .sum();
    let limit = total / target as f64;
    for _ in 0..3 {
        let start = mesh.indices.len();
        for i in (0..start).step_by(3) {
            let tri = &mesh.indices[i..i + 3];
            let [a, b, c] = points(&mesh.vertices, tri);
            let size = area([a, b, c]);
            // Keep new centroids at least two weld cells from every edge.
            let longest = (b - a).norm().max((c - b).norm()).max((a - c).norm());
            if size <= limit || size <= 0.003 * longest {
                continue;
            }
            let p = (a + b + c) / 3.0;
            let m = mesh.num_vertices() as u32;
            let (u, v, w) = (tri[0], tri[1], tri[2]);
            mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
            let j = 3 * u as usize;
            mesh.normals.extend_from_within(j..j + 3);
            mesh.indices[i + 2] = m;
            mesh.indices.extend([v, w, m, w, u, m]);
        }
        if mesh.indices.len() == start {
            break;
        }
    }
}

/// [`tessellate_brep`] with explicit parameters — e.g. a chord tolerance, so
/// a large cylinder isn't drawn as a visible 32-gon.
pub fn tessellate_brep_with(brep: &BRepSolid, params: TessellationParams) -> TriangleMesh {
    if let Some(mesh) = axial_grid::mesh(brep, &params) {
        return mesh;
    }
    // Resolve shared boundaries to one count. A closed circle can
    // contribute just one seam vertex, so the vertex bounds alone
    // can underestimate its diameter or even collapse to a point.
    let requested = params;
    let mut interiors = Vec::new();
    let params = if params.chord_tolerance.is_some() || params.angular_tolerance.is_some() {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for (_, v) in brep.topology.vertices.iter() {
            let p = [v.point.x, v.point.y, v.point.z];
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let mut r = (0..3).map(|k| hi[k] - lo[k]).fold(0.0_f64, f64::max) * 0.5;
        let mut closed_grid = false;
        for id in brep.topology.solid_faces(brep.solid_id) {
            let f = &brep.topology.faces[id];
            let s = brep.geometry.surfaces[f.surface_index].as_any();
            if let Some(c) = s.downcast_ref::<solidgrad_geom::CylinderSurface>() {
                r = r.max(c.radius.abs());
            } else if let Some(c) = s.downcast_ref::<solidgrad_geom::ConeSurface>() {
                r = r.max(cone_strip::rim_radius(&brep.topology, f.outer_loop, c));
            } else if let Some(s) = s.downcast_ref::<solidgrad_geom::SphereSurface>() {
                r = r.max(s.radius.abs());
                closed_grid = is_sphere_seam(&brep.topology, id);
            } else if let Some(t) = s.downcast_ref::<solidgrad_geom::TorusSurface>() {
                r = r.max(t.major_radius.abs().max(t.minor_radius.abs()));
                closed_grid = is_sphere_seam(&brep.topology, id);
            }
        }
        if closed_grid && brep.topology.faces.len() == 1 {
            params
        } else {
            TessellationParams::from_segments(params.circle_segments_for_radius(r))
        }
    } else {
        params
    };
    let faces = brep.topology.solid_faces(brep.solid_id);

    let mut mesh = TriangleMesh::new();
    // Positions (quantized to 0.001mm, same resolution as the welder)
    // of every vertex contributed by a Sphere face. After post-weld
    // fan-fill, we only fill boundary loops that touch at least one of
    // these positions — this makes the fill selective to convex fillet
    // vertex-blend armpit gaps, not e.g. plate-with-hole cutouts.
    let mut sphere_vert_keys: std::collections::HashSet<[i64; 3]> =
        std::collections::HashSet::new();

    for (face_ordinal, face_id) in faces.enumerate() {
        let face_ordinal = face_ordinal as u32;
        let face = &brep.topology.faces[face_id];
        let surface = &brep.geometry.surfaces[face.surface_index];
        let reversed = face.orientation == Orientation::Reversed;
        let loop_len = brep.topology.loop_len(face.outer_loop);
        // Track sphere AND torus face vertex positions. Only loops that
        // touch one of these get filled — enough to cover armpit gaps
        // at filleted junctions (always near sphere + torus blend),
        // while leaving plate-with-hole / boolean-cut rectangular
        // cutouts alone (those have no sphere OR torus faces).
        let is_fillet_face = matches!(
            surface.surface_type(),
            SurfaceKind::Sphere | SurfaceKind::Torus
        );
        let pre_face_verts = mesh.num_vertices();
        let pre_face_tris = mesh.indices.len() / 3;
        let face_kind_tag: u8 = FaceKindTag::from(surface.surface_type()) as u8;

        match surface.surface_type() {
            SurfaceKind::Plane => {
                if loop_len <= 1 {
                    let face_mesh =
                        tessellate_degenerate_cap(brep, face_id, &params, reversed, None);
                    mesh.merge(&face_mesh);
                } else {
                    // Use winding-aware tessellation to handle faces with mismatched loop winding
                    let mut face_mesh = tessellate_planar_face_with_geom(
                        &brep.topology,
                        &brep.geometry,
                        face_id,
                        &params,
                        reversed,
                    );
                    if face.inner_loops.len() > 1 {
                        refine_cap_interior(&mut face_mesh, params.circle_segments);
                    }
                    mesh.merge(&face_mesh);
                }
            }
            SurfaceKind::Cylinder => {
                let face_mesh = tessellate_cylindrical_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::Sphere => {
                let face_mesh = tessellate_spherical_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::Cone => {
                let face_mesh = tessellate_conical_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::Torus => {
                let face_mesh = tessellate_toroidal_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            // Exhaustive on purpose: a `_ =>` arm here once routed these
            // to the planar fan, flattening curved faces to their boundary
            // polygon. A new SurfaceKind must fail to compile, not flatten.
            SurfaceKind::Bilinear => {
                let face_mesh = tessellate_bilinear_face(
                    &brep.topology,
                    &brep.geometry,
                    face_id,
                    &params,
                    reversed,
                );
                mesh.merge(&face_mesh);
            }
            SurfaceKind::BSpline => {
                let face_mesh =
                    solid_inset_grid(brep, face_id, &requested, pre_face_verts, &mut interiors)
                        .unwrap_or_else(|| {
                            tessellate_bspline_face(
                                &brep.topology,
                                &brep.geometry,
                                face_id,
                                &params,
                                reversed,
                            )
                        });
                mesh.merge(&face_mesh);
            }
        }

        if is_fillet_face {
            let n_verts = mesh.num_vertices();
            for vi in pre_face_verts..n_verts {
                sphere_vert_keys.insert([
                    (mesh.vertices[3 * vi] as f64 * 1000.0).round() as i64,
                    (mesh.vertices[3 * vi + 1] as f64 * 1000.0).round() as i64,
                    (mesh.vertices[3 * vi + 2] as f64 * 1000.0).round() as i64,
                ]);
            }
        }

        // Tag every triangle this face added with its surface kind.
        // Use OVERWRITE (not just extend) because `mesh.merge` may
        // have already padded these slots with Unknown when the face's
        // sub-mesh didn't carry tags of its own (degenerate-cap path
        // uses `tessellate_disk_general`, which returns an untagged
        // mesh).
        let post_face_tris = mesh.indices.len() / 3;
        mesh.face_kinds
            .resize(post_face_tris, FaceKindTag::Unknown as u8);
        mesh.face_kinds[pre_face_tris..post_face_tris].fill(face_kind_tag);
        // …and with WHICH face, by shell ordinal. Same overwrite-not-extend
        // reasoning as the kind tag above.
        // A face sub-mesh can arrive carrying more tags than triangles (its
        // own clean-up dropped triangles); resize rather than only grow, so
        // the per-triangle arrays stay in lockstep with `indices`.
        mesh.face_ids.resize(post_face_tris, FACE_ID_UNKNOWN);
        mesh.face_ids[pre_face_tris..post_face_tris].fill(face_ordinal);
    }

    let shared = shared_trim_seams(&brep.topology, &interiors);
    weld_face_seams(&mut mesh, &interiors, shared);
    heal_t_junctions(&mut mesh);
    fill_tiny_boundary_loops(&mut mesh, 6, &sphere_vert_keys);
    // NOTE: the heavier `repair_watertightness` pipeline is deliberately
    // NOT run here. `tessellate_brep` is called mid-pipeline (boolean
    // classification probes, band checks, blend validation), where
    // repairing the mesh changes decisions those callers make. Export
    // boundaries — `Solid::to_mesh`, `BooleanResult::to_mesh` — opt in
    // explicitly.
    mesh
}

/// Collapse defective edges shorter than this (mm). Sliver double-cover
/// residue at rim seams lives at the 0.01-0.03 mm scale — far below any
/// feature size — and collapsing it moves surviving vertices by less than
/// the tessellation sag.
const MICRO_DEFECT_EDGE: f64 = 0.05;

/// Collapse bound (mm) for OVERUSED-but-balanced edges (use count above
/// two, directed net zero) — the rim an opposed flap stands on. Unlike an
/// open edge, collapsing one cannot open the surface: the two legitimate
/// covers stay paired through the merged endpoint while the flap
/// degenerates away. The whole pass still answers to the driver's
/// defect-count and volume gates.
const PINCH_COLLAPSE_EDGE: f64 = 2.0;

/// Drop exact duplicate facets: triangles whose three quantized vertex
/// positions AND winding match an earlier triangle. A same-winding copy
/// is pure redundancy (the net-orientation cancellation used elsewhere
/// deliberately keeps |net| copies, which preserves both of a duplicated
/// pair), and each copy turns every edge it touches into a four-user
/// edge. Removing all but the first cannot open the surface — the
/// surviving copy provides exactly the edges the copy did.
fn drop_exact_duplicate_triangles(mesh: &mut TriangleMesh) {
    let q = |x: f32| (x as f64 * 1e4).round() as i64;
    let vkey = |i: u32| {
        let k = i as usize * 3;
        (
            q(mesh.vertices[k]),
            q(mesh.vertices[k + 1]),
            q(mesh.vertices[k + 2]),
        )
    };
    let ntri = mesh.indices.len() / 3;
    let tagged = mesh.face_kinds.len() == ntri;
    let mut seen: std::collections::HashSet<[(i64, i64, i64); 3]> =
        std::collections::HashSet::new();
    let mut indices = Vec::with_capacity(mesh.indices.len());
    let mut kinds = Vec::new();
    let mut ids = Vec::new();
    let ids_tagged = mesh.face_ids.len() * 3 == mesh.indices.len();
    for (t, tri) in mesh.indices.chunks(3).enumerate() {
        let ks = [vkey(tri[0]), vkey(tri[1]), vkey(tri[2])];
        // Canonical rotation preserving winding: start at the smallest key.
        let start = (0..3).min_by_key(|&i| ks[i]).unwrap_or(0);
        let canon = [ks[start], ks[(start + 1) % 3], ks[(start + 2) % 3]];
        if seen.insert(canon) {
            indices.extend_from_slice(tri);
            if tagged {
                kinds.push(mesh.face_kinds[t]);
            }
            if ids_tagged {
                ids.push(mesh.face_ids[t]);
            }
        }
    }
    mesh.indices = indices;
    if ids_tagged {
        mesh.face_ids = ids;
    }
    if tagged {
        mesh.face_kinds = kinds;
    }
}

/// Collapse micro-scale defective edges by merging their endpoints.
///
/// Partial sliver overlaps at rim seams leave clusters of near-degenerate
/// triangles whose edges are overused or direction-imbalanced; the
/// cluster is smaller than the weld lattice is allowed to reach, so no
/// exact pass can repair it. Merging the endpoints of each short
/// defective edge degenerates the slivers (dropped) while moving real
/// surface vertices by at most [`MICRO_DEFECT_EDGE`].
fn collapse_short_defective_edges(mesh: &mut TriangleMesh) {
    let pos = |m: &TriangleMesh, i: u32| -> [f64; 3] {
        let k = i as usize * 3;
        [
            m.vertices[k] as f64,
            m.vertices[k + 1] as f64,
            m.vertices[k + 2] as f64,
        ]
    };
    // Thin-ness of each triangle at its edges: 2·area / edge length. A
    // flap standing on an overused edge is sliver-thin; a legitimate
    // seam (a knife-edge contact, a sphere-bore junction) carries
    // full-size triangles and must not be collapsed at flap scale.
    let tri_width = |m: &TriangleMesh, t: &[u32]| -> f64 {
        let (a, b, c) = (pos(m, t[0]), pos(m, t[1]), pos(m, t[2]));
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let area2 = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let mut lmax = 0.0_f64;
        for (x, y) in [(a, b), (b, c), (c, a)] {
            lmax = lmax.max(
                ((y[0] - x[0]).powi(2) + (y[1] - x[1]).powi(2) + (y[2] - x[2]).powi(2)).sqrt(),
            );
        }
        if lmax > 0.0 {
            area2 / lmax
        } else {
            0.0
        }
    };
    for _ in 0..4 {
        let mut counts: std::collections::HashMap<(u32, u32), (u32, i32)> =
            std::collections::HashMap::new();
        for t in mesh.indices.chunks(3) {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if a == b {
                    continue;
                }
                let e = counts.entry((a.min(b), a.max(b))).or_default();
                e.0 += 1;
                e.1 += if a < b { 1 } else { -1 };
            }
        }
        let mut thin_at: std::collections::HashMap<(u32, u32), usize> =
            std::collections::HashMap::new();
        for t in mesh.indices.chunks(3) {
            if tri_width(mesh, t) < 0.1 {
                for k in 0..3 {
                    let (a, b) = (t[k], t[(k + 1) % 3]);
                    if a != b {
                        *thin_at.entry((a.min(b), a.max(b))).or_default() += 1;
                    }
                }
            }
        }
        let mut remap: std::collections::HashMap<u32, u32> = std::collections::HashMap::new();
        for (&(a, b), &(n, net)) in &counts {
            if n == 2 && net == 0 {
                continue;
            }
            let flap_rim =
                n > 2 && net == 0 && thin_at.get(&(a.min(b), a.max(b))).copied().unwrap_or(0) >= 2;
            let bound = if flap_rim {
                PINCH_COLLAPSE_EDGE
            } else {
                MICRO_DEFECT_EDGE
            };
            let (pa, pb) = (pos(mesh, a), pos(mesh, b));
            let len2 = (pa[0] - pb[0]).powi(2) + (pa[1] - pb[1]).powi(2) + (pa[2] - pb[2]).powi(2);
            if len2 > bound * bound {
                continue;
            }
            let (keep, drop) = (a.min(b), a.max(b));
            let entry = remap.entry(drop).or_insert(keep);
            *entry = (*entry).min(keep);
        }
        if remap.is_empty() {
            return;
        }
        let resolve = |mut i: u32| {
            while let Some(&j) = remap.get(&i) {
                if j >= i {
                    break;
                }
                i = j;
            }
            i
        };
        let ntri = mesh.indices.len() / 3;
        let tagged = mesh.face_kinds.len() == ntri;
        let mut indices = Vec::with_capacity(mesh.indices.len());
        let mut kinds = Vec::new();
        let mut ids = Vec::new();
        let ids_tagged = mesh.face_ids.len() * 3 == mesh.indices.len();
        for (t, tri) in mesh.indices.chunks(3).enumerate() {
            let (a, b, c) = (resolve(tri[0]), resolve(tri[1]), resolve(tri[2]));
            if a != b && b != c && a != c {
                indices.extend_from_slice(&[a, b, c]);
                if tagged {
                    kinds.push(mesh.face_kinds[t]);
                }
                if ids_tagged {
                    ids.push(mesh.face_ids[t]);
                }
            }
        }
        mesh.indices = indices;
        if ids_tagged {
            mesh.face_ids = ids;
        }
        if tagged {
            mesh.face_kinds = kinds;
        }
    }
}

/// Collapse exactly-degenerate triangles by merging their two closest
/// corners. A DP fill or zip can emit a collinear triple; its plane
/// normal normalizes to NaN, which the STEP writer emits verbatim as
/// `DIRECTION('', (NaN, NaN, NaN))` — a file that cannot be re-imported.
/// Merging (rather than dropping) keeps the neighbourhood paired; the
/// vertex shift is bounded by the sliver's own size.
fn collapse_zero_area_triangles(mesh: &mut TriangleMesh) {
    for _ in 0..4 {
        let v = |i: u32| {
            let k = i as usize * 3;
            [
                mesh.vertices[k] as f64,
                mesh.vertices[k + 1] as f64,
                mesh.vertices[k + 2] as f64,
            ]
        };
        let mut remap: std::collections::HashMap<u32, u32> = std::collections::HashMap::new();
        for tri in mesh.indices.chunks(3) {
            let (a, b, c) = (tri[0], tri[1], tri[2]);
            let (pa, pb, pc) = (v(a), v(b), v(c));
            let u = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let w = [pc[0] - pa[0], pc[1] - pa[1], pc[2] - pa[2]];
            let n = [
                u[1] * w[2] - u[2] * w[1],
                u[2] * w[0] - u[0] * w[2],
                u[0] * w[1] - u[1] * w[0],
            ];
            if n[0] * n[0] + n[1] * n[1] + n[2] * n[2] > 1e-24 {
                continue;
            }
            let d2 = |x: [f64; 3], y: [f64; 3]| {
                (x[0] - y[0]).powi(2) + (x[1] - y[1]).powi(2) + (x[2] - y[2]).powi(2)
            };
            let pairs = [(a, b, d2(pa, pb)), (b, c, d2(pb, pc)), (c, a, d2(pc, pa))];
            if let Some(&(x, y, _)) = pairs.iter().min_by(|p, q| p.2.total_cmp(&q.2)) {
                let (keep, drop) = (x.min(y), x.max(y));
                let entry = remap.entry(drop).or_insert(keep);
                *entry = (*entry).min(keep);
            }
        }
        if remap.is_empty() {
            return;
        }
        let resolve = |mut i: u32| {
            while let Some(&j) = remap.get(&i) {
                if j >= i {
                    break;
                }
                i = j;
            }
            i
        };
        let ntri = mesh.indices.len() / 3;
        let tagged = mesh.face_kinds.len() == ntri;
        let mut indices = Vec::with_capacity(mesh.indices.len());
        let mut kinds = Vec::new();
        let mut ids = Vec::new();
        let ids_tagged = mesh.face_ids.len() * 3 == mesh.indices.len();
        for (t, tri) in mesh.indices.chunks(3).enumerate() {
            let (a, b, c) = (resolve(tri[0]), resolve(tri[1]), resolve(tri[2]));
            if a != b && b != c && a != c {
                indices.extend_from_slice(&[a, b, c]);
                if tagged {
                    kinds.push(mesh.face_kinds[t]);
                }
                if ids_tagged {
                    ids.push(mesh.face_ids[t]);
                }
            }
        }
        mesh.indices = indices;
        if ids_tagged {
            mesh.face_ids = ids;
        }
        if tagged {
            mesh.face_kinds = kinds;
        }
    }
}

/// Best-effort watertightness repair: peel redundant patches, snap and
/// stitch slit rails, bridge narrow boundary loops, and carve-and-refill
/// what remains. Every constituent pass is individually reverted when it
/// fails to strictly reduce the defective-edge count, so the result is
/// never worse than the input.
pub fn repair_watertightness(mesh: &mut TriangleMesh) {
    if !worth_repairing(mesh) {
        return;
    }
    let original = mesh.clone();
    let original_boundary = mesh.boundary_edges().len();
    // Each pass exposes work for the others — a snap closes a slit whose
    // corner then chains, a carve isolates a doubled remnant the peeler
    // can take next round — so iterate the whole set until it stops
    // paying.
    // The non-moving passes run first, unguarded: peeling a doubled sheet
    // or a membrane only removes surface that should not exist, and a
    // doubled sheet double-counts whatever it encloses — so the volume
    // reference is only meaningful AFTER they have run.
    drop_exact_duplicate_triangles(mesh);
    mesh_ray::strip_membranes_once(mesh);
    let vol0 = mesh_signed_volume_f64(mesh).abs();
    // Every remaining pass is bounded to defect-local surgery, so the
    // enclosed volume must come through (nearly) unchanged. A candidate
    // that moved it means parity or patch isolation lied — a mid-pipeline
    // fragment, an open import — and it must not be kept no matter how
    // many defects it "fixed". (A gutted mesh scores zero defects;
    // without this guard it would look perfect.)
    let vol_ok = |m: &TriangleMesh| {
        vol0 <= 1e-9 || (mesh_signed_volume_f64(m).abs() - vol0).abs() <= 0.01 * vol0
    };
    let mut best = (defective_edge_count(mesh), mesh.clone());
    if best.0 == 0 {
        return;
    }
    for _ in 0..8 {
        let before = defective_edge_count(mesh);
        collapse_short_defective_edges(mesh);
        mesh_ray::strip_membranes_once(mesh);
        prune_redundant_patches(mesh);
        snap_boundary_rails(mesh);
        bridge_boundary_slits(mesh);
        refill_defective_neighborhoods(mesh);
        let after = defective_edge_count(mesh);
        if vol_ok(mesh) && after < best.0 {
            best = (after, mesh.clone());
        }
        if after == 0 || after >= before {
            break;
        }
    }
    // Hand back the best state seen — a pass pursuing one defect class
    // must not ship a net regression in the other, and a volume-breaking
    // "fix" must not ship at all.
    *mesh = best.1;
    // The DP fills and zips reuse existing vertices, but carving and
    // snapping can leave position-duplicate vertices and micro-sliver
    // triangles behind; a final weld collapses both so downstream
    // position-keyed watertightness checks see the pairing that is
    // actually there.
    weld_coincident_vertices(mesh);
    heal_t_junctions(mesh);
    collapse_zero_area_triangles(mesh);
    // Hard exit invariant: the repair optimizes a position-quantized
    // defect measure, but plenty of consumers (the torture track's
    // validity oracle among them) count INDEX-level boundary edges. A
    // "repair" that closes doubled sheets while leaving more raw boundary
    // edges than it started with is a regression to them — hand back the
    // input instead.
    if mesh.boundary_edges().len() > original_boundary {
        *mesh = original;
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn rounded_rims_preserve_height_rows_within_precision() {
        for (world, offset, paired) in [
            (0., 3e-7, true),
            (0., 2e-6, false),
            (1e9, 2e-6, true),
            (1e9, 2e-5, false),
        ] {
            let mut cyl = solidgrad_geom::CylinderSurface::new(1.25);
            cyl.center.x = world;
            let point = |i: i32, z: f64| {
                let t = i as f64 * PI / 32.;
                let u = 0.5 * t + z * offset * t.sin();
                cyl.center + Vec3::new(cyl.radius * u.cos(), cyl.radius * u.sin(), z)
            };
            let rim: Vec<_> = (0..=32)
                .map(|i| point(i, 0.))
                .chain((0..=32).rev().map(|i| point(i, 1.)))
                .collect();
            let mut precise = vec![];
            let mut rulings = vec![];
            tessellate_ruled_two_chain(
                &cyl,
                &rim,
                false,
                128,
                2,
                false,
                false,
                None,
                false,
                false,
                false,
                false,
                false,
                Some(&mut precise),
                Some(&mut rulings),
            )
            .unwrap();
            let count = if paired { 31 } else { 0 };
            assert_eq!(rulings.len(), count, "world={world} offset={offset}");
            assert_eq!(precise.len(), rim.len() + count);
            for p in rim {
                assert!(precise.contains(&p));
            }
            for sample in rulings {
                let StripSample::Generator(mid, a, b, t) = sample else { panic!("expected generator") };
                let p = precise[a as usize];
                assert_eq!(precise[mid as usize], p + (precise[b as usize] - p) * t);
            }
        }
    }

    #[test]
    fn perpendicular_caps_keep_rows_under_distant_tilt_and_reject_slanted_or_unproven_rails() {
        use solidgrad_geom::{CylinderSurface, Plane};
        use solidgrad_topo::{HalfEdgeId, Orientation, Topology, VertexId};

        // Construct a tilted cylinder wall with 1e8-scale world coordinates where
        // axial `v` roundoff (~2e-8 mm) exceeds the 1e-9 floor.
        let tilt = 44.509_f64.to_radians();
        let (s, c) = tilt.sin_cos();
        let axis = solidgrad_math::Dir3::new_normalize(Vec3::new(0., -s, c));
        let ref_dir = solidgrad_math::Dir3::new_normalize(Vec3::new(1., 0., 0.));
        let y_dir = axis.as_ref().cross(ref_dir.as_ref());
        let center = Point3::new(47_584_697.8, -79_077_748.0, -30_075_857.0);
        let cyl = CylinderSurface {
            center,
            axis,
            ref_dir,
            radius: 1.0,
        };
        let eval = |i: usize, v: f64, du: f64| -> Point3 {
            let u = PI * i as f64 / 24. + du;
            center + *ref_dir.as_ref() * (cyl.radius * u.cos()) + y_dir * (cyl.radius * u.sin()) + *axis.as_ref() * v
        };
        let rim_a: Vec<_> = (0..=24).map(|i| eval(i, 0., 0.)).chain((0..=24).rev().map(|i| eval(i, 10., 2e-8))).collect();
        let rim_b: Vec<_> = (0..=24).map(|i| eval(i, 0., 0.)).chain((0..=24).rev().map(|i| eval(i, 10., -2e-8))).collect();
        // Without B-rep proof (`perp_caps = false`), roundoff drops to 1 row
        // and flips diagonals at height_rows = 1.
        let mut r_unproven = vec![];
        tessellate_ruled_two_chain(
            &cyl, &rim_a, false, 48, 2, false, false, None, false, false, false, false, false,
            None, Some(&mut r_unproven),
        ).unwrap();
        assert_eq!(r_unproven.len(), 0);
        // With B-rep proof (`perp_caps = true`), 2-row rulings survive and 1-row
        // diagonals stay identical across ±2e-8 rad longitude roundoff.
        let mut r_proven = vec![];
        tessellate_ruled_two_chain(
            &cyl, &rim_a, false, 48, 2, false, false, None, false, false, false, true, false,
            None, Some(&mut r_proven),
        ).unwrap();
        assert_eq!(r_proven.len(), 23);
        let m1_a = tessellate_ruled_two_chain(
            &cyl, &rim_a, false, 48, 1, false, false, None, false, false, false, true, false,
            None, None,
        ).unwrap();
        let m1_b = tessellate_ruled_two_chain(
            &cyl, &rim_b, false, 48, 1, false, false, None, false, false, false, true, false,
            None, None,
        ).unwrap();
        assert_eq!(m1_a.indices, m1_b.indices);

        // Verify `perpendicular_planar_caps` accepts two distinct perpendicular
        // planar caps and rejects slanted, curved, same-cap, or split-generator loops.
        let build_wall = |top_kind: u8, split_gen: bool| -> (Topology, GeometryStore, FaceId) {
            let mut topo = Topology::new();
            let mut geom = GeometryStore::new();
            let s_cyl = geom.add_surface(Box::new(cyl.clone()));
            let s_bot = geom.add_surface(Box::new(Plane::from_normal(center, *axis.as_ref())));
            let s_top = match top_kind {
                0 => geom.add_surface(Box::new(Plane::from_normal(
                    center + *axis.as_ref() * 10.,
                    *axis.as_ref(),
                ))),
                1 => {
                    // Slanted by 1 degree: must be rejected.
                    let slant = (45.509_f64).to_radians();
                    geom.add_surface(Box::new(Plane::from_normal(
                        center + *axis.as_ref() * 10.,
                        Vec3::new(0., -slant.sin(), slant.cos()),
                    )))
                }
                _ => geom.add_surface(Box::new(CylinderSurface::new(2.0))),
            };
            let s_side = geom.add_surface(Box::new(Plane::from_normal(center, *ref_dir.as_ref())));
            let pts = [
                eval(0, 0., 0.),
                eval(24, 0., 0.),
                eval(24, 10., 0.),
                eval(0, 10., 0.),
                eval(0, 5., 0.),
            ];
            let vs: Vec<_> = pts.iter().map(|&p| topo.add_vertex(p)).collect();
            fn add_dummy_face(
                topo: &mut Topology,
                surf: usize,
                u: VertexId,
                v: VertexId,
            ) -> HalfEdgeId {
                let h1 = topo.add_half_edge(u);
                let h2 = topo.add_half_edge(v);
                let l = topo.add_loop(&[h1, h2]);
                topo.add_face(l, surf, Orientation::Forward);
                h1
            }
            let bot_twin = add_dummy_face(&mut topo, s_bot, vs[1], vs[0]);
            let top_twin = add_dummy_face(&mut topo, s_top, vs[3], vs[2]);
            let side1_twin = add_dummy_face(&mut topo, s_side, vs[2], vs[1]);
            let (gen_hes, gen_twins) = if split_gen {
                let ha = topo.add_half_edge(vs[3]);
                let hb = topo.add_half_edge(vs[4]);
                let ta = add_dummy_face(&mut topo, s_side, vs[4], vs[3]);
                let tb = add_dummy_face(&mut topo, s_side, vs[0], vs[4]);
                (vec![ha, hb], vec![ta, tb])
            } else {
                let ha = topo.add_half_edge(vs[3]);
                let ta = add_dummy_face(&mut topo, s_side, vs[0], vs[3]);
                (vec![ha], vec![ta])
            };
            let h_bot = topo.add_half_edge(vs[0]);
            let h_s1 = topo.add_half_edge(vs[1]);
            let h_top = topo.add_half_edge(vs[2]);
            let mut ring = vec![h_bot, h_s1, h_top];
            ring.extend_from_slice(&gen_hes);
            let outer = topo.add_loop(&ring);
            let wall = topo.add_face(outer, s_cyl, Orientation::Forward);
            topo.add_edge(h_bot, bot_twin);
            topo.add_edge(h_s1, side1_twin);
            topo.add_edge(h_top, top_twin);
            for (h, t) in gen_hes.into_iter().zip(gen_twins) {
                topo.add_edge(h, t);
            }
            (topo, geom, wall)
        };
        let (t0, g0, w0) = build_wall(0, false);
        assert!(perpendicular_planar_caps(&t0, &g0, w0, &cyl));
        let (t1, g1, w1) = build_wall(1, false);
        assert!(!perpendicular_planar_caps(&t1, &g1, w1, &cyl));
        let (t2, g2, w2) = build_wall(2, false);
        assert!(!perpendicular_planar_caps(&t2, &g2, w2, &cyl));
        let (t3, g3, w3) = build_wall(0, true);
        assert!(!perpendicular_planar_caps(&t3, &g3, w3, &cyl));
    }

    #[test]
    fn distant_fan_center_preserves_symmetric_ties_without_merging_asymmetric_corners() {
        let stadium = |r1: f64, r2: f64, len: f64, segs: usize, spin_deg: f64, offset: Vec3| -> Vec<Point3> {
            let (ss, cs) = spin_deg.to_radians().sin_cos();
            let (st, ct) = 44.5_f64.to_radians().sin_cos();
            let map = |x: f64, y: f64| -> Point3 {
                let rx = cs * x - ss * y;
                let ry = ss * x + cs * y;
                Point3::new(rx, ct * ry, st * ry) + offset
            };
            let mut pts = Vec::new();
            let alpha = ((r2 - r1) / len).asin();
            // Right arc (r1) centered at (+len/2, 0), tangent to both sides
            let r1_start = -0.5 * PI + alpha;
            let r1_span = PI - 2.0 * alpha;
            for i in 0..=segs {
                let a = r1_start + r1_span * i as f64 / segs as f64;
                pts.push(map(0.5 * len + r1 * a.cos(), r1 * a.sin()));
            }
            // Left arc (r2) centered at (-len/2, 0), tangent to both sides
            let r2_start = 0.5 * PI - alpha;
            let r2_span = PI + 2.0 * alpha;
            for i in 0..=segs {
                let a = r2_start + r2_span * i as f64 / segs as f64;
                pts.push(map(-0.5 * len + r2 * a.cos(), r2 * a.sin()));
            }
            pts
        };
        let far = Vec3::new(47_584_697.8, -79_077_748.0, -30_075_857.0);
        for segs in [24, 64] {
            let local = stadium(1.0, 1.0, 5.0, segs, 29.0, Vec3::zeros());
            let expected = find_best_fan_center(&local).unwrap();
            assert_eq!(expected, 0);
            for delta in [-1e-4, 0.0, 1e-4] {
                let placed = stadium(1.0, 1.0, 5.0, segs, 29.0 + delta, far);
                assert_eq!(
                    find_best_fan_center(&placed),
                    Some(expected),
                    "segs={segs} delta={delta}"
                );
            }
            // Asymmetric tapered stadium (r1=1.0 < r2=1.2): wider end has strictly
            // longer adjacent chords (lower score) and must stay distinct from r1,
            // while its two symmetric junctions tie to the first index on r2 (segs + 1).
            let asym_local = stadium(1.0, 1.2, 5.0, segs, 29.0, Vec3::zeros());
            let asym_expected = find_best_fan_center(&asym_local).unwrap();
            assert_eq!(asym_expected, segs + 1);
            for delta in [-1e-4, 0.0, 1e-4] {
                let asym_placed = stadium(1.0, 1.2, 5.0, segs, 29.0 + delta, far);
                assert_eq!(
                    find_best_fan_center(&asym_placed),
                    Some(asym_expected),
                    "asym segs={segs} delta={delta}"
                );
            }
        }
    }

    #[test]
    fn adaptive_primitive_seams() {
        use crate::frozen::{capture_plan, evaluate_plan};
        use solidgrad_primitives::make_torus;
        let p = TessellationParams::from_tolerances(Some(0.01), None);
        for (a, b) in [(7., 20.), (20., 7.)] {
            let solid = make_cone(a, b, 30., 64);
            let plan = capture_plan(&solid, &p).unwrap();
            let m = evaluate_plan(&solid, &plan).unwrap();
            assert_eq!(m.open_edge_count(), 0);
            assert_eq!(
                m.positions.len(),
                2 * p.circle_segments_for_radius(20.) as usize + 2
            );
        }
        for solid in [
            make_cylinder(20., 30., 64),
            make_sphere(20., 64),
            make_torus(20., 5., 64),
        ] {
            let w = tessellate_brep_with(&solid, p);
            let plan = capture_plan(&solid, &p).unwrap();
            let m = evaluate_plan(&solid, &plan).unwrap();
            assert!(w.boundary_edges().is_empty() && w.non_manifold_edges().is_empty());
            assert_eq!(m.open_edge_count(), 0);
            assert_eq!(w.num_vertices(), m.positions.len());
        }
    }

    #[test]
    fn explicit_resolution_can_exceed_the_adaptive_budget() {
        let mut p = TessellationParams::from_tolerances(Some(1e-8), None);
        assert_eq!(p.circle_segments_for_radius(50.), 256);
        for n in [257, 384, 512] {
            p.circle_segments = n;
            assert_eq!(p.circle_segments_for_radius(50.), n);
            let fixed = TessellationParams::from_segments(n);
            assert_eq!(fixed.circle_segments_for_radius(1.), n);
        }
        assert!(p.latitude_segments_for_radius(1.) > 256);
        p.circle_segments = u32::MAX;
        p.latitude_segments = u32::MAX;
        assert_eq!(p.circle_segments_for_radius(1.), 512);
        assert_eq!(p.latitude_segments_for_radius(1.), 512);
    }

    #[test]
    fn topology_edges_follow_face_ids_not_angle() {
        // Flat quad split in two triangles: no crease anywhere.
        let mut m = TriangleMesh::new();
        m.vertices = vec![0., 0., 0., 1., 0., 0., 1., 1., 0., 0., 1., 0.];
        m.indices = vec![0, 1, 2, 0, 2, 3];
        // Untagged: crease fallback → only the 4 boundary edges.
        assert_eq!(m.topology_edge_segments(25.0).len(), 4);
        // Same face: the diagonal is a tessellation edge, not drawn.
        m.face_ids = vec![3, 3];
        assert_eq!(m.topology_edge_segments(25.0).len(), 4);
        // Two faces meeting tangentially (a fillet boundary): drawn.
        m.face_ids = vec![3, 4];
        assert_eq!(m.topology_edge_segments(25.0).len(), 5);
        assert_eq!(m.feature_edge_segments(25.0).len(), 4);
    }

    use super::*;
    use solidgrad_primitives::{make_cone, make_cube, make_cylinder, make_sphere};

    /// A `Surface` that reports itself as `BSpline` but evaluates a bilinear
    /// patch — lets this crate (which has no nurbs dep) drive the BSpline
    /// dispatch arm with a surface whose true shape is known in closed form.
    #[derive(Clone, Debug)]
    struct FakeBSpline(BilinearSurface);
    impl solidgrad_geom::Surface for FakeBSpline {
        fn evaluate(&self, uv: Point2) -> Point3 {
            self.0.evaluate(uv)
        }
        fn normal(&self, uv: Point2) -> solidgrad_math::Dir3 {
            self.0.normal(uv)
        }
        fn d_du(&self, uv: Point2) -> solidgrad_math::Vec3 {
            self.0.d_du(uv)
        }
        fn d_dv(&self, uv: Point2) -> solidgrad_math::Vec3 {
            self.0.d_dv(uv)
        }
        fn domain(&self) -> ((f64, f64), (f64, f64)) {
            self.0.domain()
        }
        fn surface_type(&self) -> SurfaceKind {
            SurfaceKind::BSpline
        }
        fn clone_box(&self) -> Box<dyn solidgrad_geom::Surface> {
            Box::new(self.clone())
        }
        fn as_any(&self) -> &dyn std::any::Any {
            self
        }
        fn transform(&self, t: &solidgrad_math::Transform) -> Box<dyn solidgrad_geom::Surface> {
            Box::new(FakeBSpline(
                self.0
                    .transform(t)
                    .as_any()
                    .downcast_ref::<BilinearSurface>()
                    .unwrap()
                    .clone(),
            ))
        }
    }

    /// Replace the top face (z = 10) of a 10mm cube with a twisted patch
    /// z = 10 + 5uv over the same footprint. Returns (solid, top-face ordinal).
    fn cube_with_twisted_top(as_bspline: bool) -> (BRepSolid, u32) {
        let mut brep = make_cube(10.0, 10.0, 10.0);
        let shell = &brep.topology.shells[brep.topology.solids[brep.solid_id].outer_shell];
        let (ordinal, top) = shell
            .faces
            .iter()
            .enumerate()
            .find(|(_, &f)| {
                brep.topology
                    .loop_half_edges(brep.topology.faces[f].outer_loop)
                    .all(|he| {
                        let p = brep.topology.vertices[brep.topology.half_edges[he].origin].point;
                        (p.z - 10.0).abs() < 1e-9
                    })
            })
            .map(|(i, &f)| (i as u32, f))
            .expect("top face");
        let patch = BilinearSurface::new(
            Point3::new(0.0, 0.0, 10.0),
            Point3::new(10.0, 0.0, 10.0),
            Point3::new(0.0, 10.0, 10.0),
            Point3::new(10.0, 10.0, 15.0),
        );
        let surf: Box<dyn solidgrad_geom::Surface> = if as_bspline {
            Box::new(FakeBSpline(patch))
        } else {
            Box::new(patch)
        };
        let idx = brep.geometry.add_surface(surf);
        brep.topology.faces[top].surface_index = idx;
        (brep, ordinal)
    }

    #[test]
    fn bilinear_refinement_preserves_all_four_unsplit_edges() {
        let (brep, ordinal) = cube_with_twisted_top(false);
        let topo = &brep.topology;
        let shell = &topo.shells[topo.solids[brep.solid_id].outer_shell];
        let face = shell.faces[ordinal as usize];
        for n in [3, 4, 5, 16] {
            let params = TessellationParams::from_segments(n);
            for reversed in [false, true] {
                let mesh = tessellate_bilinear_face(topo, &brep.geometry, face, &params, reversed);
                let mut edges = std::collections::HashSet::new();
                for t in mesh.indices.chunks_exact(3) {
                    for i in 0..3 {
                        assert!(edges.insert((t[i], t[(i + 1) % 3])));
                    }
                }
                let boundary: Vec<_> = edges.iter().filter(|&&(a, b)| !edges.contains(&(b, a))).collect();
                assert_eq!(boundary.len(), 4);
                for &(a, b) in boundary {
                    assert!(a < 4 && b < 4);
                    assert_eq!(b, (a + if reversed { 3 } else { 1 }) % 4);
                }
            }
        }
    }

    /// Max |z - (10 + 5uv)| over the centroids of the triangles tagged with
    /// `ordinal`, plus that face's triangle count.
    fn twisted_face_deviation(mesh: &TriangleMesh, ordinal: u32) -> (f64, usize) {
        let mut worst = 0.0f64;
        let mut n = 0;
        for (t, tri) in mesh.indices.chunks(3).enumerate() {
            if mesh.face_ids.get(t) != Some(&ordinal) {
                continue;
            }
            n += 1;
            let c = tri.iter().fold([0.0f64; 3], |mut acc, &i| {
                for (k, a) in acc.iter_mut().enumerate() {
                    *a += mesh.vertices[i as usize * 3 + k] as f64 / 3.0;
                }
                acc
            });
            let (u, v) = (c[0] / 10.0, c[1] / 10.0);
            worst = worst.max((c[2] - (10.0 + 5.0 * u * v)).abs());
        }
        (worst, n)
    }

    /// Both public entry points must tessellate Bilinear and BSpline faces
    /// on the true surface. They used to fall through `_ =>` to the planar
    /// fan of the boundary polygon: a twisted patch came back as 2 flat
    /// triangles, 1.25 mm off the surface at its centre.
    #[test]
    fn entry_points_tessellate_curved_bilinear_and_bspline_faces() {
        for as_bspline in [false, true] {
            let (brep, ordinal) = cube_with_twisted_top(as_bspline);
            for (name, mesh) in [
                ("tessellate", tessellate(&brep, 16)),
                ("tessellate_brep", tessellate_brep(&brep, 16)),
            ] {
                let (dev, n) = twisted_face_deviation(&mesh, ordinal);
                let kind = if as_bspline { "BSpline" } else { "Bilinear" };
                assert!(
                    n > 8,
                    "{name}/{kind}: only {n} triangles on the curved face"
                );
                assert!(
                    dev < 0.05,
                    "{name}/{kind}: face sits {dev:.3} mm off the true surface"
                );
            }
        }
    }

    fn assert_normals_consistent(mesh: &TriangleMesh, ctx: &str) {
        assert!(
            mesh.normals.is_empty() || mesh.normals.len() == mesh.vertices.len(),
            "{ctx}: {} normals for {} vertices (invariant: empty or 1:1)",
            mesh.normals.len(),
            mesh.vertices.len()
        );
    }

    /// Merging a face that came back with empty normals into a normal-bearing
    /// mesh must not leave a partial normals buffer — the invariant
    /// `normals.len() == vertices.len()` has to hold in release builds, where
    /// merge's old check was compiled out. Regression guard for the silent
    /// buffer underrun that hit RealityKit/Metal, GLB/STL export, and the
    /// raytracer.
    #[test]
    fn merge_empty_normals_keeps_buffers_consistent() {
        // A mesh with full per-vertex normals.
        let mut a = TriangleMesh {
            vertices: vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            indices: vec![0, 1, 2],
            normals: vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            face_kinds: Vec::new(),
            face_ids: Vec::new(),
        };
        // A second mesh with vertices but NO normals (the bug trigger). Placed
        // at z=1 so weld won't collapse it into `a`.
        let b = TriangleMesh {
            vertices: vec![0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0],
            indices: vec![0, 1, 2],
            normals: Vec::new(),
            face_kinds: Vec::new(),
            face_ids: Vec::new(),
        };

        a.merge(&b);
        assert_normals_consistent(&a, "after merge");
        assert_eq!(a.num_vertices(), 6);

        // ...and it survives weld without truncating the normals buffer.
        weld_coincident_vertices(&mut a);
        assert_normals_consistent(&a, "after weld");

        // Every normal is unit length — no zeroed/garbage slots.
        for v in 0..a.num_vertices() {
            let n = [a.normals[3 * v], a.normals[3 * v + 1], a.normals[3 * v + 2]];
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            assert!(
                (len - 1.0).abs() < 1e-4,
                "vertex {v} normal not unit: {n:?}"
            );
        }
    }

    #[test]
    fn triangulate_polygon_2d_square_is_ccw() {
        let sq = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)];
        let tris = triangulate_polygon_2d(&sq, &[]).expect("non-degenerate");
        // Two triangles, and the summed signed area is positive (CCW) and
        // equals the square's area.
        assert_eq!(tris.len(), 2);
        let mut area2 = 0.0;
        for t in &tris {
            let p = |i: u32| sq[i as usize];
            let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
            area2 += (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0);
        }
        assert!((area2 / 2.0 - 4.0).abs() < 1e-9, "area {}", area2 / 2.0);
    }

    #[test]
    fn triangulate_polygon_2d_cuts_a_hole() {
        // 10×10 square with a 2×2 CW hole → area 100 − 4 = 96.
        let outer = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        let hole = vec![(4.0, 4.0), (4.0, 6.0), (6.0, 6.0), (6.0, 4.0)];
        let tris = triangulate_polygon_2d(&outer, &[hole.clone()]).expect("holed");
        let combined: Vec<(f64, f64)> = outer.iter().copied().chain(hole).collect();
        let mut area2 = 0.0;
        for t in &tris {
            let (a, b, c) = (
                combined[t[0] as usize],
                combined[t[1] as usize],
                combined[t[2] as usize],
            );
            area2 += (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0);
        }
        assert!((area2 / 2.0 - 96.0).abs() < 1e-6, "area {}", area2 / 2.0);
    }

    /// A holed planar face whose straight side carries a T-vertex (a
    /// neighbour split there; this face was not) must keep that vertex.
    /// Earcut filters collinear points, so without reinsertion the side came
    /// back as one long edge the neighbour's two edges cannot weld to. The
    /// face is the field case: a block's front face beside a notch, the
    /// T-vertex (25, 32) where the notch's top meets the notch side, with a
    /// crossing bore's r4 hole at (20, 35).
    #[test]
    fn earcut_with_holes_keeps_collinear_boundary_vertex() {
        let outer = [
            (25.0, 60.0),
            (0.0, 60.0),
            (0.0, 20.0),
            (25.0, 20.0),
            (25.0, 32.0),
        ];
        let n = 140;
        let hole: Vec<(f64, f64)> = (0..n)
            .map(|k| {
                let a = -2.0 * std::f64::consts::PI * k as f64 / n as f64;
                (20.0 + 4.0 * a.cos(), 35.0 + 4.0 * a.sin())
            })
            .collect();
        let to3 = |p: &(f64, f64)| Point3::new(p.0, 0.0, p.1);
        let outer_3d: Vec<Point3> = outer.iter().map(to3).collect();
        let hole_3d: Vec<Point3> = hole.iter().map(to3).collect();
        let mesh = earcut_polygon_with_holes(&outer, &[hole.clone()], &outer_3d, &[hole_3d], false)
            .expect("triangulates");
        assert!(mesh.indices.contains(&4), "T-vertex (25, 32) dropped");
        // The side (25,20)-(25,60) is split at the T-vertex, never spanned
        // whole.
        let spans_side = mesh.indices.chunks(3).any(|t| {
            (0..3).any(|k| {
                let (x, y) = (t[k], t[(k + 1) % 3]);
                (x == 3 && y == 0) || (x == 0 && y == 3)
            })
        });
        assert!(!spans_side, "edge (25,20)-(25,60) skips the T-vertex");
        // Still exactly outer − hole: no overlap or gap.
        let all: Vec<(f64, f64)> = outer.iter().copied().chain(hole.iter().copied()).collect();
        let area: f64 = mesh
            .indices
            .chunks(3)
            .map(|t| {
                let (a, b, c) = (all[t[0] as usize], all[t[1] as usize], all[t[2] as usize]);
                ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)).abs() / 2.0
            })
            .sum();
        let hole_area = 0.5 * n as f64 * 16.0 * (2.0 * std::f64::consts::PI / n as f64).sin();
        assert!((area - (1000.0 - hole_area)).abs() < 1e-6, "area {area}");
    }

    #[test]
    fn triangulate_polygon_2d_rejects_degenerate() {
        // Fewer than 3 points, and collinear points (zero total area) both
        // return None rather than a mis-wound or garbage triangulation.
        assert!(triangulate_polygon_2d(&[(0.0, 0.0), (1.0, 0.0)], &[]).is_none());
        let collinear = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0)];
        assert!(triangulate_polygon_2d(&collinear, &[]).is_none());
    }

    /// A mesh whose normals buffer is shorter than its vertex buffer (partial)
    /// must be repaired by weld rather than copied slice-by-slice — otherwise
    /// the welded output keeps the shortfall.
    #[test]
    fn weld_recomputes_partial_normals() {
        // Two well-separated triangles (6 distinct verts) but normals for only
        // the first three vertices.
        let mut mesh = TriangleMesh {
            vertices: vec![
                0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0, 0.0, // tri 0
                5.0, 0.0, 0.0, 7.0, 0.0, 0.0, 5.0, 2.0, 0.0, // tri 1
            ],
            indices: vec![0, 1, 2, 3, 4, 5],
            normals: vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0], // 3 of 6
            face_kinds: Vec::new(),
            face_ids: Vec::new(),
        };

        weld_coincident_vertices(&mut mesh);
        assert_normals_consistent(&mesh, "weld of partial-normal mesh");
        assert_eq!(mesh.num_vertices(), 6);
    }

    /// Merging into an empty accumulator (the per-face loop's first iteration)
    /// keeps things consistent regardless of which side carries normals.
    #[test]
    fn merge_into_empty_accumulator() {
        let face = TriangleMesh {
            vertices: vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            indices: vec![0, 1, 2],
            normals: vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            face_kinds: Vec::new(),
            face_ids: Vec::new(),
        };
        let mut acc = TriangleMesh::new();
        acc.merge(&face);
        assert_normals_consistent(&acc, "empty.merge(full)");
        assert_eq!(acc.normals.len(), acc.vertices.len());
    }

    #[test]
    fn test_tessellate_cube() {
        let brep = make_cube(10.0, 10.0, 10.0);
        let mesh = tessellate_brep(&brep, 32);
        // A cube should have at least 12 triangles (2 per face × 6 faces)
        assert!(
            mesh.num_triangles() >= 12,
            "expected >= 12 triangles, got {}",
            mesh.num_triangles()
        );
        assert!(mesh.num_vertices() > 0);
    }

    #[test]
    fn test_closed_cube_has_no_boundary_edges() {
        let brep = make_cube(10.0, 10.0, 10.0);
        let mesh = tessellate_brep(&brep, 32);
        let boundary = mesh.boundary_edges();
        assert!(
            boundary.is_empty(),
            "closed cube should have zero boundary edges, got {}",
            boundary.len()
        );
        let nm = mesh.non_manifold_edges();
        assert!(
            nm.is_empty(),
            "closed cube should have zero non-manifold edges, got {}",
            nm.len()
        );
    }

    /// A thin quad ~25 mm from the origin with a repeated corner. The fan
    /// check rejects it (f32 rounding exceeds its tolerance here), and the
    /// repeated corner used to defeat the ear clipper's plane fit, so the
    /// face came out empty. Both paths must emit its one real triangle.
    fn far_sliver_quad() -> [Point3; 4] {
        [
            Point3::new(25.77266172598, 12.16706750808, -4.999670655715),
            Point3::new(25.77266172598, 12.16706750808, -4.999670655715),
            Point3::new(25.5249090077692, 12.254206929160299, -4.80000000000165),
            Point3::new(25.524909007769402, 12.2542069291597, -2.0),
        ]
    }

    #[test]
    fn planar_face_with_duplicate_corner_far_from_origin_is_not_empty() {
        let mesh = tessellate_planar_face_core(&far_sliver_quad(), false, None, false);
        assert!(!mesh.indices.is_empty());
    }

    #[test]
    fn ear_clip_drops_coincident_consecutive_vertices() {
        let mesh = tessellate_concave_polygon(&far_sliver_quad(), false);
        assert_eq!(mesh.indices.len(), 3);
    }

    #[test]
    fn test_tessellate_cylinder() {
        let brep = make_cylinder(5.0, 10.0, 32);
        let mesh = tessellate_brep(&brep, 32);
        // Cylinder: lateral (32 quads = 64 tris) + 2 caps (32 tris each) = ~128
        // Use 120 as threshold to ensure caps are actually present
        assert!(
            mesh.num_triangles() >= 120,
            "expected >= 120 triangles (lateral + 2 caps), got {}",
            mesh.num_triangles()
        );
    }

    fn closed_against(mesh: &TriangleMesh, ring: usize) -> usize {
        // Open edges of a one-loop patch: exactly its boundary.
        let mut count: std::collections::HashMap<(u32, u32), i32> = Default::default();
        for t in mesh.indices.chunks(3) {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        let open = count.values().filter(|&&c| c == 1).count();
        assert_eq!(open, ring, "open edges should be the boundary loop");
        open
    }

    /// A ball with a hole in it — round and dense, round and coarse, a
    /// pinprick (the near-tangent bites of the torture track's
    /// `tan-sphere-*-e3` cases), and the L-shaped corner bite of rand-396,
    /// whose area vector points INTO the patch — tessellates promptly, to
    /// about a ball's area, open only along the hole.
    #[test]
    fn large_cap_region_terminates() {
        let r = 2.9314820493167693;
        let params = TessellationParams::from_segments(32);
        let mut cases: Vec<(String, solidgrad_geom::SphereSurface, Vec<Point3>)> = Vec::new();
        for (n, rho) in [
            (9usize, 0.17f64),
            (11, 0.13),
            (32, 0.02),
            (89, 0.2),
            (32, 0.00045),
            (89, 0.00045),
        ] {
            let ring: Vec<Point3> = (0..n)
                .map(|i| {
                    let t = 2.0 * PI * i as f64 / n as f64;
                    Point3::new(
                        r * rho.sin() * t.cos(),
                        r * rho.sin() * t.sin(),
                        r * rho.cos(),
                    )
                })
                .rev()
                .collect();
            cases.push((
                format!("round n {n} rho {rho}"),
                solidgrad_geom::SphereSurface::new(r),
                ring,
            ));
        }
        let mut corner = solidgrad_geom::SphereSurface::new(r);
        corner.center = Point3::new(
            -0.22716185341878603,
            -2.6079520058211916,
            -0.8064517130475659,
        );
        let bites: [&[[f64; 3]]; 2] = [
            &[
                [0.0, 0.2002462928959634, 0.003490762008449333],
                [0.32267531371476654, 0.15626609874791786, 0.0],
                [0.8411807337496022, 0.0, 0.0002808679493985222],
                [0.7194566919308357, 0.0, 0.14016683230205573],
                [0.5165915651781441, 0.0, 0.30665393922675777],
                [0.2851444116504953, 0.0, 0.43036502017139844],
                [0.034009615660897496, 0.0, 0.5065459276732496],
                [0.0, 0.0011875227937405697, 0.5105051647722196],
                [0.0, 0.09224054851776753, 0.3120046639784817],
            ],
            &[
                [0.0, 0.0011875227937405697, 0.5105051647722196],
                [-0.22716185341878586, 0.0, 0.5322690721797598],
                [-0.4883333224984692, 0.0, 0.5065459276732496],
                [-0.739468118488067, 0.0, 0.43036502017139866],
                [-0.9709152720157159, 0.0, 0.30665393922675777],
                [-1.1737803987684077, 0.0, 0.14016683230205595],
                [-1.295504440587175, 0.0, 0.0002808679493985222],
                [-0.7769990205523399, 0.15626609874791741, 0.0],
                [-0.22716185341878603, 0.21042033295682927, 0.0],
                [0.0, 0.2002462928959634, 0.003490762008449333],
                [0.0, 0.09224054851776753, 0.3120046639784817],
            ],
        ];
        // The near-tangent bite of `tan-sphere-sphere-e3-u`: a pinprick on
        // the x axis, across the seed lattice's own axis.
        let (rx, rhox) = (5.0f64, 0.00044721f64);
        cases.push((
            "pinprick on x".to_string(),
            solidgrad_geom::SphereSurface::new(rx),
            (0..32)
                .map(|i| {
                    let t = 2.0 * PI * i as f64 / 32.0;
                    Point3::new(
                        rx * rhox.cos(),
                        rx * rhox.sin() * t.sin(),
                        -rx * rhox.sin() * t.cos(),
                    )
                })
                .rev()
                .collect(),
        ));
        for (i, bite) in bites.iter().enumerate() {
            let ring = bite.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect();
            cases.push((format!("corner bite {i}"), corner.clone(), ring));
        }
        for (label, sphere, ring) in cases {
            let n = ring.len();
            let t0 = std::time::Instant::now();
            let mesh = tessellate_spherical_region(&sphere, &[ring], &params, false)
                .unwrap_or_else(|| panic!("{label}: no mesh"));
            let secs = t0.elapsed().as_secs_f64();
            let area: f64 = mesh
                .indices
                .chunks(3)
                .map(|t| {
                    let p = |i: u32| {
                        let i = i as usize * 3;
                        Point3::new(
                            mesh.vertices[i] as f64,
                            mesh.vertices[i + 1] as f64,
                            mesh.vertices[i + 2] as f64,
                        )
                    };
                    0.5 * (p(t[1]) - p(t[0])).cross(p(t[2]) - p(t[0])).norm()
                })
                .sum();
            let ball = 4.0 * PI * sphere.radius * sphere.radius;
            eprintln!(
                "{label}: {} tris, area {area:.2} of {ball:.2}, {secs:.2}s",
                mesh.indices.len() / 3
            );
            assert!(secs < 5.0, "{label}: {secs:.1}s");
            assert!(
                mesh.indices.len() / 3 < 20_000,
                "{label}: runaway refinement"
            );
            assert!(
                (0.93 * ball..ball).contains(&area),
                "{label}: area {area:.2}"
            );
            closed_against(&mesh, n);
        }

        // And through the cap entry point the boolean pipeline uses.
        let sphere = solidgrad_geom::SphereSurface::new(r);
        let rho = 0.00045f64;
        let ring: Vec<Point3> = (0..32)
            .map(|i| {
                let t = 2.0 * PI * i as f64 / 32.0;
                Point3::new(
                    r * rho.sin() * t.cos(),
                    r * rho.sin() * t.sin(),
                    r * rho.cos(),
                )
            })
            .rev()
            .collect();
        let mesh = tessellate_spherical_cap(&sphere, &ring, &params, false);
        assert!(
            mesh.indices.len() / 3 < 20_000,
            "pinprick: runaway refinement"
        );
        closed_against(&mesh, 32);
        closed_against(&mesh, 32);
    }

    #[test]
    fn test_tessellate_sphere() {
        let brep = make_sphere(10.0, 32);
        let mesh = tessellate_brep(&brep, 32);
        assert!(
            mesh.num_triangles() >= 100,
            "expected >= 100 triangles, got {}",
            mesh.num_triangles()
        );
    }

    #[test]
    fn test_tessellate_cone() {
        let brep = make_cone(5.0, 0.0, 10.0, 32);
        let mesh = tessellate_brep(&brep, 32);
        assert!(
            mesh.num_triangles() >= 32,
            "expected >= 32 triangles, got {}",
            mesh.num_triangles()
        );
    }

    #[test]
    fn test_cube_volume_from_mesh() {
        let brep = make_cube(10.0, 10.0, 10.0);
        let mesh = tessellate_brep(&brep, 32);
        let vol = compute_mesh_volume(&mesh);
        assert!((vol - 1000.0).abs() < 1.0, "expected ~1000, got {vol}");
    }

    #[test]
    fn test_cube_surface_area_from_mesh() {
        let brep = make_cube(10.0, 10.0, 10.0);
        let mesh = tessellate_brep(&brep, 32);
        let area = compute_mesh_surface_area(&mesh);
        assert!((area - 600.0).abs() < 1.0, "expected ~600, got {area}");
    }

    #[test]
    fn test_cylinder_volume_from_mesh() {
        let brep = make_cylinder(5.0, 10.0, 64);
        let mesh = tessellate_brep(&brep, 64);
        let expected = PI * 25.0 * 10.0; // π r² h
        let vol = compute_mesh_volume(&mesh);
        assert!(
            (vol - expected).abs() < expected * 0.05,
            "expected ~{expected}, got {vol}"
        );
    }

    #[test]
    fn full_sphere_balances_longitude_and_latitude_volume_error() {
        let brep = make_sphere(7.0, 128);
        let mesh = tessellate_brep(&brep, 128);
        let expected = (4.0 / 3.0) * PI * 7.0_f64.powi(3);
        assert!((compute_mesh_volume(&mesh) / expected - 1.0).abs() < 0.001);
    }

    #[test]
    fn test_sphere_volume_from_mesh() {
        let brep = make_sphere(10.0, 64);
        let mesh = tessellate_brep(&brep, 64);
        let expected = (4.0 / 3.0) * PI * 1000.0; // (4/3)πr³
        let vol = compute_mesh_volume(&mesh);
        // Sphere tessellation is less accurate, allow 5% error
        assert!(
            (vol - expected).abs() < expected * 0.05,
            "expected ~{expected}, got {vol}"
        );
    }

    /// Compute signed volume of a triangle mesh using the divergence theorem.
    fn compute_mesh_volume(mesh: &TriangleMesh) -> f64 {
        let verts = &mesh.vertices;
        let indices = &mesh.indices;
        let mut vol = 0.0;
        for tri in indices.chunks(3) {
            let (i0, i1, i2) = (
                tri[0] as usize * 3,
                tri[1] as usize * 3,
                tri[2] as usize * 3,
            );
            let v0 = [verts[i0] as f64, verts[i0 + 1] as f64, verts[i0 + 2] as f64];
            let v1 = [verts[i1] as f64, verts[i1 + 1] as f64, verts[i1 + 2] as f64];
            let v2 = [verts[i2] as f64, verts[i2 + 1] as f64, verts[i2 + 2] as f64];
            vol += v0[0] * (v1[1] * v2[2] - v2[1] * v1[2])
                - v1[0] * (v0[1] * v2[2] - v2[1] * v0[2])
                + v2[0] * (v0[1] * v1[2] - v1[1] * v0[2]);
        }
        (vol / 6.0).abs()
    }

    /// Compute surface area of a triangle mesh.
    fn compute_mesh_surface_area(mesh: &TriangleMesh) -> f64 {
        let verts = &mesh.vertices;
        let indices = &mesh.indices;
        let mut area = 0.0;
        for tri in indices.chunks(3) {
            let (i0, i1, i2) = (
                tri[0] as usize * 3,
                tri[1] as usize * 3,
                tri[2] as usize * 3,
            );
            let v0 = [verts[i0] as f64, verts[i0 + 1] as f64, verts[i0 + 2] as f64];
            let v1 = [verts[i1] as f64, verts[i1 + 1] as f64, verts[i1 + 2] as f64];
            let v2 = [verts[i2] as f64, verts[i2 + 1] as f64, verts[i2 + 2] as f64];
            let e1 = [v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]];
            let e2 = [v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2]];
            let cross = [
                e1[1] * e2[2] - e1[2] * e2[1],
                e1[2] * e2[0] - e1[0] * e2[2],
                e1[0] * e2[1] - e1[1] * e2[0],
            ];
            area += (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt() / 2.0;
        }
        area
    }

    /// Regression test: degenerate cap face (1 half-edge outer loop) with an
    /// inner loop (hole from boolean subtraction) must still produce triangles.
    /// Previously, the code routed this to `tessellate_planar_face_with_geom()`
    /// which returned an empty mesh because outer_verts.len() < 3.
    #[test]
    fn test_degenerate_cap_with_inner_loop() {
        use solidgrad_geom::{GeometryStore, Plane};
        use solidgrad_math::{Point3, Vec3};
        use solidgrad_topo::{Orientation, ShellType, Topology};

        let mut topo = Topology::new();
        let mut geom = GeometryStore::new();

        // Outer circle: radius 10, degenerate 1-vertex loop (full circle)
        let v_outer = topo.add_vertex(Point3::new(10.0, 0.0, 0.0));
        let he_outer = topo.add_half_edge(v_outer);
        let outer_loop = topo.add_loop(&[he_outer]);

        // Inner circle: radius 3, centered at origin, 8 vertices (a hole)
        let n = 8;
        let mut inner_he_ids = Vec::new();
        for i in 0..n {
            let theta = 2.0 * PI * (i as f64) / (n as f64);
            let v = topo.add_vertex(Point3::new(3.0 * theta.cos(), 3.0 * theta.sin(), 0.0));
            inner_he_ids.push(topo.add_half_edge(v));
        }
        // Link inner half-edges into a chain
        for i in 0..n {
            let next = (i + 1) % n;
            topo.half_edges[inner_he_ids[i]].next = Some(inner_he_ids[next]);
        }
        let inner_loop = topo.add_loop(&inner_he_ids);

        // Plane at z=0, normal +Z
        let plane = Plane::new(
            Point3::origin(),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        let surf_idx = geom.add_surface(Box::new(plane));

        let face_id = topo.add_face(outer_loop, surf_idx, Orientation::Forward);
        topo.faces[face_id].inner_loops.push(inner_loop);

        let shell = topo.add_shell(vec![face_id], ShellType::Outer);
        let solid_id = topo.add_solid(shell);

        let brep = BRepSolid {
            topology: topo,
            geometry: geom,
            solid_id,
        };

        let mesh = tessellate_brep(&brep, 32);
        assert!(
            mesh.num_triangles() > 0,
            "degenerate cap with inner loop must produce triangles, got 0"
        );
        // The annular region area = π(10² - 3²) ≈ 285.88
        let area = compute_mesh_surface_area(&mesh);
        let expected = PI * (100.0 - 9.0);
        assert!(
            (area - expected).abs() < expected * 0.1,
            "expected area ~{expected:.1}, got {area:.1}"
        );
    }

    #[test]
    fn test_triangulate_square_with_circular_hole() {
        // Test the triangulation of a square with a circular hole in the center
        // This is what happens when a cylinder cuts through a planar face
        use solidgrad_math::Point3;

        // Square: 10x10 in XY plane at Z=0 (CCW winding)
        let outer_2d: Vec<(f64, f64)> = vec![(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        let outer_3d: Vec<Point3> = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ];

        // Circular hole: radius 2, center at (5, 5), 8 segments
        // CW winding (opposite to outer) - this is how B-rep stores inner loops
        let n_seg = 8usize;
        let hole_2d: Vec<(f64, f64)> = (0..n_seg)
            .rev() // CW winding: reverse the order
            .map(|i| {
                let theta = 2.0 * std::f64::consts::PI * (i as f64) / (n_seg as f64);
                (5.0 + 2.0 * theta.cos(), 5.0 + 2.0 * theta.sin())
            })
            .collect();
        let hole_3d: Vec<Point3> = hole_2d
            .iter()
            .map(|&(x, y)| Point3::new(x, y, 0.0))
            .collect();

        let inner_2d = vec![hole_2d];
        let inner_3d = vec![hole_3d];

        let mesh =
            triangulate_polygon_with_holes(&outer_2d, &inner_2d, &outer_3d, &inner_3d, false, None);

        println!(
            "Square with hole: {} triangles, {} vertices",
            mesh.num_triangles(),
            mesh.num_vertices()
        );

        // Should have triangles
        assert!(mesh.num_triangles() > 0, "Should produce triangles");

        // Compute mesh area - should be square area minus circle area
        let area = compute_mesh_surface_area(&mesh);
        let expected_area = 100.0 - std::f64::consts::PI * 4.0; // 100 - 4π ≈ 87.4
        println!("Mesh area: {:.2}, expected: {:.2}", area, expected_area);

        // Allow some tolerance due to polygon approximation of circle
        assert!(
            (area - expected_area).abs() < 5.0,
            "Area should be ~{:.1}, got {:.1}",
            expected_area,
            area
        );
    }

    #[test]
    fn earcut_frame_triangles_share_winding_and_sum_to_region_area() {
        // A symmetric square frame (10x10 outer, 6x6 centered hole): the
        // review conjecture was that "hole triangles" cancel the outer
        // triangles' signed area. Earcut triangulates the FRAME REGION
        // only; every output triangle is wound the same way, so the signed
        // areas share one sign and sum to +/- the frame area (64), never 0.
        let outer_2d = vec![(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        let hole_2d = vec![(2.0, 2.0), (8.0, 2.0), (8.0, 8.0), (2.0, 8.0)];
        let outer_3d: Vec<Point3> = outer_2d
            .iter()
            .map(|&(x, y)| Point3::new(x, y, 0.0))
            .collect();
        let hole_3d: Vec<Point3> = hole_2d
            .iter()
            .map(|&(x, y)| Point3::new(x, y, 0.0))
            .collect();

        let mesh = earcut_polygon_with_holes(
            &outer_2d,
            std::slice::from_ref(&hole_2d),
            &outer_3d,
            &[hole_3d],
            false,
        )
        .expect("frame triangulates");
        assert!(!mesh.indices.is_empty());
        let mut total = 0.0_f64;
        let mut signs = std::collections::HashSet::new();
        for t in mesh.indices.chunks(3) {
            let v = |i: u32| {
                (
                    mesh.vertices[3 * i as usize] as f64,
                    mesh.vertices[3 * i as usize + 1] as f64,
                )
            };
            let (ax, ay) = v(t[0]);
            let (bx, by) = v(t[1]);
            let (cx, cy) = v(t[2]);
            let area2 = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
            if area2.abs() > 1e-12 {
                signs.insert(area2 > 0.0);
            }
            total += area2;
        }
        assert_eq!(
            signs.len(),
            1,
            "earcut output triangles must share one winding"
        );
        assert!(
            (total.abs() / 2.0 - 64.0).abs() < 1e-9,
            "signed areas sum to the frame area, got {}",
            total / 2.0
        );
    }

    #[test]
    fn feature_edges_of_unit_cube_are_the_twelve_edges() {
        // A cube has 12 sharp edges and no curvature: every extracted
        // segment must lie on one of them, and their total length must be
        // 12 (deduped), regardless of how the faces are triangulated or
        // whether seam vertices are duplicated.
        let mut mesh = TriangleMesh::new();
        // 8 corners, 12 triangles, welded indices.
        let corners: [[f32; 3]; 8] = [
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [1., 0., 1.],
            [1., 1., 1.],
            [0., 1., 1.],
        ];
        for c in corners {
            mesh.vertices.extend_from_slice(&c);
        }
        let quads: [[u32; 4]; 6] = [
            [0, 3, 2, 1], // bottom (z=0), outward -Z
            [4, 5, 6, 7], // top
            [0, 1, 5, 4], // front
            [2, 3, 7, 6], // back
            [1, 2, 6, 5], // right
            [3, 0, 4, 7], // left
        ];
        for q in quads {
            mesh.indices
                .extend_from_slice(&[q[0], q[1], q[2], q[0], q[2], q[3]]);
        }

        let segs = mesh.feature_edge_segments(25.0);
        let mut total = 0.0f64;
        for s in &segs {
            let d = [
                (s[3] - s[0]) as f64,
                (s[4] - s[1]) as f64,
                (s[5] - s[2]) as f64,
            ];
            let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            // Every feature segment of a cube is axis-aligned with unit
            // length (face diagonals are interior smooth edges).
            assert!(
                (len - 1.0).abs() < 1e-6,
                "unexpected feature segment of length {len}"
            );
            total += len;
        }
        assert_eq!(segs.len(), 12, "cube must yield exactly its 12 edges");
        assert!((total - 12.0).abs() < 1e-6);
    }

    /// Signed volume of a mesh via the divergence theorem. Local to these
    /// tests so the stitch's "no position moves" claim is checked against an
    /// independent computation rather than a kernel helper it shares code
    /// with.
    fn signed_volume(mesh: &TriangleMesh) -> f64 {
        let p = |i: u32| -> [f64; 3] {
            let k = i as usize * 3;
            [
                mesh.vertices[k] as f64,
                mesh.vertices[k + 1] as f64,
                mesh.vertices[k + 2] as f64,
            ]
        };
        let mut v = 0.0;
        for t in 0..mesh.indices.len() / 3 {
            let a = p(mesh.indices[t * 3]);
            let b = p(mesh.indices[t * 3 + 1]);
            let c = p(mesh.indices[t * 3 + 2]);
            v += (a[0] * (b[1] * c[2] - c[1] * b[2]) - b[0] * (a[1] * c[2] - c[1] * a[2])
                + c[0] * (a[1] * b[2] - b[1] * a[2]))
                / 6.0;
        }
        v
    }

    fn mesh_from(verts: &[[f32; 3]], tris: &[[u32; 3]]) -> TriangleMesh {
        let mut m = TriangleMesh::new();
        for v in verts {
            m.vertices.extend_from_slice(v);
        }
        for t in tris {
            m.indices.extend_from_slice(t);
        }
        m
    }

    fn max_edge_use(mesh: &TriangleMesh) -> u32 {
        mesh.edge_use_counts().values().copied().max().unwrap_or(0)
    }

    /// The thing the pass exists for: a vertex in the interior of a
    /// neighbour's edge gets inserted, and the edge it split stops being
    /// unpaired.
    #[test]
    fn heal_t_junctions_closes_a_t_vertex() {
        // Edge a-b is spanned by one triangle on the +y side and by two on
        // the -y side, which meet at d — the midpoint of a-b.
        let mut mesh = mesh_from(
            &[
                [0.0, 0.0, 0.0],  // a
                [2.0, 0.0, 0.0],  // b
                [1.0, 1.0, 0.0],  // c
                [1.0, 0.0, 0.0],  // d, interior to a-b
                [1.0, -1.0, 0.0], // e
            ],
            &[[0, 1, 2], [0, 4, 3], [3, 4, 1]],
        );
        let before = defective_edge_count(&mesh);
        let vol_before = signed_volume(&mesh);

        heal_t_junctions(&mut mesh);

        let counts = mesh.edge_use_counts();
        assert!(
            !counts.contains_key(&(0, 1)),
            "the T-junction edge a-b must no longer exist unsplit"
        );
        assert_eq!(counts.get(&(0, 3)).copied(), Some(2), "a-d must be paired");
        assert_eq!(counts.get(&(1, 3)).copied(), Some(2), "d-b must be paired");
        assert!(defective_edge_count(&mesh) < before);
        assert!(
            (signed_volume(&mesh) - vol_before).abs() < 1e-9,
            "stitching inserts points that already lie on their edge, so no \
             volume may move"
        );
    }

    /// Regression for the defect that made the first version of this pass
    /// *raise* the number it was meant to lower.
    ///
    /// Edge a-b here is already correctly paired, and a stray vertex from an
    /// unrelated patch sits on it. Splitting a-b in one of the two triangles
    /// and not the other leaves the other holding the unsplit edge — one good
    /// edge becomes three bad ones, and the mesh grows non-manifold edges it
    /// did not start with. The split must be decided per undirected edge and
    /// applied to every triangle that uses it.
    #[test]
    fn heal_t_junctions_never_unpairs_a_shared_edge() {
        let mut mesh = mesh_from(
            &[
                [0.0, 0.0, 0.0],  // a
                [2.0, 0.0, 0.0],  // b
                [1.0, 1.0, 0.0],  // c
                [1.0, -1.0, 0.0], // d
                [1.0, 0.0, 0.0],  // stray, exactly on a-b
                [1.0, 0.0, 3.0],  // detached patch, well away from the quad
                [2.0, 0.0, 3.0],
            ],
            &[[0, 1, 2], [1, 0, 3], [4, 5, 6]],
        );
        let before = defective_edge_count(&mesh);
        assert_eq!(max_edge_use(&mesh), 2, "no edge is over-used to begin with");

        heal_t_junctions(&mut mesh);

        assert!(
            max_edge_use(&mesh) <= 2,
            "stitching must never create a non-manifold edge"
        );
        assert!(
            defective_edge_count(&mesh) <= before,
            "stitching must never raise the defect count"
        );
    }

    /// A closed mesh is left exactly as it was — the fast path, and the
    /// guarantee that the pass cannot disturb geometry that is already fine.
    #[test]
    fn heal_t_junctions_leaves_a_closed_mesh_alone() {
        let mut mesh = tessellate_brep(&make_cube(4.0, 5.0, 6.0), 16);
        assert_eq!(defective_edge_count(&mesh), 0);
        let before = mesh.clone();
        heal_t_junctions(&mut mesh);
        assert_eq!(mesh.indices, before.indices);
        assert_eq!(mesh.vertices, before.vertices);
    }
    /// A torus must actually mesh, and to the right size.
    ///
    /// `tessellate_brep` used to have no `Torus` arm, so torus faces fell
    /// through to the *planar* tessellator. A whole donut (four boundary
    /// half-edges meeting at one seam vertex) then produced zero triangles:
    /// `Solid::torus(..)` had volume 0, and every boolean against a torus
    /// silently returned the other operand while still reporting an
    /// analytic B-rep. Pin the closed form so that can't recur.
    #[test]
    fn torus_tessellates_to_its_closed_form_volume() {
        for (major, minor) in [(10.0_f64, 2.5_f64), (10.0, 3.0), (5.0, 1.0)] {
            let brep = solidgrad_primitives::make_torus(major, minor, 32);
            let mesh = tessellate_brep(&brep, 32);
            assert!(
                !mesh.indices.is_empty(),
                "torus(R={major}, r={minor}) produced no triangles"
            );

            // Signed volume of the closed mesh via the divergence theorem.
            let mut vol = 0.0_f64;
            for tri in mesh.indices.chunks(3) {
                let p = |k: u32| {
                    let k = 3 * k as usize;
                    [
                        mesh.vertices[k] as f64,
                        mesh.vertices[k + 1] as f64,
                        mesh.vertices[k + 2] as f64,
                    ]
                };
                let (a, b, c) = (p(tri[0]), p(tri[1]), p(tri[2]));
                vol += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                    + a[2] * (b[0] * c[1] - b[1] * c[0]))
                    / 6.0;
            }

            let exact = 2.0 * PI * PI * major * minor * minor;
            // A 32-segment inscribed torus under-reports by ~1.3%; anything
            // outside 5% means the surface is not being meshed as a torus.
            let err = (vol - exact).abs() / exact;
            assert!(
                err < 0.05,
                "torus(R={major}, r={minor}): meshed volume {vol:.3} vs exact {exact:.3} ({:.2}% off)",
                err * 100.0
            );
            assert!(vol > 0.0, "torus volume must be positive, got {vol:.3}");
        }
    }
}

#[cfg(test)]
mod face_id_tests {
    use super::*;
    use solidgrad_primitives::{make_cube, make_cylinder};

    /// Every triangle knows which face made it, and a cube's six planes are
    /// six distinct ids covering every triangle.
    #[test]
    fn cube_triangles_carry_six_face_ids() {
        let mesh = tessellate_brep(&make_cube(10.0, 10.0, 10.0), 16);
        let tris = mesh.indices.len() / 3;
        assert_eq!(mesh.face_ids.len(), tris, "one id per triangle");
        assert!(
            !mesh.face_ids.contains(&FACE_ID_UNKNOWN),
            "a cube has no bridging fill, so nothing should be untagged"
        );
        let unique: std::collections::HashSet<u32> = mesh.face_ids.iter().copied().collect();
        assert_eq!(unique.len(), 6, "six planes, got {unique:?}");
    }

    /// The ids survive the weld/heal passes that rewrite the triangle list,
    /// and stay in lockstep with `face_kinds` — the failure mode this guards
    /// is an id array that silently drifts one triangle out of step and points
    /// hover at the neighbouring face.
    #[test]
    fn cylinder_face_ids_stay_in_lockstep() {
        let mesh = tessellate_brep(&make_cylinder(5.0, 20.0, 32), 32);
        let tris = mesh.indices.len() / 3;
        assert_eq!(mesh.face_ids.len(), tris);
        assert_eq!(mesh.face_kinds.len(), tris);
        // Cylinder: two planar caps + one lateral surface.
        let unique: std::collections::HashSet<u32> = mesh
            .face_ids
            .iter()
            .copied()
            .filter(|&f| f != FACE_ID_UNKNOWN)
            .collect();
        assert_eq!(unique.len(), 3, "two caps + side, got {unique:?}");
        // Every triangle of a given id shares one surface kind: an id that
        // spans two kinds means the ordinals slipped against the tags.
        for id in unique {
            let kinds: std::collections::HashSet<u8> = (0..tris)
                .filter(|&t| mesh.face_ids[t] == id)
                .map(|t| mesh.face_kinds[t])
                .collect();
            assert_eq!(kinds.len(), 1, "face {id} spans kinds {kinds:?}");
        }
    }
}

#[cfg(test)]
mod delaunay_flip_tests {
    use super::*;

    #[test]
    fn annulus_keeps_winding_when_the_bore_grows() {
        // Unequal sample counts give earcut a long diagonal nearly
        // tangent to the bore. Reuse connectivity after a radius edit.
        let ring = |n: usize, radius: f64| {
            (0..n)
                .map(|i| {
                    let t = std::f64::consts::TAU * i as f64 / n as f64;
                    (radius * t.cos(), radius * t.sin())
                })
                .collect::<Vec<_>>()
        };
        let mut outer = ring(408, 3.735563801520777);
        let mut bore = ring(460, 2.6682598582291264);
        let lift = |p: &(f64, f64)| Point3::new(p.0, p.1, 0.0);
        bore.reverse();
        outer.rotate_left(52);
        let mesh = earcut_polygon_with_holes(
            &outer,
            std::slice::from_ref(&bore),
            &outer.iter().map(lift).collect::<Vec<_>>(),
            &[bore.iter().map(lift).collect()],
            false,
        )
        .unwrap();
        assert_eq!(mesh.indices.len(), 3 * (outer.len() + bore.len()));
        for step in [0., 0.0009] {
            let mut uv = outer.clone();
            let s = 1.0 + step / 2.6682598582291264;
            uv.extend(bore.iter().map(|p| (s * p.0, s * p.1)));
            for t in mesh.indices.chunks_exact(3) {
                let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
                let det = (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0);
                assert!(det > 0., "step {step} on {t:?} gave {det}");
            }
        }
    }

    #[test]
    fn exposed_bridge_follows_a_collinear_chain_in_either_direction() {
        for scale in [1e-3, 1., 1e3] {
            let uv = [(0., 0.), (scale, 0.), (2. * scale, 0.), (3. * scale, 0.), (0., scale)];
            let mut tris = vec![[0, 3, 4]];
            conform_planar_bridges(&mut tris, &uv, &[5]);
            assert_eq!(tris, [[0, 1, 4], [1, 2, 4], [2, 3, 4]]);
            let mut reverse = vec![[3, 0, 4]];
            conform_planar_bridges(&mut reverse, &uv, &[5]);
            assert_eq!(reverse, [[3, 2, 4], [2, 1, 4], [1, 0, 4]]);
        }
    }

    #[test]
    fn exposed_bridge_cannot_cut_across_a_notch() {
        let uv = [(0., 0.), (1., 0.), (2., 0.001), (3., 0.), (0., 1.)];
        let mut tris = vec![[0, 3, 4]];
        conform_planar_bridges(&mut tris, &uv, &[5]);
        assert_eq!(tris, [[0, 3, 4]]);
    }

    #[test]
    fn planar_bridge_chain_preserves_the_four_ring_stations() {
        let uv = [(0., 0.), (1., 0.), (2., 0.), (3., 0.), (0., -1.)];
        let mut tris = [[3, 2, 1], [3, 1, 0], [4, 3, 0]];
        repair_flat_bridges(&mut tris, &uv);
        let mut edges = std::collections::BTreeSet::new();
        for tri in tris {
            let [a, b, c] = tri.map(|i| uv[i as usize]);
            assert_eq!((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0), 1.0);
            for i in 0..3 {
                let (u, v) = (tri[i], tri[(i + 1) % 3]);
                if !edges.remove(&(v, u)) {
                    assert!(edges.insert((u, v)));
                }
            }
        }
        assert_eq!(
            edges,
            [(3, 2), (2, 1), (1, 0), (0, 4), (4, 3)]
                .into_iter()
                .collect()
        );
    }

    /// A regular grid split all one way is a field of co-circular quads.
    /// The flip tolerance used to depend on the current diagonal, so every
    /// quad flipped back and forth until the sweep cap — the bulk of a
    /// minute-long tessellation of a FreeCAD part. Now the triangulation is
    /// left as is (both diagonals are equally Delaunay) and stays valid.
    #[test]
    fn cocircular_grid_settles_without_flipping_back_and_forth() {
        let n = 60u32;
        let mut uv = Vec::new();
        for j in 0..=n {
            for i in 0..=n {
                uv.push((i as f64, j as f64));
            }
        }
        let at = |i: u32, j: u32| j * (n + 1) + i;
        let mut tris = Vec::new();
        for j in 0..n {
            for i in 0..n {
                tris.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
                tris.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
            }
        }
        let before = tris.clone();
        let t = std::time::Instant::now();
        delaunay_flip(&mut tris, &uv, &std::collections::HashSet::new());
        assert!(t.elapsed().as_secs_f64() < 2.0, "{:?}", t.elapsed());
        assert_eq!(tris, before, "co-circular quads must not flip");
    }

    /// A skinny fan from one corner is far from Delaunay; flipping must fix
    /// it and keep every triangle counter-clockwise.
    #[test]
    fn fan_is_flipped_toward_delaunay() {
        let n = 40usize;
        let mut uv = vec![(0.0, 0.0)];
        for i in 0..=n {
            let a = std::f64::consts::FRAC_PI_2 * i as f64 / n as f64;
            uv.push((a.cos() * 10.0, a.sin() * 10.0));
        }
        uv.push((3.0, 3.0));
        let c = (uv.len() - 1) as u32;
        // Triangulate (origin, arc..., interior point) crudely: fan around c.
        let mut tris = Vec::new();
        tris.push([0, 1, c]);
        for i in 1..=n as u32 {
            tris.push([i, i + 1, c]);
        }
        tris.push([n as u32 + 1, 0, c]);
        delaunay_flip(&mut tris, &uv, &std::collections::HashSet::new());
        for t in &tris {
            let (a, b, cc) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
            let o = (b.0 - a.0) * (cc.1 - a.1) - (b.1 - a.1) * (cc.0 - a.0);
            assert!(o > 0.0, "inverted {t:?}");
        }
    }

    /// Fuzz finding F11 (docs/qa/fuzz-2026-11-12.md): a boundary loop through
    /// a NaN vertex left the min-area DP's `pick` at `usize::MAX`, and the
    /// hole filler indexed with it — a panic out of an ordinary rotate.
    #[test]
    fn hole_fill_skips_loops_with_non_finite_vertices() {
        let mut m = TriangleMesh {
            vertices: vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, f32::NAN, 1.0, 0.0],
            indices: vec![0, 1, 2],
            normals: vec![0.0; 9],
            face_kinds: Vec::new(),
            face_ids: Vec::new(),
        };
        fill_closed_boundary_loops(&mut m, 256, None, false);
        assert_eq!(m.indices, vec![0, 1, 2]);
    }
}
