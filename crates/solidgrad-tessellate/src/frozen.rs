//! Frozen tessellation for the differentiable seam.
//!
//! A derivative dx/dθ of tessellated node positions with respect to a CAD
//! parameter is only meaningful if the mesh connectivity **and** the sample
//! pattern are byte-identical at θ and θ ± h, with identical vertex ordering,
//! so that node `i` corresponds to node `i` across evaluations. The stock
//! tessellator cannot guarantee this: its discrete choices (fan-center
//! selection, radius-dependent segment counts, full-vs-partial cylinder
//! detection) are functions of θ and may flip under perturbation, permuting
//! vertices and reseeding samples.
//!
//! This module splits tessellation into two phases:
//!
//! 1. **Capture** ([`capture_plan`]): run the stock tessellator once at the
//!    base parameter value and record a [`FrozenPlan`] — for every mesh node
//!    a [`NodeRecipe`] saying *how* to recompute its position from a B-rep
//!    (read a topology vertex, or evaluate a face's surface at a frozen
//!    `(u, v)`), plus the frozen triangle connectivity and a
//!    [`TopologySignature`] of the B-rep the plan was captured from.
//! 2. **Evaluate** ([`evaluate_plan`]): given a *rebuilt* B-rep (same model,
//!    perturbed parameter), first assert the topology signature is unchanged
//!    — a changed signature means the perturbation crossed a topology change
//!    (a subgradient) and node correspondence is meaningless, so this is a
//!    hard error, never a silent wrong answer — then re-emit node positions
//!    under the frozen recipes in `f64` (the stock `TriangleMesh` is `f32`,
//!    which is far too coarse for a central-difference oracle at `h ≈ 1e-6`).
//!
//! Node recipes reference topology entities by *canonical traversal index*
//! (position in a deterministic walk of shells → faces → loops → vertices),
//! not by slotmap key, so correspondence survives rebuilding the model from
//! scratch as long as the construction code takes the same branches.

mod bore_seam;
mod drill_rows;

use std::collections::HashMap;

use solidgrad_geom::{
    ConeSurface, CylinderSurface, Plane, SphereSurface, Surface, SurfaceKind, TorusSurface,
};
use solidgrad_math::{Point2, Point3, Vec2, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{FaceId, Orientation, VertexId};

use crate::TessellationParams;

/// Absolute tolerance (mm) for matching a tessellated `f32` vertex back to a
/// topology vertex during capture. Matches the stock weld quantum: tight
/// enough to only capture true coincidences, loose enough to absorb `f32`
/// rounding of the stock tessellator's output.
const VERTEX_MATCH_TOL: f64 = 1e-3;

/// Quantization step (mm) for deduplicating coincident nodes across faces
/// during capture (same value the stock `weld_coincident_vertices` uses).
const DEDUP_QUANTUM: f64 = 1e-3;

/// Tolerance (mm) for geometric correspondence when a plan is evaluated
/// against a rebuilt B-rep: an entity must lie within this distance of the
/// node's capture-time position. Far above the O(h · velocity) motion of a
/// derivative step, far below feature separation.
const MATCH_TOL: f64 = 1e-3;

/// Cheap structural fingerprint of a B-rep's combinatorics.
///
/// Two B-reps with equal signatures have the same entity counts and the
/// same *multiset* of per-face descriptors (surface kind, orientation, loop
/// lengths). The hash is deliberately order-invariant: the boolean pipeline
/// is internally order-nondeterministic (hash-map iteration decides e.g.
/// which cap face is sewn first), so an isomorphic rebuild may enumerate
/// faces in a different order — that is not a topology change. Entity
/// *correspondence* across rebuilds is recovered geometrically by
/// [`evaluate_plan`], not from traversal order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TopologySignature {
    /// Number of vertices.
    pub vertices: usize,
    /// Number of edges.
    pub edges: usize,
    /// Number of faces (across all shells of the solid).
    pub faces: usize,
    /// Number of loops.
    pub loops: usize,
    /// Order-invariant FNV-1a hash over the sorted multiset of per-face
    /// descriptors (surface kind, orientation, outer/inner loop lengths).
    pub connectivity_hash: u64,
}

/// Canonical traversal of a B-rep solid: faces in shell order (outer shell
/// first, then void shells), vertices in first-visit order along that walk.
///
/// This is the index space [`NodeRecipe`] uses to survive rebuilds.
#[derive(Debug, Clone)]
pub struct CanonicalIndex {
    /// Faces in traversal order.
    pub faces: Vec<FaceId>,
    /// Vertices in first-visit order.
    pub vertices: Vec<VertexId>,
    vertex_index: HashMap<VertexId, u32>,
}

impl CanonicalIndex {
    /// Canonical index of a topology vertex, if visited by the walk.
    pub fn vertex_position(&self, v: VertexId) -> Option<u32> {
        self.vertex_index.get(&v).copied()
    }
}

/// A point on the axis near the trimmed wall of an intact revolution.
/// The first meridian lies along ref_dir. Only the scalar radius uses the
/// distant apex, so its absolute error is attenuated by the taper.
pub fn local_cone_center(
    topo: &solidgrad_topo::Topology,
    id: FaceId,
    cone: &ConeSurface,
) -> Option<Point3> {
    let vertex = if topo.material_rims {
        topo.half_edges[topo.loops[topo.faces[id].outer_loop].half_edge].origin
    } else {
        let rails = topo.partial_turn.as_ref()?.strips.get(&id)?;
        *rails[0].first()?
    };
    let seam = topo.vertices[vertex].point;
    let radius = (seam - cone.apex).dot(cone.axis.as_ref()) * cone.half_angle.tan();
    let center = seam - *cone.ref_dir.as_ref() * radius;
    // A transformed or foreign support may choose a different angular zero.
    let scale = (seam - cone.apex).norm().max(1.0);
    (cone.radial_at(&center).norm() <= 64.0 * f64::EPSILON * scale).then_some(center)
}

/// Evaluate a complete circular trim in its moving material frame. Keep
/// the general two-surface solve for oblique cuts and non-material walls.
fn material_cone_rim(
    brep: &BRepSolid,
    a: FaceId,
    b: FaceId,
    ua: f64,
    ub: f64,
) -> Option<Point3> {
    let t = &brep.topology;
    if !t.material_rims {
        return None;
    }
    let surface = |id| brep.geometry.surfaces[t.faces[id].surface_index].as_any();
    let (wall, cap, u) = if surface(a).is::<ConeSurface>() {
        (a, b, ua)
    } else {
        (b, a, ub)
    };
    let cone = surface(wall).downcast_ref::<ConeSurface>()?;
    let plane = surface(cap).downcast_ref::<Plane>()?;
    let axis = *cone.axis.as_ref();
    let n = *plane.normal_dir.as_ref();
    if axis.cross(n).norm() > 64.0 * f64::EPSILON {
        return None;
    }
    let origin = local_cone_center(t, wall, cone)?;
    let center = origin + axis * ((plane.origin - origin).dot(n) / axis.dot(n));
    let radius = (center - cone.apex).dot(axis) * cone.half_angle.tan();
    if radius <= 1e-12 {
        return None;
    }
    let (sin, cos) = u.sin_cos();
    Some(center + (*cone.ref_dir.as_ref() * cos + cone.y_dir() * sin) * radius)
}

/// The circular walls of an intact revolution share an angular rate.
/// Read the first wall's material seam independently of the support's
/// parameterization. A pointed cone starts at its off-axis end.
/// Returns the wall index, axis and unit tangent at the seam.
pub fn capped_meridian(b: &BRepSolid) -> Option<(usize, Vec3, Vec3)> {
    let t = &b.topology;
    if !t.material_rims {
        return None;
    }
    t.faces.values().find_map(|f| {
        let surface = b.geometry.surfaces[f.surface_index].as_ref();
        let (origin, axis) = face_frame(surface).axis_line()?;
        let he = &t.half_edges[t.loops[f.outer_loop].half_edge];
        let tangent = axis.cross(t.vertices[he.origin].point - origin);
        (tangent.norm() > 1e-12).then(|| (f.surface_index, axis, tangent.normalize()))
    })
}

/// Motion of the periodic seams on capped stock or a cone with openings.
/// The outer seam follows the transverse station planes. A concentric
/// cavity on the same stock retains its own material meridian.
pub fn opening_meridian(b: &BRepSolid, wall: usize) -> Option<(usize, Vec3)> {
    let t = &b.topology;
    if let Some(chain) = t.drilled_chain {
        // A quarter arc keeps its angular station relative to the
        // preceding wall, including rotations about the corner axis.
        let k = (1..8).step_by(2).find(|&k| chain.sides[k] == wall || chain.base + k == wall)?;
        let side = chain.sides[k - 1];
        let plane = b.geometry.surfaces[side].as_any().downcast_ref::<Plane>()?;
        return Some((side, *plane.normal_dir.as_ref()));
    }
    if t.trim_stations.is_empty() {
        let (_, _, tangent) = capped_meridian(b)?;
        face_frame(b.geometry.surfaces[wall].as_ref()).axis_line()?;
        return Some((wall, tangent));
    }
    let c = b.geometry.surfaces[wall].as_any().downcast_ref::<ConeSurface>()?;
    let face = t.faces.values().find(|f| f.surface_index == wall)?;
    let seam = t.loop_vertices(face.outer_loop);
    let &[a, b0, d, e] = seam.as_slice() else { return None };
    if a != b0 || d != e || a == d {
        return None;
    }
    let axis = *c.axis.as_ref();
    let across = axis.cross(t.vertices[a].point - c.apex).normalize();
    let Some(&hole) = face.inner_loops.first() else {
        if face.orientation == solidgrad_topo::Orientation::Reversed
            && t.faces.values().any(|f| f.inner_loops.len() >= 2
                && b.geometry.surfaces[f.surface_index].as_any().is::<ConeSurface>())
        {
            return Some((wall, across));
        }
        return None;
    };
    for he in t.loop_half_edges(hole) {
        let id = t.half_edges[he].origin;
        let Some(([_, plane], _)) = t.trim_stations.get(&id) else { continue };
        let index = t.faces.get(*plane)?.surface_index;
        let p = b.geometry.surfaces[index].as_any().downcast_ref::<solidgrad_geom::Plane>()?;
        let normal = *p.normal_dir.as_ref();
        if axis.dot(normal).abs() < 1e-10 && normal.cross(across).norm() < 1e-10 {
            return Some((index, across));
        }
    }
    None
}

/// A pair of half-turn torus patches on a circular fillet has an
/// observable seam direction. A generic torus does not. Require both
/// opposite meridians, the same underlying torus, opposite reference
/// rays, and alignment of the seam endpoints with those rays.
pub fn split_torus_frames(b: &BRepSolid) -> HashMap<usize, Vec3> {
    let t = &b.topology;
    let mut frames = HashMap::new();
    if let Some((chart, wall, _)) = solidgrad_primitives::TorusBand::from_solid(t, &b.geometry) {
        frames.insert(t.faces[wall].surface_index, *chart.wall.ref_dir.as_ref());
        return frames;
    }
    for (id, face) in &t.faces {
        let surface = |f: FaceId| b.geometry.surfaces[t.faces[f].surface_index]
            .as_any().downcast_ref::<TorusSurface>();
        let Some(a) = surface(id) else { continue };
        if !face.inner_loops.is_empty() || a.major_radius <= 1e-8 {
            continue;
        }
        let axis = *a.axis.as_ref();
        let world = a.center.coords().norm();
        let tol = (16.0 * f64::EPSILON * world)
            .min(1e-5 * a.minor_radius.max(1e-6))
            .max(1e-8);
        // A concave pocket floor uses only the outer quarter of the
        // generating circle. Its seam stays regular even when the
        // untrimmed torus becomes a horn or spindle. Keep the frame
        // continuous across equal radii only on that outer patch.
        if a.major_radius <= a.minor_radius
            && (face.orientation != Orientation::Reversed
                || !t.loop_half_edges(face.outer_loop).all(|he| {
                    let p = t.vertices[t.half_edges[he].origin].point - a.center;
                    p.cross(axis).norm() >= a.major_radius - tol
                }))
        {
            continue;
        }
        let x = *a.ref_dir.as_ref();
        let mut ends = [0usize; 2];
        let mut peer = None;
        for he in t.loop_half_edges(face.outer_loop) {
            let Some(other) = t.half_edges[he].twin
                .and_then(|e| t.half_edges[e].loop_id)
                .and_then(|l| t.loops[l].face) else { continue };
            let Some(c) = surface(other) else { continue };
            if (a.center - c.center).norm() > tol
                || (a.major_radius - c.major_radius).abs() > 1e-8
                || (a.minor_radius - c.minor_radius).abs() > 1e-8
                || (axis - *c.axis.as_ref()).norm() > 1e-9
                || (x + *c.ref_dir.as_ref()).norm() > 1e-9
                || *peer.get_or_insert(other) != other
            {
                continue;
            }
            let p = t.vertices[t.half_edges[he].origin].point - a.center;
            let q = t.vertices[t.half_edge_dest(he)].point - a.center;
            let sign = p.dot(x).signum();
            let center = x * (sign * a.major_radius);
            let (u, v) = (p-center, q-center);
            if p.dot(axis.cross(x)).abs() <= tol && q.dot(axis.cross(x)).abs() <= tol
                && (u.norm() - a.minor_radius).abs() <= tol
                && (v.norm() - a.minor_radius).abs() <= tol
                && u.dot(v).abs() <= tol * a.minor_radius
            {
                ends[usize::from(sign > 0.)] += 1;
            }
        }
        if ends == [1, 1] {
            frames.insert(face.surface_index, x);
        }
    }
    frames
}

/// A rolling sector whose ends follow the neighboring contact circles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TangentBand {
    /// Canonical face indices for this patch and its two neighbors.
    pub faces: [u32; 3],
    /// Signed circle-intersection branches. Both entries are zero for
    /// tangent contacts with fixed meridians.
    pub branches: [i8; 2],
    /// Fraction of the signed sweep between the tangent meridians.
    pub fraction: f64,
    /// Signed angle at capture, including the branch for a major arc.
    pub sweep: f64,
    /// Captured coordinates used for matching surfaces.
    pub uv: Point2,
}

/// Reference frame for a rolling rim. A sphere is the zero-major-radius case.
struct BandFrame {
    center: Point3,
    axis: Vec3,
    reference: Vec3,
    major: f64,
    minor: f64,
}

impl BandFrame {
    fn from_surface(s: &dyn Surface) -> Option<Self> {
        if let Some(a) = s.as_any().downcast_ref::<TorusSurface>() {
            return Some(Self {
                center: a.center,
                axis: *a.axis.as_ref(),
                reference: *a.ref_dir.as_ref(),
                major: a.major_radius,
                minor: a.minor_radius,
            });
        }
        let a = s.as_any().downcast_ref::<SphereSurface>()?;
        Some(Self {
            center: a.center,
            axis: *a.axis.as_ref(),
            reference: *a.ref_dir.as_ref(),
            major: 0.,
            minor: a.radius,
        })
    }

    fn ray(&self, s: &dyn Surface) -> Option<Vec3> {
        if let Some(c) = s.as_any().downcast_ref::<CylinderSurface>() {
            if (self.minor - c.radius).abs() > 1e-8 || self.axis.dot(*c.axis.as_ref()).abs() > 1e-9
            {
                return None;
            }
            let x = *c.ref_dir.as_ref();
            if x.dot(self.axis).abs() >= 1e-9 {
                return None;
            }
            // A straight rim on a polygonal opening points into the
            // void. Its cylinder reference is opposite the radial ray
            // of the adjacent torus. Project the center separation onto
            // that reference so the cylinder's axial origin is immaterial.
            let offset = (c.center - self.center).dot(x);
            return Some(if self.major > 0. && offset < 0. { -x } else { x });
        }
        let b = Self::from_surface(s)?;
        let delta = b.center - self.center;
        let world = self.center.coords().norm().max(b.center.coords().norm());
        let tol = (16.0 * f64::EPSILON * world)
            .min(1e-5 * self.minor.max(1e-6))
            .max(1e-8);
        if delta.norm() < 1e-8
            || (self.minor - b.minor).abs() > 1e-8
            || self.axis.cross(b.axis).norm() > 1e-9
            || delta.dot(self.axis).abs() > tol
            || (delta.norm() - self.major - b.major).abs() > tol
        {
            return None;
        }
        Some(if self.major == 0. {
            -delta.normalize()
        } else {
            delta.normalize()
        })
    }
}

fn band_limits(brep: &BRepSolid, ci: &CanonicalIndex, face: usize) -> Option<([u32; 3], f64, f64)> {
    let topo = &brep.topology;
    let support = |id: FaceId| brep.geometry.surfaces[topo.faces[id].surface_index].as_ref();
    let id = ci.faces[face];
    let a = BandFrame::from_surface(support(id))?;
    let world = a.center.coords().norm();
    let tol = (16.0 * f64::EPSILON * world)
        .min(1e-5 * a.minor.max(1e-6))
        .max(1e-8);
    let dot_tol = 1e-8_f64.max(tol * a.minor);
    let mut limits = Vec::new();
    let mut curved = false;
    for he in topo.loop_half_edges(topo.faces[id].outer_loop) {
        let twin = topo.half_edges[he].twin?;
        let other = topo.loops[topo.half_edges[twin].loop_id?].face?;
        let b = support(other);
        let Some(d) = a.ray(b) else {
            continue;
        };
        let center = a.center + d * a.major;
        let p = topo.vertices[topo.half_edges[he].origin].point - center;
        let q = topo.vertices[topo.half_edge_dest(he)].point - center;
        if (p.norm() - a.minor).abs() > tol
            || (q.norm() - a.minor).abs() > tol
            || p.dot(q).abs() > dot_tol
            || p.dot(a.axis.cross(d)).abs() > tol
            || q.dot(a.axis.cross(d)).abs() > tol
        {
            continue;
        }
        if a.major == 0. && p.dot(d).max(q.dot(d)) < a.minor - tol {
            return None;
        }
        if b.surface_type() != SurfaceKind::Cylinder {
            curved = true;
        }
        let slot = ci.faces.iter().position(|&f| f == other)? as u32;
        let u = d.dot(a.axis.cross(a.reference)).atan2(d.dot(a.reference));
        limits.push((slot, u));
    }
    // A torus sector between two straight sides still follows both
    // contact directions when the part rotates or the corner changes.
    // Keep the existing frame for spheres bounded only by cylinders.
    if !curved && a.major == 0. {
        return None;
    }
    let &[(start, u), (end, w)] = limits.as_slice() else {
        return None;
    };
    let mut sweep = (w - u).sin().atan2((w - u).cos());
    if a.major > 0. {
        // End rays alone cannot distinguish a major arc from its shortcut.
        // An interior rim vertex identifies which interval the trim covers.
        let tau = std::f64::consts::TAU;
        let positive = (w - u).rem_euclid(tau);
        if positive.min(tau - positive) <= 1e-8 {
            return None;
        }
        for he in topo.loop_half_edges(topo.faces[id].outer_loop) {
            let v = topo.vertices[topo.half_edges[he].origin].point - a.center;
            let angle = v.dot(a.axis.cross(a.reference)).atan2(v.dot(a.reference));
            let du = (angle - u).rem_euclid(tau);
            if du.min(tau - du) > 1e-8 && (du - positive).abs() > 1e-8 {
                sweep = if du < positive { positive } else { positive - tau };
                break;
            }
        }
    }
    (sweep.abs() > 1e-8).then_some((
        [face as u32, start, end],
        u,
        sweep,
    ))
}

impl TangentBand {
    fn angle(&self, principal: f64) -> f64 {
        let tau = std::f64::consts::TAU;
        self.fraction * (principal + tau * ((self.sweep - principal) / tau).round())
    }

    /// Evaluate at the same fraction of a moved sector of three tori.
    pub fn evaluate(&self, surfaces: [&TorusSurface; 3]) -> Point3 {
        self.try_evaluate(surfaces).expect("band needs intersecting supports")
    }

    fn try_evaluate(&self, [a, b, c]: [&TorusSurface; 3]) -> Option<Point3> {
        let direction = |other: &TorusSurface, branch| {
            if branch == 0 {
                Some((other.center - a.center).normalize())
            } else {
                crate::rim::ray(a, other, self.uv.y, branch)
            }
        };
        let x = direction(b, self.branches[0])?;
        let y = a.axis.as_ref().cross(x);
        let end = direction(c, self.branches[1])?;
        let phi = self.angle(end.dot(y).atan2(end.dot(x)));
        let dir = x * phi.cos() + y * phi.sin();
        Some(a.center
            + dir * (a.major_radius + a.minor_radius * self.uv.y.cos())
            + *a.axis.as_ref() * (a.minor_radius * self.uv.y.sin()))
    }

    fn moved(&self, [a, b, c]: [&dyn Surface; 3]) -> Option<Point3> {
        if self.branches != [0, 0] {
            return self.try_evaluate([
                a.as_any().downcast_ref()?,
                b.as_any().downcast_ref()?,
                c.as_any().downcast_ref()?,
            ]);
        }
        let frame = BandFrame::from_surface(a)?;
        let x = frame.ray(b)?;
        let y = frame.axis.cross(x);
        let end = frame.ray(c)?;
        let phi = self.angle(end.dot(y).atan2(end.dot(x)));
        let dir = x * phi.cos() + y * phi.sin();
        Some(
            frame.center
                + dir * (frame.major + frame.minor * self.uv.y.cos())
                + frame.axis * (frame.minor * self.uv.y.sin()),
        )
    }
}

/// How to recompute one mesh node's position from a (rebuilt) B-rep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NodeRecipe {
    /// A torus clipped by a perpendicular plane or a coaxial cylinder. Follow the retained
    /// meridian fraction, including the two shared rim rows.
    AxialTorus {
        /// Canonical slot of the wall.
        face: u32,
        /// Support coordinates at capture.
        uv: Point2,
        /// Signed fraction of the retained half angle in [-1, 1].
        fraction: f64,
    },
    /// A material station between the two cuts of a partial revolution.
    PartialRim {
        /// Canonical interior vertex supplying incidence and signed sweep.
        vertex: u32,
        /// First vertex on this rail.
        start: u32,
        /// Angular fraction from the first to the second cut.
        fraction: f64,
    },
    /// Sample of a moving sector bounded by two tangent meridians.
    TangentBand(TangentBand),
    /// Center of a narrow cylindrical fan. Project the welded rim
    /// mean onto the current wall. UV is only used for face matching.
    CylinderFan {
        /// Canonical slot of the cylindrical wall.
        face: u32,
        /// Capture-time coordinates of the projected mean.
        uv: Point2,
        /// Index of the fan's ordered rim.
        ring: u32,
    },
    /// Fan center on a complete circular cap. The mean of its welded
    /// rim samples follows the axis even under in-plane translation.
    DiskCenter {
        /// Index into the plan's list of circular rims.
        ring: u32,
    },
    /// An interior grid sample on a straight ruling between two moving rims.
    Ruling {
        /// First welded endpoint.
        start: u32,
        /// Last welded endpoint.
        end: u32,
        /// Fraction of the distance from start to end.
        t: f64,
    },
    /// The node coincides with a topology vertex; read its position.
    /// `vertex` is a canonical first-visit index into [`CanonicalIndex`].
    TopoVertex {
        /// Canonical vertex index.
        vertex: u32,
    },
    /// The node is a surface sample at frozen parameters: evaluate the
    /// surface of the face at canonical traversal index `face` at `(u, v)`.
    SurfaceUv {
        /// Canonical face traversal index.
        face: u32,
        /// Frozen u parameter.
        u: f64,
        /// Frozen v parameter.
        v: f64,
    },
    /// The node lies on the intersection of two faces' surfaces (a trim
    /// boundary that is not carried by a topology vertex, e.g. a cap-rim
    /// ring). Its position is the Newton solution of
    /// `{g_a(x) = 0, g_b(x) = 0, t·(x − anchor) = 0}` where `t` is the
    /// intersection tangent. Circular cap rims transport the anchor with
    /// the wall's axis line; other boundaries use the world anchor. The
    /// node tracks the moving trim no matter *which* of the two surfaces θ
    /// moves. The per-face `(u, v)` are the capture-time samples, kept for
    /// geometric face matching across rebuilds.
    Boundary {
        /// Canonical traversal index of the first face.
        face_a: u32,
        /// Capture-time u on face a.
        ua: f64,
        /// Capture-time v on face a.
        va: f64,
        /// Canonical traversal index of the second face.
        face_b: u32,
        /// Capture-time u on face b.
        ub: f64,
        /// Capture-time v on face b.
        vb: f64,
    },
}

impl NodeRecipe {
    /// Locate a vertex or interpolated station and its incident supports.
    /// The optional fraction overrides the witness's material coordinate.
    pub fn vertex_sample(
        self,
        brep: &BRepSolid,
        ci: &CanonicalIndex,
    ) -> Result<(VertexId, Point3, Option<f64>), FrozenError> {
        let id = |i: u32| ci.vertices.get(i as usize).copied().ok_or(FrozenError::RecipeOutOfRange);
        match self {
            Self::TopoVertex { vertex } => {
                let v = id(vertex)?;
                Ok((v, brep.topology.vertices[v].point, None))
            }
            Self::PartialRim { vertex, start, fraction } => {
                let witness = id(vertex)?;
                let rim = crate::RimSample { witness, start: id(start)?, fraction };
                let p = rim.point(&brep.topology, &brep.geometry).ok_or(FrozenError::RecipeOutOfRange)?;
                Ok((witness, p, Some(fraction)))
            }
            _ => Err(FrozenError::RecipeOutOfRange),
        }
    }
}

/// The parameterization frame of a face's surface, snapshotted at capture.
///
/// Construction-order-nondeterministic kernels (the fillet pipeline picks
/// blend-cylinder axis signs by hash order) can rebuild the *same
/// geometric surface* with a different frame, silently changing what a
/// frozen `(u, v)` means. Evaluation therefore transports frozen samples
/// through the rebuilt frame (see `transport_uv`) instead of trusting raw
/// parameters across builds.
#[derive(Debug, Clone, Copy)]
pub enum FaceFrame {
    /// Planar frame: `(u, v)` are in-plane coordinates.
    Plane {
        /// Frame origin.
        origin: Point3,
        /// Unit normal, used to identify circular cuts at capture time.
        normal: Vec3,
    },
    /// Cylindrical frame: `u` is the angle from `ref_dir` about `axis`,
    /// `v` the height along `axis` from `center`.
    Cylinder {
        /// Axis base point.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Unit u = 0 direction.
        ref_dir: Vec3,
    },
    /// Spherical frame: `u` longitude from `ref_dir`, `v` latitude toward
    /// `axis`.
    Sphere {
        /// Sphere center.
        center: Point3,
        /// Unit pole direction.
        axis: Vec3,
        /// Unit u = 0 direction.
        ref_dir: Vec3,
    },
    /// Conical frame: `u` is the angle from `ref_dir` about `axis`, `v` the
    /// distance from the apex along the ruling. The apex and axis are
    /// intrinsic to a cone (the axis points into the meshed nappe and cannot
    /// flip without naming the other nappe), so transport corrects only a
    /// rotated `ref_dir`.
    Cone {
        /// Apex point.
        apex: Point3,
        /// Unit axis (apex → base).
        axis: Vec3,
        /// Unit u = 0 direction.
        ref_dir: Vec3,
    },
    /// Toroidal frame: `u` toroidal angle about `axis` from `ref_dir`, `v`
    /// poloidal angle about the tube. The center is intrinsic; the axis may
    /// flip between builds (the torus is symmetric under `axis → −axis` with
    /// `(u, v) → (−u, −v)`), which transport absorbs.
    Torus {
        /// Torus center.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Unit u = 0 direction.
        ref_dir: Vec3,
    },
    /// No transport support: frozen `(u, v)` are used verbatim (correct
    /// only when the construction rebuilds frames deterministically).
    Other,
}

/// Snapshot a surface's parameterization frame.
pub fn face_frame(surface: &dyn Surface) -> FaceFrame {
    match surface.surface_type() {
        SurfaceKind::Plane => match surface.as_any().downcast_ref::<Plane>() {
            Some(p) => FaceFrame::Plane {
                origin: p.origin,
                normal: *p.normal_dir.as_ref(),
            },
            None => FaceFrame::Other,
        },
        SurfaceKind::Cylinder => match surface.as_any().downcast_ref::<CylinderSurface>() {
            Some(c) => FaceFrame::Cylinder {
                center: c.center,
                axis: *c.axis.as_ref(),
                ref_dir: *c.ref_dir.as_ref(),
            },
            None => FaceFrame::Other,
        },
        SurfaceKind::Sphere => match surface.as_any().downcast_ref::<SphereSurface>() {
            Some(s) => FaceFrame::Sphere {
                center: s.center,
                axis: *s.axis.as_ref(),
                ref_dir: *s.ref_dir.as_ref(),
            },
            None => FaceFrame::Other,
        },
        SurfaceKind::Cone => match surface.as_any().downcast_ref::<ConeSurface>() {
            Some(c) => FaceFrame::Cone {
                apex: c.apex,
                axis: *c.axis.as_ref(),
                ref_dir: *c.ref_dir.as_ref(),
            },
            None => FaceFrame::Other,
        },
        SurfaceKind::Torus => match surface.as_any().downcast_ref::<TorusSurface>() {
            Some(t) => FaceFrame::Torus {
                center: t.center,
                axis: *t.axis.as_ref(),
                ref_dir: *t.ref_dir.as_ref(),
            },
            None => FaceFrame::Other,
        },
        _ => FaceFrame::Other,
    }
}

impl FaceFrame {
    /// Origin and unit direction of a cylinder or cone axis.
    pub fn axis_line(&self) -> Option<(Point3, Vec3)> {
        match *self {
            Self::Cylinder { center, axis, .. } => Some((center, axis)),
            Self::Cone { apex, axis, .. } => Some((apex, axis)),
            _ => None,
        }
    }

    /// Adjacent coaxial walls of a revolution or a rounded cap meet
    /// along a latitude. Their axes can point in opposite directions.
    pub fn joint_axis(&self, other: &Self, material: bool) -> Option<(Point3, Vec3)> {
        if !material {
            return None;
        }
        let (o, d) = self.axis_line()?;
        let (p, a) = other.axis_line()?;
        let world = o.coords_norm().max(p.coords_norm());
        let tol = (16.0 * f64::EPSILON * world).min(1e-5).max(1e-8);
        (d.cross(a).norm() < 1e-10 && (p - o).cross(d).norm() < tol).then_some((o, d))
    }

    /// A cylinder or cone meeting a perpendicular plane has a circular
    /// rim. Decide on the base frames so tilting a cap during a probe
    /// cannot switch the tangential constraint.
    pub fn rim_axis(&self, cap: &Self) -> Option<(Point3, Vec3)> {
        let Self::Plane { normal, .. } = *cap else {
            return None;
        };
        let (origin, axis) = self.axis_line()?;
        (axis.cross(normal).norm() < 1e-10).then_some((origin, axis))
    }
}

/// Map a frozen `(u, v)` from its capture-time frame into `rebuilt`'s
/// frame, so the sample denotes the same *material* point regardless of
/// how the rebuild chose axis signs / reference directions.
///
/// Planes use anchor projection (in-plane motion of an infinite plane is
/// unobservable, so the projection of the capture-time anchor is the
/// frozen-sample convention); cylinders and spheres transport the sample's
/// direction vector; unsupported kinds return the parameters verbatim.
///
/// The direction reconstruction relies on the geom kernel's frame
/// convention `y_dir = axis × ref_dir` (see `CylinderSurface::y_dir` /
/// `SphereSurface::y_dir`) on both the capture and rebuilt sides; the
/// `transport_uv_survives_reframed_cylinder_and_sphere` test round-trips
/// through those surfaces' own `evaluate`, so a convention change in
/// either crate fails loudly.
pub fn transport_uv(
    frame: &FaceFrame,
    rebuilt: &dyn Surface,
    uv: Point2,
    anchor: &Point3,
) -> Point2 {
    match frame {
        FaceFrame::Plane { .. } => match rebuilt.as_any().downcast_ref::<Plane>() {
            Some(p) => p.project(anchor),
            None => uv,
        },
        FaceFrame::Cylinder {
            center,
            axis,
            ref_dir,
        } => match rebuilt.as_any().downcast_ref::<CylinderSurface>() {
            Some(c) => {
                let y = axis.cross(*ref_dir);
                let d = *ref_dir * uv.x.cos() + y * uv.x.sin();
                let axis2 = *c.axis.as_ref();
                let ref2 = *c.ref_dir.as_ref();
                let y2 = axis2.cross(ref2);
                let u2 = d
                    .dot(y2)
                    .atan2(d.dot(ref2))
                    .rem_euclid(2.0 * std::f64::consts::PI);
                let v2 = (*center - c.center).dot(axis2) + uv.y * axis.dot(axis2);
                Point2::new(u2, v2)
            }
            None => uv,
        },
        FaceFrame::Sphere {
            center: _,
            axis,
            ref_dir,
        } => match rebuilt.as_any().downcast_ref::<SphereSurface>() {
            Some(s) => {
                let y = axis.cross(*ref_dir);
                let (cu, su) = (uv.x.cos(), uv.x.sin());
                let (cv, sv) = (uv.y.cos(), uv.y.sin());
                let d = (*ref_dir * cu + y * su) * cv + *axis * sv;
                let axis2 = *s.axis.as_ref();
                let ref2 = *s.ref_dir.as_ref();
                let y2 = axis2.cross(ref2);
                let v2 = d.dot(axis2).atan2(d.dot(ref2).hypot(d.dot(y2)));
                let u2 = d
                    .dot(y2)
                    .atan2(d.dot(ref2))
                    .rem_euclid(2.0 * std::f64::consts::PI);
                Point2::new(u2, v2)
            }
            None => uv,
        },
        FaceFrame::Cone {
            apex: _,
            axis,
            ref_dir,
        } => match rebuilt.as_any().downcast_ref::<ConeSurface>() {
            Some(c) => {
                // `u` is a pure angle: reconstruct the (frame-independent)
                // radial direction and re-read its angle in the rebuilt
                // frame. `v` is the ruling distance from the apex, invariant
                // because a cone's apex and axis are intrinsic (unlike a
                // cylinder there is no axial slide to absorb).
                let y = axis.cross(*ref_dir);
                let dir = *ref_dir * uv.x.cos() + y * uv.x.sin();
                let axis2 = *c.axis.as_ref();
                let ref2 = *c.ref_dir.as_ref();
                let y2 = axis2.cross(ref2);
                let u2 = dir
                    .dot(y2)
                    .atan2(dir.dot(ref2))
                    .rem_euclid(2.0 * std::f64::consts::PI);
                Point2::new(u2, uv.y)
            }
            None => uv,
        },
        FaceFrame::Torus {
            center: _,
            axis,
            ref_dir,
        } => match rebuilt.as_any().downcast_ref::<TorusSurface>() {
            Some(t) => {
                // Reconstruct the frame-independent toroidal (tube-center)
                // direction to absorb a rotated `ref_dir`. The poloidal angle
                // `v` is intrinsic to the tube cross-section and only negates
                // under an axis sign flip (`axis → −axis`); keeping `v`
                // intrinsic avoids shearing the cross-section when `axis`
                // genuinely tilts under a rotational parameter.
                let y = axis.cross(*ref_dir);
                let tube_dir = *ref_dir * uv.x.cos() + y * uv.x.sin();
                let axis2 = *t.axis.as_ref();
                let ref2 = *t.ref_dir.as_ref();
                let y2 = axis2.cross(ref2);
                let u2 = tube_dir
                    .dot(y2)
                    .atan2(tube_dir.dot(ref2))
                    .rem_euclid(2.0 * std::f64::consts::PI);
                let v2 = if axis.dot(axis2) >= 0.0 {
                    uv.y
                } else {
                    (-uv.y).rem_euclid(2.0 * std::f64::consts::PI)
                };
                Point2::new(u2, v2)
            }
            None => uv,
        },
        FaceFrame::Other => uv,
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum ChartMotion {
    // Interpolate from a sliding outer edge toward a moving rim.
    Radial([f64; 2]),
    // The whole row follows one component of the gap midpoint.
    Divider(usize),
}

/// Interior samples of a trimmed spline grid driven by two rim stations.
#[derive(Debug, Clone)]
pub struct RingRay {
    /// Canonical slot of the trimmed surface.
    pub face: u32,
    /// Nodes of the two rim stations.
    pub ends: [usize; 2],
    /// Capture-time surface coordinates of those stations.
    pub uv: [Point2; 2],
    /// Interpolation weight of the second station.
    pub fraction: f64,
    pub(crate) chart: ChartMotion,
    pub(crate) nodes: Vec<usize>,
}

impl RingRay {
    /// Interpolate rim motion, then scale by the chart-axis weights.
    pub fn motion(&self, [a, b]: [Vec2; 2], [u, v]: [f64; 2]) -> Vec2 {
        let d = a + (b - a) * self.fraction;
        Vec2::new(u * d.x, v * d.y)
    }

    /// Node, capture UV and weights of the interpolated u and v shifts.
    pub fn samples<'a>(
        &'a self,
        plan: &'a FrozenPlan,
    ) -> impl Iterator<Item = Result<(usize, Point2, [f64; 2]), FrozenError>> + 'a {
        self.nodes.iter().enumerate().map(move |(i, &node)| {
            let Some(&NodeRecipe::SurfaceUv { face, u, v }) = plan.nodes.get(node) else {
                return Err(FrozenError::RecipeOutOfRange);
            };
            if face != self.face {
                return Err(FrozenError::RecipeOutOfRange);
            }
            let weights = match self.chart {
                ChartMotion::Radial(slide) => {
                    let t = i as f64 / (self.nodes.len() as f64 - 0.5);
                    slide.map(|w| t + (1. - t) * w)
                }
                ChartMotion::Divider(0) => [1., 0.],
                ChartMotion::Divider(_) => [0., 1.],
            };
            Ok((node, Point2::new(u, v), weights))
        })
    }
}

// A frozen station on a verified perpendicular through-cut. At the tip,
// axial speed grows as 1/sqrt(clearance). Two different samples may be
// closer than MATCH_TOL, or the same sample may move farther than it.
#[derive(Debug, Clone)]
struct DrillStation {
    drill: usize,
    positive: bool,
    seam: bool,
    phase: Vec2,
    projection: Point3,
}

fn drill_stations(brep: &BRepSolid, ci: &CanonicalIndex) -> Option<Vec<Option<DrillStation>>> {
    brep.topology.transverse_drill?;
    let mut stations = vec![None; ci.vertices.len()];
    for pair in brep.topology.drill_pairs().chain(brep.topology.crossing_drills()) {
        record_drill(brep, ci, pair, &mut stations)?;
    }
    Some(stations)
}

fn record_drill(
    brep: &BRepSolid,
    ci: &CanonicalIndex,
    [stock, drill]: [usize; 2],
    stations: &mut [Option<DrillStation>],
) -> Option<()> {
    let topo = &brep.topology;
    let cylinder = |i: usize| {
        brep.geometry
            .surfaces
            .get(i)?
            .as_any()
            .downcast_ref::<CylinderSurface>()
    };
    let barrel = cylinder(stock)?;
    let tool = cylinder(drill)?;
    let axis = *tool.axis.as_ref();
    let frame = solidgrad_geom::DrillFrame::new(barrel, tool);
    let crossing = solidgrad_geom::CrossingLoop::new(barrel, tool);
    // Only the shared wall vertices are intersection stations. A
    // blind floor follows the tool cap even when it crosses x = 0.
    let on_stock: std::collections::HashSet<_> = topo.faces.values()
        .filter(|f| f.surface_index == stock)
        .flat_map(|f| topo.loop_vertices(f.outer_loop))
        .collect();
    for &face in &ci.faces {
        let face = &topo.faces[face];
        if face.surface_index != drill {
            continue;
        }
        for id in topo.loop_vertices(face.outer_loop) {
            if !on_stock.contains(&id) {
                continue;
            }
            let slot = ci.vertex_position(id)? as usize;
            let point = topo.vertices[id].point;
            if let Some(path) = crossing {
                let t = path.angle(point);
                if (path.jet(t).0 - point).norm() > 1e-8 {
                    return None;
                }
                stations[slot] = Some(DrillStation {
                    drill, positive: false, seam: false,
                    phase: Vec2::new(t.cos(), t.sin()), projection: point,
                });
                continue;
            }
            let frame = frame?;
            let z = frame.meridian;
            let side = frame.y;
            let d = point - tool.center;
            let x = (point - frame.origin).dot(frame.x);
            let arm = axis.cross(d);
            if !x.is_finite() || x == 0. || (arm.norm() - tool.radius).abs() > 1e-8 {
                return None;
            }
            stations[slot] = Some(DrillStation {
                drill,
                positive: x > 0.,
                seam: (arm - tool.y_dir() * tool.radius).norm() <= 1e-9 * tool.radius,
                phase: Vec2::new(d.dot(z), d.dot(side)) / tool.radius,
                projection: point - axis * (point - frame.origin).dot(axis),
            });
        }
    }
    Some(())
}

// The same faces and grid can survive a switch to a different
// dividing circle. Such a jump is not a continuous material edit.
fn drill_dividers(brep: &BRepSolid, ci: &CanonicalIndex) -> Vec<(usize, f64)> {
    if brep.topology.second_drill.is_none() {
        return Vec::new();
    }
    ci.vertices.iter().enumerate().filter_map(|(i, v)| {
        brep.topology.trim_stations.get(v).map(|&(_, fraction)| (i, fraction))
    }).collect()
}

fn check_drill_stations(
    plan: &FrozenPlan,
    brep: &BRepSolid,
    ci: &CanonicalIndex,
) -> Result<(), FrozenError> {
    if plan.drill_dividers != drill_dividers(brep, ci) {
        return Err(FrozenError::UnsupportedFace {
            reason: "transverse drill divider changed, recapture the mesh",
        });
    }
    let Some(old) = &plan.drill_stations else {
        return Ok(());
    };
    let invalid = FrozenError::UnsupportedFace {
        reason: "transverse drill station changed, recapture the mesh",
    };
    let Some(new) = drill_stations(brep, ci) else {
        return Err(invalid);
    };
    // Verify every canonical slot. The regular grid follows the stock
    // axis, while the extra seam is fixed in the cutter's local frame.
    if old.len() != new.len()
        || !old.iter().zip(new).all(|pair| match pair {
            (None, None) => true,
            (Some(a), Some(b)) => {
                a.drill == b.drill
                    && a.positive == b.positive
                    && a.seam == b.seam
                    && (a.seam || (a.phase - b.phase).norm() < 1e-9)
                    && (a.projection - b.projection).norm() <= MATCH_TOL
            }
            _ => false,
        })
    {
        return Err(invalid);
    }
    Ok(())
}

/// A frozen tessellation: recipes for every node, frozen connectivity, and
/// the topology signature of the B-rep the plan was captured from.
#[derive(Debug, Clone)]
pub struct FrozenPlan {
    /// Opt in only for a direct line extrusion (possibly affinely transformed)
    /// whose plane translation seeds retain the full motion of the origins.
    /// Its last two planes anchor the bottom and top caps, respectively.
    pub line_prism: bool,
    axial_grid: Option<crate::axial_grid::Grid>,
    vertex_pairs: HashMap<u32, VertexPair>,
    bore_ends: Vec<bore_seam::End>,
    /// Signature of the capture-time B-rep; enforced on every evaluation.
    pub signature: TopologySignature,
    /// Per-node recompute recipes.
    pub nodes: Vec<NodeRecipe>,
    disk_rims: Vec<Vec<usize>>,
    cylinder_rims: Vec<Vec<usize>>,
    // Canonical vertex -> (periodic wall slot, signed cap station).
    bore_stations: Vec<Option<(u32, i32)>>,
    split_arc_layout: Option<Vec<(usize, usize, bool)>>,
    drill_stations: Option<Vec<Option<DrillStation>>>,
    drill_dividers: Vec<(usize, f64)>,
    rim_samples: Vec<RimSample>,
    ring_rays: Vec<RingRay>,
    cone_rays: Vec<ConeRay>,
    /// Capture-time parameterization frame of each face in the canonical
    /// traversal (indexed by the same slots recipes use).
    pub face_frames: Vec<FaceFrame>,
    // A bounded periodic strip places its interior directly in the
    // cylinder chart, including axial motion of its local origin.
    material_strips: Vec<bool>,
    // The B-rep can keep all its faces while a lip moves through an
    // inscribed corner chord. Save the discrete splits, not the pose.
    plate_corners: Vec<PlateCorner>,
    opening_directions: HashMap<u32, Vec3>,
    /// Node positions at the capture-time parameter value. Used to recover
    /// entity correspondence geometrically when a plan is evaluated against
    /// a rebuilt B-rep whose enumeration order differs (the boolean
    /// pipeline is order-nondeterministic), and as the anchor that
    /// perturbed positions must stay near.
    pub base_positions: Vec<Point3>,
    /// Triangles as indices into `nodes`. Winding is inherited from the
    /// stock tessellator (outward-facing).
    pub triangles: Vec<[u32; 3]>,
    /// Split per-(node, face) corners: `(welded_node_index, canonical_face_slot)`.
    /// Preserves sharp creases across adjacent B-rep faces while keeping smooth
    /// analytical normals across curved faces (for `nvdiffrast` `dr.interpolate`
    /// and OpenUSD rendering).
    pub corners: Vec<(u32, u32)>,
    /// Material coordinates of split corners on complete Bezier panels.
    /// Empty if there are no such panels.
    pub patch_uv: Vec<Option<Point2>>,
    /// Triangles as indices into `corners` (`attr_idx` parallel to `triangles`).
    pub attr_triangles: Vec<[u32; 3]>,
    /// Canonical B-rep face slot owning each triangle (parallel to `triangles`).
    pub triangle_faces: Vec<u32>,
}

/// A cap node whose generator follows a moving conical trim.
#[derive(Clone, Copy, Debug)]
pub struct ConeRay {
    /// Cap node to replace after primary nodes have moved.
    pub node: usize,
    /// Negative and positive diameter endpoints, back seam and trim station.
    pub inputs: [usize; 4],
    /// Coefficient of the trim angle in the interpolated angle.
    pub weight: f64,
    /// Contribution from the fixed end of the angular interval.
    pub offset: f64,
}

impl ConeRay {
    /// The diameter and seam carry the orientation and scale of the cap.
    pub fn point<S: tang::Scalar>(&self, [l, r, b, p]: [tang::Point3<S>; 4]) -> tang::Point3<S> {
        let y = (r - l) * S::from_f64(0.5);
        let center = l + y;
        let x = center - b;
        let v = p - center;
        let angle = v.dot(y).atan2(v.dot(x)) * S::from_f64(self.weight) + S::from_f64(self.offset);
        center + x * angle.cos() + y * angle.sin()
    }
}

pub use crate::paired_chords::ChordPair;

/// An angular sample between two nodes on a cylinder.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RimSample {
    /// Boundary or stock interior node to update.
    pub node: usize,
    /// Endpoint nodes in edge order.
    pub ends: [usize; 2],
    /// Cylinder face in canonical order.
    pub wall: u32,
    /// Optional displaced midpoint of two adjacent chords on an opening.
    pub pair: Option<ChordPair>,
    /// Nominal fraction of the signed angle before any midpoint displacement.
    pub fraction: f64,
    /// Sketch arc direction (+1 or -1), or 0 for a short edge subdivision.
    pub sweep_sign: i8,
    /// Also interpolate the axial coordinate on a transverse stock strip.
    pub helical: bool,
}

impl RimSample {
    /// Reproduce edge sampling, including the change in angle when a
    /// trim moves. The short arc has an unambiguous signed angle. Reversing
    /// the wall axis reverses both the angle and the tangent.
    pub fn point<S: tang::Scalar>(
        &self,
        wall: &CylinderSurface<S>,
        [a, b]: [tang::Point3<S>; 2],
    ) -> tang::Point3<S> {
        let axis = *wall.axis.as_ref();
        let center = wall.center + axis * (a - wall.center).dot(axis);
        let u = a - center;
        let v = b - center;
        let (sin, cos) = (axis.dot(u.cross(v)), u.dot(v));
        let sweep = if self.sweep_sign == 0 {
            sin.atan2(cos)
        } else {
            // Move atan2's branch cut away from a semicircle. The captured
            // direction selects (0, 2π) or (-2π, 0) even on a major arc.
            (-sin).atan2(-cos) + S::from_f64(self.sweep_sign as f64 * std::f64::consts::PI)
        };
        let mut angle = sweep * S::from_f64(self.fraction);
        if let Some(pair) = self.pair {
            angle = angle + pair.offset(sweep);
        }
        let point = center + u * angle.cos() + axis.cross(u) * angle.sin();
        if self.helical {
            point + axis * ((b - a).dot(axis) * S::from_f64(self.fraction))
        } else {
            point
        }
    }
}

impl FrozenPlan {
    /// Moving generators, evaluated after their four anchor nodes.
    pub fn cone_rays(&self) -> impl Iterator<Item = Result<ConeRay, FrozenError>> + '_ {
        self.cone_rays.iter().copied().map(|s| {
            let [l, r, b, p] = s.inputs;
            if [l, r, b, s.node].iter().all(|&i| {
                matches!(self.nodes.get(i), Some(NodeRecipe::Boundary { .. }))
            }) && matches!(self.nodes.get(p), Some(NodeRecipe::TopoVertex { .. })) {
                Ok(s)
            } else {
                Err(FrozenError::RecipeOutOfRange)
            }
        })
    }

    /// Rays with topological rim anchors and moving spline samples.
    pub fn ring_rays(&self) -> impl Iterator<Item = Result<&RingRay, FrozenError>> {
        self.ring_rays.iter().map(|ray| {
            if ray
                .ends
                .iter()
                .all(|&i| matches!(self.nodes.get(i), Some(NodeRecipe::TopoVertex { .. })))
            {
                Ok(ray)
            } else {
                Err(FrozenError::RecipeOutOfRange)
            }
        })
    }

    /// Uniform arc samples depend only on endpoint vertices. Evaluate before
    /// rulings and disk centers, and scatter in reverse order for the adjoint.
    pub fn rim_samples(&self) -> impl DoubleEndedIterator<Item = Result<RimSample, FrozenError>> + '_ {
        self.rim_samples.iter().copied().map(|s| {
            if s.helical {
                // Only a verified drill and a stock cap may carry an
                // interior midpoint. Both must be primary mesh nodes.
                let stations = self.drill_stations.as_ref().ok_or(FrozenError::RecipeOutOfRange)?;
                let [a, b] = s.ends.map(|i| match self.nodes.get(i) {
                    Some(NodeRecipe::TopoVertex { vertex }) => stations.get(*vertex as usize),
                    _ => None,
                });
                return match (self.nodes.get(s.node), a, b) {
                    (Some(NodeRecipe::SurfaceUv { face, .. }), Some(a), Some(b))
                        if *face == s.wall && a.is_some() != b.is_some() => Ok(s),
                    _ => Err(FrozenError::RecipeOutOfRange),
                };
            }
            let target = match self.nodes.get(s.node) {
                Some(NodeRecipe::TopoVertex { .. }) => s.sweep_sign != 0,
                Some(NodeRecipe::Boundary { face_a, face_b, .. }) => {
                    s.sweep_sign == 0 && [*face_a, *face_b].contains(&s.wall)
                }
                _ => false,
            };
            if target
                && s.ends.iter().all(|&i| matches!(self.nodes.get(i), Some(NodeRecipe::TopoVertex{..}|NodeRecipe::PartialRim{..}))) {
                Ok(s)
            } else {Err(FrozenError::RecipeOutOfRange)}
        })
    }
}

// An intact extrusion has n consecutive edges on each of two distinct
// caps, separated by one generator on either side. Recover this order
// from the twins even when a distant tilt rounds the generator direction.
fn sketch_rail_start(brep: &BRepSolid, wall: FaceId, n: usize) -> Option<usize> {
    let t = &brep.topology;
    let surface = |id: FaceId| brep.geometry.surfaces[t.faces[id].surface_index].as_ref();
    let frame = face_frame(surface(wall));
    let caps = t.loop_half_edges(t.faces[wall].outer_loop)
        .map(|he| {
            let twin = &t.half_edges[t.half_edges[he].twin?];
            let peer = t.loops[twin.loop_id?].face?;
            Some(frame.rim_axis(&face_frame(surface(peer))).map(|_| peer))
        })
        .collect::<Option<Vec<_>>>()?;
    let start = caps.iter().position(Option::is_none)?;
    let at = |i: usize| caps[(start + i) % caps.len()];
    let (a, b) = (at(1)?, at(n + 2)?);
    (a != b && at(n + 1).is_none()
        && (1..=n).all(|i| at(i) == Some(a) && at(i + n + 1) == Some(b)))
        .then_some(start)
}

// A location reconstructed from already rounded world endpoints may
// differ by several ulps. Only use this check after establishing identity
// independently. Never use it to search for, weld or reuse a mesh node.
fn station_roundoff(delta: f64, p: Point3, spacing: f64) -> bool {
    delta <= 4.0 * f64::EPSILON * p.coords_norm() && 4.0 * delta < spacing
}

// Sketch builders sample between two trim endpoints at uniform angles.
// These topology vertices can slide on the cylinder as the sweep changes.
// Capture only intact, explicitly marked rails. No such assumption is valid
// for arbitrary intersection polylines or a clipped extrusion wall.
fn sketch_rims(
    brep: &BRepSolid,
    ci: &CanonicalIndex,
    endpoints: &HashMap<VertexId, usize>,
    positions: &[Point3],
) -> Vec<RimSample> {
    let t = &brep.topology;
    let mut result = Vec::new();
    for (wall, &id) in ci.faces.iter().enumerate() {
        let face = &t.faces[id];
        let Some(n) = face.sketch_arc_steps else {
            continue;
        };
        if n < 2 || !face.inner_loops.is_empty() || t.loop_len(face.outer_loop) != 2 * (n + 1) {
            continue;
        }
        let Some(c) = brep.geometry.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        else {
            continue;
        };
        let Some(mut ring) = t
            .loop_half_edges(face.outer_loop)
            .map(|h| endpoints.get(&t.half_edges[h].origin).copied())
            .collect::<Option<Vec<_>>>()
        else {
            continue;
        };
        let axis = *c.axis.as_ref();
        let ordered = sketch_rail_start(brep, id, n);
        let Some(start) = ordered.or_else(|| (0..ring.len()).find(|&i| {
            let d = positions[ring[(i + 1) % ring.len()]] - positions[ring[i]];
            d.cross(axis).norm() < 1e-9 && d.norm() > 1e-9
        })) else {
            continue;
        };
        ring.rotate_left((start + 1) % (2 * (n + 1)));
        let mut unique = ring.clone();
        unique.sort_unstable();
        unique.dedup();
        if unique.len() != ring.len() {
            continue;
        }
        let mut stations = Vec::new();
        for rail in ring.chunks_exact(n + 1) {
            let ends = [rail[0], rail[n]];
            let [a, b] = ends.map(|i| positions[i]);
            let direction = axis.dot((a - c.center).cross(positions[rail[1]] - a));
            if direction.abs() < 1e-14 {
                break;
            }
            for i in 1..n {
                let s = RimSample {
                    node: rail[i],
                    ends,
                    wall: wall as u32,
                    fraction: i as f64 / n as f64,
                    pair: None,
                    helical: false,
                    sweep_sign: direction.signum() as i8,
                };
                let p = positions[s.node];
                let gap = (s.point(c, [a, b]) - p).norm();
                if gap < 1e-8 || (ordered.is_some() && station_roundoff(
                    gap, p, (p - positions[rail[i - 1]]).norm().min((p - positions[rail[i + 1]]).norm()),
                )) {
                    stations.push(s);
                }
            }
        }
        if stations.len() == 2 * (n - 1) {
            result.extend(stations);
        }
    }
    result
}

// Recover the subdivision only for welded points actually sampled on a
// shared plane-cylinder edge. Full-circle seams and independent UV grids
// have no pair of endpoint witnesses and keep their existing convention.
fn capture_rim_samples(
    brep: &BRepSolid,
    ci: &CanonicalIndex,
    params: &TessellationParams,
    nodes: &[NodeRecipe],
    positions: &[Point3],
    sketch_points: &HashMap<usize, Point3>,
) -> Vec<RimSample> {
    let mut endpoints = HashMap::new();
    let mut boundaries = HashMap::new();
    for (i, recipe) in nodes.iter().enumerate() {
        match *recipe {
            NodeRecipe::TopoVertex { vertex } | NodeRecipe::PartialRim { vertex, .. } => {
                endpoints.insert(ci.vertices[vertex as usize], i);
            }
            NodeRecipe::Boundary { face_a, face_b, .. } => {
                let mut pair = [ci.faces[face_a as usize], ci.faces[face_b as usize]];
                pair.sort();
                boundaries.entry(pair).or_insert_with(Vec::new).push(i);
            }
            _ => {}
        }
    }
    if endpoints.is_empty() {
        return Vec::new();
    }
    let topo = &brep.topology;
    let mut samples = Vec::new();
    const TOL: f64 = 1e-8;
    for (pair, indices) in boundaries {
        let [x, y] = pair;
        let surf = |id| brep.geometry.surfaces[topo.faces[id].surface_index].as_ref();
        let (wall, cap) = if surf(x).surface_type() == SurfaceKind::Cylinder {
            (x, y)
        } else {
            (y, x)
        };
        let Some(cylinder) = surf(wall).as_any().downcast_ref::<CylinderSurface>() else {
            continue;
        };
        if face_frame(surf(wall))
            .rim_axis(&face_frame(surf(cap)))
            .is_none()
        {
            continue;
        }
        let mut grid = PointGrid::new(TOL);
        for &i in &indices {
            // Search the original wall samples. Independent projections
            // through the plane and cylinder need not round identically.
            grid.insert(sketch_points.get(&i).copied().unwrap_or(positions[i]));
        }
        let mut found = HashMap::new();
        let face = &topo.faces[wall];
        for ring in std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied()) {
            for he in topo.loop_half_edges(ring) {
                let h = &topo.half_edges[he];
                let Some(twin) = h.twin.and_then(|t| topo.half_edges.get(t)) else {
                    continue;
                };
                if twin.loop_id.and_then(|l| topo.loops[l].face) != Some(cap) {
                    continue;
                }
                let (Some(&a), Some(&b)) = (endpoints.get(&h.origin), endpoints.get(&twin.origin))
                else {
                    continue;
                };
                let points =
                    crate::edge_samples::edge_interior_samples(topo, &brep.geometry, he, params);
                let pair = crate::paired_chords::crossing(topo, &brep.geometry, wall, cap).map(|direction| {
                    let axis = *cylinder.axis.as_ref();
                    let center = cylinder.center + axis * (positions[a] - cylinder.center).dot(axis);
                    let (u, v) = (positions[a] - center, positions[b] - center);
                    ChordPair::for_rail(topo, wall, axis.dot(u.cross(v)).atan2(u.dot(v)),
                                   params.circle_segments_for_radius(cylinder.radius), direction)
                });
                for (j, p) in points.iter().enumerate() {
                    let (Some((idx, _)), second) = grid.two_nearest(p, TOL, None) else {
                        continue;
                    };
                    if second.is_finite() {
                        continue;
                    }
                    let node = indices[idx as usize];
                    let NodeRecipe::Boundary { face_a, face_b, .. } = nodes[node] else {
                        unreachable!()
                    };
                    // A drilled plate can bisect only the intervals
                    // near the opening. Capture the actual angular
                    // fraction for the velocity and replay rules.
                    let mut fraction = (j + 1) as f64 / (points.len() + 1) as f64;
                    if crate::edge_samples::bore_grid(topo) && topo.follows_rounded_stock(topo.faces[wall].surface_index) {
                        let axis = *cylinder.axis.as_ref();
                        let center = cylinder.center + axis * (positions[a] - cylinder.center).dot(axis);
                        let u = positions[a] - center;
                        let angle = |v: Vec3| axis.dot(u.cross(v)).atan2(u.dot(v));
                        fraction = angle(*p - center) / angle(positions[b] - center);
                    }
                    let s = RimSample {
                        node,
                        pair: pair.filter(|_| j % 2 == 0),
                        helical: false,
                        sweep_sign: 0,
                        ends: [a, b],
                        wall: if ci.faces[face_a as usize] == wall {
                            face_a
                        } else {
                            face_b
                        },
                        fraction,
                    };
                    let gap = (s.point(cylinder, [positions[a], positions[b]]) - positions[node]).norm();
                    if gap < TOL || (sketch_points.get(&node) == Some(p) && station_roundoff(
                        gap, *p, (positions[b] - positions[a]).norm() / (points.len() + 1) as f64,
                    )) {
                        found
                            .entry(node)
                            .and_modify(|v| *v = None)
                            .or_insert(Some(s));
                    }
                }
            }
        }
        samples.extend(found.into_values().flatten());
    }
    samples.sort_by_key(|s| s.node);
    let mut ordered = sketch_rims(brep, ci, &endpoints, positions);
    ordered.extend(samples);
    ordered
}

impl FrozenPlan {
    /// Validated fan-center stencils. The rim samples are independent
    /// nodes, with the duplicate endpoint at 2π omitted.
    pub fn disk_centers(&self) -> impl Iterator<Item = Result<(usize, &[usize]), FrozenError>> {
        self.nodes
            .iter()
            .enumerate()
            .filter_map(move |(i, recipe)| {
                let NodeRecipe::DiskCenter { ring } = *recipe else {
                    return None;
                };
                let rim = self.disk_rims.get(ring as usize).filter(|rim| {
                    rim.len() >= 2
                        && rim.iter().all(|&j| {
                            matches!(self.nodes.get(j), Some(NodeRecipe::Boundary { .. }))
                        })
                });
                Some(
                    rim.map(|r| (i, r.as_slice()))
                        .ok_or(FrozenError::RecipeOutOfRange),
                )
            })
    }

    /// Interpolation stencils depend only on primary nodes. Evaluate them
    /// after the rim nodes in forward mode, or scatter to those nodes first
    /// in reverse mode. Reject invalid indices and nested stencils.
    pub fn rulings(
        &self,
    ) -> impl Iterator<Item = Result<(usize, usize, usize, f64), FrozenError>> + '_ {
        self.nodes
            .iter()
            .enumerate()
            .filter_map(move |(i, recipe)| {
                let NodeRecipe::Ruling { start, end, t } = *recipe else {
                    return None;
                };
                let (a, b) = (start as usize, end as usize);
                let primary = |k| {
                    !matches!(
                        self.nodes.get(k),
                        None | Some(NodeRecipe::Ruling { .. } | NodeRecipe::DiskCenter { .. } | NodeRecipe::CylinderFan { .. })
                    )
                };
                Some(
                    if a != b && t > 0.0 && t < 1.0 && primary(a) && primary(b) {
                        Ok((i, a, b, t))
                    } else {
                        Err(FrozenError::RecipeOutOfRange)
                    },
                )
            })
    }
}

/// A frozen tessellation evaluated against a concrete B-rep: `f64` node
/// positions plus the plan's frozen connectivity.
#[derive(Debug, Clone)]
pub struct FrozenMesh {
    /// Node positions (`f64`, same order as the plan's `nodes`).
    pub positions: Vec<Point3>,
    /// Triangles (copied from the plan).
    pub triangles: Vec<[u32; 3]>,
}

/// Errors from frozen tessellation.
#[derive(Debug, Clone)]
pub enum FrozenError {
    /// The B-rep's topology signature does not match the plan's: the
    /// parameter perturbation crossed a topology change and node
    /// correspondence is lost. This is deliberately an error — returning a
    /// mesh here would silently produce garbage derivatives.
    TopologyChanged {
        /// Signature recorded in the plan.
        expected: TopologySignature,
        /// Signature of the B-rep being evaluated.
        actual: TopologySignature,
    },
    /// A face's surface kind has no frozen-capture support yet (its
    /// tessellation emits samples we cannot invert to `(u, v)`).
    UnsupportedSurface {
        /// The offending surface kind.
        kind: SurfaceKind,
    },
    /// A face's topology has no frozen-capture support yet and dropping it
    /// would silently freeze a non-watertight mesh with a wrong volume.
    UnsupportedFace {
        /// What made the face unsupported.
        reason: &'static str,
    },
    /// A node recipe referenced an entity missing from the B-rep (internal
    /// inconsistency; should be prevented by the signature check).
    RecipeOutOfRange,
    /// No entity of the rebuilt B-rep lies within matching tolerance of a
    /// node's capture-time position: the perturbation moved geometry too
    /// far (or rebuilt something else entirely), so node correspondence is
    /// lost. Like a signature mismatch, this is a hard error.
    CorrespondenceLost {
        /// Index of the node whose match failed.
        node: usize,
        /// Distance (mm) to the nearest candidate.
        distance: f64,
    },
    /// A rebuilt trim has moved through the frozen graph grid.
    InvertedTriangle {
        /// Triangle in the frozen mesh that lost positive orientation.
        triangle: usize,
    },
    /// The Newton solve for a [`NodeRecipe::Boundary`] node failed to
    /// converge (tangent degenerate, singular system, or divergence): the
    /// two surfaces no longer intersect cleanly near the anchor.
    BoundarySolveFailed {
        /// Index of the offending node.
        node: usize,
    },
}

impl std::fmt::Display for FrozenError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FrozenError::TopologyChanged { expected, actual } => write!(
                f,
                "topology changed across parameter perturbation (expected {expected:?}, got {actual:?}); \
                 the derivative step crossed a subgradient"
            ),
            FrozenError::UnsupportedSurface { kind } => {
                write!(f, "frozen capture unsupported for surface kind {kind:?}")
            }
            FrozenError::UnsupportedFace { reason } => {
                write!(f, "frozen capture unsupported for face: {reason}")
            }
            FrozenError::RecipeOutOfRange => write!(f, "node recipe out of range for this B-rep"),
            FrozenError::CorrespondenceLost { node, distance } => write!(
                f,
                "no entity within matching tolerance of node {node}'s capture-time position \
                 (nearest at {distance:.3e} mm); node correspondence across the perturbation is lost"
            ),
            FrozenError::InvertedTriangle { triangle } => write!(
                f,
                "trimmed graph triangle {triangle} lost orientation, recapture the mesh at the new parameters"
            ),
            FrozenError::BoundarySolveFailed { node } => write!(
                f,
                "boundary node {node}: Newton solve on the two-surface intersection failed to \
                 converge near the capture-time anchor"
            ),
        }
    }
}

impl std::error::Error for FrozenError {}

/// Build the canonical traversal for a B-rep solid.
pub fn canonical_index(brep: &BRepSolid) -> CanonicalIndex {
    let topo = &brep.topology;
    let solid = &topo.solids[brep.solid_id];

    let mut faces = Vec::new();
    let mut vertices = Vec::new();
    let mut vertex_index: HashMap<VertexId, u32> = HashMap::new();

    let shells = std::iter::once(solid.outer_shell).chain(solid.void_shells.iter().copied());
    for shell_id in shells {
        for &face_id in &topo.shells[shell_id].faces {
            faces.push(face_id);
            let face = &topo.faces[face_id];
            let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
            for loop_id in loops {
                for he in topo.loop_half_edges(loop_id) {
                    let v = topo.half_edges[he].origin;
                    if let std::collections::hash_map::Entry::Vacant(e) = vertex_index.entry(v) {
                        e.insert(vertices.len() as u32);
                        vertices.push(v);
                    }
                }
            }
        }
    }

    CanonicalIndex {
        faces,
        vertices,
        vertex_index,
    }
}

fn kind_tag(kind: SurfaceKind) -> u8 {
    match kind {
        SurfaceKind::Plane => 0,
        SurfaceKind::Cylinder => 1,
        SurfaceKind::Cone => 2,
        SurfaceKind::Sphere => 3,
        SurfaceKind::Torus => 4,
        SurfaceKind::BSpline => 5,
        SurfaceKind::Bilinear => 6,
    }
}

// The paired opening builder always starts at the same stock corner,
// traversing each cap and then the corresponding wall runs in order.
// An unordered signature cannot detect two strips exchanging counts.
// Compare the ordered supports and station counts before using vertex
// slots to distinguish two nearby ends of the same arc.
// A single-interval rail can also change between a fan and paired chords
// without any change in the B-rep. Check in both directions before reuse.
fn split_arc_layout(brep: &BRepSolid, ci: &CanonicalIndex) -> Option<Vec<(usize, usize, bool)>> {
    let topo = &brep.topology;
    topo.split_arc_opening.then(|| {
        ci.faces.iter().map(|&id| {
            let face = &topo.faces[id];
            (face.surface_index, face.sketch_arc_steps.unwrap_or(0),
             crate::paired_chords::refine_single(topo, &brep.geometry, id))
        }).collect()
    })
}

/// Compute the topology signature of a B-rep solid.
pub fn topology_signature(brep: &BRepSolid) -> TopologySignature {
    let ci = canonical_index(brep);
    signature_with_index(brep, &ci)
}

// Only the intact graph construction guarantees ordered holes, a common
// seam at the start of each cap loop and matching angular subdivisions.
// Verify every rim edge against the corresponding wall. Keep the table
// in canonical vertex order so a different traversal cannot silently
// change the meaning of a stored TopoVertex recipe.
fn bore_stations(brep: &BRepSolid, ci: &CanonicalIndex) -> Option<Vec<Option<(u32, i32)>>> {
    let t = &brep.topology;
    let roof = t.trimmed_patch?;
    let upper = &t.faces[roof].inner_loops;
    if upper.len() < 2 || !t.trim_stations.is_empty() {
        return None;
    }
    let base = ci.faces.iter().copied().find(|&id| {
        id != roof && t.faces[id].inner_loops.len() == upper.len()
            && brep.geometry.surfaces[t.faces[id].surface_index].surface_type() == SurfaceKind::Plane
    })?;
    let mut stations = vec![None; ci.vertices.len()];
    let mut walls = Vec::new();
    for (&a, &b) in upper.iter().zip(&t.faces[base].inner_loops) {
        let n = t.loop_len(a);
        if n < 12 || n % 4 != 0 || t.loop_len(b) != n {
            return None;
        }
        let seam = |id: solidgrad_topo::LoopId| {
            let first = t.loops[id].half_edge;
            t.half_edges[t.half_edges[first].twin?].next
        };
        let up = seam(b)?;
        let down = seam(a)?;
        let wall = t.half_edges[up].loop_id?;
        let face = t.loops[wall].face?;
        if walls.contains(&face) || t.half_edges[down].loop_id != Some(wall)
            || t.half_edges[up].twin != Some(down) || t.half_edges[down].twin != Some(up)
            || t.faces[face].outer_loop != wall || t.loop_len(wall) != 2 * n + 2
            || brep.geometry.surfaces[t.faces[face].surface_index].surface_type() != SurfaceKind::Cylinder
        {
            return None;
        }
        walls.push(face);
        let slot = ci.faces.iter().position(|&f| f == face)? as u32;
        for (id, sign) in [(a, 1), (b, -1)] {
            for (i, edge) in t.loop_half_edges(id).enumerate() {
                let he = &t.half_edges[edge];
                let twin = &t.half_edges[he.twin?];
                if twin.loop_id != Some(wall) || twin.twin != Some(edge) {
                    return None;
                }
                let index = ci.vertex_position(he.origin)? as usize;
                if stations[index].replace((slot, sign * (i as i32 + 1))).is_some() {
                    return None;
                }
            }
        }
    }
    Some(stations)
}

/// Compute the topology signature using an existing canonical traversal.
pub fn signature_with_index(brep: &BRepSolid, ci: &CanonicalIndex) -> TopologySignature {
    const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
    const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

    fn fnv(hash: &mut u64, bytes: &[u8]) {
        for &b in bytes {
            *hash ^= b as u64;
            *hash = hash.wrapping_mul(FNV_PRIME);
        }
    }

    let topo = &brep.topology;
    let mut loop_count = 0usize;
    // Count edges reachable from the canonical walk, not the whole slotmap
    // arena: the boolean pipeline can leave orphaned arena entities behind
    // in rebuild-order-dependent numbers, which must not perturb the
    // signature of the (isomorphic) solid.
    let mut reachable_edges: std::collections::HashSet<solidgrad_topo::EdgeId> =
        std::collections::HashSet::new();
    let mut face_hashes: Vec<u64> = Vec::with_capacity(ci.faces.len());
    for &face_id in &ci.faces {
        let face = &topo.faces[face_id];
        let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
        for loop_id in loops {
            for he in topo.loop_half_edges(loop_id) {
                if let Some(e) = topo.half_edges[he].edge {
                    reachable_edges.insert(e);
                }
            }
        }
        let surface = &brep.geometry.surfaces[face.surface_index];
        let mut h = FNV_OFFSET;
        fnv(
            &mut h,
            &[
                kind_tag(surface.surface_type()),
                matches!(face.orientation, Orientation::Reversed) as u8,
            ],
        );
        loop_count += 1 + face.inner_loops.len();
        fnv(
            &mut h,
            &(topo.loop_len(face.outer_loop) as u32).to_le_bytes(),
        );
        let mut inner_lens: Vec<u32> = face
            .inner_loops
            .iter()
            .map(|&l| topo.loop_len(l) as u32)
            .collect();
        inner_lens.sort_unstable();
        fnv(&mut h, &(inner_lens.len() as u32).to_le_bytes());
        for len in inner_lens {
            fnv(&mut h, &len.to_le_bytes());
        }
        face_hashes.push(h);
    }
    // Sorting makes the combined hash independent of face enumeration order.
    face_hashes.sort_unstable();
    let mut hash = FNV_OFFSET;
    for fh in face_hashes {
        fnv(&mut hash, &fh.to_le_bytes());
    }
    // Contact can preserve every loop length while changing the
    // active constraints. A plan cannot cross that event.
    if topo.arc_endpoint_contact {
        fnv(&mut hash, b"arc-endpoint-contact");
    }
    if let (true, Some([stock, _])) = (topo.fixed_blind, topo.transverse_drill) {
        fnv(&mut hash, b"fixed-blind");
        // Both ends of the opening can move by one cap station at
        // once. Loop lengths then match even though the two stock
        // panels meet at different vertices. Bind the partition to
        // the same canonical slots used by the frozen recipes.
        let mut incidence = vec![0u32; ci.vertices.len()];
        for &id in &ci.faces {
            let face = &topo.faces[id];
            if face.surface_index == stock {
                for edge in topo.loop_half_edges(face.outer_loop) {
                    if let Some(i) = ci.vertex_position(topo.half_edges[edge].origin) {
                        incidence[i as usize] += 1;
                    }
                }
            }
        }
        for (slot, count) in incidence.into_iter().enumerate() {
            if count > 1 {
                fnv(&mut hash, &(slot as u64).to_le_bytes());
                fnv(&mut hash, &count.to_le_bytes());
            }
        }
    }
    if let Some(chain) = topo.drilled_chain {
        fnv(&mut hash, b"drilled-chain");
        for i in [chain.cap, chain.base].into_iter().chain(chain.sides) {
            fnv(&mut hash, &(i as u64).to_le_bytes());
        }
    }
    if let Some(triple) = topo.exterior_blend {
        fnv(&mut hash, b"drilled-exterior");
        for index in triple {
            fnv(&mut hash, &(index as u64).to_le_bytes());
        }
    }
    // Switching the chosen cap preserves face counts but transfers
    // the transition to the opposite end. A frozen plan must rebuild.
    for [_, wall, band] in topo.bore_finishes() {
        let support = brep.geometry.surfaces[wall].as_any().downcast_ref::<CylinderSurface>();
        let patch = brep.geometry.surfaces[band].as_any();
        let axis = patch.downcast_ref::<ConeSurface>().map(|s| s.axis)
            .or_else(|| patch.downcast_ref::<TorusSurface>().map(|s| s.axis));
        if let (Some(c), Some(n)) = (support, axis) {
            fnv(&mut hash, b"bore-finish");
            // Equal radii and matching tessellation counts can hide a
            // changed pick. Include the selected support on paired bores.
            if !topo.additional_rounded_bores.is_empty() {
                fnv(&mut hash, &(wall as u64).to_le_bytes());
            }
            fnv(&mut hash, &[(n.as_ref().dot(*c.axis.as_ref()) > 0.) as u8]);
        }
    }
    // Intact partial turns also have a material ordering. Fingerprint
    // every rail's canonical indices so a close pair can be resolved by
    // station without weakening the ambiguity guard on other solids.
    if let Some(turn) = &topo.partial_turn {
        fnv(&mut hash, b"partial-turn");
        for rails in turn.strips.values() {
            for rail in rails {
                fnv(&mut hash, &(rail.len() as u64).to_le_bytes());
                for v in rail {
                    fnv(&mut hash, &ci.vertex_index[v].to_le_bytes());
                }
            }
        }
    }

    TopologySignature {
        vertices: ci.vertices.len(),
        edges: reachable_edges.len(),
        faces: ci.faces.len(),
        loops: loop_count,
        connectivity_hash: hash,
    }
}

/// Invert a point known to lie on `surface` back to `(u, v)` parameters.
///
/// Only the surface kinds needed by the M0–M2 differentiable-seam milestones
/// are supported; others return [`FrozenError::UnsupportedSurface`].
pub fn invert_uv(surface: &dyn Surface, p: &Point3) -> Result<Point2, FrozenError> {
    match surface.surface_type() {
        SurfaceKind::Plane => {
            let plane = surface.as_any().downcast_ref::<Plane>().ok_or(
                FrozenError::UnsupportedSurface {
                    kind: SurfaceKind::Plane,
                },
            )?;
            Ok(plane.project(p))
        }
        SurfaceKind::Cylinder => {
            let cyl = surface.as_any().downcast_ref::<CylinderSurface>().ok_or(
                FrozenError::UnsupportedSurface {
                    kind: SurfaceKind::Cylinder,
                },
            )?;
            let d = *p - cyl.center;
            let v = d.dot(cyl.axis.as_ref());
            let y = cyl.y_dir();
            let u = d.dot(y).atan2(d.dot(cyl.ref_dir.as_ref()));
            Ok(Point2::new(u.rem_euclid(2.0 * std::f64::consts::PI), v))
        }
        SurfaceKind::Sphere => {
            let sph = surface.as_any().downcast_ref::<SphereSurface>().ok_or(
                FrozenError::UnsupportedSurface {
                    kind: SurfaceKind::Sphere,
                },
            )?;
            let d = *p - sph.center;
            let y = sph.y_dir();
            let v = d
                .dot(sph.axis.as_ref())
                .atan2(d.dot(sph.ref_dir.as_ref()).hypot(d.dot(y)));
            let u = d.dot(y).atan2(d.dot(sph.ref_dir.as_ref()));
            Ok(Point2::new(u.rem_euclid(2.0 * std::f64::consts::PI), v))
        }
        SurfaceKind::Cone => {
            let cone = surface.as_any().downcast_ref::<ConeSurface>().ok_or(
                FrozenError::UnsupportedSurface {
                    kind: SurfaceKind::Cone,
                },
            )?;
            // Invert P = apex + v·(cos α·axis + sin α·(cos u·ref + sin u·y)):
            // axial = (P − apex)·axis = v·cos α ⇒ v = axial / cos α; the
            // radial part gives the angle in the (ref, y) frame.
            let axis = *cone.axis.as_ref();
            let d = *p - cone.apex;
            let axial = d.dot(axis);
            let radial = d - axis * axial;
            let y = cone.y_dir();
            let u = radial.dot(y).atan2(radial.dot(cone.ref_dir.as_ref()));
            let ca = cone.half_angle.cos();
            let v = if ca.abs() > f64::MIN_POSITIVE {
                axial / ca
            } else {
                axial
            };
            Ok(Point2::new(u.rem_euclid(2.0 * std::f64::consts::PI), v))
        }
        SurfaceKind::Torus => {
            let torus = surface.as_any().downcast_ref::<TorusSurface>().ok_or(
                FrozenError::UnsupportedSurface {
                    kind: SurfaceKind::Torus,
                },
            )?;
            // axial = (P − c)·axis = r·sin v; ρ = |radial| = R + r·cos v ⇒
            // v = atan2(axial, ρ − R). u is the toroidal angle of the
            // in-plane (tube-center) direction.
            let axis = *torus.axis.as_ref();
            let d = *p - torus.center;
            let axial = d.dot(axis);
            let p_radial = d - axis * axial;
            let rho = p_radial.norm();
            let y = torus.y_dir();
            let u = p_radial
                .dot(y)
                .atan2(p_radial.dot(torus.ref_dir.as_ref()))
                .rem_euclid(2.0 * std::f64::consts::PI);
            let v = axial
                .atan2(rho - torus.major_radius)
                .rem_euclid(2.0 * std::f64::consts::PI);
            Ok(Point2::new(u, v))
        }
        SurfaceKind::Bilinear | SurfaceKind::BSpline => {
            let dom = surface.domain();
            let n = if surface.surface_type() == SurfaceKind::Bilinear {
                2
            } else {
                4
            };
            let grid = solidgrad_geom::surface_sample_grid(surface, dom, n);
            let (uv, _) =
                solidgrad_geom::invert_surface_point(surface, dom, p, None, &grid, 1e-10);
            Ok(uv)
        }
    }
}

/// Preference between two `SurfaceUv` recipes for a coincident node,
/// by how many position DOF the surface's curvature pins: doubly-curved >
/// singly-curved > flat. This also decides *tangent* pairs, where the
/// Boundary upgrade correctly refuses (no transverse intersection): e.g.
/// a corner-sphere/blend-cylinder contact arc must bind to the sphere —
/// the sphere's frozen sample tracks the arc under a fillet-radius change
/// while a cylinder-bound sample would freeze its axial coordinate.
/// (Coincident nodes on *distinct, transverse* surfaces are upgraded to
/// [`NodeRecipe::Boundary`] instead; a matched topology vertex always
/// wins.)
fn kind_rank(kind: SurfaceKind) -> u8 {
    match kind {
        SurfaceKind::Plane => 0,
        SurfaceKind::Cylinder | SurfaceKind::Cone | SurfaceKind::Bilinear => 1,
        SurfaceKind::Sphere | SurfaceKind::Torus | SurfaceKind::BSpline => 2,
    }
}

/// Solve a 3×3 linear system by Cramer's rule; `None` when near-singular.
fn solve3(m: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = |m: &[[f64; 3]; 3]| -> f64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(&m);
    let scale = m
        .iter()
        .map(|row| row.iter().map(|v| v.abs()).fold(0.0, f64::max))
        .fold(0.0, f64::max);
    // Relative singularity threshold: the determinant's roundoff floor is
    // ~ε·scale³, and a legitimately independent system (the tangent
    // pre-check already rejected near-parallel gradients) has |det| far
    // above 1e-12·scale³ — so this margin rejects ill-conditioned systems
    // early instead of letting Newton amplify noise and diverge.
    if d.abs() < 1e-12 * scale.powi(3).max(f64::MIN_POSITIVE) {
        return None;
    }
    let mut out = [0.0; 3];
    for (k, o) in out.iter_mut().enumerate() {
        let mut mk = m;
        for row in 0..3 {
            mk[row][k] = b[row];
        }
        *o = det(&mk) / d;
    }
    Some(out)
}

/// Smallest sine of the angle between two surfaces' normals for which their
/// intersection is treated as a transverse curve.
///
/// Below this the pair is tangent for tracking purposes. A tangent contact
/// that geometry construction has nudged off exact tangency (a corner sphere
/// and a blend cylinder whose centers were rounded through `f32` by a
/// Boolean sit ~5e-8 apart, so they cross at an angle of ~3e-4 rad) still has
/// no well-conditioned intersection: the Newton solution's position along
/// the normal is the offset divided by the sine, so its parameter derivative
/// is dominated by the rounding, and a central difference of it never
/// converges. Such pairs fall back to the surface-rank rule (see
/// [`kind_rank`]), the same as exactly tangent ones. Genuinely transverse
/// trims (cap rims, Boolean cuts) meet at angles orders of magnitude larger.
const TANGENT_SIN: f64 = 1e-3;

/// Refine a boundary node onto the intersection of two surfaces: Newton on
/// `{g_a(x) = 0, g_b(x) = 0, t·(x − anchor) = 0}`, where `t` is the
/// intersection tangent (`∇g_a × ∇g_b`) at the anchor — the frozen-branch
/// convention that pins the node's curve parameter.
///
/// Returns `None` if either surface lacks an implicit form, the tangent is
/// degenerate, the system is singular, or Newton fails to converge.
pub fn refine_boundary_point(a: &dyn Surface, b: &dyn Surface, anchor: &Point3) -> Option<Point3> {
    let (_, ga0) = solidgrad_geom::implicit_form(a, anchor)?;
    let (_, gb0) = solidgrad_geom::implicit_form(b, anchor)?;
    let t = ga0.cross(gb0);
    let t_norm = t.norm();
    if t_norm < TANGENT_SIN * (ga0.norm() * gb0.norm()).max(f64::MIN_POSITIVE) {
        return None; // (near-)tangent surfaces: no well-defined curve
    }
    let t = t / t_norm;

    let mut x = *anchor;
    let mut converged: Option<(Point3, f64)> = None;
    for _ in 0..30 {
        let (Some((ga, na)), Some((gb, nb))) = (
            solidgrad_geom::implicit_form(a, &x),
            solidgrad_geom::implicit_form(b, &x),
        ) else {
            return converged.map(|(p, _)| p);
        };
        let gt = t.dot(x - *anchor);
        // Distance-like residuals (quadric g is not a signed distance).
        let ra = ga / na.norm().max(f64::MIN_POSITIVE);
        let rb = gb / nb.norm().max(f64::MIN_POSITIVE);
        let residual = ra.abs().max(rb.abs()).max(gt.abs());
        if let Some((previous, error)) = converged {
            return Some(if residual < error { x } else { previous });
        }
        let scale = 1.0 + x.coords_norm();
        if residual < 1e-12 * scale {
            // A sub-tolerance radial offset can dominate a second
            // difference at small steps. Try one more Newton update
            // and retain it only if it reduces the actual residual.
            if residual <= 2.0 * f64::EPSILON * scale {
                return Some(x);
            }
            converged = Some((x, residual));
        }
        let Some(delta) = solve3(
            [[na.x, na.y, na.z], [nb.x, nb.y, nb.z], [t.x, t.y, t.z]],
            [-ga, -gb, -gt],
        ) else {
            return converged.map(|(p, _)| p);
        };
        x = Point3::new(x.x + delta[0], x.y + delta[1], x.z + delta[2]);
    }
    converged.map(|(p, _)| p)
}

/// Small helper: Euclidean norm of a point's coordinates (for relative
/// convergence thresholds).
trait CoordsNorm {
    fn coords_norm(&self) -> f64;
}
impl CoordsNorm for Point3 {
    fn coords_norm(&self) -> f64 {
        (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }
}

/// Per-face tessellation used by capture. Mirrors the face dispatch of the
/// primary `tessellate_brep` entry point: degenerate single-vertex circular
/// cap loops (primitive cylinder caps, boolean-cut caps with holes) go
/// through the shared `tessellate_degenerate_cap` helper; everything else
/// through the stock per-face tessellator.
fn tessellate_face_for_capture(
    brep: &BRepSolid,
    face_id: FaceId,
    params: &TessellationParams,
    precise: &mut Vec<Point3>,
    rulings: &mut Vec<crate::StripSample>,
    patch_uv: &mut Vec<Point2>,
    rims: &mut Vec<Option<crate::RimSample>>,
    material_strip: &mut bool,
    rays: &mut Vec<RingRay>,
) -> crate::TriangleMesh {
    let topo = &brep.topology;
    let face = &topo.faces[face_id];
    let surface = &brep.geometry.surfaces[face.surface_index];
    let reversed = face.orientation == Orientation::Reversed;
    if let Some(mesh) = crate::partial_strip(
        topo, &brep.geometry, face_id, params, Some((precise, rims)), Some(rulings),
    ) {
        return mesh;
    }
    rims.clear();
    if let Some(grid) = face.bezier_grid {
        return crate::spline_grid(
            surface.as_ref(),
            crate::patch_steps(grid, params, face.helical_panel),
            reversed,
            face.helical_panel,
            Some((precise, patch_uv)),
        );
    }

    if surface.surface_type() == SurfaceKind::BSpline {
        if let Some(mesh) = crate::whole_spline_grid(
            topo,
            &brep.geometry,
            face_id,
            params,
            reversed,
            Some(rays),
            Some((precise, patch_uv)),
        ) {
            return mesh;
        }
        if let Some(mesh) = crate::periodic::cap(
            topo,
            &brep.geometry,
            face_id,
            params,
            reversed,
            Some(precise),
            Some(patch_uv),
        ) {
            return mesh;
        }
        if let Some(mesh) = crate::periodic::strip(
            topo,
            &brep.geometry,
            face_id,
            params,
            reversed,
            Some(precise),
            Some(patch_uv),
        ) {
            return mesh;
        }
    }

    if surface.surface_type() == SurfaceKind::Plane && topo.loop_len(face.outer_loop) <= 1 {
        return crate::tessellate_degenerate_cap(brep, face_id, params, reversed, Some(precise));
    }
    if surface.surface_type() == SurfaceKind::Plane {
        return crate::planar_face_grid(
            topo,
            &brep.geometry,
            face_id,
            params,
            reversed,
            Some(precise),
        );
    }
    if surface.surface_type() == SurfaceKind::Cylinder {
        return crate::cylindrical_face_grid(
            topo,
            &brep.geometry,
            face_id,
            params,
            reversed,
            Some(precise),
            Some(rulings),
            Some(material_strip),
        );
    }
    if surface.surface_type() == SurfaceKind::Cone {
        return crate::conical_face_grid(
            topo, &brep.geometry, face_id, params, reversed, Some(precise), Some(rulings),
        );
    }
    if surface.surface_type() == SurfaceKind::Torus {
        return crate::toroidal_face_grid(
            topo, &brep.geometry, face_id, params, reversed, Some(precise),
        );
    }
    if surface.surface_type() == SurfaceKind::Bilinear {
        return crate::bilinear_face_grid(
            topo, &brep.geometry, face_id, params, reversed, Some(precise),
        );
    }
    if surface.surface_type() == SurfaceKind::Sphere {
        return crate::spherical_face_grid(
            topo, &brep.geometry, face_id, params, reversed, Some(precise),
        );
    }

    crate::tessellate_face(topo, &brep.geometry, face_id, params)
}

/// Unrounded samples for the outer faces of a joined drill study.
/// Topology vertices cover the two inner wires. The caller pairs samples
/// with the welded output by exact equality at the display precision.
#[cfg(feature = "joined-bore-study")]
pub fn joined_samples(brep: &BRepSolid, segments: u32) -> Vec<Point3> {
    let t = &brep.topology;
    let params = TessellationParams::from_segments(segments);
    let mut out = Vec::new();
    for face_id in t.solid_faces(brep.solid_id) {
        let f = &t.faces[face_id];
        if f.orientation == Orientation::Reversed || !f.inner_loops.is_empty() {
            continue;
        }
        let mut precise = Vec::new();
        let mesh = tessellate_face_for_capture(
            brep, face_id, &params, &mut precise, &mut Vec::new(),
            &mut Vec::new(), &mut Vec::new(), &mut false, &mut Vec::new(),
        );
        if mesh.num_vertices() == precise.len() {
            out.extend(precise);
        }
    }
    out
}

/// A uniform spatial hash over `quantum`-sized cells for O(1)-amortized
/// nearest-point-within-tolerance queries — the accelerator for the capture-
/// and evaluation-time matches flagged as `O(n²)`-ish since M0–M2.
///
/// Points are bucketed by their rounded integer cell; a query probes the
/// 3×3×3 neighborhood of its own cell. That neighborhood is **exhaustive**
/// whenever the match tolerance does not exceed the cell size — which holds
/// for every use here (`VERTEX_MATCH_TOL`, `DEDUP_QUANTUM`, and `MATCH_TOL`
/// all equal their grid's quantum), so the nearest match is bit-identical to
/// a full linear scan. The linear reference paths are kept and checked
/// against the grid (see [`capture_plan_naive`] and the M10 equivalence test).
struct PointGrid {
    quantum: f64,
    cells: HashMap<[i64; 3], Vec<u32>>,
    pts: Vec<Point3>,
}

impl PointGrid {
    fn new(quantum: f64) -> Self {
        Self {
            quantum,
            cells: HashMap::new(),
            pts: Vec::new(),
        }
    }

    fn cell(&self, p: &Point3) -> [i64; 3] {
        [
            (p.x / self.quantum).round() as i64,
            (p.y / self.quantum).round() as i64,
            (p.z / self.quantum).round() as i64,
        ]
    }

    /// Insert a point, returning its local index (parallel to insertion order).
    fn insert(&mut self, p: Point3) -> u32 {
        let idx = self.pts.len() as u32;
        let c = self.cell(&p);
        self.cells.entry(c).or_default().push(idx);
        self.pts.push(p);
        idx
    }

    /// The two nearest inserted points within `tol` of `p`, excluding
    /// an optional subdivision by index. Returns `(best, second)`
    /// where `best = (local index, d²)` and `second` is the second-smallest
    /// squared distance (`∞` if none), for the evaluation-time ambiguity
    /// check. The 3×3×3 probe holds every point within `tol`, so both are
    /// exact.
    fn two_nearest(&self, p: &Point3, tol: f64, skip: Option<u32>) -> (Option<(u32, f64)>, f64) {
        let c = self.cell(p);
        let tol2 = tol * tol;
        let mut best: Option<(u32, f64)> = None;
        let mut second = f64::INFINITY;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let key = [c[0] + dx, c[1] + dy, c[2] + dz];
                    for &idx in self.cells.get(&key).into_iter().flatten() {
                        if Some(idx) == skip {
                            continue;
                        }
                        let d2 = (self.pts[idx as usize] - *p).norm_squared();
                        if d2 >= tol2 {
                            continue;
                        }
                        match best {
                            Some((_, bd)) if d2 < bd => {
                                second = bd;
                                best = Some((idx, d2));
                            }
                            Some(_) => second = second.min(d2),
                            None => best = Some((idx, d2)),
                        }
                    }
                }
            }
        }
        (best, second)
    }
}

/// Capture a frozen tessellation plan from a B-rep at the base parameter
/// value.
///
/// Runs the stock per-face tessellator once, then classifies every emitted
/// vertex: nodes coinciding with a topology vertex become
/// [`NodeRecipe::TopoVertex`]; all others are inverted to frozen `(u, v)`
/// samples on their face's surface ([`NodeRecipe::SurfaceUv`]). Coincident
/// nodes from adjacent faces are merged (same quantum as the stock weld) so
/// the frozen mesh shares vertices across face seams.
///
/// The cross-face dedup is already spatial-hashed (`PointGrid`-style, since
/// the M0–M2 hardening). The remaining per-face topology-vertex
/// classification scans a face's boundary loop, which is topology-bounded
/// (not a function of tessellation density), so it is not a hot spot — see
/// the M10 design note for the measurement that led this to be left as a
/// linear scan.
pub fn capture_plan(
    brep: &BRepSolid,
    params: &TessellationParams,
) -> Result<FrozenPlan, FrozenError> {
    // Arc edges are sampled on a uniform per-edge subdivision here, not the
    // canonical grid: the canonical grid's count and angles depend on the
    // radius, so a plan re-captured at θ ± h (every FD oracle does this)
    // would change discretization between the two sides of the stencil.
    let plan = crate::edge_samples::with_uniform_arc_grid(
        &brep.topology,
        &brep.geometry,
        params.circle_segments,
        || capture_plan_inner(brep, params),
    )?;
    if brep.topology.rounded_box && brep.topology.faces.len() == 26 {
        check_box_shell(&plan)?;
    }
    Ok(plan)
}

// An all-edge rectangular roundover is convex and has one genus-zero
// shell. A positive local derivative cannot certify the mesh connectivity.
// Check the final f64 positions and indices after all face-local welds.
fn check_box_shell(plan: &FrozenPlan) -> Result<(), FrozenError> {
    let invalid = FrozenError::UnsupportedFace {
        reason: "rounded box requires a closed, outward triangle mesh",
    };
    let points = &plan.base_positions;
    if points.len() < 4 || plan.triangles.len() != 2 * points.len() - 4 {
        return Err(invalid);
    }
    let anchor = points[0];
    let center = anchor + points.iter().fold(Vec3::zeros(), |sum, &p| sum + (p - anchor))
        / points.len() as f64;
    let mut edges = Vec::with_capacity(3 * plan.triangles.len());
    let mut used = vec![false; points.len()];
    for &[a, b, c] in &plan.triangles {
        let [x, y, z] = [a, b, c].map(|i| points[i as usize]);
        let sign = (y - x).cross(z - x).dot(x - center);
        if !sign.is_finite() || sign <= 0. {
            return Err(invalid);
        }
        for (u, v) in [(a, b), (b, c), (c, a)] {
            used[u as usize] = true;
            edges.push((u.min(v), u.max(v), u < v));
        }
    }
    edges.sort_unstable();
    let mut last = None;
    for pair in edges.chunks_exact(2) {
        let (u, v, forward) = pair[0];
        if last == Some((u, v)) || forward || pair[1] != (u, v, true) {
            return Err(invalid);
        }
        last = Some((u, v));
    }
    if used.contains(&false) {
        return Err(invalid);
    }
    Ok(())
}

#[derive(Debug, Clone)]
struct PlateCorner {
    bore: bool,
    side: usize,
    intervals: usize,
    angles: Vec<f64>,
}

fn plate_corners(
    brep: &BRepSolid,
    params: &TessellationParams,
) -> Result<Vec<PlateCorner>, FrozenError> {
    let topo = &brep.topology;
    if crate::edge_samples::bore_grid(topo) {
        let geom = &brep.geometry;
        let mut quarters = Vec::new();
        for (id, face) in &topo.faces {
            let side = face.surface_index;
            let Some(c) = geom.surfaces[side].as_any().downcast_ref::<CylinderSurface>() else {
                continue;
            };
            let intervals = crate::edge_samples::corner_intervals(id, c.radius, params);
            if let Some((_, angles)) = crate::edge_samples::bore_corner(topo, geom, id, intervals) {
                quarters.push(PlateCorner { bore: true, side, intervals, angles });
            }
        }
        return Ok(quarters);
    }
    let Some(chain) = topo.drilled_chain else {
        return Ok(Vec::new());
    };
    if !topo.bore_finishes().any(|[cap, ..]| cap == chain.cap) {
        return Ok(Vec::new());
    }
    let geom = &brep.geometry;
    (1..8)
        .step_by(2)
        .map(|side| {
            let wall = geom.surfaces[chain.sides[side]]
                .as_any()
                .downcast_ref::<CylinderSurface>()
                .ok_or(FrozenError::RecipeOutOfRange)?;
            let intervals = params.circle_segments_for_radius(wall.radius).div_ceil(4).max(1) as usize;
            let (_, angles) = crate::edge_samples::plate_corner(topo, geom, side, intervals)
                .ok_or(FrozenError::RecipeOutOfRange)?;
            Ok(PlateCorner { bore: false, side, intervals, angles })
        })
        .collect()
}

// The anchor is a mesh node. The split is an adjacent B-rep vertex
// absorbed during welding. Match only while both incidence and the
// short edge persist on the rebuilt solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct VertexPair {
    anchor: u32,
    split: u32,
    support: PairSupport,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PairSupport {
    Planes([usize; 3]),
    Circular {
        cap: usize,
        wall: usize,
        cylinder: usize,
    },
    // This cap node survives separately. Its neighbor was absorbed by
    // a three-plane corner, never by the cap node itself.
    CapNeighbor {
        cap: usize,
        wall: usize,
    },
}

fn short_edges(brep: &BRepSolid, ci: &CanonicalIndex) -> HashMap<(u32, u32), VertexPair> {
    let topo = &brep.topology;
    let mut supports = vec![Vec::new(); ci.vertices.len()];
    let mut edges = Vec::new();
    for &id in &ci.faces {
        let face = &topo.faces[id];
        for ring in std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied()) {
            for h in topo.loop_half_edges(ring) {
                let e = &topo.half_edges[h];
                let Some(a) = ci.vertex_position(e.origin) else {
                    continue;
                };
                supports[a as usize].push(face.surface_index);
                let b = topo.half_edge_dest(h);
                let d = topo.vertices[e.origin].point - topo.vertices[b].point;
                if d.norm_squared() < DEDUP_QUANTUM * DEDUP_QUANTUM
                    && e.twin.is_some_and(|t| topo.half_edges[t].twin == Some(h))
                {
                    if let Some(b) = ci.vertex_position(b) {
                        edges.push((a, b));
                    }
                }
            }
        }
    }
    for s in &mut supports {
        s.sort_unstable();
        s.dedup();
    }
    let plane = |i: usize| brep.geometry.surfaces[i].as_any().downcast_ref::<Plane>();
    let normal = |p: &Plane| *p.normal_dir.as_ref();
    let on = |p: &Plane, x: Point3| (x - p.origin).dot(normal(p)).abs() < 1e-8;
    let mut result = HashMap::new();
    for (corner, split) in edges {
        let s = &supports[corner as usize];
        let t = &supports[split as usize];
        let x = topo.vertices[ci.vertices[corner as usize]].point;
        let y = topo.vertices[ci.vertices[split as usize]].point;
        if let &[cap] = t.as_slice() {
            // A partition inside a planar cap can end very close to a
            // trimmed rim. Only one end of this edge has wall support.
            let Some(p) = plane(cap) else { continue };
            if !s.contains(&cap) || !on(p, x) || !on(p, y) {
                continue;
            }
            let Some((wall, q)) = s
                .iter()
                .copied()
                .filter(|&i| i != cap)
                .find_map(|i| plane(i).map(|q| (i, q)))
            else {
                continue;
            };
            let tangent = normal(p).cross(normal(q));
            if !on(q, x) || on(q, y) || tangent.norm() <= 1e-6 {
                continue;
            }
            if s.len() == 2 {
                let pair = VertexPair {
                    anchor: split,
                    split: corner,
                    support: PairSupport::CapNeighbor { cap, wall },
                };
                result.insert((split, corner), pair);
            } else if s.len() == 3 {
                let Some(&cylinder) = s.iter().find(|&&i| i != cap && i != wall) else {
                    continue;
                };
                let Some(c) = brep.geometry.surfaces[cylinder]
                    .as_any()
                    .downcast_ref::<CylinderSurface>()
                else {
                    continue;
                };
                let axis = *c.axis.as_ref();
                let d = x - c.center;
                let radial = d - axis * d.dot(axis);
                if (radial.norm() - c.radius).abs() < 1e-8
                    && tangent.dot(radial).abs() > 1e-6 * radial.norm()
                {
                    let pair = VertexPair {
                        anchor: corner,
                        split,
                        support: PairSupport::Circular {
                            cap,
                            wall,
                            cylinder,
                        },
                    };
                    result.insert((corner, split), pair);
                    result.insert((split, corner), pair);
                }
            }
            continue;
        }
        // A third independent plane fixes the end of a split stock edge.
        let &[a, b] = t.as_slice() else { continue };
        if s.len() != 3 || !s.contains(&a) || !s.contains(&b) {
            continue;
        }
        let Some(&c) = s.iter().find(|&&i| i != a && i != b) else {
            continue;
        };
        let (Some(p), Some(q), Some(r)) = (plane(a), plane(b), plane(c)) else {
            continue;
        };
        if normal(p).cross(normal(q)).dot(normal(r)).abs() > 1e-6
            && on(p, x)
            && on(q, x)
            && on(r, x)
            && on(p, y)
            && on(q, y)
            && !on(r, y)
        {
            let pair = VertexPair {
                anchor: corner,
                split,
                support: PairSupport::Planes([a, b, c]),
            };
            result.insert((corner, split), pair);
            result.insert((split, corner), pair);
        }
    }
    result
}

// A split absorbed by a three-plane corner can also be close to a
// separate node on the cap. Ignore that split only when the corner
// survives and the split itself has no mesh node. Replay checks both
// short edges and still rejects competing surviving vertices.
fn register_cap_neighbors(
    nodes: &[NodeRecipe],
    edges: &HashMap<(u32, u32), VertexPair>,
    pairs: &mut HashMap<u32, VertexPair>,
) {
    if !edges
        .values()
        .any(|p| matches!(p.support, PairSupport::CapNeighbor { .. }))
    {
        return;
    }
    let present: std::collections::HashSet<_> = nodes
        .iter()
        .filter_map(|n| match n {
            NodeRecipe::TopoVertex { vertex } => Some(*vertex),
            _ => None,
        })
        .collect();
    let absorbed: std::collections::HashSet<_> = pairs
        .values()
        .filter(|p| matches!(p.support, PairSupport::Planes(_)) && present.contains(&p.anchor))
        .map(|p| p.split)
        .collect();
    let mut candidates = HashMap::new();
    for &pair in edges.values() {
        if matches!(pair.support, PairSupport::CapNeighbor { .. })
            && present.contains(&pair.anchor)
            && !present.contains(&pair.split)
            && absorbed.contains(&pair.split)
        {
            candidates
                .entry(pair.anchor)
                .and_modify(|v| *v = None)
                .or_insert(Some(pair));
        }
    }
    for pair in candidates.into_values().flatten() {
        pairs.entry(pair.anchor).or_insert(pair);
    }
}

fn capture_plan_inner(
    brep: &BRepSolid,
    params: &TessellationParams,
) -> Result<FrozenPlan, FrozenError> {
    let topo = &brep.topology;
    let ci = canonical_index(brep);
    let signature = signature_with_index(brep, &ci);

    let mut face_frames: Vec<FaceFrame> = ci
        .faces
        .iter()
        .map(|&fid| face_frame(brep.geometry.surfaces[topo.faces[fid].surface_index].as_ref()))
        .collect();
    if let Some((chart, wall, cap)) =
        solidgrad_primitives::TorusBand::from_solid(topo, &brep.geometry)
    {
        let grid = crate::axial_grid::Grid::new(chart, params);
        if !grid.resolved {
            return Err(FrozenError::UnsupportedFace {
                reason: "axial torus too close to tangency for reliable mesh derivatives",
            });
        }
        let slot = |face| {
            ci.faces.iter().position(|&id| id == face)
                .map(|i| i as u32).ok_or(FrozenError::RecipeOutOfRange)
        };
        let (wall, cap) = (slot(wall)?, slot(cap)?);
        face_frames[wall as usize] = FaceFrame::Other;
        let (nodes, base_positions) = grid.samples(chart).map(|(uv, fraction)| {
            let recipe = NodeRecipe::AxialTorus { face: wall, uv, fraction };
            (recipe, chart.wall.evaluate(uv))
        }).unzip();
        // Positions are shared. Normals split at each rim.
        let count = grid.len();
        let n = grid.columns;
        let corners = (0..count).map(|i| (i, wall))
            .chain((0..n).chain(count - n..count).map(|i| (i, cap))).collect();
        let mut triangles = Vec::with_capacity(2 * count as usize);
        let mut attr_triangles = Vec::with_capacity(triangles.capacity());
        let mut triangle_faces = Vec::with_capacity(triangles.capacity());
        for (tri, closing) in grid.triangles() {
            triangles.push(tri);
            triangle_faces.push(if closing { cap } else { wall });
            attr_triangles.push(if closing {
                tri.map(|i| if i < n { count + i } else { i + 2 * n })
            } else {
                tri
            });
        }
        return Ok(FrozenPlan {
            line_prism: false,
            axial_grid: Some(grid),
            vertex_pairs: HashMap::new(),
            bore_ends: Vec::new(),
            bore_stations: Vec::new(),
            split_arc_layout: None,
            drill_stations: None,
            drill_dividers: Vec::new(),
            opening_directions: HashMap::new(),
            ring_rays: Vec::new(),
            cone_rays: Vec::new(),
            rim_samples: Vec::new(),
            signature,
            nodes,
            disk_rims: Vec::new(),
            cylinder_rims: Vec::new(),
            material_strips: vec![false; ci.faces.len()],
            plate_corners: Vec::new(),
            face_frames,
            base_positions,
            triangles,
            corners,
            patch_uv: Vec::new(),
            attr_triangles,
            triangle_faces,
        });
    }
    let split = split_torus_frames(brep);
    let mut nodes: Vec<NodeRecipe> = Vec::new();
    let mut base_positions: Vec<Point3> = Vec::new();
    let mut node_kinds: Vec<SurfaceKind> = Vec::new();
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    let mut corners: Vec<(u32, u32)> = Vec::new();
    let mut patch_uv = Vec::new();
    let mut attr_triangles: Vec<[u32; 3]> = Vec::new();
    let mut triangle_faces: Vec<u32> = Vec::new();
    let mut corner_map: HashMap<(u32, u32), u32> = HashMap::new();
    // Spatial hash for cross-face dedup. Lookup probes the 27 neighboring
    // cells and merges on true distance, so two computations of the same
    // logical node that straddle a cell boundary (f32 drift between two
    // faces' paths) still merge — a straddle-split node would silently
    // dodge the recipe-priority promotion below.
    let mut junctions = None;
    let mut vertex_pairs = HashMap::new();
    let mut dedup: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    let cell = |p: &Point3| -> [i64; 3] {
        [
            (p.x / DEDUP_QUANTUM).round() as i64,
            (p.y / DEDUP_QUANTUM).round() as i64,
            (p.z / DEDUP_QUANTUM).round() as i64,
        ]
    };
    let find_near =
        |dedup: &HashMap<[i64; 3], Vec<u32>>, positions: &[Point3], p: &Point3| -> Option<u32> {
            let c = cell(p);
            let mut best: Option<(u32, f64)> = None;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        let key = [c[0] + dx, c[1] + dy, c[2] + dz];
                        for &idx in dedup.get(&key).into_iter().flatten() {
                            let d2 = (positions[idx as usize] - *p).norm_squared();
                            if d2 < DEDUP_QUANTUM * DEDUP_QUANTUM
                                && best.map(|(_, bd)| d2 < bd).unwrap_or(true)
                            {
                                best = Some((idx, d2));
                            }
                        }
                    }
                }
            }
            best.map(|(idx, _)| idx)
        };

    // A single-edge cap loop has a seam vertex only because a closed
    // circle needs a start in the B-rep. Give it the same azimuth rule
    // as the other samples on the rim. A genuine split rim retains its
    // topology vertices and their adjacent constraints.
    let mut rim_seams = std::collections::HashSet::new();
    if topo.material_rims {
        // Closed wall edges share their seam with the adjacent wall
        // or disk. Dense annular inner loops are sampling aids only.
        for f in topo.faces.values() {
            for h in topo.loop_half_edges(f.outer_loop) {
                let v = topo.half_edges[h].origin;
                if topo.half_edge_dest(h) == v {
                    rim_seams.insert(v);
                }
            }
            for &ring in &f.inner_loops {
                rim_seams.extend(topo.loop_vertices(ring));
            }
        }
    }
    for (fi, &id) in ci.faces.iter().enumerate() {
        if !matches!(face_frames[fi], FaceFrame::Plane { .. }) {
            continue;
        }
        let f = &topo.faces[id];
        for ring in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            let first = &topo.half_edges[topo.loops[ring].half_edge];
            if first.next != Some(topo.loops[ring].half_edge) {
                continue;
            }
            let other = first
                .twin
                .and_then(|h| topo.half_edges[h].loop_id)
                .and_then(|l| topo.loops[l].face);
            if let Some(wall) = other {
                let support = &brep.geometry.surfaces[topo.faces[wall].surface_index];
                if face_frame(support.as_ref())
                    .rim_axis(&face_frames[fi])
                    .is_some()
                {
                    rim_seams.insert(first.origin);
                }
            }
        }
    }
    let mut rulings = Vec::new();
    let mut rim_samples = Vec::new();
    let mut material_strips = vec![false; ci.faces.len()];
    let mut bands = Vec::new();
    let mut split_nodes = Vec::new();
    // In a marked through-cut the outer side may be closer to a
    // distinct rim station than the ordinary weld tolerance.
    let shared_outer = topo.trimmed_patch
        .and_then(|id| super::opening::outer_steps(topo, id, params)).is_some();
    let mut ring_rays = Vec::new();
    let mut cone_rays = Vec::new();
    let mut fans = Vec::new();
    let mut wall_fans = Vec::new();
    // A shared rim station can project to different world-space floats on
    // the two carriers. Keep its half-edge and ordinal until the twin is
    // visited. Only exact, unambiguous samples of this face can claim it.
    let mut pending_rim = HashMap::new();
    let mut sketch_points = HashMap::new();
    for (fi, &face_id) in ci.faces.iter().enumerate() {
        let face = &topo.faces[face_id];
        let surface = brep.geometry.surfaces[face.surface_index].as_ref();
        let kind = surface.surface_type();
        let local_cone = surface.as_any().downcast_ref::<ConeSurface>().and_then(|cone| {
            local_cone_center(topo, face_id, cone).map(|center| (cone, center))
        });
        let mut precise = Vec::new();
        let mut local_rulings = Vec::new();
        let mut coords = Vec::new();
        let mut rims = Vec::new();
        let mut rays = Vec::new();
        let mesh = tessellate_face_for_capture(
            brep,
            face_id,
            params,
            &mut precise,
            &mut local_rulings,
            &mut coords,
            &mut rims,
            &mut material_strips[fi],
            &mut rays,
        );
        if kind == SurfaceKind::Torus
            && (topo.drilled_chain.is_some() || topo.bore_finishes().any(|f| f[2] == face.surface_index))
        {
            material_strips[fi] = true;
        }
        // Both the corner pole and the cylinder's central station
        // are material in the intact box builder. Preserve their UVs.
        if topo.follows_rounded_stock(face.surface_index) && matches!(kind, SurfaceKind::Sphere | SurfaceKind::Cylinder) {
            material_strips[fi] = true;
        }
        // A generic face mesh can lose shared rim indices after a
        // multi-opening grid fails. Never freeze that open boundary.
        if topo.trimmed_patch == Some(face_id) && face.inner_loops.len() >= 2
            && (coords.is_empty() || coords.len() != mesh.num_vertices())
        {
            return Err(FrozenError::UnsupportedFace {
                reason: "multiple openings require a conforming trimmed graph grid",
            });
        }
        debug_assert!(precise.is_empty() || precise.len() == mesh.num_vertices());
        if mesh.indices.is_empty() {
            // A degenerate-cap loop that carries holes needs the CDT path
            // `tessellate_brep` has inline but the per-face tessellator does
            // not; silently dropping the face would freeze a non-watertight
            // mesh with a plausibly wrong volume. Fail loudly instead.
            if topo.loop_len(face.outer_loop) <= 1 && !face.inner_loops.is_empty() {
                return Err(FrozenError::UnsupportedFace {
                    reason: "degenerate single-vertex cap loop with inner loops (holes)",
                });
            }
            continue;
        }

        // A rolling corner's f64 latitude grid is dense near the pole.
        // The first row can have distinct azimuths closer than the f32
        // weld tolerance. Its shared meridians are analytic, so require
        // close agreement for both vertex matches and sample welds.
        let corner_grid = kind == SurfaceKind::Sphere
            && !precise.is_empty()
            && topo.loop_len(face.outer_loop) == 3;
        // A cut may add a wall bordering an ordinary f32 pocket floor.
        // Verified transverse cuts share f64 stations on every face.
        // Distinct near-tip samples can fall inside the f32 weld radius.
        // All faces of a closed drilled chain supply f64 positions.
        // A shrinking inset arc can fit inside the ordinary weld cell.
        let chain = topo.drilled_chain.is_some();
        // Paired cap and corner samples use the same f64 rails. A
        // close drill can sit inside the ordinary 1e-3 mm weld cell.
        // On a rounded box the planes and strips share f64 endpoints
        // with the spherical corners. Use the same weld tolerance on
        // both sides, even when opposite rails share a coarse grid cell.
        let rounded_grid = topo.rounded_box && topo.faces.len() == 26 && !precise.is_empty();
        let exact_grid = rounded_grid || chain || crate::edge_samples::bore_grid(topo) || topo.transverse_drill.is_some()
            || shared_outer || topo.split_arc_opening || corner_grid || !rims.is_empty()
            || (face.bezier_grid.is_none() && !coords.is_empty());
        // An intersected sketch can have an extremely short but
        // distinct cap edge next to the stock wall. Its two copies
        // come from shared f64 rails, as on a drilled chain.
        let vertex_tol = if chain || topo.arc_clip.is_some() {
            1e-10
        } else if exact_grid {
            1e-8
        } else {
            VERTEX_MATCH_TOL
        };

        // Topology vertices bounding this face, with canonical indices.
        let mut loop_verts: Vec<(u32, Point3)> = Vec::new();
        let mut face_world = 0.0_f64;
        let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
        for loop_id in loops {
            for he in topo.loop_half_edges(loop_id) {
                let vid = topo.half_edges[he].origin;
                let pt = topo.vertices[vid].point;
                face_world = face_world.max(pt.coords_norm());
                if rim_seams.contains(&vid) {
                    continue;
                }
                let idx = ci
                    .vertex_position(vid)
                    .expect("loop vertex visited by canonical walk");
                loop_verts.push((idx, pt));
            }
        }
        let mut stations = HashMap::new();
        let point_key = |p: Point3| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        let use_stations = !precise.is_empty()
            && (topo.split_arc_opening
                || (exact_grid && 64.0 * f64::EPSILON * face_world >= vertex_tol));
        if use_stations {
            let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
            for loop_id in loops {
                for he in topo.loop_half_edges(loop_id) {
                    if let Some(twin) = topo.half_edges[he].twin {
                        let samples = crate::edge_samples::edge_interior_samples(
                            topo, &brep.geometry, he, params,
                        );
                        for (i, &p) in samples.iter().enumerate() {
                            let opposite = (twin, samples.len() - 1 - i);
                            stations.entry(point_key(p))
                                .and_modify(|entry| *entry = None)
                                .or_insert(Some(((he, i), opposite)));
                        }
                    }
                }
            }
        }

        if kind == SurfaceKind::Sphere && crate::is_sphere_seam(topo, face_id) {
            loop_verts.clear();
        }
        // A full torus has one artificial seam vertex. Freezing that vertex
        // in the rebuilt frame while transporting all other samples in the
        // captured frame introduces a spurious twist at just one node.
        if kind == SurfaceKind::Torus
            && face.inner_loops.is_empty()
            && loop_verts.len() == 4
            && loop_verts.iter().all(|v| v.0 == loop_verts[0].0)
        {
            loop_verts.clear();
        }

        // Only classify vertices actually referenced by triangles.
        let mut used = vec![false; mesh.num_vertices()];
        for &i in &mesh.indices {
            used[i as usize] = true;
        }

        let mut local_map: Vec<u32> = vec![u32::MAX; mesh.num_vertices()];
        for (v, mapped) in local_map.iter_mut().enumerate() {
            if !used[v] {
                continue;
            }
            let p = Point3::new(
                mesh.vertices[3 * v] as f64,
                mesh.vertices[3 * v + 1] as f64,
                mesh.vertices[3 * v + 2] as f64,
            );
            let p = precise.get(v).copied().unwrap_or(p);

            // Classify: coincident topology vertex, else frozen (u, v) sample.
            let mut best: Option<(u32, f64)> = None;
            for &(idx, q) in &loop_verts {
                let d2 = (p - q).norm_squared();
                if d2 < vertex_tol * vertex_tol
                    && best.map(|(_, bd)| d2 < bd).unwrap_or(true)
                {
                    best = Some((idx, d2));
                }
            }
            let (recipe, position) = match (coords.get(v), best.map(|(idx, _)| idx)) {
                _ if rims.get(v).is_some_and(Option::is_some) => {
                    let rim = rims[v].unwrap();
                    let vertex = ci.vertex_position(rim.witness).ok_or(FrozenError::RecipeOutOfRange)?;
                    let start = ci.vertex_position(rim.start).ok_or(FrozenError::RecipeOutOfRange)?;
                    (NodeRecipe::PartialRim { vertex, start, fraction: rim.fraction }, p)
                }
                // A whole inset patch keeps four real topological corners.
                // Preserve their incidence equations at both orders.
                (Some(_), Some(idx)) if face.bezier_grid.is_none() => (
                    NodeRecipe::TopoVertex { vertex: idx },
                    topo.vertices[ci.vertices[idx as usize]].point,
                ),
                // The grid includes its boundary. Treat even a shared
                // corner as a material spline sample: tangent panels do
                // not supply independent implicit vertex equations.
                (Some(uv), _) => (
                    NodeRecipe::SurfaceUv {
                        face: fi as u32,
                        u: uv.x,
                        v: uv.y,
                    },
                    p,
                ),
                (_, Some(idx)) => (
                    NodeRecipe::TopoVertex { vertex: idx },
                    topo.vertices[ci.vertices[idx as usize]].point,
                ),
                (_, None) => {
                    let mut uv = invert_uv(surface, &p)?;
                    if let Some((cone, center)) = local_cone {
                        let d = p - center;
                        uv.x = d.dot(cone.y_dir()).atan2(d.dot(cone.ref_dir.as_ref()))
                            .rem_euclid(2.0 * std::f64::consts::PI);
                    }
                    // Canonical base position: the exact f64 surface
                    // evaluation at the frozen (u, v), not the f32 point
                    // the stock tessellator emitted — future evaluations
                    // reproduce it bit-for-bit.
                    (
                        NodeRecipe::SurfaceUv {
                            face: fi as u32,
                            u: uv.x,
                            v: uv.y,
                        },
                        surface.evaluate(uv),
                    )
                }
            };

            // Match before the independent inverse-UV round trips. Keep
            // the ordinary spatial test for every unproven correspondence.
            let station = if !stations.is_empty() && matches!(recipe, NodeRecipe::SurfaceUv { .. }) {
                stations.remove(&point_key(p)).flatten()
            } else {
                None
            };
            let twin = station.and_then(|(_, opposite)| pending_rim.remove(&opposite));
            let candidate = twin.or_else(|| {
                find_near(&dedup, &base_positions, &position).filter(|&i| {
                    !exact_grid || (base_positions[i as usize] - position).norm_squared() < vertex_tol * vertex_tol
                })
            });
            let idx = match candidate {
                Some(existing) => {
                    // Merge coincident contributions. A matched topology
                    // vertex always wins; two samples on *distinct*
                    // surfaces mark a trim-boundary node and upgrade to a
                    // `Boundary` recipe (Newton-tracked intersection, so
                    // the node follows the moving trim regardless of which
                    // surface carries θ); same-surface duplicates keep the
                    // higher-ranked sample.
                    let e = existing as usize;
                    let merged: Option<(NodeRecipe, Point3, SurfaceKind)> = match (nodes[e], recipe)
                    {
                        (NodeRecipe::SurfaceUv { face, .. }, _)
                            if topo.faces[ci.faces[face as usize]].bezier_grid.is_some()
                                || topo.trimmed_patch == Some(ci.faces[face as usize]) =>
                        {
                            None
                        }
                        // A matched extrusion grid samples the curved
                        // profile directly. A planar end only trims the
                        // profile. Its inverse UV cannot carry a radius
                        // edit, so keep the wall recipe in either order.
                        (NodeRecipe::SurfaceUv { face, .. }, NodeRecipe::SurfaceUv { .. })
                            if !coords.is_empty()
                                && surface.is_extruded_in_v()
                                && surface.has_linear_boundary()
                                && {
                                    let id = ci.faces[face as usize];
                                    let wall =
                                        &brep.geometry.surfaces[topo.faces[id].surface_index];
                                    wall.is_extruded_in_v() && !wall.has_linear_boundary()
                                } =>
                        {
                            None
                        }
                        _ if !coords.is_empty() => Some((recipe, position, kind)),
                        (NodeRecipe::PartialRim { .. }, _) => None,
                        (_, NodeRecipe::PartialRim { .. }) => Some((recipe, position, kind)),
                        (NodeRecipe::TopoVertex { vertex: a }, NodeRecipe::TopoVertex { vertex: b })
                            if a != b =>
                        {
                            let pairs = junctions.get_or_insert_with(|| short_edges(brep, &ci));
                            pairs.get(&(a, b)).and_then(|&pair| {
                                if matches!(pair.support, PairSupport::CapNeighbor { .. }) {
                                    return None;
                                }
                                vertex_pairs.insert(pair.anchor, pair);
                                (pair.anchor == b).then_some((recipe, position, kind))
                            })
                        }
                        (NodeRecipe::TopoVertex { .. }, _) => None,
                        (_, NodeRecipe::TopoVertex { .. }) => Some((recipe, position, kind)),
                        (NodeRecipe::Boundary { .. }, _) | (_, NodeRecipe::Boundary { .. }) => None,
                        (NodeRecipe::Ruling { .. } | NodeRecipe::DiskCenter { .. } | NodeRecipe::CylinderFan { .. } | NodeRecipe::TangentBand(_) | NodeRecipe::AxialTorus { .. }, _)
                        | (_, NodeRecipe::Ruling { .. } | NodeRecipe::DiskCenter { .. } | NodeRecipe::CylinderFan { .. } | NodeRecipe::TangentBand(_) | NodeRecipe::AxialTorus { .. }) => {
                            unreachable!("interpolation is assigned only after all welds")
                        }
                        (
                            NodeRecipe::SurfaceUv {
                                face: fa,
                                u: ua,
                                v: va,
                            },
                            NodeRecipe::SurfaceUv {
                                face: fb,
                                u: ub,
                                v: vb,
                            },
                        ) => {
                            let sidx_a = topo.faces[ci.faces[fa as usize]].surface_index;
                            let sidx_b = topo.faces[ci.faces[fb as usize]].surface_index;
                            let refined = (sidx_a != sidx_b)
                                .then(|| {
                                    let sa = brep.geometry.surfaces[sidx_a].as_ref();
                                    let sb = brep.geometry.surfaces[sidx_b].as_ref();
                                    // Carry the wall's f64 azimuth across the
                                    // weld, independent of cap traversal order.
                                    // Rounding it through f32 introduces noise
                                    // amplified by fresh finite differences.
                                    let branch = if matches!(kind, SurfaceKind::Cylinder | SurfaceKind::Cone) {
                                        &position
                                    } else {
                                        &base_positions[e]
                                    };
                                    // Keep the transversality check: a zero-radius
                                    // cap at the apex is not a circular boundary.
                                    let hit = refine_boundary_point(sa, sb, branch)?;
                                    Some(material_cone_rim(
                                        brep, ci.faces[fa as usize], ci.faces[fb as usize], ua, ub,
                                    ).unwrap_or(hit))
                                })
                                .flatten();
                            match refined {
                                Some(p) => Some((
                                    NodeRecipe::Boundary {
                                        face_a: fa,
                                        ua,
                                        va,
                                        face_b: fb,
                                        ub,
                                        vb,
                                    },
                                    p,
                                    node_kinds[e],
                                )),
                                // Same surface, tangent surfaces, or no
                                // implicit form: keep the higher rank.
                                None if kind_rank(kind) > kind_rank(node_kinds[e]) => {
                                    Some((recipe, position, kind))
                                }
                                None => None,
                            }
                        }
                    };
                    if let Some((r, p, k)) = merged {
                        let old_cell = cell(&base_positions[e]);
                        let new_cell = cell(&p);
                        nodes[e] = r;
                        base_positions[e] = p;
                        node_kinds[e] = k;
                        if new_cell != old_cell {
                            dedup.entry(new_cell).or_default().push(existing);
                        }
                    }
                    existing
                }
                None => {
                    let new_idx = nodes.len() as u32;
                    nodes.push(recipe);
                    base_positions.push(position);
                    node_kinds.push(kind);
                    dedup.entry(cell(&position)).or_default().push(new_idx);
                    new_idx
                }
            };
            if let (None, Some((key, _))) = (twin, station) {
                pending_rim.insert(key, idx);
            }
            if (face.sketch_arc_steps.is_some() || station.is_some()) && !precise.is_empty()
                && matches!(recipe, NodeRecipe::SurfaceUv { .. })
            {
                sketch_points.insert(idx as usize, p);
            }
            *mapped = idx;
        }

        crate::cone_strip::register(brep, face_id, params, &local_map, &mut cone_rays);
        let fi_u32 = fi as u32;
        // Defer until all welds: the same meridian belongs to two
        // tangent faces, and its endpoints also lie on the cap or wall.
        if split.contains_key(&face.surface_index) {
            // Both rims and the entire intervening patch follow the
            // material frame. Keep the stored UV through all welds.
            face_frames[fi] = FaceFrame::Other;
            for &node in &local_map {
                if node == u32::MAX { continue; }
                let uv = invert_uv(surface, &base_positions[node as usize])?;
                split_nodes.push((node, NodeRecipe::SurfaceUv {
                    face: fi_u32,
                    u: uv.x,
                    v: uv.y,
                }));
            }
        } else if let Some(trim) = crate::rim::Trim::capture(brep, &ci, fi) {
            for &node in &local_map {
                if node == u32::MAX { continue; }
                let uv = invert_uv(surface, &base_positions[node as usize])?;
                bands.push((node, trim.sample(uv).ok_or(FrozenError::RecipeOutOfRange)?));
            }
        } else if let Some((faces, u0, sweep)) = band_limits(brep, &ci, fi) {
            for &node in &local_map {
                if node == u32::MAX { continue; }
                let uv = invert_uv(surface, &base_positions[node as usize])?;
                let du = uv.x-u0;
                let fraction = if kind == SurfaceKind::Sphere && uv.y.cos().abs() < 1e-9 {
                    0.0
                } else {
                    // Unwrap around the midpoint, keeping both endpoints
                    // on the same branch even when the sweep exceeds pi.
                    let d = du - 0.5 * sweep;
                    0.5 + d.sin().atan2(d.cos()) / sweep
                };
                if (-1e-8..=1.0+1e-8).contains(&fraction) {
                    bands.push((node, TangentBand { faces, fraction, sweep, uv, branches: [0, 0] }));
                }
            }
        }
        if kind == SurfaceKind::Plane
            && face.inner_loops.is_empty()
            && topo.loop_len(face.outer_loop) == 1
            && local_map.len() >= 5
            && local_map[1] == *local_map.last().unwrap()
            && !local_map.contains(&u32::MAX)
        {
            let ring: Vec<_> = local_map[1..local_map.len() - 1]
                .iter()
                .map(|&v| v as usize)
                .collect();
            fans.push((fi_u32, local_map[0] as usize, ring));
        }
        for sample in local_rulings {
            let (mid, start, end, t) = match sample {
                crate::StripSample::Generator(i, a, b, t) => (i, a, b, t),
                crate::StripSample::CylinderFan => {
                    if local_map.len() >= 4 && !local_map.contains(&u32::MAX) {
                        let rim = local_map[1..].iter().map(|&j| j as usize).collect::<Vec<_>>();
                        wall_fans.push((fi_u32, local_map[0] as usize, rim));
                    }
                    continue;
                }
                crate::StripSample::HelixMidpoint(i, a, b) => {
                    let [node, start, end] = [i, a, b].map(|k| local_map[k as usize] as usize);
                    rim_samples.push(RimSample {
                        node,
                        ends: [start, end],
                        wall: fi_u32,
                        fraction: 0.5,
                        pair: None,
                        sweep_sign: 0,
                        helical: true,
                    });
                    continue;
                }
            };
            let [i, a, b] = [mid, start, end].map(|k| local_map[k as usize]);
            if ![i, a, b].contains(&u32::MAX) && i != a && i != b && a != b {
                rulings.push((fi_u32, i as usize, a, b, t));
            }
        }
        // A divider moves only its own row. Other interior samples
        // can still use the cheaper fixed-coordinate normal pullback.
        let moving_chart = rays.iter().any(|r| matches!(r.chart, ChartMotion::Radial(_)));
        let mut sliding = Vec::new();
        for mut ray in rays {
            if let ChartMotion::Divider(_) = ray.chart {
                sliding.resize(local_map.len(), false);
                for &i in &ray.nodes {
                    sliding[i] = true;
                }
            }
            ray.face = fi_u32;
            for i in ray.nodes.iter_mut().chain(&mut ray.ends) {
                *i = local_map[*i] as usize;
            }
            ring_rays.push(ray);
        }
        for tri in mesh.indices.as_chunks::<3>().0 {
            let a = local_map[tri[0] as usize];
            let b = local_map[tri[1] as usize];
            let c = local_map[tri[2] as usize];
            if a == b || b == c || c == a {
                continue; // degenerate after cross-face dedup
            }
            let mut corner_of = |node_idx: u32, local: u32| -> u32 {
                *corner_map.entry((node_idx, fi_u32)).or_insert_with(|| {
                    let cid = corners.len() as u32;
                    // Sliding corners need the position term in the normal derivative.
                    // A rectangular opening keeps the interior grid fixed,
                    // but its trim vertices slide on the roof during edits.
                    let sliding_trim = !face.inner_loops.is_empty()
                        && matches!(nodes[node_idx as usize], NodeRecipe::TopoVertex { .. });
                    if !moving_chart && !sliding_trim && !coords.is_empty()
                        && !sliding.get(local as usize).copied().unwrap_or(false)
                    {
                        patch_uv.resize(corners.len(), None);
                        patch_uv.push(Some(coords[local as usize]));
                    }
                    corners.push((node_idx, fi_u32));
                    cid
                })
            };
            let ca = corner_of(a, tri[0]);
            let cb = corner_of(b, tri[1]);
            let cc = corner_of(c, tri[2]);
            triangles.push([a, b, c]);
            attr_triangles.push([ca, cb, cc]);
            triangle_faces.push(fi_u32);
        }
    }

    // Wait for all welds. Never replace a trim constraint or a topology
    // vertex, even when that node also appears inside a grid column.
    for (slot, i, start, end, t) in rulings {
        if matches!(nodes[i], NodeRecipe::SurfaceUv { face, .. } if face == slot)
            && t > 0.0 && t < 1.0
        {
            // Use the same affine interpolation as replay. A round trip
            // through apex-relative UV loses digits on a shallow taper.
            if matches!(face_frames[slot as usize], FaceFrame::Cone { .. }) {
                let a = base_positions[start as usize];
                base_positions[i] = a + (base_positions[end as usize] - a) * t;
            }
            nodes[i] = NodeRecipe::Ruling { start, end, t };
        }
    }
    for (i, band) in bands {
        nodes[i as usize] = NodeRecipe::TangentBand(band);
    }
    for (i, recipe) in split_nodes {
        nodes[i as usize] = recipe;
    }
    let mut disk_rims = Vec::new();
    for (slot, i, rim) in fans {
        if matches!(nodes[i], NodeRecipe::SurfaceUv { face, .. } if face == slot)
            && rim
                .iter()
                .all(|&j| matches!(nodes[j], NodeRecipe::Boundary { .. }))
        {
            nodes[i] = NodeRecipe::DiskCenter {
                ring: disk_rims.len() as u32,
            };
            // Nonuniform angular sampling biases the rim mean. The midpoint
            // of a fixed diameter still gives the exact disk center.
            let diameter = cone_rays.iter().find(|r| rim.contains(&r.node));
            disk_rims.push(diameter.map_or(rim, |r| r.inputs[..2].to_vec()));
        }
    }
    // Only the original interior sample may become a fan center.
    // Welding may instead have promoted it to a trim or a vertex.
    let mut cylinder_rims = Vec::new();
    for (face, i, rim) in wall_fans {
        if !matches!(nodes[i], NodeRecipe::SurfaceUv { face: owner, .. } if owner == face)
            || rim.contains(&i)
        {
            continue;
        }
        let surface = &brep.geometry.surfaces[topo.faces[ci.faces[face as usize]].surface_index];
        let wall = surface.as_any().downcast_ref::<CylinderSurface>()
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let point = cylinder_fan_point(wall, disk_mean(&rim, &base_positions))?;
        let uv = invert_uv(surface.as_ref(), &point)?;
        nodes[i] = NodeRecipe::CylinderFan { face, uv, ring: cylinder_rims.len() as u32 };
        base_positions[i] = point;
        cylinder_rims.push(rim);
    }
    let opening_directions = ci.faces.iter().enumerate().filter_map(|(i, &id)| {
        let (_, y) = opening_meridian(brep, topo.faces[id].surface_index)?;
        Some((i as u32, y))
    }).collect();
    let stations = bore_stations(brep, &ci);
    if stations.is_none() && topo.trimmed_patch.is_some_and(|id| {
        topo.faces[id].inner_loops.len() >= 2 && topo.trim_stations.is_empty()
    }) {
        return Err(FrozenError::UnsupportedFace {
            reason: "circular openings require distinct paired rim stations",
        });
    }
    rim_samples.extend(capture_rim_samples(brep, &ci, params, &nodes, &base_positions, &sketch_points));
    if let Some(edges) = junctions {
        register_cap_neighbors(&nodes, &edges, &mut vertex_pairs);
    }
    let mut plan = FrozenPlan {
        line_prism: false,
        axial_grid: None,
        vertex_pairs,
        bore_ends: bore_seam::layout(brep, &ci).ok_or(FrozenError::UnsupportedFace {
            reason: "independent bore seam has no paired cap endpoints",
        })?,
        bore_stations: stations.unwrap_or_default(),
        split_arc_layout: split_arc_layout(brep, &ci),
        drill_dividers: drill_dividers(brep, &ci),
        drill_stations: if topo.transverse_drill.is_some() {
            Some(drill_stations(brep, &ci).ok_or(FrozenError::UnsupportedFace {
                reason: "invalid transverse drill stations",
            })?)
        } else {
            None
        },
        opening_directions,
        ring_rays,
        cone_rays,
        rim_samples,
        signature,
        nodes,
        disk_rims,
        cylinder_rims,
        material_strips,
        plate_corners: plate_corners(brep, params)?,
        face_frames,
        base_positions,
        triangles,
        corners,
        patch_uv,
        attr_triangles,
        triangle_faces,
    };
    if let Some(roof) = topo.trimmed_patch {
        let face = &topo.faces[roof];
        if face.inner_loops.len() > 1 {
            let slot = ci.faces.iter().position(|&f| f == roof)
                .ok_or(FrozenError::RecipeOutOfRange)? as u32;
            let surface = brep.geometry.surfaces[face.surface_index].as_ref();
            check_graph_orientation(&plan, &plan.base_positions, slot, surface, face.orientation, true)?;
        }
    }
    if topo.second_drill.is_some() && params.height_segments >= 2 {
        let _ = drill_rows::refine(&mut plan, brep, &ci, params.height_segments);
    }
    Ok(plan)
}

/// Evaluate a frozen plan against a (rebuilt) B-rep, producing `f64` node
/// positions under the frozen recipes.
///
/// Errors with [`FrozenError::TopologyChanged`] if the B-rep's signature
/// differs from the plan's — the invariant that separates a correct seam
/// from a plausible wrong one.
///
/// Entity correspondence is *geometric*: the boolean pipeline enumerates an
/// isomorphic result in a nondeterministic order (its cap faces can swap
/// between two builds), so traversal indices recorded at capture cannot be
/// trusted across rebuilds. Intact material charts can verify station identity across builds.
/// Otherwise each `TopoVertex` node resolves to the
/// rebuilt vertex nearest its capture-time position, and each face slot
/// used by `SurfaceUv` nodes resolves to the rebuilt face whose surface,
/// evaluated at the frozen `(u, v)`, lands nearest the capture-time
/// position. A nearest match farther than the tolerance is
/// [`FrozenError::CorrespondenceLost`].
///
/// The `TopoVertex` resolution is grid-accelerated (`PointGrid`) — turning
/// the per-node scan over all rebuilt vertices (`O(nodes · vertices)`, the one
/// genuinely quadratic scan in the seam once dedup was hashed) into O(1)
/// amortized. Because a node's anchor sits ~1e-6 mm from its rebuilt vertex
/// (far inside `MATCH_TOL`), the grid's 3×3×3 probe is exhaustive and the
/// result is **bit-identical** to the linear reference [`evaluate_plan_naive`]
/// (which the M10 equivalence test checks).
pub fn evaluate_plan(brep: &BRepSolid, plan: &FrozenPlan) -> Result<FrozenMesh, FrozenError> {
    evaluate_plan_impl(brep, plan, true)
}

/// The linear-scan reference of [`evaluate_plan`]: bit-identical output, the
/// `O(nodes · vertices)` vertex resolution instead of the grid. Exposed for
/// the M10 perf equivalence test and as the accelerator's defining oracle.
pub fn evaluate_plan_naive(brep: &BRepSolid, plan: &FrozenPlan) -> Result<FrozenMesh, FrozenError> {
    evaluate_plan_impl(brep, plan, false)
}

fn evaluate_plan_impl(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    use_grid: bool,
) -> Result<FrozenMesh, FrozenError> {
    let ci = canonical_index(brep);
    let actual = signature_with_index(brep, &ci);
    if actual != plan.signature {
        return Err(FrozenError::TopologyChanged {
            expected: plan.signature,
            actual,
        });
    }
    if plan.base_positions.len() != plan.nodes.len() {
        return Err(FrozenError::RecipeOutOfRange);
    }

    let topo = &brep.topology;

    // Compare the whole subdivision at the original base resolution.
    // Equal sample counts alone do not identify which chord was split.
    for corner in &plan.plate_corners {
        let current = if corner.bore {
            topo.faces.iter().find(|(_, f)| f.surface_index == corner.side).and_then(|(id, _)| {
                crate::edge_samples::bore_corner(topo, &brep.geometry, id, corner.intervals)
            })
        } else {
            crate::edge_samples::plate_corner(topo, &brep.geometry, corner.side, corner.intervals)
        };
        if !current.is_some_and(|(_, angles)| angles == corner.angles) {
            return Err(FrozenError::UnsupportedFace {
                reason: "plate corner subdivision changed, recapture the mesh",
            });
        }
    }
    check_drill_stations(plan, brep, &ci)?;
    if bore_seam::layout(brep, &ci).as_ref() != Some(&plan.bore_ends) {
        return Err(FrozenError::UnsupportedFace {
            reason: "bore seam or grid ownership changed, recapture the mesh",
        });
    }
    if plan.split_arc_layout != split_arc_layout(brep, &ci) {
        return Err(FrozenError::UnsupportedFace {
            reason: "split arc rail layout changed, recapture the mesh",
        });
    }
    if !plan.bore_stations.is_empty()
        && bore_stations(brep, &ci).as_ref() != Some(&plan.bore_stations)
    {
        return Err(FrozenError::UnsupportedFace {
            reason: "paired bore station ownership changed, recapture the mesh",
        });
    }

    // Resolve every referenced face slot up front, against ALL of the
    // slot's samples at once: the matched face must reproduce every frozen
    // sample (frame-transported) near its anchor. Matching per-node would
    // let an ambiguous first sample — e.g. a node on the shared edge of
    // two faces, whose anchor lies on both planes — poison the slot's
    // cache for every later node. Transporting through each candidate's
    // frame makes the match robust to rebuilds that pick different axis
    // signs / reference directions for the same geometric surface (the
    // fillet pipeline does), while the worst-sample distance criterion
    // still disambiguates coplanar/co-axial distinct faces.
    let mut slot_samples: std::collections::BTreeMap<u32, Vec<(Point2, Point3, usize)>> =
        std::collections::BTreeMap::new();
    for (i, recipe) in plan.nodes.iter().enumerate() {
        let anchor = plan.base_positions[i];
        match *recipe {
            NodeRecipe::CylinderFan { face, uv, .. } => {
                slot_samples.entry(face).or_default().push((uv, anchor, i));
            }
            NodeRecipe::TangentBand(band) => {
                slot_samples.entry(band.faces[0]).or_default().push((band.uv, anchor, i));
            }
            NodeRecipe::SurfaceUv { face, u, v } => {
                slot_samples
                    .entry(face)
                    .or_default()
                    .push((Point2::new(u, v), anchor, i));
            }
            NodeRecipe::Boundary {
                face_a,
                ua,
                va,
                face_b,
                ub,
                vb,
            } => {
                slot_samples
                    .entry(face_a)
                    .or_default()
                    .push((Point2::new(ua, va), anchor, i));
                slot_samples
                    .entry(face_b)
                    .or_default()
                    .push((Point2::new(ub, vb), anchor, i));
            }
            NodeRecipe::AxialTorus { .. }
            | NodeRecipe::TopoVertex { .. }
            | NodeRecipe::PartialRim { .. }
            | NodeRecipe::Ruling { .. }
            | NodeRecipe::DiskCenter { .. } => {}
        }
    }
    // A straight rim can be entirely bounded by spherical corners.
    // Its endpoints then belong to moving sectors and its interior
    // nodes to rulings, leaving no SurfaceUv samples of its own. Use
    // its split corners to recover the cylinder for the sector rays.
    for &(node, slot) in &plan.corners {
        let i = node as usize;
        let NodeRecipe::TangentBand(band) = plan.nodes[i] else { continue };
        if !band.faces[1..].contains(&slot) {
            continue;
        }
        if let Some(FaceFrame::Cylinder { center, axis, ref_dir }) =
            plan.face_frames.get(slot as usize)
        {
            let anchor = plan.base_positions[i];
            let d = anchor - *center;
            let u = d.dot(axis.cross(*ref_dir)).atan2(d.dot(*ref_dir));
            let uv = Point2::new(u, d.dot(*axis));
            slot_samples.entry(slot).or_default().push((uv, anchor, i));
        }
    }
    let mut face_match: HashMap<u32, FaceId> = HashMap::new();
    for (&slot, samples) in &slot_samples {
        let frame = plan
            .face_frames
            .get(slot as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let mut best: Option<(FaceId, f64, usize)> = None;
        for &fid in &ci.faces {
            let surface = brep.geometry.surfaces[topo.faces[fid].surface_index].as_ref();
            let mut worst = 0.0_f64;
            let mut worst_node = samples[0].2;
            for &(uv, anchor, node) in samples {
                let mut uv2 = if plan.material_strips[slot as usize]
                    && matches!(plan.nodes[node], NodeRecipe::SurfaceUv { .. })
                {
                    uv
                } else {
                    transport_uv(frame, surface, uv, &anchor)
                };
                // Match a trimmed cone at the anchor's axial station. A
                // near-cylinder's apex may move many millimeters while its
                // actual trim moves only microns. The trim solve below still
                // verifies the final 3D displacement of every boundary node.
                if matches!(frame, FaceFrame::Cone { .. })
                    && matches!(plan.nodes[node], NodeRecipe::Boundary { .. })
                {
                    if let Some(cone) = surface.as_any().downcast_ref::<ConeSurface>() {
                        uv2.y = (anchor - cone.apex).dot(cone.axis.as_ref()) / cone.half_angle.cos();
                    }
                }
                let d2 = (surface.evaluate(uv2) - anchor).norm_squared();
                if d2 > worst {
                    worst = d2;
                    worst_node = node;
                    // Remaining samples can only increase the maximum.
                    if best.is_some_and(|(_, bd, _)| worst >= bd) {
                        break;
                    }
                }
            }
            if best.map(|(_, bd, _)| worst < bd).unwrap_or(true) {
                best = Some((fid, worst, worst_node));
            }
        }
        let (fid, d2, node) = best.ok_or(FrozenError::RecipeOutOfRange)?;
        if d2 > MATCH_TOL * MATCH_TOL {
            return Err(FrozenError::CorrespondenceLost {
                node,
                distance: d2.sqrt(),
            });
        }
        face_match.insert(slot, fid);
    }
    // All later lookups use the resolved face map. Release the per-face
    // anchors before allocating the vertex grid and the output mesh.
    drop(slot_samples);
    let resolve_face = |slot: u32| -> Result<FaceId, FrozenError> {
        face_match
            .get(&slot)
            .copied()
            .ok_or(FrozenError::RecipeOutOfRange)
    };

    // Grid the rebuilt topology vertices once: resolving each `TopoVertex`
    // node to its nearest rebuilt vertex was an O(vertices) scan per node
    // (quadratic overall). The probe is exhaustive within `MATCH_TOL` (the
    // grid quantum), so the resolved vertex and the ambiguity decision are
    // bit-identical to the linear scan. `evaluate_plan_naive` takes the
    // linear branch to serve as that reference.
    let junctions = (!plan.vertex_pairs.is_empty()).then(|| short_edges(brep, &ci));
    let vgrid = use_grid.then(|| {
        let mut g = PointGrid::new(MATCH_TOL);
        for &vid in &ci.vertices {
            g.insert(topo.vertices[vid].point);
        }
        g
    });

    // The two nearest rebuilt vertices to `anchor` within `MATCH_TOL`, as
    // `(best point, best d², second d²)`; grid- or linear-resolved. Both take
    // the strict-minimum squared distance in `ci.vertices` order, so ties
    // resolve identically.
    let resolve_vertex = |anchor: &Point3, skip: Option<u32>| -> (Option<(Point3, f64)>, f64) {
        if let Some(g) = &vgrid {
            let (best, second) = g.two_nearest(anchor, MATCH_TOL, skip);
            (best.map(|(local, d2)| (g.pts[local as usize], d2)), second)
        } else {
            let tol2 = MATCH_TOL * MATCH_TOL;
            let mut best: Option<(Point3, f64)> = None;
            let mut second = f64::INFINITY;
            for (idx, &vid) in ci.vertices.iter().enumerate() {
                if Some(idx as u32) == skip {
                    continue;
                }
                let q = topo.vertices[vid].point;
                let d2 = (q - *anchor).norm_squared();
                if d2 >= tol2 {
                    continue;
                }
                match best {
                    Some((_, bd)) if d2 < bd => {
                        second = bd;
                        best = Some((q, d2));
                    }
                    Some(_) => second = second.min(d2),
                    None => best = Some((q, d2)),
                }
            }
            (best, second)
        }
    };

    let section = solidgrad_primitives::TorusBand::from_solid(topo, &brep.geometry);
    if let Some(grid) = plan.axial_grid {
        let (chart, _, _) = section.ok_or(FrozenError::RecipeOutOfRange)?;
        if crate::axial_grid::Grid::with_columns(chart, grid.columns) != grid {
            return Err(FrozenError::UnsupportedFace {
                reason: "axial torus refinement changed, recapture the tessellation",
            });
        }
    }
    let mut positions = Vec::with_capacity(plan.nodes.len());
    for (i, recipe) in plan.nodes.iter().enumerate() {
        let anchor = plan.base_positions[i];
        let p = match *recipe {
            NodeRecipe::Ruling { .. } | NodeRecipe::DiskCenter { .. } | NodeRecipe::CylinderFan { .. } => anchor,
            NodeRecipe::AxialTorus { uv, fraction, .. } => {
                let (chart, _, _) = section.ok_or(FrozenError::RecipeOutOfRange)?;
                let p = chart.wall.evaluate(chart.uv(uv.x, fraction));
                let distance = (p - anchor).norm();
                if !distance.is_finite() || distance > MATCH_TOL {
                    return Err(FrozenError::CorrespondenceLost { node: i, distance });
                }
                p
            }
            NodeRecipe::TangentBand(band) => {
                let support = |slot| -> Result<&dyn Surface, FrozenError> {
                    let fid = resolve_face(slot)?;
                    Ok(brep.geometry.surfaces[topo.faces[fid].surface_index].as_ref())
                };
                let [a,b,c] = band.faces;
                let p = band.moved([support(a)?, support(b)?, support(c)?])
                    .ok_or(FrozenError::RecipeOutOfRange)?;
                let distance = (p-anchor).norm();
                if !distance.is_finite() || distance > MATCH_TOL {
                    return Err(FrozenError::CorrespondenceLost { node: i, distance });
                }
                p
            }
            NodeRecipe::PartialRim { vertex, .. } | NodeRecipe::TopoVertex { vertex }
                if plan.split_arc_layout.is_some()
                || plan.bore_stations.get(vertex as usize).is_some_and(Option::is_some)
                || topo.partial_turn.as_ref().is_some_and(|turn| {
                    // Only an intact strip chart preserves station order.
                    // After clipping, the same slot can name an unrelated
                    // station on a rebuild. Use geometric correspondence
                    // below for all topology vertices of a clipped sector.
                    !turn.strips.is_empty()
                        && ci.vertices.get(vertex as usize).is_some_and(|v| turn.stations.contains_key(v))
                }) => {
                let (_, q, _) = recipe.vertex_sample(brep, &ci)?;
                let distance = (q - anchor).norm();
                if !distance.is_finite() || distance > MATCH_TOL {
                    return Err(FrozenError::CorrespondenceLost { node: i, distance });
                }
                q
            }
            NodeRecipe::PartialRim { .. } => return Err(FrozenError::RecipeOutOfRange),
            NodeRecipe::TopoVertex { vertex }
                if plan.drill_stations.as_ref()
                    .and_then(|slots| slots.get(vertex as usize)).is_some_and(Option::is_some) => {
                // The branch and material coordinate were checked above.
                recipe.vertex_sample(brep, &ci)?.1
            }
            NodeRecipe::TopoVertex { vertex } => {
                let corner = plan.vertex_pairs.get(&vertex);
                let partner = plan.bore_ends.iter().find_map(|end| end.partner(vertex));
                let skip = corner.map(|pair| pair.split).or(partner);
                let (best, second_d2) = resolve_vertex(&anchor, skip);
                let (q, d2) = match best {
                    Some(hit) => hit,
                    // Nothing within tolerance: the perturbation moved the
                    // vertex too far. Recover the true nearest distance for
                    // the error (rare, off the hot path).
                    None => {
                        let nearest = ci
                            .vertices
                            .iter()
                            .map(|&vid| (topo.vertices[vid].point - anchor).norm_squared())
                            .fold(f64::INFINITY, f64::min);
                        return Err(FrozenError::CorrespondenceLost {
                            node: i,
                            distance: nearest.sqrt(),
                        });
                    }
                };
                // Ambiguous match: a second distinct vertex also inside the
                // tolerance (a near-tangency pair) could bind differently at
                // θ+h vs θ−h and silently corrupt the FD oracle. Refuse.
                // Require the same short edge and supporting surfaces
                // on rebuild, with the captured vertex uniquely nearest.
                if let Some(pair) = corner {
                    let same = junctions.as_ref().and_then(|m| m.get(&(vertex, pair.split)));
                    if same != Some(pair)
                        || topo.vertices[ci.vertices[vertex as usize]].point != q
                        || second_d2.is_finite()
                        || (topo.vertices[ci.vertices[pair.split as usize]].point - anchor)
                            .norm_squared() <= d2
                    {
                        return Err(FrozenError::CorrespondenceLost { node: i, distance: d2.sqrt() });
                    }
                } else if let Some(neighbor) = partner {
                    // The two vertices both survive. Their cap, seam and
                    // ordering were checked above. Require a unique nearest
                    // hit in the original slot and reject any third candidate.
                    if topo.vertices[ci.vertices[vertex as usize]].point != q
                        || second_d2.is_finite()
                        || (topo.vertices[ci.vertices[neighbor as usize]].point - anchor)
                            .norm_squared() <= d2
                    {
                        return Err(FrozenError::CorrespondenceLost { node: i, distance: d2.sqrt() });
                    }
                } else if second_d2 <= MATCH_TOL * MATCH_TOL && second_d2 > d2 {
                    return Err(FrozenError::CorrespondenceLost {
                        node: i,
                        distance: second_d2.sqrt(),
                    });
                }
                q
            }
            NodeRecipe::SurfaceUv { face, u, v } => {
                let uv = Point2::new(u, v);
                let face_id = resolve_face(face)?;
                let surface = brep.geometry.surfaces[topo.faces[face_id].surface_index].as_ref();
                let frame = plan
                    .face_frames
                    .get(face as usize)
                    .ok_or(FrozenError::RecipeOutOfRange)?;
                let uv = if plan.material_strips[face as usize] {
                    uv
                } else {
                    transport_uv(frame, surface, uv, &anchor)
                };
                let p = surface.evaluate(uv);
                // Verify EVERY node against its anchor, not just the slot's
                // first: a wrong face match that agrees near one sample but
                // diverges elsewhere (tangent surfaces, duplicated boolean
                // surface copies, a rebuilt surface with a different frame)
                // must error, not silently evaluate the wrong geometry.
                let d2 = (p - anchor).norm_squared();
                if d2 > MATCH_TOL * MATCH_TOL {
                    return Err(FrozenError::CorrespondenceLost {
                        node: i,
                        distance: d2.sqrt(),
                    });
                }
                p
            }
            NodeRecipe::Boundary { face_a, face_b, ua, ub, .. } => {
                let fa = resolve_face(face_a)?;
                let fb = resolve_face(face_b)?;
                let sa = brep.geometry.surfaces[topo.faces[fa].surface_index].as_ref();
                let sb = brep.geometry.surfaces[topo.faces[fb].surface_index].as_ref();
                // Move the branch anchor with the rim center, preserving
                // azimuth independently of axis sign, reference direction
                // and axial origin. The two implicit equations still set
                // the height and radius (including a moving cap).
                let a = &plan.face_frames[face_a as usize];
                let b = &plan.face_frames[face_b as usize];
                let rim = a.rim_axis(b).or_else(|| a.joint_axis(b, topo.material_rims || topo.drilled_chain.is_some()))
                    .map(|line| (line, sa))
                    .or_else(|| b.rim_axis(a).map(|line| (line, sb)));
                let branch = if let Some(((origin, axis), wall)) = rim {
                    let center = origin + axis * (anchor - origin).dot(axis);
                    let (o, d) = face_frame(wall).axis_line()
                        .ok_or(FrozenError::BoundarySolveFailed { node: i })?;
                    let moved = o + d * (center - o).dot(d);
                    if let Some((&y, id)) = plan.opening_directions.get(&face_a).map(|y| (y, fa))
                        .or_else(|| plan.opening_directions.get(&face_b).map(|y| (y, fb)))
                    {
                        let (_, new_y) = opening_meridian(brep, topo.faces[id].surface_index)
                            .ok_or(FrozenError::BoundarySolveFailed { node: i })?;
                        let r = anchor - center;
                        moved + new_y * r.dot(y) + d.cross(new_y) * r.dot(axis.cross(y))
                    } else {
                        anchor + (moved - center)
                    }
                } else {
                    anchor
                };
                let hit = refine_boundary_point(sa, sb, &branch)
                    .ok_or(FrozenError::BoundarySolveFailed { node: i })?;
                let p = material_cone_rim(brep, fa, fb, ua, ub).unwrap_or(hit);
                let d2 = (p - anchor).norm_squared();
                if d2 > MATCH_TOL * MATCH_TOL {
                    return Err(FrozenError::CorrespondenceLost {
                        node: i,
                        distance: d2.sqrt(),
                    });
                }
                p
            }
        };
        positions.push(p);
    }

    for sample in plan.rim_samples() {
        let s = sample?;
        // Rebuilding the sketch already evaluated its topological stations
        // at the new sweep. Keep those exact points as the replay oracle.
        // Low-density rails can lack any surface UV samples for this wall.
        if s.sweep_sign != 0 {
            continue;
        }
        let face = resolve_face(s.wall)?;
        let wall = brep.geometry.surfaces[topo.faces[face].surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let ends = s.ends.map(|i| positions[i]);
        if let Some(pair) = s.pair {
            let axis = *wall.axis.as_ref();
            let center = wall.center + axis * (ends[0] - wall.center).dot(axis);
            let [u, v] = ends.map(|p| p - center);
            if !pair.accepts(axis.dot(u.cross(v)).atan2(u.dot(v))) {
                return Err(FrozenError::UnsupportedFace {
                    reason: "split arc sampling changed, recapture the mesh",
                });
            }
        }
        let p = s.point(wall, ends);
        let distance = (p - plan.base_positions[s.node]).norm();
        // The helical midpoint is determined by the verified cap and
        // drill stations. Its tip can travel farther than MATCH_TOL.
        if !distance.is_finite() || (!s.helical && distance > MATCH_TOL) {
            return Err(FrozenError::CorrespondenceLost {
                node: s.node,
                distance,
            });
        }
        positions[s.node] = p;
    }
    for ray in plan.ring_rays() {
        let ray = ray?;
        let face = resolve_face(ray.face)?;
        let surface = brep.geometry.surfaces[topo.faces[face].surface_index].as_ref();
        let [a, b] = ray.ends.map(|i| invert_uv(surface, &positions[i]));
        let (a, b) = (a?, b?);
        if let ChartMotion::Divider(axis) = ray.chart {
            let gap = if axis == 0 { b.x - a.x } else { b.y - a.y };
            if !gap.is_finite() || gap <= 0. {
                return Err(FrozenError::UnsupportedFace {
                    reason: "divider lost ordered rim supports, recapture the mesh",
                });
            }
        }
        let da = a - ray.uv[0];
        let db = b - ray.uv[1];
        for sample in ray.samples(plan) {
            let (node, uv, weights) = sample?;
            let p = surface.evaluate(uv + ray.motion([da, db], weights));
            let distance = (p - plan.base_positions[node]).norm();
            if !distance.is_finite() || distance > MATCH_TOL {
                return Err(FrozenError::CorrespondenceLost { node, distance });
            }
            positions[node] = p;
        }
    }
    for ray in plan.cone_rays() {
        let s = ray?;
        let p = s.point(s.inputs.map(|i| positions[i]));
        let distance = (p - plan.base_positions[s.node]).norm();
        if !distance.is_finite() || distance > MATCH_TOL {
            return Err(FrozenError::CorrespondenceLost { node: s.node, distance });
        }
        positions[s.node] = p;
    }
    for sample in plan.rulings() {
        let (i, a, b, t) = sample?;
        positions[i] = positions[a] + (positions[b] - positions[a]) * t;
    }
    for sample in plan.disk_centers() {
        let (i, rim) = sample?;
        positions[i] = disk_mean(rim, &positions);
    }
    for sample in plan.cylinder_fans() {
        let (node, slot, rim) = sample?;
        let face = resolve_face(slot)?;
        let wall = brep.geometry.surfaces[topo.faces[face].surface_index]
            .as_any().downcast_ref::<CylinderSurface>()
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let point = cylinder_fan_point(wall, disk_mean(rim, &positions))?;
        let distance = (point - plan.base_positions[node]).norm();
        if !distance.is_finite() || distance > MATCH_TOL {
            return Err(FrozenError::CorrespondenceLost { node, distance });
        }
        positions[node] = point;
    }
    if let Some(roof) = topo.trimmed_patch {
        // Topological counts and nearest-entity matches can stay valid
        // while a moving rim passes the frozen inset. Check the actual
        // samples after all dependent rays have been reconstructed.
        let slot = face_match
            .iter()
            .find_map(|(&slot, &id)| (id == roof).then_some(slot))
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let face = &topo.faces[roof];
        let surface = brep.geometry.surfaces[face.surface_index].as_ref();
        check_graph_orientation(
            plan, &positions, slot, surface, face.orientation, face.inner_loops.len() > 1,
        )?;
    }
    Ok(FrozenMesh {
        positions,
        triangles: plan.triangles.clone(),
    })
}

// Only marked through-cut graphs have affine in-plane coordinates and
// straight natural boundaries. Projecting onto the oriented corner
// frame tests signed chart area without inverting a spline per point.
// The roof slope and rigid placement do not affect the sign.
fn check_graph_orientation(
    plan: &FrozenPlan,
    positions: &[Point3],
    slot: u32,
    surface: &dyn Surface,
    orientation: Orientation,
    check_normals: bool,
) -> Result<(), FrozenError> {
    let ((u0, u1), (v0, v1)) = surface.domain();
    let origin = surface.evaluate(Point2::new(u0, v0));
    let du = surface.evaluate(Point2::new(u1, v0)) - origin;
    let dv = surface.evaluate(Point2::new(u0, v1)) - origin;
    let axis = if orientation == Orientation::Reversed {
        dv.cross(du)
    } else {
        du.cross(dv)
    };
    if plan.triangle_faces.len() != plan.triangles.len() {
        return Err(FrozenError::RecipeOutOfRange);
    }
    let point = |i: u32| {
        positions.get(i as usize).copied().ok_or(FrozenError::RecipeOutOfRange)
    };
    // A thin web between independently sampled curved rims can have
    // positive chart area and still point away from a surface normal.
    // Recover the parameters by affine projection and evaluate each
    // normal once, including at the moving rim vertices.
    let mut normals = check_normals.then(|| vec![None; positions.len()]);
    for (triangle, &owner) in plan.triangle_faces.iter().enumerate() {
        if owner != slot {
            continue;
        }
        let [a, b, c] = plan.triangles[triangle];
        let p = point(a)?;
        let cross = (point(b)? - p).cross(point(c)? - p);
        let area = cross.dot(axis);
        if !area.is_finite() || area <= 0. {
            return Err(FrozenError::InvertedTriangle { triangle });
        }
        if let Some(normals) = &mut normals {
            for node in [a, b, c] {
                let i = node as usize;
                let normal = normals[i].get_or_insert_with(|| {
                    let r = positions[i] - origin;
                    let uv = Point2::new(
                        u0 + (u1 - u0) * r.dot(du) / du.norm_squared(),
                        v0 + (v1 - v0) * r.dot(dv) / dv.norm_squared(),
                    );
                    let n = *surface.normal(uv);
                    if orientation == Orientation::Reversed { -n } else { n }
                });
                let agreement = cross.dot(*normal);
                if !agreement.is_finite() || agreement <= 0. {
                    return Err(FrozenError::InvertedTriangle { triangle });
                }
            }
        }
    }
    Ok(())
}

/// Radially project the mean of a narrow fan onto its cylindrical wall.
/// The mean stays well away from the axis on a short arc. Reject a
/// collapsed or incompatible rim before normalizing its radial vector.
pub fn cylinder_fan_point<S: tang::Scalar>(
    wall: &CylinderSurface<S>,
    mean: tang::Point3<S>,
) -> Result<tang::Point3<S>, FrozenError> {
    let z = *wall.axis.as_ref();
    let foot = wall.center + z * (mean - wall.center).dot(z);
    let radial = mean - foot;
    let r = radial.norm();
    if !(wall.radius > S::ZERO && r > S::HALF * wall.radius && r < S::INFINITY) {
        return Err(FrozenError::RecipeOutOfRange);
    }
    Ok(foot + radial * (wall.radius / r))
}

impl FrozenPlan {
    /// Center, wall and ordered boundary nodes of each cylindrical fan.
    /// Evaluate centers last in forward mode and scatter them first in reverse.
    pub fn cylinder_fans(
        &self,
    ) -> impl Iterator<Item = Result<(usize, u32, &[usize]), FrozenError>> {
        self.nodes
            .iter()
            .enumerate()
            .filter_map(move |(i, recipe)| {
                let NodeRecipe::CylinderFan { face, ring, .. } = *recipe else {
                    return None;
                };
                let rim = self.cylinder_rims.get(ring as usize).filter(|rim| {
                    rim.len() >= 3
                        && rim.iter().all(|&j| {
                            !matches!(
                                self.nodes.get(j),
                                None | Some(NodeRecipe::CylinderFan { .. })
                            )
                        })
                });
                Some(
                    rim.map(|r| (i, face, r.as_slice()))
                        .ok_or(FrozenError::RecipeOutOfRange),
                )
            })
    }
}

/// Average the rim around a nearby point to limit roundoff after translation.
pub fn disk_mean(rim: &[usize], positions: &[Point3]) -> Point3 {
    let a = positions[rim[0]];
    a + rim
        .iter()
        .fold(Vec3::zeros(), |v, &j| v + (positions[j] - a))
        / rim.len() as f64
}

/// Mean first or second derivative of a disk's rim.
pub fn disk_mean_vector(rim: &[usize], values: &[Vec3]) -> Vec3 {
    rim.iter().fold(Vec3::zeros(), |v, &j| v + values[j]) / rim.len() as f64
}

/// Signed volume of a closed mesh via the divergence theorem (outward winding →
/// positive), generic over the scalar type. This is the single volume
/// integrator for the differentiable seam: the FD oracle evaluates it at
/// `f64` and the analytic side at `Dual<f64>` (velocity-seeded points), so
/// both sides of every FD-vs-analytic gate integrate with the same formula
/// by construction.
pub fn mesh_volume<S: tang::Scalar>(positions: &[tang::Point3<S>], triangles: &[[u32; 3]]) -> S {
    let Some(first) = triangles.first() else {
        return S::ZERO;
    };
    // A closed surface has zero net area vector. Choose a nearby
    // tetrahedron apex so large placement offsets cancel before products.
    let origin = positions[first[0] as usize];
    let mut six_v = S::ZERO;
    for t in triangles {
        let [a, b, c] = t.map(|i| positions[i as usize] - origin);
        six_v += a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
            + a.z * (b.x * c.y - b.y * c.x);
    }
    six_v / S::from_f64(6.0)
}

impl FrozenMesh {
    /// Signed volume via the divergence theorem (outward winding → positive).
    pub fn volume(&self) -> f64 {
        mesh_volume(&self.positions, &self.triangles)
    }

    /// Count of boundary (odd-parity) undirected edges. Zero for a
    /// watertight mesh.
    pub fn open_edge_count(&self) -> usize {
        let mut counts: HashMap<(u32, u32), i64> = HashMap::new();
        for t in &self.triangles {
            for (i, j) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                let key = (i.min(j), i.max(j));
                let delta = if i < j { 1 } else { -1 };
                *counts.entry(key).or_insert(0) += delta;
            }
        }
        counts.values().filter(|&&c| c != 0).count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidgrad_primitives::{make_cube, make_cylinder};

    #[test]
    fn convex_shell_guard_rejects_open_duplicate_and_reversed_triangles() {
        let mut plan = capture_plan(&make_cube(2., 3., 4.), &TessellationParams::default()).unwrap();
        check_box_shell(&plan).unwrap();
        let triangle = plan.triangles.pop().unwrap();
        assert!(check_box_shell(&plan).is_err());
        plan.triangles.push(plan.triangles[0]);
        assert!(check_box_shell(&plan).is_err());
        *plan.triangles.last_mut().unwrap() = [triangle[0], triangle[2], triangle[1]];
        assert!(check_box_shell(&plan).is_err());
    }

    #[test]
    fn cap_neighbors_require_one_absorbed_split_and_a_surviving_corner() {
        let corner = VertexPair {
            anchor: 0,
            split: 1,
            support: PairSupport::Planes([0, 1, 2]),
        };
        let cap = VertexPair {
            anchor: 2,
            split: 1,
            support: PairSupport::CapNeighbor { cap: 0, wall: 1 },
        };
        let edges = HashMap::from([((2, 1), cap)]);
        let nodes = [0, 2, 1].map(|vertex| NodeRecipe::TopoVertex { vertex });
        for (recipes, expected) in [
            (&nodes[..2], true),
            (&nodes[..], false),
            (&nodes[1..2], false),
            (&nodes[..1], false),
        ] {
            let mut pairs = HashMap::from([(0, corner)]);
            register_cap_neighbors(recipes, &edges, &mut pairs);
            assert_eq!(pairs.get(&2), expected.then_some(&cap));
        }

        let mut pairs = HashMap::from([(0, corner), (3, VertexPair {
            anchor: 3,
            split: 4,
            ..corner
        })]);
        let mut ambiguous = edges;
        ambiguous.insert((2, 4), VertexPair { split: 4, ..cap });
        let nodes = [0, 2, 3].map(|vertex| NodeRecipe::TopoVertex { vertex });
        register_cap_neighbors(&nodes, &ambiguous, &mut pairs);
        assert!(!pairs.contains_key(&2));
    }

    #[test]
    fn full_torus_has_no_pinned_seam_sample() {
        let ring = solidgrad_primitives::make_torus(10.0, 2.0, 32);
        let plan = capture_plan(&ring, &TessellationParams::default()).unwrap();
        // The 32-segment minimum becomes ceil(32*sqrt(2)/4)*4 on
        // each periodic axis. Both seams must weld without pinning.
        assert_eq!(plan.nodes.len(), 48 * 48);
        assert_eq!(plan.triangles.len(), 2 * 48 * 48);
        let exact = 2.0 * std::f64::consts::PI.powi(2) * 10.0 * 2.0_f64.powi(2);
        let angle = std::f64::consts::TAU / 32.0;
        let ratio = evaluate_plan(&ring, &plan).unwrap().volume() / exact;
        assert!(ratio > angle.sin() / angle && ratio < 1.0);
        assert!(plan.nodes.iter().all(|n| matches!(n, NodeRecipe::SurfaceUv { .. })));
        assert_eq!(evaluate_plan(&ring, &plan).unwrap().open_edge_count(), 0);
    }

    #[test]
    fn cube_plan_captures_topo_vertices() {
        let cube = make_cube(4.0, 3.0, 2.0);
        let plan = capture_plan(&cube, &TessellationParams::default()).unwrap();
        assert_eq!(plan.nodes.len(), 8, "cube has 8 shared corner nodes");
        assert_eq!(plan.triangles.len(), 12, "cube has 2 triangles per face");
        assert!(plan
            .nodes
            .iter()
            .all(|n| matches!(n, NodeRecipe::TopoVertex { .. })));
    }

    #[test]
    fn cube_plan_reevaluates_to_same_positions_and_volume() {
        let cube = make_cube(4.0, 3.0, 2.0);
        let plan = capture_plan(&cube, &TessellationParams::default()).unwrap();
        let mesh = evaluate_plan(&cube, &plan).unwrap();
        assert_eq!(mesh.open_edge_count(), 0, "cube mesh must be watertight");
        assert!((mesh.volume() - 24.0).abs() < 1e-12);

        // Rebuild with a perturbed height: same signature, moved positions.
        let cube2 = make_cube(4.0, 3.0, 2.0005);
        let mesh2 = evaluate_plan(&cube2, &plan).unwrap();
        assert!((mesh2.volume() - 4.0 * 3.0 * 2.0005).abs() < 1e-12);
    }

    #[test]
    fn signature_flags_topology_change() {
        let cube = make_cube(4.0, 3.0, 2.0);
        let plan = capture_plan(&cube, &TessellationParams::default()).unwrap();
        let cyl = make_cylinder(2.0, 5.0, 32);
        match evaluate_plan(&cyl, &plan) {
            Err(FrozenError::TopologyChanged { .. }) => {}
            other => panic!("expected TopologyChanged, got {other:?}"),
        }
    }

    #[test]
    fn circular_caps_share_the_wall_limit() {
        let cyl = make_cylinder(6., 15., 32);
        for n in [384, 512, 513, 768] {
            let params = TessellationParams::from_segments(n);
            let plan = capture_plan(&cyl, &params).unwrap();
            let mesh = evaluate_plan(&cyl, &plan).unwrap();
            assert_eq!(mesh.open_edge_count(), 0, "request {n}");
            assert_eq!(mesh.triangles.len(), 4 * n.min(512) as usize);
        }
    }

    #[test]
    fn cylinder_plan_is_watertight_and_frozen() {
        let params = TessellationParams {
            circle_segments: 24,
            height_segments: 4,
            ..Default::default()
        };
        let cyl = make_cylinder(5.0, 8.0, 24);
        let plan = capture_plan(&cyl, &params).unwrap();
        let mesh = evaluate_plan(&cyl, &plan).unwrap();
        assert_eq!(
            mesh.open_edge_count(),
            0,
            "frozen cylinder mesh must be watertight"
        );
        // Interior lateral samples exist (height_segments > 1).
        let interior = plan
            .nodes
            .iter()
            .filter(|n| matches!(n, NodeRecipe::Ruling { .. }))
            .count();
        assert_eq!(interior, 24 * 3);

        // Volume of the frozen mesh matches the inscribed prism closed form.
        let n = 24.0_f64;
        let expected = 0.5 * n * (2.0 * std::f64::consts::PI / n).sin() * 25.0 * 8.0;
        assert!(
            (mesh.volume() - expected).abs() / expected < 1e-9,
            "volume {} vs expected {}",
            mesh.volume(),
            expected
        );

        // Re-evaluating at a perturbed radius keeps the pattern frozen and
        // scales the volume exactly like the closed form.
        let cyl2 = make_cylinder(5.0 + 1e-4, 8.0, 24);
        let mesh2 = evaluate_plan(&cyl2, &plan).unwrap();
        let expected2 =
            0.5 * n * (2.0 * std::f64::consts::PI / n).sin() * (5.0001_f64).powi(2) * 8.0;
        assert!(
            (mesh2.volume() - expected2).abs() / expected2 < 1e-9,
            "volume {} vs expected {}",
            mesh2.volume(),
            expected2
        );
        assert_eq!(mesh2.open_edge_count(), 0);
    }

    #[test]
    fn transport_uv_survives_reframed_cylinder_and_sphere() {
        // The scenario frame transport exists for: the same geometric
        // surface rebuilt with a different frame (flipped axis, rotated
        // ref_dir, center slid along the axis — the fillet kernel does all
        // three between builds). Transporting a capture-time (u, v) must
        // land the *rebuilt* surface's evaluate on the same material point.
        // This also pins the frame convention: both sides reconstruct with
        // y = axis × ref_dir, matching CylinderSurface/SphereSurface::y_dir.
        use solidgrad_math::Dir3;

        let axis = Vec3::new(0.3, -0.4, 0.85).normalize();
        let ref_dir = axis.cross(Vec3::new(0.0, 0.0, 1.0)).normalize();
        let y = axis.cross(ref_dir);
        let cyl = CylinderSurface {
            center: Point3::new(1.0, 2.0, 3.0),
            axis: Dir3::new_normalize(axis),
            ref_dir: Dir3::new_normalize(ref_dir),
            radius: 2.5,
        };
        // Same cylinder: axis flipped, ref_dir rotated 0.7 rad about the
        // axis, center slid 1.7 along it.
        let phi = 0.7_f64;
        let cyl2 = CylinderSurface {
            center: cyl.center + axis * 1.7,
            axis: Dir3::new_normalize(-axis),
            ref_dir: Dir3::new_normalize(ref_dir * phi.cos() + y * phi.sin()),
            radius: 2.5,
        };
        let frame = face_frame(&cyl);
        for &(u, v) in &[(0.0, 0.0), (1.1, 4.0), (5.9, -2.5)] {
            let uv = Point2::new(u, v);
            let p = CylinderSurface::evaluate(&cyl, uv);
            let uv2 = transport_uv(&frame, &cyl2, uv, &p);
            let p2 = CylinderSurface::evaluate(&cyl2, uv2);
            assert!(
                (p2 - p).norm() < 1e-12,
                "cylinder ({u}, {v}): {p:?} vs {p2:?}"
            );
        }

        let sph = SphereSurface {
            center: Point3::new(-2.0, 0.5, 4.0),
            radius: 1.5,
            ref_dir: Dir3::new_normalize(ref_dir),
            axis: Dir3::new_normalize(axis),
        };
        // Same sphere under a completely different orthonormal frame.
        let axis2 = Vec3::new(0.9, 0.1, -0.3).normalize();
        let ref2 = axis2.cross(Vec3::new(0.0, 1.0, 0.0)).normalize();
        let sph2 = SphereSurface {
            center: sph.center,
            radius: 1.5,
            ref_dir: Dir3::new_normalize(ref2),
            axis: Dir3::new_normalize(axis2),
        };
        let frame = face_frame(&sph);
        for &(u, v) in &[(0.2, 0.3), (2.8, -1.1), (4.4, 1.4)] {
            let uv = Point2::new(u, v);
            let p = SphereSurface::evaluate(&sph, uv);
            let uv2 = transport_uv(&frame, &sph2, uv, &p);
            let p2 = SphereSurface::evaluate(&sph2, uv2);
            assert!(
                (p2 - p).norm() < 1e-12,
                "sphere ({u}, {v}): {p:?} vs {p2:?}"
            );
        }
    }

    #[test]
    fn transport_uv_survives_reframed_cone_and_torus() {
        // M7: the cone/torus analogues of the cylinder/sphere transport
        // test. Same geometric surface, rebuilt with a rotated ref_dir
        // (cone: apex/axis intrinsic, so only ref_dir can differ) and, for
        // the torus, a flipped axis as well (the torus is symmetric under
        // axis → −axis with v → −v). Transported (u, v) must land the
        // rebuilt surface's own evaluate on the same material point.
        use solidgrad_geom::{ConeSurface, TorusSurface};
        use solidgrad_math::Dir3;

        let axis = Vec3::new(0.3, -0.4, 0.85).normalize();
        let ref_dir = axis.cross(Vec3::new(0.0, 0.0, 1.0)).normalize();
        let y = axis.cross(ref_dir);

        // --- Cone: rotate ref_dir 1.3 rad about the (intrinsic) axis. ---
        let cone = ConeSurface {
            apex: Point3::new(0.5, -1.0, 2.0),
            axis: Dir3::new_normalize(axis),
            ref_dir: Dir3::new_normalize(ref_dir),
            half_angle: 0.35,
        };
        let psi = 1.3_f64;
        let cone2 = ConeSurface {
            apex: cone.apex,
            axis: Dir3::new_normalize(axis),
            ref_dir: Dir3::new_normalize(ref_dir * psi.cos() + y * psi.sin()),
            half_angle: 0.35,
        };
        let frame = face_frame(&cone);
        for &(u, v) in &[(0.0, 1.0), (1.1, 4.0), (5.9, 2.5)] {
            let uv = Point2::new(u, v);
            let p = ConeSurface::evaluate(&cone, uv);
            let uv2 = transport_uv(&frame, &cone2, uv, &p);
            let p2 = ConeSurface::evaluate(&cone2, uv2);
            assert!((p2 - p).norm() < 1e-12, "cone ({u}, {v}): {p:?} vs {p2:?}");
        }

        // --- Torus: flip axis AND rotate ref_dir. ---
        let torus = TorusSurface {
            center: Point3::new(-1.0, 2.0, 0.5),
            axis: Dir3::new_normalize(axis),
            ref_dir: Dir3::new_normalize(ref_dir),
            major_radius: 6.0,
            minor_radius: 1.5,
        };
        let phi = 0.9_f64;
        let torus2 = TorusSurface {
            center: torus.center,
            axis: Dir3::new_normalize(-axis),
            ref_dir: Dir3::new_normalize(ref_dir * phi.cos() + y * phi.sin()),
            major_radius: 6.0,
            minor_radius: 1.5,
        };
        let frame = face_frame(&torus);
        for &(u, v) in &[(0.0, 0.0), (1.1, 2.2), (3.4, 5.1), (5.9, 0.7)] {
            let uv = Point2::new(u, v);
            let p = TorusSurface::evaluate(&torus, uv);
            let uv2 = transport_uv(&frame, &torus2, uv, &p);
            let p2 = TorusSurface::evaluate(&torus2, uv2);
            assert!((p2 - p).norm() < 1e-12, "torus ({u}, {v}): {p:?} vs {p2:?}");
        }
    }
}
