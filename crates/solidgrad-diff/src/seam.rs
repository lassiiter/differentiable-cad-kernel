//! Assembly of the seam: per-node positions and velocities for a frozen
//! plan, plus dual-valued quantities of interest built on top of them.

use std::collections::{BTreeSet, HashMap};

use tang::Dual;
use solidgrad_math::{Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_tessellate::frozen::{
    canonical_index, invert_uv, mesh_volume, refine_boundary_point, signature_with_index,
    FrozenError, FrozenPlan, NodeRecipe,
};
use solidgrad_topo::VertexId;

use crate::implicit::tangency_rows_with_plane_seeds;
use crate::{
    constraint_row, lift_surface, solve_vertex_velocity, surface_residual, ConstraintRow,
    DiffError, ParamSeeding,
};

/// Incidence tolerance (mm) for treating a topology vertex as lying on a
/// surface. Must sit above the placement error of boolean/trim vertices on
/// their defining surfaces (analytic intersections are ~machine precision;
/// sampled-fallback intersections can be off by ~1e-6 mm — a missed
/// incidence silently *loses* a constraint, so the tolerance errs high) and
/// far below feature separation.
const INCIDENCE_TOL: f64 = 1e-4;

/// Tolerance (mm) for the structural capture-time-B-rep check: every
/// resolved node must land on the plan's recorded base position.
pub(crate) const ANCHOR_TOL: f64 = 1e-3;

/// A frozen mesh with first-order sensitivities: node `i` of `positions`
/// corresponds to node `i` of `velocities` (dx/dθ).
#[derive(Debug, Clone)]
pub struct SeamMesh {
    /// Node positions x(θ).
    pub positions: Vec<Point3>,
    /// Node velocities dx/dθ.
    pub velocities: Vec<Vec3>,
    /// Frozen connectivity (copied from the plan).
    pub triangles: Vec<[u32; 3]>,
    /// Recipes (copied from the plan) so callers can select node classes
    /// (e.g. rim vertices vs interior surface samples) in their gates.
    pub recipes: Vec<NodeRecipe>,
}

/// Enforce the seam's capture-time-B-rep contract and return the canonical
/// index: topology signature match plus plan-shape sanity. Shared by the
/// forward pass and the reverse-mode pullback so both enforce identical
/// preconditions.
pub(crate) fn checked_index(
    brep: &BRepSolid,
    plan: &FrozenPlan,
) -> Result<solidgrad_tessellate::frozen::CanonicalIndex, DiffError> {
    let ci = primal_index(brep, plan)?;
    if brep.topology.arc_endpoint_contact {
        return Err(DiffError::ArcEndpointContact);
    }
    Ok(ci)
}

// Primal normals and same-state replay remain defined at contact.
pub(crate) fn primal_index(
    brep: &BRepSolid,
    plan: &FrozenPlan,
) -> Result<solidgrad_tessellate::frozen::CanonicalIndex, DiffError> {
    let ci = canonical_index(brep);
    let actual = signature_with_index(brep, &ci);
    if actual != plan.signature {
        return Err(FrozenError::TopologyChanged {
            expected: plan.signature,
            actual,
        }
        .into());
    }
    if plan.base_positions.len() != plan.nodes.len() {
        return Err(FrozenError::RecipeOutOfRange.into());
    }
    Ok(ci)
}

/// Trimmed-face axis-aligned bounding box used to prevent distant coplanar or
/// coaxial surfaces from injecting spurious infinite-surface constraints.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FaceAabb {
    min: Point3,
    max: Point3,
}

impl FaceAabb {
    fn unbounded() -> Self {
        Self {
            min: Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
            max: Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        }
    }

    fn contains_padded(&self, p: &Point3, pad: f64) -> bool {
        p.x >= self.min.x - pad
            && p.x <= self.max.x + pad
            && p.y >= self.min.y - pad
            && p.y <= self.max.y + pad
            && p.z >= self.min.z - pad
            && p.z <= self.max.z + pad
    }
}

/// Compute a conservative 3D AABB of a trimmed face from its loop vertices and
/// analytic surface geometry.
fn face_aabb(brep: &BRepSolid, face_id: solidgrad_topo::FaceId) -> FaceAabb {
    use solidgrad_geom::{
        BilinearSurface, ConeSurface, CylinderSurface, SphereSurface, SurfaceKind, TorusSurface,
    };
    use solidgrad_nurbs::BSplineSurface;
    let topo = &brep.topology;
    let face = &topo.faces[face_id];
    let surface = brep.geometry.surfaces[face.surface_index].as_ref();

    let mut pts: Vec<Point3> = Vec::new();
    let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
    for loop_id in loops {
        for he in topo.loop_half_edges(loop_id) {
            pts.push(topo.vertices[topo.half_edges[he].origin].point);
        }
    }

    let pts_aabb = |ps: &[Point3]| -> FaceAabb {
        let mut min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for p in ps {
            min.x = min.x.min(p.x);
            min.y = min.y.min(p.y);
            min.z = min.z.min(p.z);
            max.x = max.x.max(p.x);
            max.y = max.y.max(p.y);
            max.z = max.z.max(p.z);
        }
        FaceAabb { min, max }
    };

    match surface.surface_type() {
        SurfaceKind::Plane => {
            if pts.len() >= 3 {
                pts_aabb(&pts)
            } else {
                // Degenerate circular cap (1 or 2 seam vertices): cannot bound
                // by loop vertices alone without the adjacent wall's radius.
                FaceAabb::unbounded()
            }
        }
        SurfaceKind::Cylinder => {
            if let Some(c) = surface.as_any().downcast_ref::<CylinderSurface>() {
                if pts.is_empty() {
                    return FaceAabb::unbounded();
                }
                let a = *c.axis.as_ref();
                let mut t_min = f64::INFINITY;
                let mut t_max = f64::NEG_INFINITY;
                for p in &pts {
                    let t = (*p - c.center).dot(a);
                    t_min = t_min.min(t);
                    t_max = t_max.max(t);
                }
                let p0 = c.center + a * t_min;
                let p1 = c.center + a * t_max;
                let rx = c.radius * (1.0 - a.x * a.x).max(0.0).sqrt();
                let ry = c.radius * (1.0 - a.y * a.y).max(0.0).sqrt();
                let rz = c.radius * (1.0 - a.z * a.z).max(0.0).sqrt();
                FaceAabb {
                    min: Point3::new(p0.x.min(p1.x) - rx, p0.y.min(p1.y) - ry, p0.z.min(p1.z) - rz),
                    max: Point3::new(p0.x.max(p1.x) + rx, p0.y.max(p1.y) + ry, p0.z.max(p1.z) + rz),
                }
            } else {
                FaceAabb::unbounded()
            }
        }
        SurfaceKind::Cone => {
            if let Some(c) = surface.as_any().downcast_ref::<ConeSurface>() {
                if pts.is_empty() {
                    return FaceAabb::unbounded();
                }
                let a = *c.axis.as_ref();
                let mut t_min = f64::INFINITY;
                let mut t_max = f64::NEG_INFINITY;
                let mut r_max = 0.0_f64;
                for p in &pts {
                    let d = *p - c.apex;
                    let t = d.dot(a);
                    t_min = t_min.min(t);
                    t_max = t_max.max(t);
                    r_max = r_max.max((d - a * t).norm());
                }
                r_max = r_max.max(t_min.abs().max(t_max.abs()) * c.half_angle.tan());
                let p0 = c.apex + a * t_min;
                let p1 = c.apex + a * t_max;
                let rx = r_max * (1.0 - a.x * a.x).max(0.0).sqrt();
                let ry = r_max * (1.0 - a.y * a.y).max(0.0).sqrt();
                let rz = r_max * (1.0 - a.z * a.z).max(0.0).sqrt();
                FaceAabb {
                    min: Point3::new(p0.x.min(p1.x) - rx, p0.y.min(p1.y) - ry, p0.z.min(p1.z) - rz),
                    max: Point3::new(p0.x.max(p1.x) + rx, p0.y.max(p1.y) + ry, p0.z.max(p1.z) + rz),
                }
            } else {
                FaceAabb::unbounded()
            }
        }
        SurfaceKind::Sphere => {
            if let Some(s) = surface.as_any().downcast_ref::<SphereSurface>() {
                let r = s.radius;
                FaceAabb {
                    min: Point3::new(s.center.x - r, s.center.y - r, s.center.z - r),
                    max: Point3::new(s.center.x + r, s.center.y + r, s.center.z + r),
                }
            } else {
                FaceAabb::unbounded()
            }
        }
        SurfaceKind::Torus => {
            if let Some(t) = surface.as_any().downcast_ref::<TorusSurface>() {
                let r = t.major_radius + t.minor_radius;
                FaceAabb {
                    min: Point3::new(t.center.x - r, t.center.y - r, t.center.z - r),
                    max: Point3::new(t.center.x + r, t.center.y + r, t.center.z + r),
                }
            } else {
                FaceAabb::unbounded()
            }
        }
        SurfaceKind::Bilinear => {
            if let Some(b) = surface.as_any().downcast_ref::<BilinearSurface>() {
                pts_aabb(&[b.p00, b.p10, b.p01, b.p11])
            } else if !pts.is_empty() {
                pts_aabb(&pts)
            } else {
                FaceAabb::unbounded()
            }
        }
        SurfaceKind::BSpline => {
            if let Some(r) = surface
                .as_any()
                .downcast_ref::<solidgrad_nurbs::NurbsSurface>()
            {
                if r.control_points
                    .iter()
                    .all(|p| p.weight.is_finite() && p.weight > 0.)
                {
                    pts_aabb(&r.control_points.iter().map(|p| p.point).collect::<Vec<_>>())
                } else {
                    FaceAabb::unbounded()
                }
            } else if let Some(bs) = surface.as_any().downcast_ref::<BSplineSurface>() {
                if !bs.control_points.is_empty() {
                    pts_aabb(&bs.control_points)
                } else {
                    FaceAabb::unbounded()
                }
            } else if !pts.is_empty() {
                pts_aabb(&pts)
            } else {
                FaceAabb::unbounded()
            }
        }
    }
}

/// Characteristic bounding-box diagonal of the solid (combining topology
/// vertices AND analytic surface extents so 1-vertex solids like a Torus or
/// 2-vertex Cylinders report their true geometric scale rather than 0).
pub(crate) fn solid_bbox_diag(brep: &BRepSolid) -> f64 {
    use solidgrad_geom::{CylinderSurface, SphereSurface, SurfaceKind, TorusSurface};
    let mut min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut any = false;
    let mut geom_scale = 0.0_f64;
    for (_, v) in &brep.topology.vertices {
        any = true;
        min.x = min.x.min(v.point.x);
        min.y = min.y.min(v.point.y);
        min.z = min.z.min(v.point.z);
        max.x = max.x.max(v.point.x);
        max.y = max.y.max(v.point.y);
        max.z = max.z.max(v.point.z);
    }
    for s in &brep.geometry.surfaces {
        match s.surface_type() {
            SurfaceKind::Sphere => {
                if let Some(sp) = s.as_any().downcast_ref::<SphereSurface>() {
                    geom_scale = geom_scale.max(2.0 * sp.radius);
                }
            }
            SurfaceKind::Torus => {
                if let Some(t) = s.as_any().downcast_ref::<TorusSurface>() {
                    geom_scale = geom_scale.max(2.0 * (t.major_radius + t.minor_radius));
                }
            }
            SurfaceKind::Cylinder => {
                if let Some(c) = s.as_any().downcast_ref::<CylinderSurface>() {
                    geom_scale = geom_scale.max(2.0 * c.radius);
                }
            }
            _ => {}
        }
    }
    let vert_diag = if any { (max - min).norm() } else { 0.0 };
    vert_diag.max(geom_scale).max(1e-6)
}

/// A sketch arc lies on one side of the chord through its endpoints.
/// An infinite cylinder can pass within incidence tolerance of a vertex
/// just past a tangency, even though the trim ends well before it.
/// Only use this bound for a marked, intact pair of extrusion rails.
fn sketch_chord(brep: &BRepSolid, face: &solidgrad_topo::Face) -> Option<(Point3, Vec3)> {
    let n = face.sketch_arc_steps?;
    let t = &brep.topology;
    if n < 2 || !face.inner_loops.is_empty() || t.loop_len(face.outer_loop) != 2 * (n + 1) {
        return None;
    }
    let c = brep.geometry.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<solidgrad_geom::CylinderSurface>()?;
    let axis = *c.axis.as_ref();
    let mut ring: Vec<_> = t
        .loop_half_edges(face.outer_loop)
        .map(|h| t.vertices[t.half_edges[h].origin].point)
        .collect();
    let start = (0..ring.len()).find(|&i| {
        let d = ring[(i + 1) % ring.len()] - ring[i];
        d.cross(axis).norm() < 1e-9 && d.norm() > 1e-9
    })?;
    ring.rotate_left((start + 1) % (2 * (n + 1)));
    let a = ring[0];
    let normal = (ring[n] - a).cross(axis);
    if normal.norm() < 1e-9 {
        return None;
    }
    let normal = normal.normalize();
    let inside = if (ring[1] - a).dot(normal) > 0.0 {
        normal
    } else {
        -normal
    };
    let lift = ring[2 * n + 1] - a;
    for i in 0..=n {
        let q = ring[i];
        if (ring[2 * n + 1 - i] - q - lift).norm() > 1e-8
            || (q - a).dot(axis).abs() > 1e-8
            || ((q - c.center).cross(axis).norm() - c.radius).abs() > 1e-8
            || (i > 0 && i < n && (q - a).dot(inside) <= 1e-9)
        {
            return None;
        }
    }
    Some((a, inside))
}

/// A plane next to a cylindrical blend can inherit the blend's entire
/// bounding box. Bound it along the wall as well. Every outer edge must
/// be a straight intersection (two transverse planes, or an axial
/// generator of a cylinder). Otherwise the wire could bulge beyond
/// the vertex extrema. Inner loops cannot enlarge the outer interval.
fn wall_interval(brep: &BRepSolid, face: &solidgrad_topo::Face) -> Option<(Point3, Vec3, f64)> {
    use solidgrad_geom::{CylinderSurface, Plane};
    let t = &brep.topology;
    let surface = |idx: usize| brep.geometry.surfaces[idx].as_any();
    let plane = surface(face.surface_index).downcast_ref::<Plane>()?;
    let n = *plane.normal_dir.as_ref();
    let mut along = None;
    for h in t.loop_half_edges(face.outer_loop) {
        let twin = t.half_edges[h].twin?;
        let peer = &t.half_edges[twin];
        if peer.twin != Some(h)
            || t.half_edge_dest_opt(h)? != peer.origin
            || t.half_edge_dest_opt(twin)? != t.half_edges[h].origin
        {
            return None;
        }
        let other = surface(t.faces[t.loops[peer.loop_id?].face?].surface_index);
        let a = t.vertices[t.half_edges[h].origin].point;
        let b = t.vertices[peer.origin].point;
        if (a - plane.origin).dot(n).abs() > 1e-9 {
            return None;
        }
        if let Some(p) = other.downcast_ref::<Plane>() {
            if p.normal_dir.as_ref().cross(n).norm() < 1e-9
                || [a, b]
                    .iter()
                    .any(|&x| (x - p.origin).dot(*p.normal_dir.as_ref()).abs() > 1e-9)
            {
                return None;
            }
        } else {
            let c = other.downcast_ref::<CylinderSurface>()?;
            let axis = *c.axis.as_ref();
            if n.dot(axis).abs() > 1e-10
                || (b - a).cross(axis).norm() > 1e-9
                || ((a - c.center).cross(axis).norm() - c.radius).abs() > 1e-9
            {
                return None;
            }
            if ((c.center - plane.origin).dot(n).abs() - c.radius).abs() < 1e-9 {
                along = Some(n.cross(axis).normalize());
            }
        }
    }
    let dir = along?;
    let base = t.vertices[t.half_edges[t.loops[face.outer_loop].half_edge].origin].point;
    let (mut lo, mut hi) = (0_f64, 0_f64);
    for h in t.loop_half_edges(face.outer_loop) {
        let x = (t.vertices[t.half_edges[h].origin].point - base).dot(dir);
        lo = lo.min(x);
        hi = hi.max(x);
    }
    (hi > lo).then_some((base + dir * lo, dir, hi - lo))
}

/// Adjacency and referenced-surface context for implicit vertex
/// differentiation, built once per evaluation.
pub(crate) struct IncidenceContext {
    /// Adjacent surface indices per topology vertex (distinct only).
    pub adjacent: HashMap<VertexId, BTreeSet<usize>>,
    /// Referenced surfaces outside the optional spatial index.
    pub referenced: BTreeSet<usize>,
    /// Conservative z intervals for large sets of small swept patches.
    patch_slabs: HashMap<i64, Vec<usize>>,
    slab_width: f64,
    /// Conservative trimmed-face AABBs per referenced surface index.
    pub surface_aabbs: HashMap<usize, Vec<FaceAabb>>,
    /// (Anchor, inward direction, span) on a single trimmed face.
    /// A sketch arc has one chord boundary and an infinite span.
    trim_bounds: HashMap<usize, (Point3, Vec3, f64)>,
    /// Scale-aware geometric incidence tolerance.
    pub incidence_tol: f64,
}

pub(crate) fn incidence_context(
    brep: &BRepSolid,
    faces: &[solidgrad_topo::FaceId],
) -> IncidenceContext {
    let topo = &brep.topology;
    let mut adjacent: HashMap<VertexId, BTreeSet<usize>> = HashMap::new();
    let mut referenced: BTreeSet<usize> = BTreeSet::new();
    let mut surface_aabbs: HashMap<usize, Vec<FaceAabb>> = HashMap::new();
    let mut face_boxes: Vec<(solidgrad_topo::FaceId, usize, FaceAabb)> =
        Vec::with_capacity(faces.len());
    let mut vertex_curved_boxes: HashMap<VertexId, Vec<FaceAabb>> = HashMap::new();
    for &face_id in faces {
        let face = &topo.faces[face_id];
        referenced.insert(face.surface_index);
        let aabb = face_aabb(brep, face_id);
        // A complete bilinear patch can twist, but its four boundary
        // segments are straight. Extending a neighboring planar face to
        // include the whole patch can make its infinite plane constrain a
        // different ring on a fine sweep.
        let surface = brep.geometry.surfaces[face.surface_index].as_ref();
        let is_curved = match surface.surface_type() {
            solidgrad_geom::SurfaceKind::Plane => false,
            solidgrad_geom::SurfaceKind::Bilinear => {
                let patch = surface.as_any().downcast_ref::<solidgrad_geom::BilinearSurface>();
                !patch.is_some_and(|b| {
                    face.inner_loops.is_empty() && topo.loop_len(face.outer_loop) == 4
                        && topo.loop_half_edges(face.outer_loop).all(|he| {
                            let p = topo.vertices[topo.half_edges[he].origin].point;
                            [b.p00, b.p10, b.p01, b.p11].contains(&p)
                        })
                })
            }
            _ => true,
        };
        face_boxes.push((face_id, face.surface_index, aabb));
        let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
        for loop_id in loops {
            for he in topo.loop_half_edges(loop_id) {
                let vid = topo.half_edges[he].origin;
                adjacent.entry(vid).or_default().insert(face.surface_index);
                if is_curved {
                    vertex_curved_boxes.entry(vid).or_default().push(aabb);
                }
            }
        }
    }
    // A planar face bounded by a curved trim arc may bulge past the AABB of its
    // discrete chord vertices; union in the AABB of any adjacent curved face
    // sharing a loop vertex so curved rim vertices are never clipped, while
    // disjoint purely planar pads keep their exact tight polygon AABBs.
    for (face_id, sidx, mut aabb) in face_boxes {
        if brep.geometry.surfaces[sidx].surface_type() == solidgrad_geom::SurfaceKind::Plane {
            let face = &topo.faces[face_id];
            let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
            for loop_id in loops {
                for he in topo.loop_half_edges(loop_id) {
                    let vid = topo.half_edges[he].origin;
                    if let Some(cboxes) = vertex_curved_boxes.get(&vid) {
                        for cb in cboxes {
                            aabb.min.x = aabb.min.x.min(cb.min.x);
                            aabb.min.y = aabb.min.y.min(cb.min.y);
                            aabb.min.z = aabb.min.z.min(cb.min.z);
                            aabb.max.x = aabb.max.x.max(cb.max.x);
                            aabb.max.y = aabb.max.y.max(cb.max.y);
                            aabb.max.z = aabb.max.z.max(cb.max.z);
                        }
                    }
                }
            }
        }
        surface_aabbs.entry(sidx).or_default().push(aabb);
    }
    // A slot through a hollow cylinder splits its planar tool wall
    // at the cavity heights and the inner radius. A seam shared by
    // two pieces of this same plane extends a real corner to the other
    // rim. Its far end needs the defining support of the near corner,
    // even though it lies beyond the trimmed face's bounding box.
    let plane = |i: usize| {
        brep.geometry.surfaces[i]
            .as_any()
            .downcast_ref::<solidgrad_geom::Plane>()
    };
    let cylinder = |i: usize| {
        brep.geometry.surfaces[i]
            .as_any()
            .downcast_ref::<solidgrad_geom::CylinderSurface>()
    };
    let mut extensions = Vec::new();
    for (h, e) in &topo.half_edges {
        let Some(k) = e.twin else { continue };
        let peer = &topo.half_edges[k];
        let support = |l| topo.loops[l].face.map(|f| topo.faces[f].surface_index);
        let Some(id) = e.loop_id.and_then(support) else {
            continue;
        };
        if peer.loop_id.and_then(support) != Some(id) {
            continue;
        }
        let Some(side) = plane(id) else { continue };
        let (u, v) = (e.origin, peer.origin);
        let (Some(end), Some(corner)) = (adjacent.get(&u), adjacent.get(&v)) else {
            continue;
        };
        if end.len() != 2 || corner.len() != 3 {
            continue;
        }
        let Some(&c) = corner.iter().find(|&&i| cylinder(i).is_some()) else {
            continue;
        };
        let Some(&z) = corner.iter().find(|&&i| i != id && plane(i).is_some()) else {
            continue;
        };
        let cyl = cylinder(c).unwrap();
        let axis = *cyl.axis.as_ref();
        let n = *side.normal_dir.as_ref();
        let p = topo.vertices[u].point;
        let q = topo.vertices[v].point;
        if (p - q).norm() < 1e-8 {
            continue;
        }
        let Some(&support) = end.iter().find(|&&i| i != id) else {
            continue;
        };
        let tool = plane(z).unwrap();
        let m = *tool.normal_dir.as_ref();
        // A planar cutter may subdivide a stock cap beyond the end
        // of the cut. The far vertex slides on the stock edge with the
        // intersection of the cap, outer wall and extended cutter plane.
        // Only follow a reciprocal seam between distinct cap faces to
        // a transverse plane/cylinder corner, never a nearby free point.
        if n.cross(axis).norm() < 1e-10 {
            let Some(outer) = plane(support) else {
                continue;
            };
            let w = *outer.normal_dir.as_ref();
            let radial = (q - cyl.center).cross(axis);
            if peer.twin == Some(h)
                && topo.half_edge_dest_opt(h) == Some(v)
                && topo.half_edge_dest_opt(k) == Some(u)
                && e.loop_id.and_then(|l| topo.loops[l].face)
                    != peer.loop_id.and_then(|l| topo.loops[l].face)
                && m.dot(axis).abs() < 1e-10
                && w.dot(axis).abs() < 1e-10
                && n.dot(w.cross(m)).abs() > 1e-8
                && (radial.norm() - cyl.radius).abs() < 1e-8
                && radial.dot(m).abs() > 1e-8
                && (p - outer.origin).dot(w).abs() < 1e-8
                && [p, q].iter().all(|&x| {
                    (x - side.origin).dot(n).abs() < 1e-8 && (x - tool.origin).dot(m).abs() < 1e-8
                })
            {
                extensions.push((u, z));
            }
            continue;
        }
        if n.dot(axis).abs() > 1e-10 || m.cross(axis).norm() > 1e-10 {
            continue;
        }
        if let Some(cap) = plane(support) {
            // The inner generator reaches the outer cap. At tangency
            // its normal supplies no independent constraint.
            let radial = (p - cylinder(c).unwrap().center).cross(axis);
            if cap.normal_dir.as_ref().cross(axis).norm() < 1e-10
                && (p - q).cross(axis).norm() < 1e-8
                && (radial.norm() - cylinder(c).unwrap().radius).abs() < 1e-8
                && radial.dot(n).abs() > 1e-8
            {
                extensions.push((u, c));
            }
            // A blind bore also splits a planar stock wall at its
            // floor. The far end of the split lies on a transverse
            // stock wall outside the floor's trimmed bounding box.
            // Only extend the floor along its actual trace on the side.
            let other = *cap.normal_dir.as_ref();
            if other.dot(axis).abs() < 1e-10
                && other.cross(n).norm() > 1e-8
                && (p - q).dot(axis).abs() < 1e-8
                && (p - q).dot(n).abs() < 1e-8
            {
                extensions.push((u, z));
            }
        } else if let Some(wall) = cylinder(support) {
            // The inner cap's trace continues to the coaxial outer wall.
            if (p - q).dot(axis).abs() < 1e-8
                && wall.axis.as_ref().cross(axis).norm() < 1e-10
                && (wall.center - cylinder(c).unwrap().center)
                    .cross(axis)
                    .norm()
                    < 1e-8
                && (wall.radius - cylinder(c).unwrap().radius).abs() > 1e-8
            {
                extensions.push((u, z));
            }
        }
    }
    for (v, i) in extensions {
        adjacent.entry(v).or_default().insert(i);
    }
    // A blind cut can stop partway down a sector. A ruling used to
    // split the stock wall continues from the intersection at the
    // floor to the opposite cap. Its two patches share one support,
    // so the cap endpoint lacks the cutter row that fixes its position.
    // Follow only an axial edge on a cylinder or sector meridian to
    // a transverse intersection with an actual cutter at the floor.
    if let Some(turn) = topo.partial_turn.as_ref().filter(|s| s.strips.is_empty()) {
        let meridians = turn.meridians.map(|f| topo.faces[f].surface_index);
        use solidgrad_geom::CylinderSurface;
        let cylinder = |idx: usize| {
            brep.geometry.surfaces[idx]
                .as_any()
                .downcast_ref::<CylinderSurface>()
        };
        let mut extra = Vec::new();
        for (_, e) in &topo.half_edges {
            let Some(k) = e.twin else { continue };
            let peer = &topo.half_edges[k];
            let support = |l| topo.loops[l].face.map(|f| topo.faces[f].surface_index);
            let Some(id) = e.loop_id.and_then(support) else {
                continue;
            };
            if peer.loop_id.and_then(support) != Some(id) {
                continue;
            }
            let stock = cylinder(id);
            if stock.is_none() && !meridians.contains(&id) {
                continue;
            }
            let (u, v) = (e.origin, peer.origin);
            let (Some(at_cap), Some(at_floor)) = (adjacent.get(&u), adjacent.get(&v)) else {
                continue;
            };
            if at_cap.len() != 2 || at_floor.len() < 3 {
                continue;
            }
            let p = topo.vertices[u].point;
            let q = topo.vertices[v].point;
            if (p - q).norm() < 1e-8 {
                continue;
            }
            for &i in at_floor.difference(at_cap) {
                let Some(tool) = cylinder(i) else { continue };
                let axis = *tool.axis.as_ref();
                let radial = (p - tool.center).cross(axis);
                if (p - q).cross(axis).norm() > 1e-9 || (radial.norm() - tool.radius).abs() > 1e-8 {
                    continue;
                }
                let valid = if let Some(c) = stock {
                    axis.cross(*c.axis.as_ref()).norm() < 1e-10
                        && (c.center - tool.center).cross(axis).norm() > 1e-8
                } else {
                    // Both witnesses must lie on the same radial wall.
                    // At tangency its normal cannot resolve the missing DOF.
                    brep.geometry.surfaces[id]
                        .as_any()
                        .downcast_ref::<solidgrad_geom::Plane>()
                        .is_some_and(|plane| {
                            let n = *plane.normal_dir.as_ref();
                            n.dot(axis).abs() < 1e-10 && n.dot(radial).abs() > 1e-8
                        })
                };
                if valid {
                    extra.push((u, i));
                }
            }
        }
        for (v, i) in extra {
            adjacent.entry(v).or_default().insert(i);
        }
    }
    let scale = solid_bbox_diag(brep);
    let incidence_tol = (1e-5 * scale).min(INCIDENCE_TOL).max(1e-8);
    // At high resolution a sweep can have tens of thousands of patches.
    // Index their padded boxes, leaving all other faces on the usual path.
    // Every candidate still goes through the full box and residual tests.
    let slab_width = (scale / 256.0).max(incidence_tol);
    let mut patch_slabs: HashMap<i64, Vec<usize>> = HashMap::new();
    if referenced.len() > 256 {
        referenced.retain(|&sidx| {
            if brep.geometry.surfaces[sidx].surface_type() != solidgrad_geom::SurfaceKind::Bilinear {
                return true;
            }
            let boxes = &surface_aabbs[&sidx];
            if boxes.len() != 1 {
                return true;
            }
            let b = boxes[0];
            let lo = ((b.min.z - incidence_tol) / slab_width).floor() as i64;
            let hi = ((b.max.z + incidence_tol) / slab_width).floor() as i64;
            if lo > hi || hi.saturating_sub(lo) > 32 {
                return true;
            }
            for slab in lo..=hi {
                patch_slabs.entry(slab).or_default().push(sidx);
            }
            false
        });
    }
    let mut trim_bounds = HashMap::new();
    for &id in faces {
        let face = &topo.faces[id];
        let idx = face.surface_index;
        if surface_aabbs.get(&idx).is_some_and(|boxes| boxes.len() == 1) {
            if let Some(chord) = sketch_chord(brep, face) {
                trim_bounds.insert(idx, (chord.0, chord.1, f64::INFINITY));
            } else if let Some(bound) = wall_interval(brep, face) {
                trim_bounds.insert(idx, bound);
            }
        }
    }
    IncidenceContext {
        trim_bounds,
        adjacent,
        referenced,
        patch_slabs,
        slab_width,
        surface_aabbs,
        incidence_tol,
    }
}

/// A cylinder rim may pass closer than the incidence tolerance to a
/// separate wall. At the vertex's axial station the entire circular
/// section projects at most one radius along the wall normal. Allow
/// for axis tilt over the search tolerance and floating point error.
/// Only an existing cylindrical constraint can exclude a candidate
/// plane. Never drop an adjacent face or decide a tangency by rounding.
fn separated_from_rim(
    brep: &BRepSolid,
    adjacent: &BTreeSet<usize>,
    wall: &solidgrad_geom::Plane,
    x: &Point3,
    tol: f64,
) -> bool {
    let n = *wall.normal_dir.as_ref();
    adjacent.iter().any(|&i| {
        let Some(c) = brep.geometry.surfaces[i]
            .as_any()
            .downcast_ref::<solidgrad_geom::CylinderSurface>()
        else {
            return false;
        };
        let axis = *c.axis.as_ref();
        let offset = *x - c.center;
        let station = c.center + axis * offset.dot(axis);
        let scale = [*x, c.center, wall.origin]
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(c.radius, f64::max);
        let margin = (128.0 * f64::EPSILON * scale).max(1e-9);
        (offset.cross(axis).norm() - c.radius).abs() <= margin
            && (station - wall.origin).dot(n).abs() > c.radius + tol * axis.dot(n).abs() + margin
    })
}

// Use only the existing supports. A candidate added by the geometric
// search must never help certify the exclusion of a later candidate.
fn corner_planes<'a>(
    brep: &'a BRepSolid,
    ctx: &IncidenceContext,
    vid: VertexId,
) -> Option<[&'a solidgrad_geom::Plane; 3]> {
    let adjacent = ctx.adjacent.get(&vid).filter(|s| s.len() == 3)?;
    let mut planes = adjacent.iter().filter_map(|&i| {
        brep.geometry.surfaces[i]
            .as_any()
            .downcast_ref::<solidgrad_geom::Plane>()
    });
    Some([planes.next()?, planes.next()?, planes.next()?])
}

/// Three independent planes can already pin a corner. A nearby cylinder
/// then adds a spurious velocity constraint if its radius differs from
/// the corner's distance to the axis by less than the incidence tolerance.
/// Keep the wider search on incomplete, inaccurate or ambiguous supports.
fn separated_from_corner(
    planes: [&solidgrad_geom::Plane; 3],
    cylinder: &solidgrad_geom::CylinderSurface,
    x: &Point3,
) -> bool {
    let scale = planes
        .iter()
        .map(|p| p.origin)
        .chain([*x, cylinder.center])
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(cylinder.radius, f64::max);
    let margin = (128.0 * f64::EPSILON * scale).max(1e-9);
    let [a, b, c] = planes.map(|p| *p.normal_dir.as_ref());
    let det = a.dot(b.cross(c)).abs();
    if det <= 1e-6
        || !planes
            .iter()
            .all(|p| (*x - p.origin).dot(*p.normal_dir.as_ref()).abs() <= margin)
    {
        return false;
    }

    // Each column of the inverse normal matrix is a cross product of
    // unit normals divided by det. Allow two margins per plane for the
    // measured residual and roundoff. Distance to the axis is 1-Lipschitz.
    let radius = (*x - cylinder.center).cross(*cylinder.axis.as_ref()).norm();
    (radius - cylinder.radius).abs() > margin + 6.0 * margin / det
}

#[test]
fn close_cylinder_requires_a_resolved_planar_corner() {
    use solidgrad_geom::{CylinderSurface, Plane};
    let x = Point3::new(1., 0., 0.);
    let planes = [Vec3::x(), Vec3::y(), Vec3::z()].map(|n| Plane::from_normal(x, n));
    let [a, b, c] = &planes;
    let close = CylinderSurface::new(1.00005);
    assert!(separated_from_corner([a, b, c], &close, &x));
    assert!(separated_from_corner(
        [a, b, c],
        &CylinderSurface::new(0.99995),
        &x
    ));
    for r in [1., 1. + 1e-10] {
        assert!(!separated_from_corner(
            [a, b, c],
            &CylinderSurface::new(r),
            &x
        ));
    }
    let nearly_parallel = Plane::from_normal(x, Vec3::x() + Vec3::z() * 1e-5);
    assert!(!separated_from_corner([a, b, &nearly_parallel], &close, &x));
    assert!(!separated_from_corner([a, b, b], &close, &x));
    let displaced = x + Vec3::z() * 1e-6;
    assert!(!separated_from_corner([a, b, c], &close, &displaced));
}

/// The constraint set of a topology vertex = topological adjacency ∪
/// trimmed-face geometric incidence. The union matters: after a boolean, a rim
/// vertex may carry half-edges of only one of its two defining faces (the other
/// keeps an untrimmed seam loop), while AABB gating prevents unrelated distant
/// coplanar or coaxial surfaces from injecting spurious infinite-surface rows.
pub(crate) fn vertex_incident_surfaces(
    brep: &BRepSolid,
    ctx: &IncidenceContext,
    vid: VertexId,
    x: &Point3,
) -> BTreeSet<usize> {
    let mut incident: BTreeSet<usize> = ctx.adjacent.get(&vid).cloned().unwrap_or_default();
    // Both drilled bands have reciprocal half-edges. Their two wall
    // charts occupy the same infinite cylinder, and after a rotation
    // their boxes can overlap. Adding the other chart at a drill rim
    // would hide the unique stock/tool pair and lose its moving phase.
    if brep.topology.second_drill.is_some() {
        return incident;
    }
    // Graph through-cuts and split sketch arcs have explicit twins
    // on every edge. A nearby plane must not constrain a moving rim
    // across a narrow gap or across the two ends of a short arc.
    if brep.topology.trimmed_patch.is_some() || brep.topology.split_arc_opening {
        return incident;
    }
    // At an intact all-edge box trim the plane, two strips and corner
    // sphere already share one welded vertex. As the straight span L
    // shrinks, another strip's infinite cylinder can be only O(L²/r)
    // away even though its trimmed patch ends a full span away.
    if brep.topology.rounded_box && incident.len() == 4 && brep.topology.faces.len() == 26 {
        return incident;
    }
    // A verified bore has both twins on every cap edge. Its support
    // and the plane are the complete constraint set. The extension of
    // a nearby tangent blend can lie within the residual tolerance
    // even when the actual fillet is separated by a clear gap.
    let topo = &brep.topology;
    if (topo.rounded_bore.is_some() || topo.bore_finish.is_some()) && incident.iter().any(|&i| !topo.follows_rounded_stock(i)) {
        return incident;
    }
    // Intact sectors have paired rims. The opposite meridian at a
    // half turn lies on the same infinite plane with different motion.
    if brep.topology.partial_turn.as_ref().is_some_and(|s| s.stations.contains_key(&vid)) {
        return incident;
    }
    let tol = ctx.incidence_tol;
    let slab = (x.z / ctx.slab_width).floor() as i64;
    let patches = ctx.patch_slabs.get(&slab).into_iter().flatten();
    for &sidx in ctx.referenced.iter().chain(patches) {
        if incident.contains(&sidx) {
            continue;
        }
        // Likewise a stock vertex cannot belong to a disjoint bore.
        if (topo.rounded_bore.is_some() || topo.bore_finish.is_some()) && !topo.follows_rounded_stock(sidx) {
            continue;
        }
        // Both meridians of a half turn occupy one infinite plane.
        // If this vertex already lies on one end, the opposite end
        // cannot constrain it just because their padded boxes overlap.
        if let Some(turn) = &brep.topology.partial_turn {
            let planes = turn.meridians.map(|id| brep.topology.faces[id].surface_index);
            if planes.contains(&sidx) && planes.iter().any(|i| incident.contains(i)) {
                continue;
            }
        }
        let in_box = ctx
            .surface_aabbs
            .get(&sidx)
            .map(|boxes| boxes.iter().any(|b| b.contains_padded(x, tol)))
            .unwrap_or(true);
        if !in_box {
            continue;
        }
        if let Some(&(anchor, inward, span)) = ctx.trim_bounds.get(&sidx) {
            let distance = (*x - anchor).dot(inward);
            if distance < -tol || distance > span + tol {
                continue;
            }
        }
        let surface = brep.geometry.surfaces[sidx].as_ref();
        if let Some(res) = surface_residual(surface, x) {
            if res < tol {
                if let Some(wall) = surface.as_any().downcast_ref::<solidgrad_geom::Plane>() {
                    if ctx
                        .adjacent
                        .get(&vid)
                        .is_some_and(|adjacent| separated_from_rim(brep, adjacent, wall, x, tol))
                    {
                        continue;
                    }
                }
                if let Some(cylinder) = surface
                    .as_any()
                    .downcast_ref::<solidgrad_geom::CylinderSurface>()
                {
                    if corner_planes(brep, ctx, vid)
                        .is_some_and(|planes| separated_from_corner(planes, cylinder, x))
                    {
                        continue;
                    }
                }
                incident.insert(sidx);
            }
        }
    }
    incident
}

/// Where a vertex-system row came from — which surface owns it and through
/// which construction. The reverse-mode pullback re-materializes rows from
/// their source with basis seeds to read off each row's seed-Jacobian, so
/// forward and reverse can never disagree about a row's seed dependence.
#[derive(Debug, Clone, Copy)]
pub(crate) enum RowSource {
    /// An implicit-form constraint row of the surface at this index.
    Constraint {
        /// Surface index in the geometry store.
        surface: usize,
    },
    /// Row `index` of the tangency completion of `surface` against an
    /// incident plane `plane` with normal `plane_normal`.
    Tangency {
        /// Surface index of the incident plane.
        plane: usize,
        /// Normal of the incident plane.
        plane_normal: Vec3,
        /// Surface index of the tangent curved surface.
        surface: usize,
        /// Index into the rows `tangency_rows` returned for this pair.
        index: usize,
    },
    /// Carry completion: `direction · ẋ = direction · ẋ_carrier`, where
    /// `ẋ_carrier` is the velocity of the carrier surface's point at the
    /// vertex's frozen `(u, v)` (see [`carry_rows`]).
    Carry {
        /// Surface index of the carrier surface.
        surface: usize,
        /// Selected cylinder rate (trim or seam) and its angular arm.
        phase: Option<(usize, Vec3)>,
        /// Unit direction the implicit rows left unconstrained.
        direction: Vec3,
    },
    /// Coordinate of a material point at a nearly straight sketch corner.
    Crossing(crate::crossing::Station),
    Prism { point: crate::prism::Station, direction: Vec3 },
    /// A zero of the weighted sum of two plane equations.
    Station { terms: [(usize, f64); 2] },
    /// Circular trim phase follows the axis line. Axial spin is gauge.
    Rim {
        surface: usize,
        tangent: Vec3,
        offset: Vec3,
        spin: Option<MeridianSpin>,
    },
}

/// Complete the tangential equation with the projected center velocity
/// and the angular rates of the cut planes at a fixed material fraction.
pub(crate) fn partial_turn_rows(
    brep: &BRepSolid,
    vertex: VertexId,
    station: Option<f64>,
    seeding: &ParamSeeding,
    x: &Point3,
    rows: &mut Vec<(RowSource, ConstraintRow)>,
) {
    let topo = &brep.topology;
    let Some(turn) = &topo.partial_turn else {
        return;
    };
    let Some(&(wall, fraction)) = turn.stations.get(&vertex) else {
        return;
    };
    let fraction = station.unwrap_or(fraction);
    let surface = topo.faces[wall].surface_index;
    let support = brep.geometry.surfaces[surface].as_ref();
    let Some((origin, axis)) = solidgrad_tessellate::frozen::face_frame(support).axis_line()
    else {
        return;
    };
    let delta = *x - origin;
    let offset = axis * delta.dot(axis);
    let radial = delta - offset;
    let radius = radial.norm();
    let mut push = |tangent: Vec3, spin: Option<MeridianSpin>| {
        let mut rhs: f64 = seeding
            .get(surface)
            .iter()
            .map(|&s| rim_rhs(s, tangent, offset))
            .sum();
        if let Some(spin) = spin {
            for (id, arm) in spin.arms() {
                for seed in seeding.get(id) {
                    if let crate::SurfaceSeed::Rotate { angular_velocity } = seed {
                        rhs += arm.dot(*angular_velocity);
                    }
                }
            }
        }
        rows.push((
            RowSource::Rim {
                surface,
                tangent,
                offset,
                spin,
            },
            ConstraintRow {
                gradient: tangent,
                rhs,
            },
        ));
    };
    if radius > 1e-9 {
        let planes = turn.meridians.map(|id| topo.faces[id].surface_index);
        let spin = MeridianSpin::Blend {
            planes,
            fraction,
            arm: axis * radius,
        };
        push(axis.cross(radial) / radius, Some(spin));
    } else {
        // A point on the axis follows it in both transverse directions,
        // even when the meridians coincide at half a turn. At an apex
        // the cone equation has zero gradient, so also track its height.
        let u = axis
            .cross(if axis.x.abs() < 0.9 {
                Vec3::x()
            } else {
                Vec3::y()
            })
            .normalize();
        push(u, None);
        push(axis.cross(u), None);
        if delta.norm() < 1e-9 && support.surface_type() == solidgrad_geom::SurfaceKind::Cone {
            push(axis, None);
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum MeridianSpin {
    Blend { planes: [usize; 2], fraction: f64, arm: Vec3 },
    Projected { stock: usize, drill: usize, z: Vec3, arm: Vec3 },
}

impl MeridianSpin {
    // For the regular drill stations, the meridian is the normalized
    // projection of stock axis Z onto the plane normal to drill axis D.
    // Its angular speed about D is A·ω_stock + (D−A)·ω_drill,
    // where A = (D−μZ)/(1−μ²), μ = Z·D. Differentiate A as well
    // for the acceleration constraint. A common rotation gives D·ω.
    pub(crate) fn axes(
        self, d: Vec3, dd: Vec3, omega: impl Fn(usize) -> Vec3,
    ) -> [(usize, Vec3, Vec3); 2] {
        match self {
            Self::Blend { planes, fraction: f, .. } => [
                (planes[0], d * (1. - f), dd * (1. - f)),
                (planes[1], d * f, dd * f),
            ],
            Self::Projected { stock, drill, z, .. } => {
                let dz = omega(stock).cross(z);
                let mu = z.dot(d);
                let dm = dz.dot(d) + z.dot(dd);
                let den = 1. - mu * mu;
                let a = (d - z * mu) / den;
                let da = (dd - z * dm - dz * mu + a * (2. * mu * dm)) / den;
                [(stock, a, da), (drill, d - a, dd - da)]
            }
        }
    }

    pub(crate) fn arms(self) -> [(usize, Vec3); 2] {
        match self {
            Self::Blend { planes, fraction: f, arm } => [
                (planes[0], arm * (1. - f)),
                (planes[1], arm * f),
            ],
            Self::Projected { arm, .. } => {
                let r = arm.norm();
                self.axes(arm / r, Vec3::zeros(), |_| Vec3::zeros())
                    .map(|(i, a, _)| (i, a * r))
            }
        }
    }
}

/// The through-drill SSI places samples at fixed angles from the stock
/// axis on the smaller cylinder. The drill seam itself follows its own
/// material frame. Both are moving meridians, so use the same source for
/// forward, adjoint and acceleration as a partial turn.
fn transverse_row(
    brep: &BRepSolid,
    incident: &BTreeSet<usize>,
    seeding: &ParamSeeding,
    x: &Point3,
) -> Option<(RowSource, ConstraintRow)> {
    let mutual = brep.topology.crossing_drills();
    let [mut stock, mut drill] = brep.topology.drill_pairs().chain(mutual).find(|[a, b]| {
        incident.len() == 2 && incident.contains(a) && incident.contains(b)
    })?;
    let mut turning = false;
    if mutual == Some([stock, drill]) {
        let cylinder = |i: usize| brep.geometry.surfaces[i].as_any()
            .downcast_ref::<solidgrad_geom::CylinderSurface>();
        if let Some(path) = solidgrad_geom::CrossingLoop::new(cylinder(stock)?, cylinder(drill)?) {
            let fraction = path.angle(*x).sin().powi(2);
            if fraction > 1e-12 && fraction < 1. - 1e-12 {
                let station = crate::crossing::Station { walls: [stock, drill], fraction };
                return Some((RowSource::Crossing(station), ConstraintRow {
                    gradient: station.normal(brep),
                    rhs: station.rate(brep, x, seeding),
                }));
            }
            // At either end of the height range the height constraint
            // is redundant. Follow the extremal generator instead.
            turning = true;
            if fraction > 0.5 {
                std::mem::swap(&mut stock, &mut drill);
            }
        }
    }
    let surface = brep.geometry.surfaces[drill].as_ref();
    let cyl = surface.as_any().downcast_ref::<solidgrad_geom::CylinderSurface>()?;
    let (seam, arm) = cylinder_phase(surface, x)?;
    let axis = *cyl.axis.as_ref();
    let offset = axis * (*x - cyl.center).dot(axis);
    let tangent = arm.normalize();
    let arm = axis * arm.norm();
    let spin = if !turning && seam == 1 {
        MeridianSpin::Blend { planes: [drill; 2], fraction: 0., arm }
    } else {
        let barrel = brep.geometry.surfaces[stock].as_any()
            .downcast_ref::<solidgrad_geom::CylinderSurface>()?;
        MeridianSpin::Projected { stock, drill, z: *barrel.axis.as_ref(), arm }
    };
    let rhs = seeding.get(drill).iter()
        .map(|&seed| rim_rhs(seed, tangent, offset))
        .sum::<f64>() + spin.arms().into_iter()
        .map(|(i, a)| a.dot(crate::lift::angular(seeding.get(i))))
        .sum::<f64>();
    Some((
        RowSource::Rim { surface: drill, tangent, offset, spin: Some(spin) },
        ConstraintRow { gradient: tangent, rhs },
    ))
}

/// The first variation of the projected rim center along its tangent
/// is t·(origin' + ω × offset). Changes in height, radius and reference
/// direction have no tangential component. Keep the same row for the
/// forward, reverse and fixed-axis second-order solves.
pub(crate) fn rim_row(
    brep: &BRepSolid,
    a: usize,
    b: usize,
    seeding: &ParamSeeding,
    x: &Point3,
) -> Option<(RowSource, ConstraintRow)> {
    use solidgrad_tessellate::frozen::face_frame;
    let fa = face_frame(brep.geometry.surfaces[a].as_ref());
    let fb = face_frame(brep.geometry.surfaces[b].as_ref());
    let (surface, (origin, axis)) = fa.rim_axis(&fb)
        .or_else(|| fa.joint_axis(&fb, brep.topology.material_rims || brep.topology.drilled_chain.is_some()))
        .map(|line| (a, line))
        .or_else(|| fb.rim_axis(&fa).map(|line| (b, line)))?;
    let offset = axis * (*x - origin).dot(axis);
    let tangent = axis.cross(*x - origin).normalize();
    let mut rhs = seeding.get(surface).iter()
        .map(|&seed| rim_rhs(seed, tangent, offset))
        .sum::<f64>();
    let spin = solidgrad_tessellate::frozen::opening_meridian(brep, surface)
        .map(|(plane, _)| {
            let arm = axis * axis.cross(*x - origin).norm();
            rhs += arm.dot(crate::lift::angular(seeding.get(plane)));
            MeridianSpin::Blend { planes: [plane; 2], fraction: 0., arm }
        });
    Some((
        RowSource::Rim { surface, tangent, offset, spin },
        ConstraintRow { gradient: tangent, rhs },
    ))
}

pub(crate) fn rim_rhs(seed: crate::SurfaceSeed, tangent: Vec3, offset: Vec3) -> f64 {
    match seed {
        crate::SurfaceSeed::Translate { velocity } => tangent.dot(velocity),
        crate::SurfaceSeed::Rotate { angular_velocity } => tangent.dot(angular_velocity.cross(offset)),
        _ => 0.0,
    }
}

/// Velocity of `surface`'s point at the frozen `(u, v)` of `x`, under
/// `seeds`. `None` when the kind has no parameter inversion.
fn carried_velocity(
    surface: &dyn solidgrad_geom::Surface,
    seeds: &[crate::SurfaceSeed],
    x: &Point3,
) -> Result<Option<Vec3>, DiffError> {
    let Ok(uv) = invert_uv(surface, x) else {
        return Ok(None);
    };
    Ok(Some(
        lift_surface(surface, seeds)?.evaluate_with_velocity(uv).1,
    ))
}

/// The rhs of a [`RowSource::Carry`] row under `seeds` (also used by the
/// reverse-mode pullback to read the row's seed-Jacobian).
pub(crate) fn carry_rhs(
    surface: &dyn solidgrad_geom::Surface,
    seeds: &[crate::SurfaceSeed],
    x: &Point3,
    direction: Vec3,
) -> Result<f64, DiffError> {
    Ok(carried_velocity(surface, seeds, x)?
        .map(|v| direction.dot(v))
        .unwrap_or(0.0))
}

/// The cylinder intersection grid and the u=0 seam can have different
/// angular speeds. Use the support frame to select the material sample.
pub(crate) fn cylinder_phase(
    surface: &dyn solidgrad_geom::Surface,
    x: &Point3,
) -> Option<(usize, Vec3)> {
    let c = surface.as_any().downcast_ref::<solidgrad_geom::CylinderSurface>()?;
    let arm = c.axis.as_ref().cross(*x - c.center);
    let seam = (arm - c.y_dir() * c.radius).norm() <= 1e-9 * c.radius;
    Some((usize::from(seam), arm))
}

// An intact pair of reversed sketch walls traverses its shared
// generator upwards on the chart starting there. At a distant origin
// the chart center and each endpoint were rounded independently.
// Check the directed choice at BOTH ends, carrying coordinate roundoff
// through axis × (point - center). A second plausible chart is ambiguous.
fn rounded_start(
    start: &solidgrad_geom::CylinderSurface,
    other: &solidgrad_geom::CylinderSurface,
    ends: [Point3; 2],
) -> bool {
    let matches = |c: &solidgrad_geom::CylinderSurface, p: Point3| {
        let axis = *c.axis.as_ref();
        let abs = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
        let e = (abs(p.coords()) + abs(c.center.coords())) * f64::EPSILON;
        let z = abs(axis);
        let bound = Vec3::new(
            z.y * e.z + z.z * e.y,
            z.z * e.x + z.x * e.z,
            z.x * e.y + z.y * e.x,
        );
        let r = abs(axis.cross(p - c.center) - c.y_dir() * c.radius);
        if !r.norm().is_finite() || !bound.norm().is_finite() {
            return false;
        }
        let excess = Vec3::new(
            (r.x - bound.x).max(0.),
            (r.y - bound.y).max(0.),
            (r.z - bound.z).max(0.),
        );
        excess.norm() <= 1e-9 * c.radius
    };
    ends.iter().all(|&p| matches(start, p) && !matches(other, p))
}

/// Two trims of the same cylinder can meet on an axial edge. At that
/// edge, only the chart starting there witnesses its material angle.
/// Pick it geometrically so the forward and transpose solves agree even
/// when one is assembled with no parameter seeds.
fn shared_meridian(
    brep: &BRepSolid,
    vertex: VertexId,
    incident: &BTreeSet<usize>,
    x: &Point3,
) -> Option<usize> {
    use solidgrad_geom::CylinderSurface;
    let t = &brep.topology;
    let mut cylinders = incident.iter().filter_map(|&i| {
        let s = brep.geometry.surfaces[i].as_ref();
        Some((i, s.as_any().downcast_ref::<CylinderSurface>()?))
    });
    let (a, ca) = cylinders.next()?;
    let (b, cb) = cylinders.next()?;
    let axis = *ca.axis.as_ref();
    if cylinders.next().is_some()
        || (axis - *cb.axis.as_ref()).norm() > 1e-10
        || (ca.radius - cb.radius).abs() > 1e-10
        || (ca.center - cb.center).norm() > 1e-10
    {
        return None;
    }
    let phase = |i: usize| cylinder_phase(brep.geometry.surfaces[i].as_ref(), x).map(|p| p.0);
    let owner = match (phase(a)?, phase(b)?) {
        (1, 0) => Some(a),
        (0, 1) => Some(b),
        (0, 0) if t.split_arc_opening => None,
        _ => return None,
    };
    // Geometric incidence can include nearby or overlapping charts.
    // Require the two faces to actually share this generator.
    // A cap may have unpaired half-edges, so walking the vertex star
    // can miss the generator. Inspect the two outer wall loops directly.
    for face in t.faces.values().filter(|f| [a, b].contains(&f.surface_index)) {
        for id in t.loop_half_edges(face.outer_loop) {
            let he = &t.half_edges[id];
            if he.origin != vertex {
                continue;
            }
            let Some(mate) = he.twin else { continue };
            let twin = &t.half_edges[mate];
            let other = &t.faces[t.loops[twin.loop_id?].face?];
            let q = t.vertices[twin.origin].point;
            let d = q - x;
            let abs = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
            let e = (abs(q.coords()) + abs(x.coords())) * (2. * f64::EPSILON);
            let z = abs(axis);
            let bound = Vec3::new(
                z.y * e.z + z.z * e.y,
                z.z * e.x + z.x * e.z,
                z.x * e.y + z.y * e.x,
            );
            let cross = abs(d.cross(axis));
            let cross_excess = Vec3::new(
                (cross.x - bound.x).max(0.),
                (cross.y - bound.y).max(0.),
                (cross.z - bound.z).max(0.),
            );
            if other.surface_index != face.surface_index
                && [a, b].contains(&other.surface_index)
                && other.outer_loop == twin.loop_id?
                && twin.twin == Some(id)
                && t.half_edges[he.next?].origin == twin.origin
                && t.half_edges[twin.next?].origin == vertex
                && d.norm() > 1e-9
                && cross_excess.norm() < 1e-9
            {
                if owner.is_some() {
                    return owner;
                }
                let marked = |f: &solidgrad_topo::Face| {
                    f.orientation == solidgrad_topo::Orientation::Reversed
                        && f.sketch_arc_steps.is_some()
                };
                if !marked(face) || !marked(other) || he.edge.is_none() || he.edge != twin.edge {
                    return None;
                }
                let index = if d.dot(axis) > 0. {
                    face.surface_index
                } else {
                    other.surface_index
                };
                let (start, end) = if index == a { (ca, cb) } else { (cb, ca) };
                return rounded_start(start, end, [*x, t.vertices[twin.origin].point])
                    .then_some(index);
            }
        }
    }
    None
}

/// Carry completion for a topology vertex whose implicit and tangency rows
/// leave directions unconstrained.
///
/// A Boolean-cut rim vertex (the end of a hole wall's seam line on a cap
/// plane) gets only two independent rows, plane and cylinder, and the
/// minimum-norm solve would freeze its slide along the rim. The kernel does
/// not: the vertex is where a line of fixed angle on the tool surface meets
/// the plane, so it moves with the tool, and the same-plan oracle reads
/// that position. Freezing it is harmless for volume (the rim is a
/// polygon inscribed in its circle, and opposite slides cancel) but wrong
/// for moments: a hole translated along x carries its rim vertices at
/// `ẋ = (½, 0, 0)` while the frozen solve reports ~0.
///
/// The completion makes the vertex ride with the highest-ranked curved
/// incident surface (sphere/torus over cylinder/cone; shared meridian or
/// lowest index on a tie) at its frozen `(u, v)` in every direction the other rows leave
/// open. Planes never carry (they have no intrinsic parametrization the
/// kernel preserves), so vertices with only planar neighbours keep the
/// minimum-norm convention. The rows' gradients depend on geometry only,
/// so the completion stays linear in the seeds and the pullback mirrors it.
fn carry_rows(
    brep: &BRepSolid,
    vertex: VertexId,
    incident: &BTreeSet<usize>,
    seeding: &ParamSeeding,
    x: &Point3,
    rows: &[(RowSource, ConstraintRow)],
) -> Result<Vec<(RowSource, ConstraintRow)>, DiffError> {
    let mut basis: Vec<Vec3> = Vec::new();
    for (_, row) in rows {
        let norm = row.gradient.norm();
        if norm < f64::MIN_POSITIVE {
            continue;
        }
        let mut g = row.gradient / norm;
        for e in &basis {
            g -= *e * g.dot(*e);
        }
        let res = g.norm();
        if res > crate::implicit::DEPENDENT_TOL {
            basis.push(g / res);
        }
    }
    if basis.len() >= 3 {
        return Ok(Vec::new());
    }
    // A sampled spline extrusion has the same free direction as an
    // analytic cylinder rim. Follow its material station. The planar
    // cap can also be a degree-one spline, but supplies no rim phase.
    let rank = |i: usize| -> u8 {
        use solidgrad_geom::SurfaceKind as K;
        let s = brep.geometry.surfaces[i].as_ref();
        match s.surface_type() {
            K::Sphere | K::Torus => 3,
            K::Cylinder | K::Cone => 2,
            K::BSpline if s.is_extruded_in_v() && !s.has_linear_boundary() => 1,
            _ => 0,
        }
    };
    let carrier = incident
        .iter()
        .copied()
        .filter(|&i| rank(i) > 0)
        .filter(|&i| invert_uv(brep.geometry.surfaces[i].as_ref(), x).is_ok())
        .max_by_key(|&i| (rank(i), std::cmp::Reverse(i)));
    let Some(carrier) = carrier else {
        return Ok(Vec::new());
    };
    let meridian = if incident.len() >= 3
        && brep.geometry.surfaces[carrier].surface_type() == solidgrad_geom::SurfaceKind::Cylinder
    {
        shared_meridian(brep, vertex, incident, x)
    } else {
        None
    };
    let carrier = meridian.unwrap_or(carrier);
    // Orthonormal complement of the constrained directions.
    let mut free: Vec<Vec3> = Vec::new();
    for e in [Vec3::x(), Vec3::y(), Vec3::z()] {
        let mut g = e;
        for b in basis.iter().chain(&free) {
            g -= *b * g.dot(*b);
        }
        let n = g.norm();
        if n > 0.5 && basis.len() + free.len() < 3 {
            free.push(g / n);
        }
    }
    let surface = brep.geometry.surfaces[carrier].as_ref();
    // At a transverse cylinder/spline intersection, the sampled bore
    // follows a generator at fixed angular coordinate. Completing the
    // system with the shortest displacement instead slides the sample
    // around the rim whenever the spline has a circumferential slope.
    if basis.len() == 2
        && incident.len() == 2
        && incident.iter().any(|&i| {
            brep.geometry.surfaces[i].surface_type() == solidgrad_geom::SurfaceKind::BSpline
        })
    {
        if let Some(cylinder) = surface
            .as_any()
            .downcast_ref::<solidgrad_geom::CylinderSurface>()
        {
            let offset = *x - cylinder.center;
            let cross = cylinder.axis.as_ref().cross(offset);
            if cross.norm() > 1e-9 {
                let tangent = cross.normalize();
                if tangent.dot(basis[0].cross(basis[1])).abs() > crate::implicit::DEPENDENT_TOL {
                    let rhs = seeding
                        .get(carrier)
                        .iter()
                        .map(|&seed| rim_rhs(seed, tangent, offset))
                        .sum();
                    return Ok(vec![(
                        RowSource::Rim {
                            surface: carrier,
                            tangent,
                            offset,
                            spin: None,
                        },
                        ConstraintRow {
                            gradient: tangent,
                            rhs,
                        },
                    )]);
                }
            }
        }
    }
    // Record the same phase for the primal, transpose and acceleration
    // even when the transpose builds these rows without any seeds.
    let phase = cylinder_phase(surface, x).map(|(slot, arm)| {
        (if meridian.is_some() { 1 } else { slot }, arm)
    });
    // When a cylindrical carrier meets only surfaces whose normals lie in the
    // cylinder's meridian planes (perpendicular planes or parallel-axis
    // cylinders/cones/tori), the exact free direction is purely circumferential
    // (`tangent ⊥ axis`). Using `axis × (x - center)` directly rather than the
    // Gram-Schmidt complement of two radial gradients keeps `direction · axis = 0`
    // to machine precision even at distant placements where independent radial
    // vectors differ by O(eps * |x| / r) and would otherwise leak the cylinder's
    // projected axial gauge velocity into the tangential carry row.
    if free.len() == 1 {
        if let Some(cyl) = surface
            .as_any()
            .downcast_ref::<solidgrad_geom::CylinderSurface>()
        {
            let axis = *cyl.axis.as_ref();
            let coaxial_or_perp = incident.iter().all(|&i| {
                let any = brep.geometry.surfaces[i].as_any();
                any.downcast_ref::<solidgrad_geom::Plane>()
                    .is_some_and(|p| p.normal_dir.as_ref().cross(axis).norm() < 1e-10)
                    || any
                        .downcast_ref::<solidgrad_geom::CylinderSurface>()
                        .is_some_and(|c| c.axis.as_ref().cross(axis).norm() < 1e-10)
                    || any
                        .downcast_ref::<solidgrad_geom::ConeSurface>()
                        .is_some_and(|c| c.axis.as_ref().cross(axis).norm() < 1e-10)
                    || any
                        .downcast_ref::<solidgrad_geom::TorusSurface>()
                        .is_some_and(|t| t.axis.as_ref().cross(axis).norm() < 1e-10)
            });
            if coaxial_or_perp {
                let cross = axis.cross(*x - cyl.center);
                if cross.norm() > 1e-9 {
                    let tangent = cross.normalize();
                    if basis.len() == 2
                        && tangent.dot(basis[0].cross(basis[1])).abs()
                            > crate::implicit::DEPENDENT_TOL
                    {
                        free[0] = tangent;
                    }
                }
            }
        }
    }
    free.into_iter()
        .map(|direction| {
            let mut rhs = carry_rhs(surface, seeding.get(carrier), x, direction)?;
            if let Some(rates) = seeding.cylinder_phase.get(&carrier) {
                if let Some((slot, arm)) = phase {
                    rhs += rates[slot] * direction.dot(arm);
                }
            }
            Ok((
                RowSource::Carry {
                    surface: carrier,
                    phase,
                    direction,
                },
                ConstraintRow {
                    gradient: direction,
                    rhs,
                },
            ))
        })
        .collect()
}

/// Assemble the full implicit system of a topology vertex: one constraint
/// row per incident surface, plus tangency completion. A curved surface
/// resting on an incident plane duplicates the plane's row instead of
/// pinning the vertex tangentially; its tangent-curve rows carry the
/// missing directions (a rounded-cube corner vertex slides along the
/// support face as the fillet radius grows). Looping over all
/// (plane, surface) pairs over-generates safely: non-tangent pairs
/// contribute no rows at all, and redundant rows from multiple tangent
/// contacts are orthogonalized away by the solver after a consistency
/// check — disagreement is a hard error, never a silent average.
pub(crate) fn assemble_vertex_rows(
    brep: &BRepSolid,
    vertex: VertexId,
    station: Option<f64>,
    line_prism: bool,
    incident: &BTreeSet<usize>,
    seeding: &ParamSeeding,
    x: &Point3,
) -> Result<Vec<(RowSource, ConstraintRow)>, DiffError> {
    let mut rows = Vec::new();
    if line_prism {
        if let Some(point) = crate::prism::Station::resolve(brep, incident, *x) {
            let v = point.motion(seeding);
            // Use the well-conditioned coordinates first. All incident
            // support rows below still enforce consistency in both modes.
            for direction in [Vec3::x(), Vec3::y(), Vec3::z()] {
                rows.push((
                    RowSource::Prism { point, direction },
                    ConstraintRow { gradient: direction, rhs: direction.dot(v) },
                ));
            }
        }
    }
    partial_turn_rows(brep, vertex, station, seeding, x, &mut rows);
    rows.extend(transverse_row(brep, incident, seeding, x));
    // A point on the roof and one wall can still slide along the
    // intersection. Its signed distances to the other two (opposing)
    // planes have a fixed ratio, including as those planes rotate.
    if let Some(&(ends, t)) = brep.topology.trim_stations.get(&vertex) {
        let [a, b] = ends.map(|id| brep.topology.faces[id].surface_index);
        let terms = [(a, 1. - t), (b, -t)];
        let mut row = ConstraintRow {
            gradient: Vec3::zeros(),
            rhs: 0.,
        };
        for (i, weight) in terms {
            let s = brep.geometry.surfaces[i].as_ref();
            let part = constraint_row(s, seeding.get(i), x)?;
            row.gradient += part.gradient * weight;
            row.rhs += part.rhs * weight;
        }
        rows.push((RowSource::Station { terms }, row));
    }
    // Adjacent swept patches share *material* corners. At a fine resolution
    // their normals can be almost parallel, making an implicit intersection
    // ill-conditioned. Take the corner motion directly, retaining every
    // incident constraint below as a consistency check. Never do this at a
    // trim in the interior of a patch.
    let shared_patch = incident.iter().copied().filter(|&idx| {
        let surf = brep.geometry.surfaces[idx].as_ref();
        let Some(b) = surf.as_any().downcast_ref::<solidgrad_geom::BilinearSurface>() else {
            return false;
        };
        [b.p00, b.p10, b.p01, b.p11].iter().any(|p| (*p - x).norm() < 1e-10)
    });
    let mut corners = shared_patch.take(2);
    if let (Some(carrier), Some(_)) = (corners.next(), corners.next()) {
        let surface = brep.geometry.surfaces[carrier].as_ref();
        if let Some(v) = carried_velocity(surface, seeding.get(carrier), x)? {
            for direction in [Vec3::x(), Vec3::y(), Vec3::z()] {
                rows.push((
                    RowSource::Carry { surface: carrier, direction, phase: None },
                    ConstraintRow { gradient: direction, rhs: direction.dot(v) },
                ));
            }
        }
    }
    for &sidx in incident {
        let surface = brep.geometry.surfaces[sidx].as_ref();
        rows.push((
            RowSource::Constraint { surface: sidx },
            constraint_row(surface, seeding.get(sidx), x)?,
        ));
    }
    for &pidx in incident {
        let plane = brep.geometry.surfaces[pidx].as_ref();
        let Some(p) = plane.as_any().downcast_ref::<solidgrad_geom::Plane>() else {
            continue;
        };
        let n = *p.normal_dir.as_ref();
        for &sidx in incident {
            if sidx == pidx {
                continue;
            }
            let surface = brep.geometry.surfaces[sidx].as_ref();
            for (index, row) in tangency_rows_with_plane_seeds(
                n,
                seeding.get(pidx),
                surface,
                seeding.get(sidx),
                x,
            )?
            .into_iter()
            .enumerate()
            {
                rows.push((
                    RowSource::Tangency {
                        plane: pidx,
                        plane_normal: n,
                        surface: sidx,
                        index,
                    },
                    row,
                ));
            }
        }
    }
    let carry = carry_rows(brep, vertex, incident, seeding, x, &rows)?;
    rows.extend(carry);
    Ok(rows)
}

/// Evaluate a frozen plan against a B-rep with analytic sensitivities.
///
/// `brep` must be the **capture-time B-rep** (the primal model at the base
/// θ): recipes resolve entities by capture-time traversal index, which is
/// only meaningful on the B-rep the plan was captured from. Perturbed
/// rebuilds are the FD oracle's business (`frozen::evaluate_plan`, which
/// matches entities geometrically instead). This contract is enforced, not
/// just documented: every resolved node is checked against the plan's
/// recorded base position, so a rebuilt B-rep whose (order-nondeterministic)
/// enumeration permutes entities fails with `CorrespondenceLost` instead of
/// silently binding recipes to the wrong geometry.
///
/// - `SurfaceUv` nodes go through the lift-bridge: the face's surface is
///   lifted to `Dual<f64>` with its seed and evaluated at the frozen
///   `(u, v)` (Pillar 2 — exact forward AD).
/// - `TopoVertex` nodes are differentiated implicitly through the system of
///   their adjacent surfaces (Pillar 3).
///
/// The plan's topology signature is enforced first; a mismatch is a hard
/// error ([`FrozenError::TopologyChanged`]).
pub fn evaluate_with_sensitivity(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    seeding: &ParamSeeding,
) -> Result<SeamMesh, DiffError> {
    let ci = checked_index(brep, plan)?;
    let topo = &brep.topology;
    let ctx = incidence_context(brep, &ci.faces);

    // Lift each referenced face surface once (they are shared by many nodes).
    let mut lifted: HashMap<u32, crate::DualSurface> = HashMap::new();

    let anchor_check = |node: usize, p: &Point3, anchor: &Point3| -> Result<(), DiffError> {
        let d2 = (*p - *anchor).norm_squared();
        if d2 > ANCHOR_TOL * ANCHOR_TOL {
            return Err(FrozenError::CorrespondenceLost {
                node,
                distance: d2.sqrt(),
            }
            .into());
        }
        Ok(())
    };

    let mut positions = Vec::with_capacity(plan.nodes.len());
    let mut velocities = Vec::with_capacity(plan.nodes.len());
    let axial = crate::band::AxialFrame::new(brep);
    for (i, recipe) in plan.nodes.iter().enumerate() {
        match *recipe {
            NodeRecipe::Ruling { .. } | NodeRecipe::DiskCenter { .. } | NodeRecipe::CylinderFan { .. } => {
                positions.push(plan.base_positions[i]);
                velocities.push(Vec3::zeros());
            }
            NodeRecipe::TopoVertex { .. } | NodeRecipe::PartialRim { .. } => {
                let (vid, x, station) = recipe.vertex_sample(brep, &ci)?;
                anchor_check(i, &x, &plan.base_positions[i])?;
                let incident = vertex_incident_surfaces(brep, &ctx, vid, &x);
                let rows: Vec<ConstraintRow> = assemble_vertex_rows(brep, vid, station, plan.line_prism, &incident, seeding, &x)?
                    .into_iter()
                    .map(|(_, row)| row)
                    .collect();
                let v = solve_vertex_velocity(&rows)?;
                positions.push(x);
                velocities.push(v);
            }
            NodeRecipe::SurfaceUv { .. } | NodeRecipe::TangentBand(_)
            | NodeRecipe::AxialTorus { .. } => {
                let (face, u, v) = crate::band::coordinates(*recipe);
                let surface_index = {
                    let face_id = *ci
                        .faces
                        .get(face as usize)
                        .ok_or(FrozenError::RecipeOutOfRange)?;
                    topo.faces[face_id].surface_index
                };
                if let std::collections::hash_map::Entry::Vacant(e) = lifted.entry(face) {
                    let surface = brep.geometry.surfaces[surface_index].as_ref();
                    e.insert(lift_surface(surface, seeding.get(surface_index))?);
                }
                let (p, mut vel) =
                    lifted[&face].evaluate_with_velocity(solidgrad_math::Point2::new(u, v));
                if let NodeRecipe::AxialTorus { uv, fraction, .. } = *recipe {
                    let motion = axial.as_ref()
                        .ok_or(solidgrad_tessellate::frozen::FrozenError::RecipeOutOfRange)?
                        .at(uv, fraction);
                    vel += motion.velocity(seeding);
                }
                if let NodeRecipe::TangentBand(band) = *recipe {
                    vel += crate::band::Motion::new(brep, &ci, band, p)?.velocity(seeding);
                }
                anchor_check(i, &p, &plan.base_positions[i])?;
                positions.push(p);
                velocities.push(vel);
            }
            NodeRecipe::Boundary { face_a, face_b, .. } => {
                // A trim-boundary node: position from the two-surface
                // Newton refinement; the two surface equations constrain
                // normal motion and circular rims also follow their axis.
                let sidx = |slot: u32| -> Result<usize, DiffError> {
                    let face_id = *ci
                        .faces
                        .get(slot as usize)
                        .ok_or(FrozenError::RecipeOutOfRange)?;
                    Ok(topo.faces[face_id].surface_index)
                };
                let (sidx_a, sidx_b) = (sidx(face_a)?, sidx(face_b)?);
                let sa = brep.geometry.surfaces[sidx_a].as_ref();
                let sb = brep.geometry.surfaces[sidx_b].as_ref();
                let anchor = plan.base_positions[i];
                let x = refine_boundary_point(sa, sb, &anchor)
                    .ok_or(FrozenError::BoundarySolveFailed { node: i })?;
                anchor_check(i, &x, &anchor)?;
                let mut rows = vec![
                    constraint_row(sa, seeding.get(sidx_a), &x)?,
                    constraint_row(sb, seeding.get(sidx_b), &x)?,
                ];
                if let Some((_, row)) = rim_row(brep, sidx_a, sidx_b, seeding, &x) {
                    rows.push(row);
                }
                let v = solve_vertex_velocity(&rows)?;
                positions.push(x);
                velocities.push(v);
            }
        }
    }

    for sample in plan.rim_samples() {
        let s = sample?;
        let (idx, wall) = crate::rim::support(brep, &ci, s)?;
        let (x, v) = crate::rim::first(
            s, wall, seeding.get(idx),
            s.ends.map(|i| positions[i]), s.ends.map(|i| velocities[i]),
        )?;
        anchor_check(s.node, &x, &plan.base_positions[s.node])?;
        positions[s.node] = x;
        velocities[s.node] = v;
    }
    for ray in plan.ring_rays() {
        let ray = ray?;
        let id = *ci
            .faces
            .get(ray.face as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let idx = topo.faces[id].surface_index;
        let surface = brep.geometry.surfaces[idx].as_ref();
        let patch = lifted.get(&ray.face).ok_or(FrozenError::RecipeOutOfRange)?;
        crate::slide::first(ray, plan, surface, patch, &mut velocities)?;
    }
    for ray in plan.cone_rays() {
        let s = ray?;
        let q = s.point(s.inputs.map(|i| {
            let (p, v) = (positions[i], velocities[i]);
            tang::Point3::new(
                tang::Dual::new(p.x, v.x),
                tang::Dual::new(p.y, v.y),
                tang::Dual::new(p.z, v.z),
            )
        }));
        let x = Point3::new(q.x.real, q.y.real, q.z.real);
        anchor_check(s.node, &x, &plan.base_positions[s.node])?;
        positions[s.node] = x;
        velocities[s.node] = Vec3::new(q.x.dual, q.y.dual, q.z.dual);
    }
    for sample in plan.rulings() {
        let (i, a, b, t) = sample?;
        positions[i] = positions[a] + (positions[b] - positions[a]) * t;
        velocities[i] = velocities[a] * (1.0 - t) + velocities[b] * t;
    }
    for sample in plan.disk_centers() {
        use solidgrad_tessellate::frozen::{disk_mean, disk_mean_vector};
        let (i, rim) = sample?;
        positions[i] = disk_mean(rim, &positions);
        velocities[i] = disk_mean_vector(rim, &velocities);
    }
    for sample in plan.cylinder_fans() {
        use solidgrad_tessellate::frozen::{disk_mean, disk_mean_vector};
        let (i, slot, rim) = sample?;
        let (idx, wall) = crate::fan::support(brep, &ci, slot)?;
        let (p, v) = crate::fan::first(
            wall, seeding.get(idx), disk_mean(rim, &positions), disk_mean_vector(rim, &velocities),
        )?;
        anchor_check(i, &p, &plan.base_positions[i])?;
        positions[i] = p;
        velocities[i] = v;
    }
    Ok(SeamMesh {
        positions,
        velocities,
        triangles: plan.triangles.clone(),
        recipes: plan.nodes.clone(),
    })
}

/// Volume and dV/dθ of a seam mesh: nodes are packed into `Dual<f64>`
/// points (real = position, dual = velocity) and pushed through the shared
/// generic volume integral
/// ([`solidgrad_tessellate::frozen::mesh_volume`] — the same integrator
/// the FD oracle uses at `f64`), so
/// `dV/dθ = Σ_i (∂V/∂x_i) · (dx_i/dθ)` falls out of dual arithmetic.
pub fn volume_with_derivative(seam: &SeamMesh) -> (f64, f64) {
    let pts: Vec<tang::Point3<Dual<f64>>> = seam
        .positions
        .iter()
        .zip(&seam.velocities)
        .map(|(p, v)| {
            tang::Point3::new(
                Dual::new(p.x, v.x),
                Dual::new(p.y, v.y),
                Dual::new(p.z, v.z),
            )
        })
        .collect();
    let vol = mesh_volume(&pts, &seam.triangles);
    (vol.real, vol.dual)
}

#[cfg(test)]
#[test]
fn partial_turn_transports_material_angles_and_their_pullbacks() {
    use solidgrad_sketch::{revolve, SketchProfile};
    use solidgrad_tessellate::frozen::{capture_plan, evaluate_plan};
    use solidgrad_tessellate::TessellationParams;

    let profile = SketchProfile::rectangle(Point3::new(5., 0., 0.), Vec3::x(), Vec3::z(), 3., 10.);
    let build = |a| revolve(&profile, Point3::origin(), Vec3::z(), a).unwrap();
    for (degrees, count, height) in [0.1_f64, 90., 180., 227.5, 359.999]
        .into_iter()
        .flat_map(|angle| {
            [(79, 1), (79, 5), (192, 1), (512, 1), (512, 2), (768, 1)]
                .map(|(n, h)| (angle, n, h))
        })
    {
        let a = degrees.to_radians();
        let h = 1e-7;
        let base = build(a);
        let plus = build(a + h);
        let minus = build(a - h);
        let mut params = TessellationParams::from_segments(count);
        params.height_segments = height;
        let plan = capture_plan(&base, &params).unwrap();
        let intervals = count.min(512) as usize;
        let interior = 2 * (intervals - 1) * (height as usize - 1);
        assert_eq!(plan.nodes.len(), 4 * (intervals + 1) + interior);
        assert_eq!(plan.rulings().count(), interior);
        assert_eq!(plan.triangles.len(), 2 * plan.nodes.len() - 4);
        let prepared = crate::prepare_synthesis(&base).unwrap();
        let seed = crate::synthesize_from_builds(&prepared, &plus, &minus, h).unwrap();
        let seam = evaluate_with_sensitivity(&base, &plan, &seed).unwrap();
        let hi = evaluate_plan(&plus, &plan).unwrap();
        let lo = evaluate_plan(&minus, &plan).unwrap();
        let mut weights = Vec::new();
        let mut expected = 0.;
        for (i, p) in seam.positions.iter().enumerate() {
            let fraction = p.y.atan2(p.x).rem_euclid(std::f64::consts::TAU) / a;
            let velocity = Vec3::new(-p.y, p.x, 0.) * fraction;
            let fd = (hi.positions[i] - lo.positions[i]) / (2. * h);
            let u = i as f64;
            let w = Vec3::new(u.cos(), (u * 0.73).sin(), u.sin());
            weights.push(w);
            expected += w.dot(velocity);
            assert!((velocity - fd).norm() < 1e-6);
            assert!((velocity - seam.velocities[i]).norm() < 1e-6);
        }
        let pullback = crate::evaluate_with_pullback(&base, &plan, &weights).unwrap();
        assert!((pullback.contract_checked(&seed).unwrap() - expected).abs() < 1e-5);
        let dv = 0.5 * 10. * (64. - 25.) * (a / intervals as f64).cos();
        assert!((volume_with_derivative(&seam).1 - dv).abs() < 1e-5);
    }
}

#[cfg(test)]
mod periodic_tests {
    use super::*;
    use solidgrad::solidgrad_step::{read_step_from_buffer_with_report, write_step_to_buffer};
    use solidgrad_geom::{Surface, SurfaceKind};
    use solidgrad_nurbs::{NurbsSurface, WeightedPoint};
    use solidgrad_primitives::make_cylinder;
    use solidgrad_tessellate::{frozen::capture_plan, tessellate_brep_with, TessellationParams};

    #[test]
    fn translated_rational_wall_keeps_each_rim_sample() {
        // Import two real closed circles. Change the lateral support to
        // four rational quadratic quarters without altering the trims.
        let bytes = write_step_to_buffer(&make_cylinder(3., 6., 64)).unwrap();
        let mut read = read_step_from_buffer_with_report(&bytes).unwrap();
        let b = read.solids.first_mut().unwrap();
        let side = b
            .geometry
            .surfaces
            .iter()
            .position(|s| s.surface_type() == SurfaceKind::Cylinder)
            .unwrap();
        let mut poles = Vec::new();
        for z in [0., 6.] {
            for (x, y) in [
                (3., 0.),
                (3., 3.),
                (0., 3.),
                (-3., 3.),
                (-3., 0.),
                (-3., -3.),
                (0., -3.),
                (3., -3.),
                (3., 0.),
            ] {
                let w = if x * y == 0. {
                    1.
                } else {
                    std::f64::consts::FRAC_1_SQRT_2
                };
                poles.push(WeightedPoint::new(Point3::new(x, y, z), w));
            }
        }
        let knots = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
        let mut s = NurbsSurface::new(poles, 9, 2, knots, vec![0., 0., 1., 1.], 2, 1);
        assert!(s.is_extruded_in_v());
        s.control_points[12].weight += 0.01;
        assert!(!s.is_extruded_in_v());
        s.control_points[12].weight = s.control_points[3].weight;
        b.geometry.surfaces[side] = Box::new(s);
        let params = TessellationParams::from_segments(128);
        let plan = capture_plan(b, &params).unwrap();
        let mesh = tessellate_brep_with(b, params);
        assert!(mesh.boundary_edges().is_empty());
        let volume = mesh_volume(&plan.base_positions, &plan.triangles);
        assert!(
            (volume - 54. * std::f64::consts::PI).abs() < 0.02,
            "{volume}"
        );
        let v = Vec3::new(0.25, -0.36, 0.47);
        let mut seed = ParamSeeding::new();
        for i in 0..b.geometry.surfaces.len() {
            seed.seed(i, crate::SurfaceSeed::Translate { velocity: v });
        }
        let m = evaluate_with_sensitivity(b, &plan, &seed).unwrap();
        let mut checked = 0;
        for (recipe, velocity) in plan.nodes.iter().zip(&m.velocities) {
            if matches!(recipe, NodeRecipe::TopoVertex { .. }) {
                assert!((*velocity - v).norm() < 1e-9);
                checked += 1;
            }
        }
        assert!(checked >= 64);

        // With two planar spline caps, all samples can use matched
        // stations. Keep the planes fixed and change the wall radius
        // through its poles. Every added rim sample must follow it.
        use solidgrad_math::Point2;
        use solidgrad_nurbs::BSplineSurface;
        for surface in b.geometry.surfaces.iter_mut() {
            if surface.surface_type() != SurfaceKind::Plane {
                continue;
            }
            let uv = Point2::new(0., 0.);
            let z = surface.evaluate(uv).z;
            let a = 4. * surface.normal(uv).as_ref().z.signum();
            // Offset the support centre to distinguish it from the rim mean.
            let k = vec![0., 0., 1., 1.];
            *surface = Box::new(BSplineSurface::new(
                vec![
                    Point3::new(-a + 0.2, -4., z),
                    Point3::new(a + 0.2, -4., z),
                    Point3::new(-a + 0.2, 4., z),
                    Point3::new(a + 0.2, 4., z),
                ],
                2,
                2,
                k.clone(),
                k,
                1,
                1,
            ));
        }
        let plan = capture_plan(b, &params).unwrap();
        assert!(plan.nodes.len() >= 1026);
        let mut seed = ParamSeeding::new();
        let wall = b.geometry.surfaces[side]
            .as_any()
            .downcast_ref::<NurbsSurface>()
            .unwrap();
        for (index, pole) in wall.control_points.iter().enumerate() {
            let velocity = Vec3::new(pole.point.x, pole.point.y, 0.);
            seed.seed(
                side,
                crate::SurfaceSeed::BSplineControlPoint { index, velocity },
            );
        }
        let m = evaluate_with_sensitivity(b, &plan, &seed).unwrap();
        let mut sampled = 0;
        for (p, velocity) in plan.base_positions.iter().zip(&m.velocities) {
            assert!(p.z.abs() < 1e-8 || (p.z - 6.).abs() < 1e-8, "{p:?}");
            if p.x.hypot(p.y) > 1. {
                assert!(
                    (*velocity - Vec3::new(p.x, p.y, 0.)).norm() < 1e-8,
                    "{p:?} {velocity:?}"
                );
                sampled += 1;
            } else {
                assert!((p.x - 0.2).abs() < 1e-9 && velocity.norm() < 1e-9);
            }
        }
        assert_eq!(sampled, plan.nodes.len() - 2);
    }
}

#[cfg(test)]
mod meridian_tests {
    use super::*;
    use solidgrad_geom::CylinderSurface;
    use solidgrad_math::Dir3;

    #[test]
    fn distant_start_needs_unique_support_at_both_ends() {
        let mut start = CylinderSurface::new(0.001);
        start.center = Point3::new(100_000., 0., 0.);
        let mut other = start.clone();
        other.ref_dir = Dir3::new_normalize(Vec3::y());
        let a = start.center + Vec3::x() * start.radius;
        let b = a + Vec3::z() * 0.01;
        assert_eq!(cylinder_phase(&start, &a).unwrap().0, 0);
        assert!(rounded_start(&start, &other, [a, b]));
        assert!(!rounded_start(&other, &start, [a, b]));
        assert!(!rounded_start(&start, &start, [a, b]));
        // A large X coordinate cannot excuse a tangential Y offset,
        // even when only one end of the generator is inconsistent.
        let near = b + Vec3::y() * 5e-12;
        assert!(!rounded_start(&start, &other, [a, near]));
    }

    #[test]
    fn tilted_distant_shared_generator_keeps_roundoff_bound_and_rejects_skew() {
        use solidgrad_geom::{GeometryStore, Surface};
        use solidgrad_math::Transform;
        use solidgrad_topo::{Orientation, ShellType, Topology};

        // Two reversed split-arc walls on a tilted cylinder translated by 7.5e7 mm along Y.
        let tilt = Transform::rotation_x(27.0_f64.to_radians())
            .then(&Transform::rotation_y(-19.0_f64.to_radians()));
        let shift = Transform::translation(0.0, 7.5e7, 0.0);
        let tr = tilt.then(&shift);

        let r = 1.1;
        let base_a = CylinderSurface::new(r);
        let mut base_b = CylinderSurface::new(r);
        base_b.ref_dir = Dir3::new_normalize(Vec3::y());

        let mut geom = GeometryStore::new();
        geom.add_surface(base_a.transform(&tr));
        geom.add_surface(base_b.transform(&tr));

        let make_brep = |skew: Vec3| {
            let mut topo = Topology::new();
            // Shared generator at u = pi/2 (start of wall b, end of wall a).
            let p_bot = tr.apply_point(&Point3::new(0.0, r, 0.0));
            let p_top = tr.apply_point(&Point3::new(0.0, r, 10.0)) + skew;
            let p_a_bot = tr.apply_point(&Point3::new(r, 0.0, 0.0));
            let p_a_top = tr.apply_point(&Point3::new(r, 0.0, 10.0));
            let p_b_bot = tr.apply_point(&Point3::new(-r, 0.0, 0.0));
            let p_b_top = tr.apply_point(&Point3::new(-r, 0.0, 10.0));

            let vb = topo.add_vertex(p_bot);
            let vt = topo.add_vertex(p_top);
            let vab = topo.add_vertex(p_a_bot);
            let vat = topo.add_vertex(p_a_top);
            let vbb = topo.add_vertex(p_b_bot);
            let vbt = topo.add_vertex(p_b_top);

            // Reversed cut walls: wall a runs down the shared generator (vt -> vb);
            // wall b (starting at u = pi/2) runs up the shared generator (vb -> vt).
            let ha0 = topo.add_half_edge(vt);
            let ha1 = topo.add_half_edge(vb);
            let ha2 = topo.add_half_edge(vab);
            let ha3 = topo.add_half_edge(vat);
            let la = topo.add_loop(&[ha0, ha1, ha2, ha3]);
            let fa = topo.add_face(la, 0, Orientation::Reversed);
            topo.faces[fa].sketch_arc_steps = Some(8);

            let hb0 = topo.add_half_edge(vb);
            let hb1 = topo.add_half_edge(vt);
            let hb2 = topo.add_half_edge(vbt);
            let hb3 = topo.add_half_edge(vbb);
            let lb = topo.add_loop(&[hb0, hb1, hb2, hb3]);
            let fb = topo.add_face(lb, 1, Orientation::Reversed);
            topo.faces[fb].sketch_arc_steps = Some(8);

            topo.add_edge(ha0, hb0);
            let shell = topo.add_shell(vec![fa, fb], ShellType::Outer);
            let solid_id = topo.add_solid(shell);
            topo.split_arc_opening = true;
            let brep = BRepSolid {
                topology: topo,
                geometry: geom.clone(),
                solid_id,
            };
            (brep, vb, p_bot)
        };

        let incident: BTreeSet<usize> = [0, 1].into_iter().collect();
        // Valid tilted distant generator must select chart 1 (starting at the shared edge).
        let (brep_ok, vb_ok, p_bot) = make_brep(Vec3::zeros());
        assert_eq!(shared_meridian(&brep_ok, vb_ok, &incident, &p_bot), Some(1));

        // Genuinely skewed generator (+1e-5 mm along untranslated X) must still refuse.
        let (brep_skew, vb_skew, p_bot_s) = make_brep(Vec3::new(1e-5, 0.0, 0.0));
        assert_eq!(shared_meridian(&brep_skew, vb_skew, &incident, &p_bot_s), None);
    }
}
