//! Axis-aligned bounding box computation and face-pair filtering.
//!
//! Used as a broadphase filter: only face pairs with overlapping AABBs
//! need surface-surface intersection tests.

use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::FaceId;

/// Half-width along a unit direction. A torus sweeps a ball around
/// its major circle, so their projected half-widths add. The cross
/// product retains small tilts even when the cosine rounds to one.
pub(crate) fn torus_extent(t: &vcad_kernel_geom::TorusSurface, direction: Vec3) -> f64 {
    t.major_radius * t.axis.as_ref().cross(direction).norm() + t.minor_radius
}

/// Axis-aligned bounding box in 3D.
#[derive(Debug, Clone, Copy)]
pub struct Aabb3 {
    /// Minimum corner.
    pub min: Point3,
    /// Maximum corner.
    pub max: Point3,
}

impl Aabb3 {
    /// Create an AABB from min and max corners.
    pub fn new(min: Point3, max: Point3) -> Self {
        Self { min, max }
    }

    /// Create an empty (inverted) AABB suitable for expansion.
    pub fn empty() -> Self {
        Self {
            min: Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            max: Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        }
    }

    /// Expand this AABB to include a point.
    pub fn include_point(&mut self, p: &Point3) {
        self.min.x = self.min.x.min(p.x);
        self.min.y = self.min.y.min(p.y);
        self.min.z = self.min.z.min(p.z);
        self.max.x = self.max.x.max(p.x);
        self.max.y = self.max.y.max(p.y);
        self.max.z = self.max.z.max(p.z);
    }

    /// Test if two AABBs overlap (touching counts as overlap).
    pub fn overlaps(&self, other: &Aabb3) -> bool {
        self.min.x <= other.max.x
            && self.max.x >= other.min.x
            && self.min.y <= other.max.y
            && self.max.y >= other.min.y
            && self.min.z <= other.max.z
            && self.max.z >= other.min.z
    }

    /// Expand the AABB by a tolerance in all directions.
    pub fn expand(&mut self, tol: f64) {
        self.min.x -= tol;
        self.min.y -= tol;
        self.min.z -= tol;
        self.max.x += tol;
        self.max.y += tol;
        self.max.z += tol;
    }
}

/// [`face_aabb`], tightened for rendering.
///
/// Cylinder and cone faces are boxed by the full turn between their loops'
/// extreme heights, about the surface's real axis. `face_aabb` keeps
/// shapes the boolean pipeline's candidate selection is tuned against (a
/// `0.3·r` pad on partial cylinder faces, a Z-axis assumption on full ones,
/// a cone's apex always included); for a renderer those balloon or
/// misplace the box — a far-off chamfer apex inflates the BVH root and the
/// camera zooms out — or under-cover an arc much past 120°.
pub fn face_render_aabb(brep: &BRepSolid, face_id: FaceId) -> Aabb3 {
    let surface = &brep.geometry.surfaces[brep.topology.faces[face_id].surface_index];
    if let Some(cyl) = surface
        .as_any()
        .downcast_ref::<vcad_kernel_geom::CylinderSurface>()
    {
        let axis = cyl.axis.into_inner();
        let (v_min, v_max) = face_axial_range(brep, face_id, |p| (p - cyl.center).dot(axis));
        return revolution_band_aabb(
            cyl.center + v_min * axis,
            cyl.radius,
            cyl.center + v_max * axis,
            cyl.radius,
            &axis,
        );
    }
    if let Some(cone) = surface
        .as_any()
        .downcast_ref::<vcad_kernel_geom::ConeSurface>()
    {
        // The apex belongs to the face only when the loops reach a single
        // ring (a drill tip: its apex VERTEX_LOOP is dropped on import).
        let axis = cone.axis.into_inner();
        let (ca, sa) = (cone.half_angle.cos(), cone.half_angle.sin());
        let (mut v_min, mut v_max) =
            face_axial_range(brep, face_id, |p| (p - cone.apex).dot(axis) / ca);
        if v_max - v_min <= 1e-9 * v_min.abs().max(v_max.abs()).max(1.0) {
            v_min = v_min.min(0.0);
            v_max = v_max.max(0.0);
        }
        return revolution_band_aabb(
            cone.apex + (v_min * ca) * axis,
            v_min.abs() * sa,
            cone.apex + (v_max * ca) * axis,
            v_max.abs() * sa,
            &axis,
        );
    }
    face_aabb(brep, face_id)
}

/// Range of `measure` over every vertex of every loop of a face.
pub(crate) fn face_axial_range(
    brep: &BRepSolid,
    face_id: FaceId,
    measure: impl Fn(Point3) -> f64,
) -> (f64, f64) {
    let topo = &brep.topology;
    let face = &topo.faces[face_id];
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &loop_id in std::iter::once(&face.outer_loop).chain(&face.inner_loops) {
        for he_id in topo.loop_half_edges(loop_id) {
            let m = measure(topo.vertices[topo.half_edges[he_id].origin].point);
            lo = lo.min(m);
            hi = hi.max(m);
        }
    }
    (lo, hi)
}

/// Axis-aligned box of two coaxial circles (and so of the full-turn band of
/// any cylinder or cone between them). A circle of radius `r` about unit
/// axis `a` extends `r·sqrt(1 − a_i²)` along world axis `i`.
fn revolution_band_aabb(c0: Point3, r0: f64, c1: Point3, r1: f64, axis: &Vec3) -> Aabb3 {
    let ext = |r: f64| {
        Vec3::new(
            r * (1.0 - axis.x * axis.x).max(0.0).sqrt(),
            r * (1.0 - axis.y * axis.y).max(0.0).sqrt(),
            r * (1.0 - axis.z * axis.z).max(0.0).sqrt(),
        )
    };
    let mut aabb = Aabb3::empty();
    for (c, r) in [(c0, r0), (c1, r1)] {
        let e = ext(r);
        aabb.include_point(&(c - e));
        aabb.include_point(&(c + e));
    }
    aabb
}

/// Prove separation along the common normal of the two cylinder axes.
/// For a partial extruded wall, use its trimmed angular interval. Other
/// cylinders are bounded by a full turn, independent of their axial trims.
pub(crate) fn cylinder_faces_are_separated(
    a: &BRepSolid,
    face_a: FaceId,
    b: &BRepSolid,
    face_b: FaceId,
) -> bool {
    let (Some(ca), Some(cb)) = (cylinder_surface(a, face_a), cylinder_surface(b, face_b)) else {
        return false;
    };
    let across = ca.axis.as_ref().cross(cb.axis.as_ref());
    if across.norm() < 1e-9 {
        return false;
    }
    let direction = across.normalize();
    let (a_lo, a_hi) = cylinder_radial_range(a, face_a, ca, direction);
    let (b_lo, b_hi) = cylinder_radial_range(b, face_b, cb, direction);
    let delta = cb.center - ca.center;
    let shift = delta.dot(direction);
    let tol = 1e-9 * delta.norm().max(ca.radius).max(cb.radius).max(1.0);
    a_hi + tol < b_lo + shift || b_hi + shift + tol < a_lo
}

/// An octant of a box fillet is within its radius of each of three
/// incident wall planes. For an axial drill, require clearance from the
/// *whole* rim of the planar cap. Testing just the octant can expose an
/// unresolved intersection with an adjacent cylindrical blend.
pub(crate) fn octant_misses_cylinder(
    stock: &BRepSolid,
    corner: FaceId,
    tool: &BRepSolid,
    wall: FaceId,
) -> bool {
    let topo = &stock.topology;
    let face = &topo.faces[corner];
    if !topo.follows_rounded_stock(face.surface_index) {
        return false;
    }
    let Some(s) = stock.geometry.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<vcad_kernel_geom::SphereSurface>()
    else {
        return false;
    };
    let Some(c) = cylinder_surface(tool, wall) else {
        return false;
    };
    let axis = *c.axis.as_ref();
    let mut sides = 0;
    let mut ends = 0;
    for f in topo.faces.values() {
        let Some(plane) = stock.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<vcad_kernel_geom::Plane>()
        else {
            continue;
        };
        let n = *plane.normal_dir.as_ref();
        if n.cross(axis).norm() < 1e-10 {
            ends += 1;
            continue;
        }
        let tilt = n.dot(axis).abs();
        if tilt > 1e-10 {
            return false;
        }
        // The sphere center is interior to the stock's support planes,
        // irrespective of how a copied plane's normal is oriented.
        let inside = (s.center - plane.origin).dot(n);
        let delta = c.center - plane.origin;
        let extent = (s.center - c.center).dot(axis).abs() + s.radius;
        let margin = 1e-9 * (1. + delta.norm() + extent + c.radius);
        let clearance = delta.dot(n) * inside.signum() - c.radius - tilt * extent;
        if !(inside.abs() > margin && clearance > s.radius + margin) {
            return false;
        }
        sides += 1;
    }
    ends == 2 && sides == 4
}

/// A disk on the end of a post can miss a rounded shoulder even when
/// its infinite plane intersects the cylinder on both sides. Bound the
/// cylinder along an axis perpendicular to both normals, and the disk
/// by its radius. No claim is made for nearly parallel axes.
pub(crate) fn disk_misses_cylinder(
    disk: &BRepSolid,
    cap: FaceId,
    wall: &BRepSolid,
    face: FaceId,
) -> bool {
    let Some(cyl) = cylinder_surface(wall, face) else {
        return false;
    };
    let Some((center, radius, normal)) = crate::split::get_disk_circle_params(disk, cap) else {
        return false;
    };
    let across = normal.cross(*cyl.axis.as_ref());
    if across.norm() < 1e-9 {
        return false;
    }
    let direction = across.normalize();
    let (lo, hi) = cylinder_radial_range(wall, face, cyl, direction);
    let delta = center - cyl.center;
    let d = delta.dot(direction);
    let tol = 1e-6_f64.max(1e-9 * delta.norm().max(radius).max(cyl.radius));
    d + radius + tol < lo || d - radius - tol > hi
}

fn cylinder_surface(brep: &BRepSolid, face: FaceId) -> Option<&CylinderSurface> {
    let surface = brep.topology.faces.get(face)?.surface_index;
    brep.geometry.surfaces.get(surface)?.as_any().downcast_ref()
}

fn cylinder_radial_range(
    brep: &BRepSolid,
    face: FaceId,
    cylinder: &CylinderSurface,
    direction: Vec3,
) -> (f64, f64) {
    use std::f64::consts::{PI, TAU};

    let Some((u_lo, u_hi)) = cylinder_strip_angles(brep, face, cylinder) else {
        return (-cylinder.radius, cylinder.radius);
    };
    let radial_y = cylinder.axis.as_ref().cross(cylinder.ref_dir.as_ref());
    let peak = radial_y
        .dot(direction)
        .atan2(cylinder.ref_dir.as_ref().dot(direction));
    let lo = (u_lo - peak).cos() * cylinder.radius;
    let hi = (u_hi - peak).cos() * cylinder.radius;
    let covers = |u: f64| (u - u_lo).rem_euclid(TAU) <= u_hi - u_lo;
    (
        if covers(peak + PI) {
            -cylinder.radius
        } else {
            lo.min(hi)
        },
        if covers(peak) {
            cylinder.radius
        } else {
            lo.max(hi)
        },
    )
}

/// Recognize the rectangular UV trim of an extruded arc from its ordered
/// boundary: two circular rims connected by two axial generators.
fn cylinder_strip_angles(
    brep: &BRepSolid,
    face: FaceId,
    cylinder: &CylinderSurface,
) -> Option<(f64, f64)> {
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    const ANGULAR_TOL: f64 = 1e-9;

    let topo = &brep.topology;
    let face = &topo.faces[face];
    let axis = cylinder.axis.as_ref();
    let radial_x = cylinder.ref_dir.as_ref();
    let radial_y = axis.cross(radial_x);
    let uv: Vec<_> = topo
        .loop_half_edges(face.outer_loop)
        .map(|he| {
            let rel = topo.vertices[topo.half_edges[he].origin].point - cylinder.center;
            (rel.dot(radial_y).atan2(rel.dot(radial_x)), rel.dot(axis))
        })
        .collect();
    if !face.inner_loops.is_empty() {
        return None;
    }

    let axial_tol = 1e-9 * cylinder.radius.max(1.0);
    // A planar box fillet has just four corners. The endpoints alone
    // cannot distinguish a quarter turn from its three-quarter complement.
    // Require on-cylinder corners and the short trim's oriented UV winding.
    // A full cylinder's coincident seam fails the nonzero sweep test below.
    if uv.len() == 4 {
        for he in topo.loop_half_edges(face.outer_loop) {
            let rel = topo.vertices[topo.half_edges[he].origin].point - cylinder.center;
            if (rel.cross(*axis).norm() - cylinder.radius).abs() > axial_tol {
                return None;
            }
        }
    } else if uv.len() < 8 {
        return None;
    }
    let (mut u, _) = uv[0];
    let (mut lo, mut hi) = (u, u);
    let mut axial_edges = 0;
    let mut angular_travel = 0.0;
    let mut signed_area = 0.0;
    for ((a, v_a), (b, v_b)) in uv.iter().zip(uv.iter().cycle().skip(1)) {
        let du = (b - a + PI).rem_euclid(TAU) - PI;
        let dv = (v_b - v_a).abs();
        if du.abs() <= ANGULAR_TOL && dv > axial_tol {
            axial_edges += 1;
        } else if du.abs() <= ANGULAR_TOL || du.abs() > FRAC_PI_2 + ANGULAR_TOL || dv > axial_tol {
            return None;
        }
        signed_area += (u - uv[0].0) * (v_b - v_a);
        u += du;
        lo = lo.min(u);
        hi = hi.max(u);
        angular_travel += du.abs();
    }
    let span = hi - lo;
    if uv.len() == 4
        && ((span - FRAC_PI_2).abs() > ANGULAR_TOL
            || signed_area.abs() <= axial_tol
            || (signed_area > 0.0) != (face.orientation == vcad_kernel_topo::Orientation::Forward))
    {
        return None;
    }
    if axial_edges != 2
        || (u - uv[0].0).abs() > ANGULAR_TOL
        || (angular_travel - 2.0 * span).abs() > ANGULAR_TOL
        || span >= TAU - ANGULAR_TOL
    {
        return None;
    }
    Some((lo - ANGULAR_TOL, hi + ANGULAR_TOL))
}


/// Rectangular trim of a cylindrical face, in the face's own `(u, v)`
/// parameters (`u` angle about the axis, `v` axial coordinate). Only the
/// two trim families whose region is exactly a rectangle are recognized:
/// a strip (an extruded arc, e.g. a box side blend) and a full band (a
/// bore wall between two constant-`v` rims). Anything else — wavy rims,
/// holes, patch trims from earlier booleans — returns `None` and callers
/// must not draw conclusions from it.
#[derive(Debug)]
pub(crate) enum CylinderTrim {
    /// `u ∈ [u_lo, u_hi]`, `v ∈ [v_lo, v_hi]`.
    Strip {
        u_lo: f64,
        u_hi: f64,
        v_lo: f64,
        v_hi: f64,
    },
    /// Full turn, `v ∈ [v_lo, v_hi]`.
    Band { v_lo: f64, v_hi: f64 },
}

pub(crate) fn cylinder_trim(
    brep: &BRepSolid,
    face_id: FaceId,
) -> Option<(&CylinderSurface, CylinderTrim)> {
    let face = brep.topology.faces.get(face_id)?;
    if !face.inner_loops.is_empty() {
        return None;
    }
    let cyl = cylinder_surface(brep, face_id)?;
    let axis = *cyl.axis.as_ref();
    let (v_lo, v_hi) = face_axial_range(brep, face_id, |p| (p - cyl.center).dot(axis));
    if !(v_hi > v_lo) {
        return None;
    }
    // Full band first: a frozen band's dense rings also satisfy the strip
    // recognizer, with a spurious angular gap at the seam. The band test
    // mirrors `trim::point_in_face`: two unique seam vertices, or dense
    // vertices on exactly two `v` levels covering the full turn. A dense
    // strip spanning more than three quarters of a turn is read as a band
    // here just as it is there; that only ever widens the trim, so the
    // partial-loop test below can miss a crossing, never invent one.
    let verts: Vec<Point3> = brep
        .topology
        .loop_half_edges(face.outer_loop)
        .map(|he| brep.topology.vertices[brep.topology.half_edges[he].origin].point)
        .collect();
    let mut unique: Vec<Point3> = Vec::new();
    for v in &verts {
        if !unique.iter().any(|u| (*u - *v).norm() < 1e-6) {
            unique.push(*v);
        }
    }
    let full_band = unique.len() == 2 || {
        unique.len() >= 8
            && unique.iter().all(|p| {
                let v = (p - cyl.center).dot(axis);
                (v - v_lo).abs() < 1e-6 || (v - v_hi).abs() < 1e-6
            })
            && {
                let ref_dir = cyl.ref_dir.as_ref();
                let y_dir = axis.cross(ref_dir);
                let mut us: Vec<f64> = unique
                    .iter()
                    .map(|p| {
                        let d = *p - cyl.center;
                        d.dot(y_dir).atan2(d.dot(ref_dir)).rem_euclid(std::f64::consts::TAU)
                    })
                    .collect();
                us.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let mut max_gap = us[0] + std::f64::consts::TAU - us[us.len() - 1];
                for w in us.windows(2) {
                    max_gap = max_gap.max(w[1] - w[0]);
                }
                max_gap < std::f64::consts::FRAC_PI_2
            }
    };
    if full_band {
        return Some((cyl, CylinderTrim::Band { v_lo, v_hi }));
    }
    let (u_lo, u_hi) = cylinder_strip_angles(brep, face_id, cyl)?;
    Some((
        cyl,
        CylinderTrim::Strip {
            u_lo,
            u_hi,
            v_lo,
            v_hi,
        },
    ))
}

/// Signed margin (mm) of a point on the cylinder from the trim rectangle:
/// positive inside, negative outside, magnitude the smaller of the axial
/// distance and the angular distance scaled by the radius. The point is
/// assumed to lie on the cylinder surface, as loop points do.
fn trim_margin(cyl: &CylinderSurface, trim: &CylinderTrim, p: &Point3) -> f64 {
    let axis = *cyl.axis.as_ref();
    let rel = *p - cyl.center;
    let v = rel.dot(axis);
    let (v_lo, v_hi) = match trim {
        CylinderTrim::Strip { v_lo, v_hi, .. } | CylinderTrim::Band { v_lo, v_hi } => (*v_lo, *v_hi),
    };
    let mut margin = (v - v_lo).min(v_hi - v);
    if let CylinderTrim::Strip { u_lo, u_hi, .. } = trim {
        let ref_dir = cyl.ref_dir.as_ref();
        let y_dir = axis.cross(ref_dir);
        let u_raw = rel.dot(y_dir).atan2(rel.dot(ref_dir));
        // Shift by whole turns to the representative nearest the strip, so
        // the margin measures angular distance to the strip, not to a
        // branch cut.
        let center = 0.5 * (u_lo + u_hi);
        let u = u_raw
            + std::f64::consts::TAU
                * ((center - u_raw) / std::f64::consts::TAU).round();
        margin = margin.min((u - u_lo).min(u_hi - u) * cyl.radius);
    }
    margin
}

/// Does a perpendicular-unequal cylinder pair cross only *partially* —
/// some arc of an intersection loop lying in both faces' trims while the
/// rest of the loop leaves at least one trim?
///
/// The cylindrical splitters consume whole loops (a profile winding one
/// face, a patch inside the other). A partial loop — a bore reaching a
/// cylindrical side blend, where the true trim arc is a sliver against the
/// blend's boundary — is silently dropped by the probe that decides
/// whether a loop lies on both faces, and the boolean then closes the
/// bore with a straight chord across the blend boundary: a watertight
/// solid whose trim edge misses the bore surface by the penetration
/// depth. Exact mode must refuse that configuration instead.
///
/// The test is certified, not sampled: adaptive subdivision of the loop
/// parameter with a Lipschitz bound on the loop speed, against both
/// faces' rectangular trims (see [`cylinder_trim`]). It returns `true`
/// when a partial crossing is proved, and also when the loop provably
/// leaves a trim but subdivision cannot resolve whether an arc enters
/// both trims (tangency, sub-resolution clearance, near-pinching loops)
/// — that is precisely an uncertifiable trim. It returns `false` when
/// every loop is proved disjoint from at least one trim (a clear cut) or
/// wholly inside both (the supported radial-hole case), and when either
/// trim is outside the recognized families, where no conclusion is drawn
/// and existing behavior stands.
pub(crate) fn perpendicular_loop_partially_crosses(
    loops: &crate::ssi::PerpendicularLoops,
    a: &BRepSolid,
    face_a: FaceId,
    b: &BRepSolid,
    face_b: FaceId,
) -> bool {
    let (Some((cyl_a, trim_a)), Some((cyl_b, trim_b))) =
        (cylinder_trim(a, face_a), cylinder_trim(b, face_b))
    else {
        return false;
    };
    let speed = loops.speed_bound();
    // Subdivision budget across both loops. Intervals only accumulate
    // near a trim boundary; exhausting the budget with the loop known to
    // leave a trim means the crossing question is unresolved at any
    // practical resolution, which exact mode treats as uncertifiable.
    let mut budget: usize = 262_144;
    for plus in [true, false] {
        let mut found_in_both = false;
        let mut leaves_trim = false;
        let mut unresolved = false;
        // Start from 64 parameter intervals so whole-loop status is
        // usually decided without deep subdivision.
        let mut stack: Vec<(f64, f64)> = (0..64)
            .map(|i| {
                let w = std::f64::consts::TAU / 64.0;
                (i as f64 * w, (i + 1) as f64 * w)
            })
            .collect();
        while let Some((lo, hi)) = stack.pop() {
            if budget == 0 {
                unresolved = true;
                break;
            }
            budget -= 1;
            let mid = 0.5 * (lo + hi);
            let p = loops.point(mid, plus);
            let margin_a = trim_margin(cyl_a, &trim_a, &p);
            let margin_b = trim_margin(cyl_b, &trim_b, &p);
            if margin_a > 0.0 && margin_b > 0.0 {
                found_in_both = true;
            }
            if margin_a < 0.0 || margin_b < 0.0 {
                leaves_trim = true;
            }
            if found_in_both && leaves_trim {
                return true;
            }
            // Every loop point in this interval lies within `travel` of
            // the midpoint along the curve, so its margins differ from
            // the midpoint's by at most `travel`.
            let travel = speed * 0.5 * (hi - lo);
            let certainly_in_both = margin_a > travel && margin_b > travel;
            let certainly_out = margin_a < -travel || margin_b < -travel;
            if certainly_in_both || certainly_out {
                continue;
            }
            if hi - lo < 1e-10 {
                unresolved = true;
                continue;
            }
            stack.push((lo, mid));
            stack.push((mid, hi));
        }
        if leaves_trim && (found_in_both || unresolved) {
            return true;
        }
    }
    false
}


/// Compute the AABB for a face from its boundary vertex positions.
///
/// For planar faces this is exact. For curved faces (cylinder, sphere, cone)
/// this is conservative — the actual surface may extend beyond the vertices,
/// but vertex positions bound the trim loop endpoints. We add a small
/// tolerance to account for curvature.
pub fn face_aabb(brep: &BRepSolid, face_id: FaceId) -> Aabb3 {
    let topo = &brep.topology;
    let face = &topo.faces[face_id];
    let mut aabb = Aabb3::empty();

    // Include all vertices from outer loop
    for he_id in topo.loop_half_edges(face.outer_loop) {
        let v_id = topo.half_edges[he_id].origin;
        aabb.include_point(&topo.vertices[v_id].point);
    }

    // Include all vertices from inner loops (holes)
    for &inner_loop in &face.inner_loops {
        for he_id in topo.loop_half_edges(inner_loop) {
            let v_id = topo.half_edges[he_id].origin;
            aabb.include_point(&topo.vertices[v_id].point);
        }
    }

    // For curved surfaces, the surface may bulge beyond vertices.
    // Expand the AABB based on the actual surface geometry.
    let surface = &brep.geometry.surfaces[face.surface_index];
    match surface.surface_type() {
        vcad_kernel_geom::SurfaceKind::Plane => {
            // Circular boundaries (cylinder/sphere caps) have degenerate outer loops
            // with only 1-2 vertices at the seam. The AABB from these vertices alone
            // is far too small — expand based on the actual circle radius.
            //
            // We check the outer loop vertex count directly rather than AABB diagonal,
            // because inner loop vertices (from boolean holes) can inflate the diagonal
            // while the outer boundary is still a full circle that needs expansion.
            let outer_loop_len = topo.loop_len(face.outer_loop);
            if outer_loop_len <= 2 {
                if let Some(plane) = surface.as_any().downcast_ref::<vcad_kernel_geom::Plane>() {
                    let first_he = topo.loop_half_edges(face.outer_loop).next();
                    if let Some(he_id) = first_he {
                        let v_pos = topo.vertices[topo.half_edges[he_id].origin].point;
                        let to_vertex = v_pos - plane.origin;
                        let normal = plane.normal_dir.into_inner();
                        let on_plane = to_vertex - to_vertex.dot(normal) * normal;
                        let radius = on_plane.norm();

                        if radius > 1e-6 {
                            // Expand the AABB to cover the full circle
                            let x_dir = *plane.x_dir.as_ref();
                            let y_dir = *plane.y_dir.as_ref();
                            let center = plane.origin;
                            aabb = Aabb3::empty();
                            aabb.include_point(&(center + radius * x_dir + radius * y_dir));
                            aabb.include_point(&(center + radius * x_dir - radius * y_dir));
                            aabb.include_point(&(center - radius * x_dir + radius * y_dir));
                            aabb.include_point(&(center - radius * x_dir - radius * y_dir));
                        }
                    }
                }
            }
        }
        vcad_kernel_geom::SurfaceKind::Cylinder => {
            // For cylinders, check if it's a FULL wrap or PARTIAL face by examining
            // the unique vertex positions. A full cylinder has only 2 unique positions
            // (bottom seam and top seam), while a partial face has 4 distinct positions.
            if let Some(cyl) = surface
                .as_any()
                .downcast_ref::<vcad_kernel_geom::CylinderSurface>()
            {
                // Collect unique vertex positions
                let mut unique_positions: Vec<Point3> = Vec::new();
                for he_id in topo.loop_half_edges(face.outer_loop) {
                    let v_id = topo.half_edges[he_id].origin;
                    let point = topo.vertices[v_id].point;
                    // Check if this position is already in the list
                    let is_duplicate = unique_positions.iter().any(|p| {
                        (p.x - point.x).abs() < 1e-6
                            && (p.y - point.y).abs() < 1e-6
                            && (p.z - point.z).abs() < 1e-6
                    });
                    if !is_duplicate {
                        unique_positions.push(point);
                    }
                }

                // A full cylinder has 2 unique positions (seam vertices at top/bottom).
                // A partial cylinder has 4 unique positions (two at each height).
                let is_full_cylinder = unique_positions.len() <= 2;

                if is_full_cylinder {
                    // Full wrap face - expand to full cylinder extent
                    // Heights from *every* loop: a seamless wall (STEP
                    // writers emit these) is two one-vertex circles in two
                    // loops, and the outer one alone would flatten the box
                    // to the bottom ring.
                    let (v_min, v_max) = face_axial_range(brep, face_id, |p| {
                        (p - cyl.center).dot(cyl.axis.as_ref())
                    });

                    let axis = cyl.axis.as_ref();
                    let center = cyl.center;
                    let r = cyl.radius;

                    let bottom_center = center + v_min * axis;
                    let top_center = center + v_max * axis;

                    aabb = Aabb3::empty();
                    aabb.include_point(&(bottom_center + vcad_kernel_math::Vec3::new(r, r, 0.0)));
                    aabb.include_point(&(bottom_center + vcad_kernel_math::Vec3::new(r, -r, 0.0)));
                    aabb.include_point(&(bottom_center + vcad_kernel_math::Vec3::new(-r, r, 0.0)));
                    aabb.include_point(&(bottom_center + vcad_kernel_math::Vec3::new(-r, -r, 0.0)));
                    aabb.include_point(&(top_center + vcad_kernel_math::Vec3::new(r, r, 0.0)));
                    aabb.include_point(&(top_center + vcad_kernel_math::Vec3::new(r, -r, 0.0)));
                    aabb.include_point(&(top_center + vcad_kernel_math::Vec3::new(-r, r, 0.0)));
                    aabb.include_point(&(top_center + vcad_kernel_math::Vec3::new(-r, -r, 0.0)));
                } else {
                    // Partial face - vertices define the arc endpoints.
                    // The arc may bulge slightly beyond the chord, so expand by a
                    // small fraction of the radius to be conservative.
                    // For a quarter arc, max bulge is r*(1 - cos(θ/2)) ≈ 0.29r for 90°
                    let bulge_factor = 0.3 * cyl.radius;
                    aabb.expand(bulge_factor);
                }
            }
        }
        vcad_kernel_geom::SurfaceKind::Sphere => {
            // Compute AABB directly from center ± radius instead of expanding vertex box.
            // Sphere faces have degenerate pole loops (2 vertices at poles + seam point),
            // so the vertex AABB is too narrow — it doesn't account for the equatorial bulge.
            if let Some(sph) = surface
                .as_any()
                .downcast_ref::<vcad_kernel_geom::SphereSurface>()
            {
                let c = sph.center;
                let r = sph.radius;
                aabb.min.x = aabb.min.x.min(c.x - r);
                aabb.min.y = aabb.min.y.min(c.y - r);
                aabb.min.z = aabb.min.z.min(c.z - r);
                aabb.max.x = aabb.max.x.max(c.x + r);
                aabb.max.y = aabb.max.y.max(c.y + r);
                aabb.max.z = aabb.max.z.max(c.z + r);
            }
        }
        vcad_kernel_geom::SurfaceKind::Cone => {
            // For cones, compute tight bounds from apex and base circle.
            if let Some(cone) = surface
                .as_any()
                .downcast_ref::<vcad_kernel_geom::ConeSurface>()
            {
                // Compute V range from boundary vertices to find the height range
                let ca = cone.half_angle.cos();
                let mut v_min = f64::INFINITY;
                let mut v_max = f64::NEG_INFINITY;
                for he_id in topo.loop_half_edges(face.outer_loop) {
                    let v_id = topo.half_edges[he_id].origin;
                    let p = topo.vertices[v_id].point;
                    let d = p - cone.apex;
                    let v = d.dot(cone.axis.as_ref()) / ca;
                    v_min = v_min.min(v);
                    v_max = v_max.max(v);
                }
                for &inner_loop in &face.inner_loops {
                    for he_id in topo.loop_half_edges(inner_loop) {
                        let v_id = topo.half_edges[he_id].origin;
                        let p = topo.vertices[v_id].point;
                        let d = p - cone.apex;
                        let v = d.dot(cone.axis.as_ref()) / ca;
                        v_min = v_min.min(v);
                        v_max = v_max.max(v);
                    }
                }

                // The maximum radius occurs at the V value farthest from apex
                let sa = cone.half_angle.sin();
                let max_radius = v_max.abs().max(v_min.abs()) * sa;

                // Rebuild AABB from apex and the circle at maximum extent
                let center_min = cone.apex + (v_min * ca) * cone.axis.into_inner();
                let center_max = cone.apex + (v_max * ca) * cone.axis.into_inner();

                aabb = Aabb3::empty();
                aabb.include_point(&cone.apex);
                aabb.include_point(&center_min);
                aabb.include_point(&center_max);
                aabb.expand(max_radius);
            } else {
                // Fallback: conservative expansion
                let diag = ((aabb.max.x - aabb.min.x).powi(2)
                    + (aabb.max.y - aabb.min.y).powi(2)
                    + (aabb.max.z - aabb.min.z).powi(2))
                .sqrt();
                aabb.expand(diag * 0.5);
            }
        }
        vcad_kernel_geom::SurfaceKind::Bilinear => {
            // Bilinear surfaces: vertices are exact bounds (surface is defined by corners)
        }
        vcad_kernel_geom::SurfaceKind::Torus => {
            // For torus, compute tight bounds: center ± (R+r) in plane, center ± r along axis
            if let Some(torus) = surface
                .as_any()
                .downcast_ref::<vcad_kernel_geom::TorusSurface>()
            {
                let center = torus.center;
                let extent = Vec3::new(
                    torus_extent(torus, Vec3::x()),
                    torus_extent(torus, Vec3::y()),
                    torus_extent(torus, Vec3::z()),
                );
                aabb = Aabb3::new(center - extent, center + extent);
            } else {
                // Fallback: conservative expansion
                let diag = ((aabb.max.x - aabb.min.x).powi(2)
                    + (aabb.max.y - aabb.min.y).powi(2)
                    + (aabb.max.z - aabb.min.z).powi(2))
                .sqrt();
                aabb.expand(diag * 0.5);
            }
        }
        vcad_kernel_geom::SurfaceKind::BSpline => {
            // For B-spline surfaces, use conservative expansion
            // based on the vertex bounding box diagonal
            let diag = ((aabb.max.x - aabb.min.x).powi(2)
                + (aabb.max.y - aabb.min.y).powi(2)
                + (aabb.max.z - aabb.min.z).powi(2))
            .sqrt();
            aabb.expand(diag * 0.5);
        }
    }

    aabb
}

/// Compute the AABB for the entire solid.
///
/// Uses the union of all face AABBs, which properly accounts for curved surfaces
/// (cylinders, cones, spheres) that may extend beyond their boundary vertices.
pub fn solid_aabb(brep: &BRepSolid) -> Aabb3 {
    let mut aabb = Aabb3::empty();
    for (face_id, _) in &brep.topology.faces {
        let face_box = face_aabb(brep, face_id);
        aabb.include_point(&face_box.min);
        aabb.include_point(&face_box.max);
    }
    aabb
}

/// Find candidate face pairs between two solids whose AABBs overlap.
///
/// Returns `(face_from_a, face_from_b)` pairs. Only these pairs need
/// surface-surface intersection tests.
pub fn find_candidate_face_pairs(a: &BRepSolid, b: &BRepSolid) -> Vec<(FaceId, FaceId)> {
    // First check if the overall solids overlap at all
    let aabb_a = solid_aabb(a);
    let aabb_b = solid_aabb(b);
    if !aabb_a.overlaps(&aabb_b) {
        return Vec::new();
    }

    // Precompute face AABBs for solid B
    let b_faces: Vec<(FaceId, Aabb3)> = b
        .topology
        .faces
        .iter()
        .map(|(fid, _)| (fid, face_aabb(b, fid)))
        .collect();

    // Large × large operands (unioning chip-layer islands accumulates
    // 100k-face solids) make the quadratic scan below intractable; use a
    // sweep over x instead.
    let n_a = a.topology.faces.len();
    if n_a.saturating_mul(b_faces.len()) > 65_536 {
        let a_faces: Vec<(FaceId, Aabb3)> = a
            .topology
            .faces
            .iter()
            .map(|(fid, _)| (fid, face_aabb(a, fid)))
            .collect();
        return sweep_candidate_face_pairs(&a_faces, &b_faces);
    }

    let mut pairs = Vec::new();

    for (fa_id, _) in &a.topology.faces {
        let aabb_fa = face_aabb(a, fa_id);

        for &(fb_id, ref aabb_fb) in &b_faces {
            if aabb_fa.overlaps(aabb_fb) {
                pairs.push((fa_id, fb_id));
            }
        }
    }

    pairs
}

/// Sweep-and-prune broadphase over the x axis: process faces of both solids
/// in ascending `min.x`, keeping per-side active lists pruned by `max.x`,
/// and emit pairs whose y/z extents also overlap. O(n log n + k) for
/// spatially spread inputs instead of the quadratic all-pairs scan.
fn sweep_candidate_face_pairs(
    a_faces: &[(FaceId, Aabb3)],
    b_faces: &[(FaceId, Aabb3)],
) -> Vec<(FaceId, FaceId)> {
    // Event list: (min_x, side, index). Sorted ascending.
    let mut events: Vec<(f64, bool, usize)> = Vec::with_capacity(a_faces.len() + b_faces.len());
    events.extend(
        a_faces
            .iter()
            .enumerate()
            .map(|(i, (_, bb))| (bb.min.x, false, i)),
    );
    events.extend(
        b_faces
            .iter()
            .enumerate()
            .map(|(i, (_, bb))| (bb.min.x, true, i)),
    );
    events.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));

    let mut active_a: Vec<usize> = Vec::new();
    let mut active_b: Vec<usize> = Vec::new();
    let mut pairs = Vec::new();

    let yz_overlap = |p: &Aabb3, q: &Aabb3| -> bool {
        p.min.y <= q.max.y && p.max.y >= q.min.y && p.min.z <= q.max.z && p.max.z >= q.min.z
    };

    for (min_x, is_b, idx) in events {
        if is_b {
            let bb = &b_faces[idx].1;
            active_a.retain(|&ia| a_faces[ia].1.max.x >= min_x);
            for &ia in &active_a {
                if yz_overlap(&a_faces[ia].1, bb) {
                    pairs.push((a_faces[ia].0, b_faces[idx].0));
                }
            }
            active_b.push(idx);
        } else {
            let bb = &a_faces[idx].1;
            active_b.retain(|&ib| b_faces[ib].1.max.x >= min_x);
            for &ib in &active_b {
                if yz_overlap(bb, &b_faces[ib].1) {
                    pairs.push((a_faces[idx].0, b_faces[ib].0));
                }
            }
            active_a.push(idx);
        }
    }

    pairs
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_primitives::make_cube;

    #[test]
    fn tilted_torus_bounds_include_the_tube_extrema() {
        for tilt in [1e-9_f64, 0.5] {
            let mut brep = vcad_kernel_primitives::make_torus(5.0, 2.0, 32);
            let t = vcad_kernel_geom::TorusSurface::with_axis(
                Point3::origin(),
                Vec3::new(tilt.sin(), 0.0, tilt.cos()),
                5.0,
                2.0,
            );
            brep.geometry.surfaces[0] = Box::new(t);
            let bounds = solid_aabb(&brep);
            let height = 5.0 * tilt.sin() + 2.0;
            assert!((bounds.max.z - height).abs() < 1e-14);
            assert!((bounds.min.z + height).abs() < 1e-14);
        }
    }

    #[test]
    fn test_aabb_overlap() {
        let a = Aabb3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 10.0, 10.0));
        let b = Aabb3::new(Point3::new(5.0, 5.0, 5.0), Point3::new(15.0, 15.0, 15.0));
        assert!(a.overlaps(&b));
        assert!(b.overlaps(&a));

        let c = Aabb3::new(Point3::new(20.0, 20.0, 20.0), Point3::new(30.0, 30.0, 30.0));
        assert!(!a.overlaps(&c));
    }

    #[test]
    fn test_aabb_touching() {
        let a = Aabb3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 10.0, 10.0));
        let b = Aabb3::new(Point3::new(10.0, 0.0, 0.0), Point3::new(20.0, 10.0, 10.0));
        assert!(a.overlaps(&b)); // touching counts
    }

    #[test]
    fn test_non_overlapping_cubes_no_pairs() {
        // Two cubes far apart — no candidate pairs
        let a = make_cube(10.0, 10.0, 10.0);
        let mut b = make_cube(10.0, 10.0, 10.0);
        // Translate b's vertices by (100, 0, 0)
        for (_, v) in &mut b.topology.vertices {
            v.point.x += 100.0;
        }
        let pairs = find_candidate_face_pairs(&a, &b);
        assert!(pairs.is_empty());
    }

    #[test]
    fn test_overlapping_cubes_has_pairs() {
        // Two identical cubes at origin — all face pairs overlap
        let a = make_cube(10.0, 10.0, 10.0);
        let b = make_cube(10.0, 10.0, 10.0);
        let pairs = find_candidate_face_pairs(&a, &b);
        // Both have 6 faces, and all AABBs overlap
        assert!(!pairs.is_empty());
        // Could be up to 36 pairs (6×6), but some may not overlap
        assert!(pairs.len() >= 6); // at least face-to-face matches
    }

    #[test]
    fn test_partially_overlapping_cubes() {
        let a = make_cube(10.0, 10.0, 10.0);
        let mut b = make_cube(10.0, 10.0, 10.0);
        // Shift b by (5, 0, 0) — partial overlap
        for (_, v) in &mut b.topology.vertices {
            v.point.x += 5.0;
        }
        let pairs = find_candidate_face_pairs(&a, &b);
        // Some pairs should exist but not all 36
        assert!(!pairs.is_empty());
        assert!(pairs.len() < 36);
    }

    #[test]
    fn test_face_aabb_cube() {
        let brep = make_cube(10.0, 10.0, 10.0);
        // Check that the solid AABB spans (0,0,0) to (10,10,10)
        let aabb = solid_aabb(&brep);
        assert!((aabb.min.x - 0.0).abs() < 1e-10);
        assert!((aabb.min.y - 0.0).abs() < 1e-10);
        assert!((aabb.min.z - 0.0).abs() < 1e-10);
        assert!((aabb.max.x - 10.0).abs() < 1e-10);
        assert!((aabb.max.y - 10.0).abs() < 1e-10);
        assert!((aabb.max.z - 10.0).abs() < 1e-10);
    }

    #[test]
    fn sweep_emits_each_pair_exactly_once_even_with_equal_min_x() {
        // Grid of A boxes and B boxes deliberately sharing min.x values so
        // event ordering between sides at equal x is arbitrary. The sweep
        // must match the quadratic reference as a MULTISET: any duplicate
        // emission would show up as a count mismatch.
        let mk = |x0: f64, y0: f64| Aabb3 {
            min: Point3::new(x0, y0, 0.0),
            max: Point3::new(x0 + 2.0, y0 + 2.0, 1.0),
        };
        let a_faces: Vec<(FaceId, Aabb3)> = (0..6)
            .map(|i| {
                (
                    FaceId::from(slotmap::KeyData::from_ffi(i + 1)),
                    mk((i % 3) as f64, (i / 3) as f64),
                )
            })
            .collect();
        // B boxes share the same min.x lattice and overlap the A boxes.
        let b_faces: Vec<(FaceId, Aabb3)> = (0..6)
            .map(|i| {
                (
                    FaceId::from(slotmap::KeyData::from_ffi(100 + i)),
                    mk((i % 3) as f64, 0.5 + (i / 3) as f64),
                )
            })
            .collect();

        let mut swept = sweep_candidate_face_pairs(&a_faces, &b_faces);

        let mut reference: Vec<(FaceId, FaceId)> = Vec::new();
        for (fa, ba) in &a_faces {
            for (fb, bb) in &b_faces {
                if ba.overlaps(bb) {
                    reference.push((*fa, *fb));
                }
            }
        }
        swept.sort();
        reference.sort();
        assert_eq!(
            swept, reference,
            "sweep must equal quadratic reference exactly (no dups, no misses)"
        );
    }

    /// A seamless cylinder wall (no seam edge; one circle per loop) must be
    /// boxed over both rings. Sizing it from the outer loop alone flattened
    /// the box to the bottom ring, and the ray tracer's BVH then culled every
    /// ray aimed at the rest of the wall.
    #[test]
    fn test_seamless_cylinder_wall_spans_both_rings() {
        use vcad_kernel_geom::{CylinderSurface, GeometryStore};
        use vcad_kernel_topo::{Orientation, ShellType, Topology};

        let (r, h) = (5.0, 8.0);
        let mut topo = Topology::new();
        let mut geom = GeometryStore::new();
        let cyl = geom.add_surface(Box::new(CylinderSurface::new(r)));
        let v_bot = topo.add_vertex(Point3::new(r, 0.0, 0.0));
        let v_top = topo.add_vertex(Point3::new(r, 0.0, h));
        let he_bot = topo.add_half_edge(v_bot);
        let he_top = topo.add_half_edge(v_top);
        let outer = topo.add_loop(&[he_bot]);
        let inner = topo.add_loop(&[he_top]);
        let face = topo.add_face(outer, cyl, Orientation::Forward);
        topo.add_inner_loop(face, inner);
        let shell = topo.add_shell(vec![face], ShellType::Outer);
        let solid_id = topo.add_solid(shell);
        let brep = BRepSolid {
            topology: topo,
            geometry: geom,
            solid_id,
        };

        let b = face_aabb(&brep, face);
        assert!((b.min.z - 0.0).abs() < 1e-9 && (b.max.z - h).abs() < 1e-9);
        assert!((b.min.x + r).abs() < 1e-9 && (b.max.y - r).abs() < 1e-9);
    }
}
