//! M6 — seeding synthesis: derive a [`ParamSeeding`] from the build function.
//!
//! Every milestone up to M5 hand-writes its seeding: the author knows "this θ
//! grows these twenty blend radii at rate 1 while each center retreats
//! `(±1, ±1, 0)`", transcribes it into a [`ParamSeeding`], and asserts the
//! surface census by hand ([`crate::ParamSeeding::seed_where`] returns the
//! count precisely so the author *can* assert it). That is exactly the kind of
//! bookkeeping a machine should do. M6 reads the seeding off the build
//! function itself.
//!
//! # Why probe the surface *fields*, not the mesh
//!
//! The obvious alternative — finite-difference the mesh node positions and
//! call that dx/dθ — is wrong for the same reason the whole seam exists: the
//! tessellator's discrete choices are functions of θ and flip under
//! perturbation, so node `i` at θ + h is not node `i` at θ − h. Even under a
//! *frozen* plan, mesh-level FD only reproduces what the analytic seam already
//! computes and inherits the plan's O(h) correspondence noise on top.
//!
//! Surface fields are different: they are **smooth in θ with no combinatorial
//! structure**. A plane's offset, a cylinder's radius and axis, a sphere's
//! center — each is an analytic function of θ that a central difference
//! recovers to O(h²), with no branch to cross. So M6 finite-differences the
//! *fields*, hands the per-surface velocities to the seam as a
//! [`ParamSeeding`], and lets the existing analytic machinery (lift-bridge,
//! implicit rows, tangency completion) do the geometry. The seam is still
//! exact in the fields; only the θ → field map is numerical, and that map is
//! the one part with no combinatorics to get wrong.
//!
//! # Matching and observability
//!
//! Two builds of the same model enumerate the geometry store in **different
//! order** (the boolean pipeline and the fillet kernel are both
//! order-nondeterministic — a rebuild flips blend-axis signs, rotates
//! reference directions, and slides cylinder centers along their axes). So a
//! base surface cannot be found in a perturbed build by store index; it is
//! matched by **frame-invariant geometric identity** (see [`same_surface`]),
//! and the extraction reads only the **observable** field components, in the
//! base surface's own frame:
//!
//! - **Plane** — only motion along the normal is observable (in-plane origin
//!   drift is gauge). The seed is `Translate { velocity = ṅ_offset · n }`.
//! - **Cylinder** — the along-axis position of `center` is gauge (the fillet
//!   kernel slides it freely between builds), so only the radial center
//!   velocity is seeded, plus a `CylinderRadius` rate from the radius delta.
//!   Both are read in the base axis frame, so an axis-sign flip in the
//!   perturbed build cannot corrupt them.
//! - **Sphere** — center and radius are fully observable: full `Translate`
//!   velocity plus a `SphereRadius` rate.
//! - **Cone** — the apex is a genuine point of the surface's geometry (an
//!   apex slid along the axis changes the radius at every height), so the
//!   full apex velocity is observable: full `Translate` plus a `ConeAngle`
//!   rate. Only the axis *sign* is gauge (the implicit form is symmetric
//!   under it).
//! - **Torus** — like the sphere, nothing translational is gauge: full
//!   center `Translate` plus independent `TorusMajorRadius` /
//!   `TorusMinorRadius` rates.
//!
//! Composite seeds (radius rate *and* center velocity on the same blend) fall
//! out for free — [`ParamSeeding`] composes, so both are pushed. Duplicate
//! copies of a moving surface in a boolean's store are each matched and seeded
//! independently, which is exactly the invariant the vertex solve needs (see
//! [`crate::ParamSeeding::seed_where`]).
//!
//! Any change of the surface census under perturbation — a differing topology
//! signature, or a base surface with no perturbed match — is a hard error, not
//! a silently partial seeding: a step that crosses a topology change has no
//! meaningful derivative.

use std::collections::BTreeMap;

use vcad_kernel_geom::{
    BilinearSurface, ConeSurface, CylinderSurface, Plane, SphereSurface, Surface, SurfaceKind,
    TorusSurface,
};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::frozen::{topology_signature, FrozenError, TopologySignature};

use crate::seam::solid_bbox_diag;
use crate::{DiffError, ParamSeeding, SurfaceSeed};

/// Scale-aware matching and noise-floor tolerances derived from the base
/// solid's bounding-box diagonal, so synthesis works equally well on mm-scale
/// CAD models and SI metre-scale robotics assets.
#[derive(Debug, Clone, Copy)]
struct SynthTols {
    /// Max surface-offset / radius / center mismatch across a `±h` probe.
    match_tol: f64,
    /// Max face-centroid drift for disambiguating coplanar or conical faces.
    ref_tol: f64,
    /// Max `sin(angle)` (`‖a × b‖`) for axis/normal alignment across `±h`.
    angle_tol: f64,
    /// Max position/radius delta for accepting two store copies as duplicates.
    dup_pos_eps: f64,
    /// Max `sin(angle)` for accepting two store copies as duplicates.
    dup_angle_eps: f64,
    /// Noise floor below which extracted seed components are treated as zero.
    zero_tol: f64,
}

impl SynthTols {
    fn from_scale(scale: f64) -> Self {
        let s = scale.max(1e-6);
        Self {
            match_tol: (1e-4 * s).min(1e-3).max(1e-7),
            ref_tol: (5e-3 * s).max(1e-4),
            angle_tol: 5e-3, // ~0.28° linear in angle
            dup_pos_eps: (1e-10 * s).max(1e-12),
            dup_angle_eps: 1e-10,
            zero_tol: (1e-9 * s).min(1e-7).max(1e-12),
        }
    }
}

/// The frame-invariant geometric identity of a surface, extracted once per
/// live referenced surface per build. Only the kinds the seed vocabulary can
/// express are represented; other kinds are rejected up front
/// ([`DiffError::UnsupportedSynthesis`]).
#[derive(Debug, Clone)]
enum SurfInfo {
    /// Plane as `{x : normal · (x − origin) = 0}` (normal defined up to sign),
    /// paired with the centroid of its referencing face vertices to
    /// disambiguate distinct coplanar pads/flanges.
    Plane {
        /// Structural identity of either end of an intact partial turn.
        meridian: Option<usize>,
        /// Unit normal.
        normal: Vec3,
        /// A point on the plane.
        origin: Point3,
        /// Representative point on the trimmed face(s) referencing this plane.
        ref_point: Option<Point3>,
    },
    /// Cylinder by axis line, radius (axis defined up to sign; `center` sits
    /// anywhere on the axis line).
    Cylinder {
        /// A point on the axis line.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Radius.
        radius: f64,
    },
    /// Sphere by center and radius.
    Sphere {
        /// Center.
        center: Point3,
        /// Radius.
        radius: f64,
    },
    /// Cone by apex, signed axis (apex → nappe), half-angle, and a face
    /// centroid so shallow-draft cones match on the actual trimmed wall rather
    /// than on a distant fast-moving apex.
    Cone {
        /// Apex point.
        apex: Point3,
        /// Unit axis (signed, pointing into the meshed nappe).
        axis: Vec3,
        /// Half-angle (radians).
        half_angle: f64,
        /// Representative point on the trimmed cone wall.
        ref_point: Option<Point3>,
    },
    /// Torus by center, axis (up to sign) and both radii.
    Torus {
        /// Center of the ring.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Major radius.
        major: f64,
        /// Minor radius.
        minor: f64,
        /// A pair of half-turn patches may have a physical split ray.
        seam: Option<Vec3>,
    },
    /// Bilinear patch by its 4 ordered corner points `[p00, p10, p01, p11]`.
    Bilinear {
        /// Ordered corners `[p00, p10, p01, p11]`.
        corners: [Point3; 4],
    },
    /// Tensor-product B-spline surface by grid dimensions, degrees, and control points.
    BSpline {
        /// Grid size in u.
        n_u: usize,
        /// Grid size in v.
        n_v: usize,
        /// Degree in u.
        degree_u: usize,
        /// Degree in v.
        degree_v: usize,
        /// Full U and V knot vectors, including multiplicities.
        knots: [Vec<f64>; 2],
        /// Rational pole weights in the input gauge.
        weights: Option<Vec<f64>>,
        /// Control points in row-major order.
        control_points: Vec<Point3>,
    },
}

impl SurfInfo {
    /// The kind tag, for census / mismatch reporting.
    fn kind(&self) -> SurfaceKind {
        match self {
            SurfInfo::Plane { .. } => SurfaceKind::Plane,
            SurfInfo::Cylinder { .. } => SurfaceKind::Cylinder,
            SurfInfo::Sphere { .. } => SurfaceKind::Sphere,
            SurfInfo::Cone { .. } => SurfaceKind::Cone,
            SurfInfo::Torus { .. } => SurfaceKind::Torus,
            SurfInfo::Bilinear { .. } => SurfaceKind::Bilinear,
            SurfInfo::BSpline { .. } => SurfaceKind::BSpline,
        }
    }
}

/// Extract the frame-invariant identity of a surface, or reject a kind the
/// seed vocabulary cannot express.
fn surf_info(s: &dyn Surface, ref_point: Option<Point3>) -> Result<SurfInfo, DiffError> {
    match s.surface_type() {
        SurfaceKind::Plane => {
            let p = crate::downcast::<Plane>(s, SurfaceKind::Plane)?;
            Ok(SurfInfo::Plane {
                meridian: None,
                normal: *p.normal_dir.as_ref(),
                origin: p.origin,
                ref_point,
            })
        }
        SurfaceKind::Cylinder => {
            let c = crate::downcast::<CylinderSurface>(s, SurfaceKind::Cylinder)?;
            Ok(SurfInfo::Cylinder {
                center: c.center,
                axis: *c.axis.as_ref(),
                radius: c.radius,
            })
        }
        SurfaceKind::Sphere => {
            let sp = crate::downcast::<SphereSurface>(s, SurfaceKind::Sphere)?;
            Ok(SurfInfo::Sphere {
                center: sp.center,
                radius: sp.radius,
            })
        }
        SurfaceKind::Cone => {
            let c = crate::downcast::<ConeSurface>(s, SurfaceKind::Cone)?;
            Ok(SurfInfo::Cone {
                apex: c.apex,
                axis: *c.axis.as_ref(),
                half_angle: c.half_angle,
                ref_point,
            })
        }
        SurfaceKind::Torus => {
            let t = crate::downcast::<TorusSurface>(s, SurfaceKind::Torus)?;
            Ok(SurfInfo::Torus {
                center: t.center,
                axis: *t.axis.as_ref(),
                major: t.major_radius,
                minor: t.minor_radius,
                seam: None,
            })
        }
        SurfaceKind::Bilinear => {
            let b = crate::downcast::<BilinearSurface>(s, SurfaceKind::Bilinear)?;
            Ok(SurfInfo::Bilinear {
                corners: [b.p00, b.p10, b.p01, b.p11],
            })
        }
        SurfaceKind::BSpline => {
            let (bs, rational) = crate::knot::data(s)?;
            Ok(SurfInfo::BSpline {
                n_u: bs.n_u,
                n_v: bs.n_v,
                degree_u: bs.degree_u,
                degree_v: bs.degree_v,
                knots: [bs.knots_u.clone(), bs.knots_v.clone()],
                weights: rational.map(|n| n.control_points.iter().map(|p| p.weight).collect()),
                control_points: bs.control_points.clone(),
            })
        }
    }
}

/// Extract the identity of every **live** (face-referenced) surface in a build,
/// paired with its original store index and the centroid of the loop vertices
/// of the face(s) referencing it. Orphaned surfaces left in the geometry store
/// by booleans are ignored so they can never cause spurious mismatches.
fn build_infos(brep: &BRepSolid) -> Result<Vec<(usize, SurfInfo)>, DiffError> {
    let topo = &brep.topology;
    let split = vcad_kernel_tessellate::frozen::split_torus_frames(brep);
    let mut accum: BTreeMap<usize, (Vec3, usize)> = BTreeMap::new();
    for face in topo.faces.values() {
        let entry = accum
            .entry(face.surface_index)
            .or_insert((Vec3::new(0.0, 0.0, 0.0), 0));
        let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
        for loop_id in loops {
            for he in topo.loop_half_edges(loop_id) {
                let p = topo.vertices[topo.half_edges[he].origin].point;
                entry.0 += Vec3::new(p.x, p.y, p.z);
                entry.1 += 1;
            }
        }
    }
    let mut out = Vec::with_capacity(accum.len());
    for (sidx, (sum, count)) in accum {
        let ref_point = (count > 0).then(|| {
            let inv = 1.0 / (count as f64);
            Point3::new(sum.x * inv, sum.y * inv, sum.z * inv)
        });
        let mut info = surf_info(brep.geometry.surfaces[sidx].as_ref(), ref_point)?;
        if let (Some(turn), SurfInfo::Plane { meridian, .. }) = (&topo.partial_turn, &mut info) {
            *meridian = turn.meridians.iter().position(|&id| topo.faces[id].surface_index == sidx);
        }
        if let SurfInfo::Torus { seam, .. } = &mut info {
            *seam = split.get(&sidx).copied();
        }
        out.push((sidx, info));
    }
    Ok(out)
}

/// Perpendicular component of `v` with respect to the unit axis `axis`.
fn reject(v: Vec3, axis: Vec3) -> Vec3 {
    v - axis * v.dot(axis)
}

/// Signed radial offset of a reference point in the cone normal direction.
fn cone_point_residual(apex: Point3, axis: Vec3, half_angle: f64, p: Point3) -> f64 {
    let d = p - apex;
    let h = d.dot(axis);
    let rho = (d - axis * h).norm();
    rho * half_angle.cos() - h * half_angle.sin()
}

/// Distinguish the complementary patches on a split circular rim.
fn same_seam(a: Option<Vec3>, b: Option<Vec3>, tol: f64) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(u), Some(v)) => (u - v).norm() < tol,
        _ => false,
    }
}

/// Whether two surface identities are the same surface within `tols`.
fn same_surface(a: &SurfInfo, b: &SurfInfo, tols: &SynthTols) -> bool {
    match (a, b) {
        (
            SurfInfo::Plane {
                normal: na,
                origin: oa,
                ref_point: ra,
                meridian: ma,
            },
            SurfInfo::Plane {
                normal: nb,
                origin: ob,
                ref_point: rb,
                meridian: mb,
            },
        ) => {
            if ma != mb || na.cross(*nb).norm() >= tols.angle_tol {
                return false;
            }
            if (*oa - *ob).dot(*na).abs() >= tols.match_tol {
                return false;
            }
            if let (Some(pa), Some(pb)) = (ra, rb) {
                if (*pa - *pb).norm() >= tols.ref_tol {
                    return false;
                }
            }
            true
        }
        (
            SurfInfo::Cylinder {
                center: ca,
                axis: aa,
                radius: ra,
            },
            SurfInfo::Cylinder {
                center: cb,
                axis: ab,
                radius: rb,
            },
        ) => {
            aa.cross(*ab).norm() < tols.angle_tol
                && (ra - rb).abs() < tols.match_tol
                && reject(*ca - *cb, *aa).norm() < tols.match_tol
        }
        (
            SurfInfo::Sphere {
                center: ca,
                radius: ra,
            },
            SurfInfo::Sphere {
                center: cb,
                radius: rb,
            },
        ) => (*ca - *cb).norm() < tols.match_tol && (ra - rb).abs() < tols.match_tol,
        (
            SurfInfo::Cone {
                apex: pa,
                axis: aa,
                half_angle: ha,
                ref_point: ra,
            },
            SurfInfo::Cone {
                apex: pb,
                axis: ab,
                half_angle: hb,
                ref_point: rb,
            },
        ) => {
            // Signed axis alignment prevents matching opposite nappes.
            if aa.dot(*ab) <= 0.0 || aa.cross(*ab).norm() >= tols.angle_tol {
                return false;
            }
            if (ha - hb).abs() >= tols.angle_tol.max(1e-2) {
                return false;
            }
            match (ra, rb) {
                (Some(p_a), Some(p_b)) => {
                    // A trim's mean vertex lies inside a conical sector.
                    // Compare signed support distances at both centroids.
                    (*p_a - *p_b).norm() < tols.ref_tol
                        && [*p_a, *p_b].into_iter().all(|p| {
                            (cone_point_residual(*pb, *ab, *hb, p)
                                - cone_point_residual(*pa, *aa, *ha, p)).abs() < tols.match_tol
                        })
                }
                _ => (*pa - *pb).norm() < tols.match_tol,
            }
        }
        (
            SurfInfo::Torus {
                center: ca,
                axis: aa,
                major: ma,
                minor: na,
                seam: sa,
            },
            SurfInfo::Torus {
                center: cb,
                axis: ab,
                major: mb,
                minor: nb,
                seam: sb,
            },
        ) => {
            aa.cross(*ab).norm() < tols.angle_tol
                && same_seam(*sa, *sb, tols.angle_tol)
                && (*ca - *cb).norm() < tols.match_tol
                && (ma - mb).abs() < tols.match_tol
                && (na - nb).abs() < tols.match_tol
        }
        (SurfInfo::Bilinear { corners: ca }, SurfInfo::Bilinear { corners: cb }) => {
            (0..4).all(|i| (ca[i] - cb[i]).norm() < tols.match_tol)
        }
        (
            SurfInfo::BSpline {
                n_u: nua,
                n_v: nva,
                degree_u: dua,
                degree_v: dva,
                knots: ka,
                weights: wa,
                control_points: cpa,
            },
            SurfInfo::BSpline {
                n_u: nub,
                n_v: nvb,
                degree_u: dub,
                degree_v: dvb,
                knots: kb,
                weights: wb,
                control_points: cpb,
            },
        ) => {
            nua == nub
                && nva == nvb
                && dua == dub
                && dva == dvb
                && match (wa, wb) {
                    (None, None) => true,
                    (Some(a), Some(b)) => {
                        a.len() == b.len()
                            && a.iter()
                                .zip(b)
                                .all(|(l, r)| (l - r).abs() <= 1e-3 * l.max(*r))
                    }
                    _ => false,
                }
                && ka.iter().zip(kb).all(|(a, b)| {
                    let span = a[a.len() - 1] - a[0];
                    a.len() == b.len() && a.iter().zip(b).all(|(l, r)| (l - r).abs() <= 1e-3 * span)
                })
                && cpa.len() == cpb.len()
                && cpa
                    .iter()
                    .zip(cpb)
                    .all(|(pa, pb)| (*pa - *pb).norm() < tols.match_tol)
        }
        _ => false,
    }
}

// A matching bilinear patch must agree at all four ordered corners. A
// sorted coordinate of the first corner therefore gives an exhaustive
// shortlist, including candidates needed for ambiguity detection.
fn patch_index(infos: &[(usize, SurfInfo)]) -> Vec<(f64, usize)> {
    let mut index = Vec::new();
    for (i, (_, info)) in infos.iter().enumerate() {
        if let SurfInfo::Bilinear { corners } = info {
            if corners[0].x.is_finite() {
                index.push((corners[0].x, i));
            }
        }
    }
    index.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    index
}

/// Find the perturbed counterpart of `base` among `others`.
///
/// Returns the matched identity. Multiple candidates are accepted only when
/// they are mutually identical (duplicate store copies within `dup_*_eps`);
/// genuinely distinct candidates inside `match_tol` are a hard
/// [`DiffError::AmbiguousMatch`]. No candidate is a census change, reported as
/// a topology change.
fn find_match(
    base_index: usize,
    base: &SurfInfo,
    base_sig: TopologySignature,
    actual_sig: TopologySignature,
    others: &[(usize, SurfInfo)],
    index: &[(f64, usize)],
    tols: &SynthTols,
) -> Result<SurfInfo, DiffError> {
    let mut matches = Vec::new();
    if let SurfInfo::Bilinear { corners } = base {
        let x = corners[0].x;
        let lo = index.partition_point(|&(u, _)| u - x < -tols.match_tol);
        let hi = index.partition_point(|&(u, _)| u - x <= tols.match_tol);
        for &(_, i) in &index[lo..hi] {
            if same_surface(base, &others[i].1, tols) {
                matches.push(i);
            }
        }
        matches.sort_unstable(); // preserve source order for duplicate identities
    } else {
        for (i, (_, other)) in others.iter().enumerate() {
            if same_surface(base, other, tols) {
                matches.push(i);
            }
        }
    }
    let mut candidates = matches.into_iter().map(|i| &others[i].1);
    let Some(first) = candidates.next() else {
        return Err(DiffError::Frozen(FrozenError::TopologyChanged {
            expected: base_sig,
            actual: actual_sig,
        }));
    };
    for other in candidates {
        if !close_enough(first, other, tols) {
            return Err(DiffError::AmbiguousMatch { base_index });
        }
    }
    Ok(first.clone())
}

/// Tight geometric agreement of two identities (for the duplicate-vs-ambiguous
/// decision): uses linear angle `‖a × b‖` and tight `dup_pos_eps` so
/// stationary vs slow-moving/tilting coplanar faces are never conflated.
fn close_enough(a: &SurfInfo, b: &SurfInfo, tols: &SynthTols) -> bool {
    let peps = tols.dup_pos_eps;
    let aeps = tols.dup_angle_eps;
    match (a, b) {
        (
            SurfInfo::Plane {
                normal: na,
                origin: oa,
                ..
            },
            SurfInfo::Plane {
                normal: nb,
                origin: ob,
                ..
            },
        ) => na.cross(*nb).norm() < aeps && (*oa - *ob).dot(*na).abs() < peps,
        (
            SurfInfo::Cylinder {
                center: ca,
                axis: aa,
                radius: ra,
            },
            SurfInfo::Cylinder {
                center: cb,
                axis: ab,
                radius: rb,
            },
        ) => {
            aa.cross(*ab).norm() < aeps
                && (ra - rb).abs() < peps
                && reject(*ca - *cb, *aa).norm() < peps
        }
        (
            SurfInfo::Sphere {
                center: ca,
                radius: ra,
            },
            SurfInfo::Sphere {
                center: cb,
                radius: rb,
            },
        ) => (*ca - *cb).norm() < peps && (ra - rb).abs() < peps,
        (
            SurfInfo::Cone {
                apex: pa,
                axis: aa,
                half_angle: ha,
                ..
            },
            SurfInfo::Cone {
                apex: pb,
                axis: ab,
                half_angle: hb,
                ..
            },
        ) => {
            aa.dot(*ab) > 0.0
                && aa.cross(*ab).norm() < aeps
                && (*pa - *pb).norm() < peps
                && (ha - hb).abs() < aeps
        }
        (
            SurfInfo::Torus {
                center: ca,
                axis: aa,
                major: ma,
                minor: na,
                seam: sa,
            },
            SurfInfo::Torus {
                center: cb,
                axis: ab,
                major: mb,
                minor: nb,
                seam: sb,
            },
        ) => {
            aa.cross(*ab).norm() < aeps
                && same_seam(*sa, *sb, aeps)
                && (*ca - *cb).norm() < peps
                && (ma - mb).abs() < peps
                && (na - nb).abs() < peps
        }
        (SurfInfo::Bilinear { corners: ca }, SurfInfo::Bilinear { corners: cb }) => {
            (0..4).all(|i| (ca[i] - cb[i]).norm() < peps)
        }
        (
            SurfInfo::BSpline {
                n_u: nua,
                n_v: nva,
                degree_u: dua,
                degree_v: dva,
                knots: ka,
                weights: wa,
                control_points: cpa,
            },
            SurfInfo::BSpline {
                n_u: nub,
                n_v: nvb,
                degree_u: dub,
                degree_v: dvb,
                knots: kb,
                weights: wb,
                control_points: cpb,
            },
        ) => {
            nua == nub
                && nva == nvb
                && dua == dub
                && dva == dvb
                && wa == wb
                && ka == kb
                && cpa.len() == cpb.len()
                && cpa
                    .iter()
                    .zip(cpb)
                    .all(|(pa, pb)| (*pa - *pb).norm() < peps)
        }
        _ => false,
    }
}

/// Sign-align unit direction `d` to `reference` (normals and axes are defined
/// up to sign across rebuilds).
fn align_dir(d: Vec3, reference: Vec3) -> Vec3 {
    if d.dot(reference) >= 0.0 {
        d
    } else {
        -d
    }
}

/// Angular velocity `ω ⊥ base_dir` rotating unit vector `base_dir` at rate
/// `(d_plus − d_minus) / (2h)`. The component of `ω` parallel to `base_dir`
/// is gauge (in-plane / axial spin) and vanishes identically.
fn extract_axis_omega(base_dir: Vec3, d_plus: Vec3, d_minus: Vec3, two_h: f64) -> Vec3 {
    let dp = align_dir(d_plus, base_dir);
    let dm = align_dir(d_minus, base_dir);
    let d_dot = reject((dp - dm) / two_h, base_dir);
    base_dir.cross(d_dot)
}

/// Closest point on the axis line `{c + t·a}` to `query`. Invariant to sliding
/// `c` along `a` and to flipping the sign of `a`.
fn project_onto_line(query: Point3, line_point: Point3, line_axis: Vec3) -> Point3 {
    line_point + line_axis * (query - line_point).dot(line_axis)
}

/// Read the observable seed values of one base surface off its matched
/// `plus`/`minus` counterparts (central difference over `2h`), pushing every
/// non-zero seed onto `seeding` at `index`.
fn extract_seeds(
    seeding: &mut ParamSeeding,
    index: usize,
    base: &SurfInfo,
    plus: &SurfInfo,
    minus: &SurfInfo,
    h: f64,
    zero_tol: f64,
) {
    let two_h = 2.0 * h;
    match (base, plus, minus) {
        (
            SurfInfo::Plane {
                normal: n0,
                origin: o0,
                ..
            },
            SurfInfo::Plane {
                normal: np,
                origin: op,
                ..
            },
            SurfInfo::Plane {
                normal: nm,
                origin: om,
                ..
            },
        ) => {
            // Normal tilt: ω = n0 × ṅ (in-plane spin along n0 is gauge).
            let omega = extract_axis_omega(*n0, *np, *nm, two_h);
            push_rotate(seeding, index, omega, zero_tol);
            // Normal offset velocity evaluated AT the base origin o0 using each
            // perturbed plane's own aligned normal: invariant to arbitrary
            // in-plane origin drift on the tilted planes.
            let np_a = align_dir(*np, *n0);
            let nm_a = align_dir(*nm, *n0);
            let sp = (*op - *o0).dot(np_a);
            let sm = (*om - *o0).dot(nm_a);
            let velocity = *n0 * ((sp - sm) / two_h);
            push_translate(seeding, index, velocity, zero_tol);
        }
        (
            SurfInfo::Cylinder {
                center: c0,
                axis: a0,
                ..
            },
            SurfInfo::Cylinder {
                center: cp,
                axis: ap,
                radius: rp,
            },
            SurfInfo::Cylinder {
                center: cm,
                axis: am,
                radius: rm,
            },
        ) => {
            let radius_rate = (rp - rm) / two_h;
            if radius_rate.abs() > zero_tol {
                seeding.seed(index, SurfaceSeed::CylinderRadius { rate: radius_rate });
            }
            let omega = extract_axis_omega(*a0, *ap, *am, two_h);
            push_rotate(seeding, index, omega, zero_tol);
            // Project base center c0 onto each perturbed axis line before
            // differencing: invariant to arbitrary along-axis center slides
            // even when the axis tilts (avoids λ·ȧ contamination).
            let pp = project_onto_line(*c0, *cp, *ap);
            let pm = project_onto_line(*c0, *cm, *am);
            let velocity = reject((pp - pm) / two_h, *a0);
            push_translate(seeding, index, velocity, zero_tol);
        }
        (
            SurfInfo::Sphere { .. },
            SurfInfo::Sphere {
                center: cp,
                radius: rp,
            },
            SurfInfo::Sphere {
                center: cm,
                radius: rm,
            },
        ) => {
            let radius_rate = (rp - rm) / two_h;
            if radius_rate.abs() > zero_tol {
                seeding.seed(index, SurfaceSeed::SphereRadius { rate: radius_rate });
            }
            let velocity = (*cp - *cm) / two_h;
            push_translate(seeding, index, velocity, zero_tol);
        }
        (
            SurfInfo::Cone { axis: a0, .. },
            SurfInfo::Cone {
                apex: pp,
                axis: ap,
                half_angle: hp,
                ..
            },
            SurfInfo::Cone {
                apex: pm,
                axis: am,
                half_angle: hm,
                ..
            },
        ) => {
            // The apex has no translational gauge: seed its full velocity.
            let angle_rate = (hp - hm) / two_h;
            if angle_rate.abs() > zero_tol {
                seeding.seed(index, SurfaceSeed::ConeAngle { rate: angle_rate });
            }
            let omega = extract_axis_omega(*a0, *ap, *am, two_h);
            push_rotate(seeding, index, omega, zero_tol);
            let velocity = (*pp - *pm) / two_h;
            push_translate(seeding, index, velocity, zero_tol);
        }
        (
            SurfInfo::Torus { axis: a0, seam: s0, .. },
            SurfInfo::Torus {
                center: cp,
                axis: ap,
                major: mp,
                minor: np,
                seam: sp,
            },
            SurfInfo::Torus {
                center: cm,
                axis: am,
                major: mm,
                minor: nm,
                seam: sm,
            },
        ) => {
            let major_rate = (mp - mm) / two_h;
            if major_rate.abs() > zero_tol {
                seeding.seed(index, SurfaceSeed::TorusMajorRadius { rate: major_rate });
            }
            let minor_rate = (np - nm) / two_h;
            if minor_rate.abs() > zero_tol {
                seeding.seed(index, SurfaceSeed::TorusMinorRadius { rate: minor_rate });
            }
            let mut omega = extract_axis_omega(*a0, *ap, *am, two_h);
            if let (Some(x), Some(p), Some(m)) = (s0, sp, sm) {
                let dx = (*p - *m) / two_h;
                omega += *a0 * a0.cross(*x).dot(dx);
            }
            push_rotate(seeding, index, omega, zero_tol);
            let velocity = (*cp - *cm) / two_h;
            push_translate(seeding, index, velocity, zero_tol);
        }
        (
            SurfInfo::Bilinear { .. },
            SurfInfo::Bilinear { corners: cp },
            SurfInfo::Bilinear { corners: cm },
        ) => {
            for c in 0..4 {
                let vel = (cp[c] - cm[c]) / two_h;
                if vel.x.abs() > zero_tol || vel.y.abs() > zero_tol || vel.z.abs() > zero_tol {
                    seeding.seed(
                        index,
                        SurfaceSeed::BilinearCorner {
                            corner: c as u8,
                            velocity: vel,
                        },
                    );
                }
            }
        }
        (
            SurfInfo::BSpline { .. },
            SurfInfo::BSpline {
                weights: wp,
                control_points: cpp,
                ..
            },
            SurfInfo::BSpline {
                weights: wm,
                control_points: cpm,
                ..
            },
        ) => {
            if let (Some(p), Some(m)) = (wp, wm) {
                for (i, (l, r)) in p.iter().zip(m).enumerate() {
                    let rate = (l - r) / two_h;
                    if rate != 0. {
                        seeding.seed(index, SurfaceSeed::NurbsWeight { index: i, rate });
                    }
                }
            }
            for (cp_idx, (pp, pm)) in cpp.iter().zip(cpm).enumerate() {
                let vel = (*pp - *pm) / two_h;
                if vel.x.abs() > zero_tol || vel.y.abs() > zero_tol || vel.z.abs() > zero_tol {
                    seeding.seed(
                        index,
                        SurfaceSeed::BSplineControlPoint {
                            index: cp_idx,
                            velocity: vel,
                        },
                    );
                }
            }
        }
        // find_match guarantees kinds agree, so the mixed arms are unreachable.
        _ => unreachable!("matched surfaces share a kind"),
    }
}

/// Push a `Translate` seed unless it is numerically zero in every component.
fn push_translate(seeding: &mut ParamSeeding, index: usize, velocity: Vec3, zero_tol: f64) {
    if velocity.x.abs() > zero_tol || velocity.y.abs() > zero_tol || velocity.z.abs() > zero_tol {
        seeding.seed(index, SurfaceSeed::Translate { velocity });
    }
}

/// Push a `Rotate` seed unless it is numerically zero in every component.
fn push_rotate(seeding: &mut ParamSeeding, index: usize, angular_velocity: Vec3, zero_tol: f64) {
    if angular_velocity.x.abs() > zero_tol
        || angular_velocity.y.abs() > zero_tol
        || angular_velocity.z.abs() > zero_tol
    {
        seeding.seed(index, SurfaceSeed::Rotate { angular_velocity });
    }
}

/// Pre-extracted base-build metadata shared across all `K` parameter probes
/// in a single backward pass (avoids recomputing the base topology signature,
/// bounding scale, and live surface identities per parameter).
#[derive(Debug, Clone)]
pub struct PreparedSynthesis {
    base_sig: TopologySignature,
    rounded_box: bool,
    rounded_bore: Option<usize>,
    bore_finishes: Vec<[usize; 3]>,
    additional_rounded_bores: Vec<usize>,
    base_infos: Vec<(usize, SurfInfo)>,
    capped: Option<(usize, Vec3, Vec3)>,
    tols: SynthTols,
}

/// Extract base-build signature, scale-aware tolerances, and live surface
/// identities once for reuse across multiple [`synthesize_from_builds`] calls.
pub fn prepare_synthesis(base: &BRepSolid) -> Result<PreparedSynthesis, DiffError> {
    let base_sig = topology_signature(base);
    let base_infos = build_infos(base)?;
    let tols = SynthTols::from_scale(solid_bbox_diag(base));
    Ok(PreparedSynthesis {
        base_sig,
        rounded_box: base.topology.rounded_box,
        rounded_bore: base.topology.rounded_bore,
        bore_finishes: base.topology.bore_finishes().collect(),
        additional_rounded_bores: base.topology.additional_rounded_bores.clone(),
        base_infos,
        capped: vcad_kernel_tessellate::frozen::capped_meridian(base),
        tols,
    })
}

/// Synthesize a [`ParamSeeding`] directly from a pre-prepared base build and
/// borrowed `±h` perturbed builds (zero `BRepSolid` cloning).
pub fn synthesize_from_builds(
    prepared: &PreparedSynthesis,
    plus: &BRepSolid,
    minus: &BRepSolid,
    h: f64,
) -> Result<ParamSeeding, DiffError> {
    let plus_sig = topology_signature(plus);
    let minus_sig = topology_signature(minus);
    if plus_sig != prepared.base_sig {
        return Err(DiffError::Frozen(FrozenError::TopologyChanged {
            expected: prepared.base_sig,
            actual: plus_sig,
        }));
    }
    if minus_sig != prepared.base_sig {
        return Err(DiffError::Frozen(FrozenError::TopologyChanged {
            expected: prepared.base_sig,
            actual: minus_sig,
        }));
    }

    if prepared.rounded_box != plus.topology.rounded_box
        || prepared.rounded_box != minus.topology.rounded_box
        || prepared.bore_finishes.iter().copied().ne(plus.topology.bore_finishes())
        || prepared.bore_finishes.iter().copied().ne(minus.topology.bore_finishes())
        || prepared.rounded_bore != plus.topology.rounded_bore
        || prepared.rounded_bore != minus.topology.rounded_bore
        || prepared.additional_rounded_bores != plus.topology.additional_rounded_bores
        || prepared.additional_rounded_bores != minus.topology.additional_rounded_bores
    {
        return Err(FrozenError::UnsupportedFace { reason: "changed box fillet frame" }.into());
    }
    let plus_infos = build_infos(plus)?;
    let minus_infos = build_infos(minus)?;
    let plus_index = patch_index(&plus_infos);
    let minus_index = patch_index(&minus_infos);

    let mut seeding = ParamSeeding::new();
    let mut box_rotation = Vec3::zeros();
    for &(sidx, ref base_info) in &prepared.base_infos {
        let mp = find_match(
            sidx,
            base_info,
            prepared.base_sig,
            plus_sig,
            &plus_infos,
            &plus_index,
            &prepared.tols,
        )?;
        let mm = find_match(
            sidx,
            base_info,
            prepared.base_sig,
            minus_sig,
            &minus_infos,
            &minus_index,
            &prepared.tols,
        )?;
        debug_assert_eq!(base_info.kind(), mp.kind());
        debug_assert_eq!(base_info.kind(), mm.kind());
        if let (
            SurfInfo::BSpline { knots, degree_u, degree_v, .. },
            SurfInfo::BSpline { knots: kp, .. },
            SurfInfo::BSpline { knots: km, .. },
        ) = (base_info, &mp, &mm)
        {
            for (axis, &p) in [degree_u, degree_v].into_iter().enumerate() {
                let k = &knots[axis];
                for (i, &x) in k.iter().enumerate() {
                    if kp[axis][i] == x && km[axis][i] == x {
                        continue;
                    }
                    if ![k, &kp[axis], &km[axis]].iter().all(|v| crate::knot::supported(v, p, i)) {
                        return Err(FrozenError::UnsupportedFace {
                            reason: "moving knots require simple interior knots of degree at least two",
                        }.into());
                    }
                    let rate = (kp[axis][i] - km[axis][i]) / (2. * h);
                    if rate != 0. {
                        seeding.seed(sidx, SurfaceSeed::BSplineKnot { along_u: axis == 0, index: i, rate });
                    }
                }
            }
        }
        if plus.topology.follows_rounded_stock(sidx) {
            match (base_info, &mp, &mm) {
                (SurfInfo::Plane { normal, .. }, SurfInfo::Plane { normal: a, .. },
                 SurfInfo::Plane { normal: b, .. }) => {
                    // Sum over all six walls: Σ n × (ω × n) = 4ω.
                    box_rotation += normal.cross(*a - *b) / (8. * h);
                }
                (SurfInfo::Cylinder { axis, .. }, SurfInfo::Cylinder { center: a, .. },
                 SurfInfo::Cylinder { center: b, .. }) => {
                    // The regular cylinder extractor drops axial motion.
                    let velocity = *axis * (axis.dot(*a - *b) / (2. * h));
                    push_translate(&mut seeding, sidx, velocity, prepared.tols.zero_tol);
                }
                _ => {}
            }
        }
        extract_seeds(
            &mut seeding,
            sidx,
            base_info,
            &mp,
            &mm,
            h,
            prepared.tols.zero_tol,
        );
    }
    if prepared.rounded_box || prepared.rounded_bore.is_some() || !prepared.bore_finishes.is_empty() {
        for &(index, ref info) in &prepared.base_infos {
            if !plus.topology.follows_rounded_stock(index) {
                continue;
            }
            let spin = match info {
                SurfInfo::Sphere { .. } => box_rotation,
                SurfInfo::Cylinder { axis, .. } => *axis * axis.dot(box_rotation),
                _ => continue,
            };
            push_rotate(&mut seeding, index, spin, prepared.tols.zero_tol);
        }
    }
    if let Some((_, axis, tangent)) = prepared.capped {
        // Axis tilt leaves one free component. The shared seam vertex
        // supplies it even when the surface reference frame is arbitrary.
        let direction = |b| {
            vcad_kernel_tessellate::frozen::capped_meridian(b)
                .map(|(_, _, t)| align_dir(t, tangent))
                .ok_or(FrozenError::UnsupportedFace { reason: "lost capped meridian" })
        };
        let rate = tangent.cross((direction(plus)? - direction(minus)?) / (2. * h));
        for &(index, ref info) in &prepared.base_infos {
            if matches!(info, SurfInfo::Cylinder { .. } | SurfInfo::Cone { .. }) {
                push_rotate(&mut seeding, index, axis * axis.dot(rate), prepared.tols.zero_tol);
            }
        }
    }
    Ok(seeding)
}

/// Synthesize the [`ParamSeeding`] for parameter `k` of a build function, by
/// central-difference probing the *surface fields* at θ_k ± h.
pub fn synthesize_seeding(
    build: &dyn Fn(&[f64]) -> BRepSolid,
    theta: &[f64],
    k: usize,
    h: f64,
) -> Result<ParamSeeding, DiffError> {
    if k >= theta.len() {
        return Err(DiffError::ParameterOutOfRange {
            k,
            len: theta.len(),
        });
    }
    let base = build(theta);
    let prepared = prepare_synthesis(&base)?;
    synthesize_one(build, theta, &prepared, k, h)
}

/// Synthesize a seeding per parameter of a build function in one base build.
pub fn synthesize_all(
    build: &dyn Fn(&[f64]) -> BRepSolid,
    theta: &[f64],
    h: f64,
) -> Result<Vec<ParamSeeding>, DiffError> {
    let base = build(theta);
    let prepared = prepare_synthesis(&base)?;
    (0..theta.len())
        .map(|k| synthesize_one(build, theta, &prepared, k, h))
        .collect()
}

/// Endpoints and effective half-width of a central parameter probe.
/// Rounding the two endpoints can change their separation, especially
/// when the probe step is small compared with the nominal parameter.
pub fn probe_interval(value: f64, h: f64) -> Result<(f64, f64, f64), DiffError> {
    let lo = value - h;
    let hi = value + h;
    let span = hi - lo;
    if !(lo < value && value < hi && span.is_finite() && 0.5 * span > 0.0) {
        return Err(DiffError::InvalidProbe { value, h });
    }
    Ok((lo, hi, 0.5 * span))
}

#[test]
fn numerical_probes_use_the_represented_span() {
    let (lo, hi, step) = probe_interval(18., 1e-6).unwrap();
    assert_ne!(step, 1e-6);
    assert_eq!((hi - lo) / (2. * step), 1.);
    for h in [0., -1., 1e-20, f64::MAX, f64::NAN, f64::INFINITY] {
        assert!(probe_interval(18., h).is_err());
    }
    // A step between the lower and upper half-ULPs at a power of two.
    assert!(probe_interval(32., 2.5e-15).is_err());
}

/// Core probe: given a prepared base, difference parameter `k`.
fn synthesize_one(
    build: &dyn Fn(&[f64]) -> BRepSolid,
    theta: &[f64],
    prepared: &PreparedSynthesis,
    k: usize,
    h: f64,
) -> Result<ParamSeeding, DiffError> {
    let (lo, hi, h) = probe_interval(theta[k], h)?;
    let mut theta_plus = theta.to_vec();
    theta_plus[k] = hi;
    let mut theta_minus = theta.to_vec();
    theta_minus[k] = lo;
    let plus = build(&theta_plus);
    let minus = build(&theta_minus);
    synthesize_from_builds(prepared, &plus, &minus, h)
}
