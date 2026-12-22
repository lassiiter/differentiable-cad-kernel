//! Provenance-tracked analytical surface-seed propagation for CAD backward.
//!
//! Instead of rebuilding the entire B-rep DAG `2K` times via black-box finite
//! differences, this module evaluates scalar `Expr` derivatives in forward-mode
//! `Dual<f64>` and propagates exact surface-parameter velocities (`SurfDeriv`)
//! through every analytic primitive, affine transform, and exact CSG Boolean:
//!
//! - **Primitives (`Cube`, `Cylinder`, `Sphere`, `Cone`, `Torus`, `Wedge`)**:
//!   exact closed-form dual derivatives — zero extra B-rep builds.
//! - **BicubicBlock**: linear control net and side plane velocities.
//! - **Revolve**: dual meridian coordinates on stable line profiles, including
//!   moving frames, generator dimensions and partial sweep angles.
//! - **Extrude**: polygon loops with holes and verified fixed-angle line/arc profiles.
//! - **Loft**: line-profile vertices on stable planar and bilinear faces.
//! - **Affine transforms (`Translate`, `Rotate`, `Scale`, `Mirror`)**:
//!   exact analytical Lie-algebra / chain-rule propagation — zero extra builds.
//! - **Exact Booleans (`Union`, `Difference`, `Intersection`)**:
//!   exact surface provenance lookup from operands `A` and `B` — **zero** Boolean
//!   rebuilds during backward! (Ambiguous coplanar ties with differing velocities
//!   fail closed to a local node probe.)
//! - **Fillet**: centered cylinder strips and spherical corners on rigidly placed boxes.
//! - **Chamfer**, **EdgeBlend**: planar bevels and selected circular rounds on rigid boxes.
//! - **ShellOpen**: verified planar copies and inward offsets on stable selections.
//! - **Derived feature / generator ops (other `Fillet`, other `Chamfer`, `Shell`, other `ShellOpen`,
//!   `Prism`, other extrusions, ambiguous lofts and revolutions)**:
//!   isolated **local-node** incremental `±h` probe on only that node's ancestor
//!   subgraph (never rebuilding downstream Booleans), whose resulting surface
//!   seeds then propagate analytically through all downstream transforms & Booleans.

use std::collections::HashSet;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::OnceLock;

use rayon::prelude::*;
use tang::Dual;
use solidgrad::Solid;
use solidgrad::solidgrad_booleans::history::SlotHistory;
use solidgrad_diff::{
    prepare_synthesis, synthesize_from_builds, ParamSeeding, PreparedSynthesis, SurfaceSeed,
};
use solidgrad_fillet::EdgeQuery;
use solidgrad_geom::{
    ConeSurface, CylinderSurface, Plane, SphereSurface, Surface, SurfaceKind, TorusSurface,
};
use solidgrad_math::{Dir3, Point3, Transform, Vec3};
use solidgrad_brep::BRepSolid;
use solidgrad_primitives::{AxialTorus, BandClosure, TorusBand};

use crate::error::CoreError;
use crate::expr::eval_vec3_dual;
use crate::program::{panic_message, NodeOp, Program};

pub(crate) mod extrude;
mod bore;
pub(crate) mod chamfer;
#[cfg(test)]
mod fillet;
mod loft;
pub(crate) mod plate;
mod revolve;
mod rolling;
mod roof;
mod shell;

type D = Dual<f64>;

/// Canonical first-order surface parameter velocity vector for one B-rep surface.
#[derive(Debug, Clone, Default)]
struct SurfDeriv {
    vel: Vec3,
    omega: Vec3,
    cyl_r: f64,
    // Axial rotation already present when the Boolean sampled its trims.
    tool_spin: f64,
    sph_r: f64,
    cone_a: f64,
    torus_maj: f64,
    torus_min: f64,
    bilinear_corners: [Vec3; 4],
    bspline_cps: Vec<(usize, Vec3)>,
    bspline_knots: std::collections::BTreeMap<(bool, usize), f64>,
    nurbs_weights: std::collections::BTreeMap<usize, f64>,
}

impl SurfDeriv {
    fn from_seeds(seeds: &[SurfaceSeed]) -> Self {
        let mut d = Self::default();
        for s in seeds {
            match *s {
                SurfaceSeed::Translate { velocity } => d.vel += velocity,
                SurfaceSeed::Rotate { angular_velocity } => d.omega += angular_velocity,
                SurfaceSeed::CylinderRadius { rate } => d.cyl_r += rate,
                SurfaceSeed::SphereRadius { rate } => d.sph_r += rate,
                SurfaceSeed::ConeAngle { rate } => d.cone_a += rate,
                SurfaceSeed::TorusMajorRadius { rate } => d.torus_maj += rate,
                SurfaceSeed::TorusMinorRadius { rate } => d.torus_min += rate,
                SurfaceSeed::BilinearCorner { corner, velocity } if (corner as usize) < 4 => {
                    d.bilinear_corners[corner as usize] += velocity;
                }
                SurfaceSeed::NurbsWeight { index, rate } => {
                    *d.nurbs_weights.entry(index).or_default() += rate;
                }
                SurfaceSeed::BSplineKnot { along_u, index, rate } => {
                    *d.bspline_knots.entry((along_u, index)).or_default() += rate;
                }
                SurfaceSeed::BSplineControlPoint { index, velocity } => {
                    if let Some((_, v)) = d.bspline_cps.iter_mut().find(|(i, _)| *i == index) {
                        *v += velocity;
                    } else {
                        d.bspline_cps.push((index, velocity));
                    }
                }
                _ => {}
            }
        }
        d
    }

    fn to_seeds(&self, kind: SurfaceKind) -> Vec<SurfaceSeed> {
        const EPS: f64 = 1e-15;
        let mut out = Vec::new();
        if self.vel.norm() > EPS {
            out.push(SurfaceSeed::Translate { velocity: self.vel });
        }
        if self.omega.norm() > EPS
            && !matches!(
                kind,
                SurfaceKind::Sphere | SurfaceKind::Bilinear | SurfaceKind::BSpline
            )
        {
            out.push(SurfaceSeed::Rotate {
                angular_velocity: self.omega,
            });
        }
        match kind {
            SurfaceKind::Cylinder if self.cyl_r.abs() > EPS => {
                out.push(SurfaceSeed::CylinderRadius { rate: self.cyl_r });
            }
            SurfaceKind::Sphere if self.sph_r.abs() > EPS => {
                out.push(SurfaceSeed::SphereRadius { rate: self.sph_r });
            }
            SurfaceKind::Cone if self.cone_a.abs() > EPS => {
                out.push(SurfaceSeed::ConeAngle { rate: self.cone_a });
            }
            SurfaceKind::Torus => {
                if self.torus_maj.abs() > EPS {
                    out.push(SurfaceSeed::TorusMajorRadius {
                        rate: self.torus_maj,
                    });
                }
                if self.torus_min.abs() > EPS {
                    out.push(SurfaceSeed::TorusMinorRadius {
                        rate: self.torus_min,
                    });
                }
            }
            SurfaceKind::Bilinear => {
                for (c, &v) in self.bilinear_corners.iter().enumerate() {
                    if v.norm() > EPS {
                        out.push(SurfaceSeed::BilinearCorner {
                            corner: c as u8,
                            velocity: v,
                        });
                    }
                }
            }
            SurfaceKind::BSpline => {
                for (&index, &rate) in &self.nurbs_weights {
                    out.push(SurfaceSeed::NurbsWeight { index, rate });
                }
                for (&(along_u, index), &rate) in &self.bspline_knots {
                    out.push(SurfaceSeed::BSplineKnot { along_u, index, rate });
                }
                for &(idx, v) in &self.bspline_cps {
                    if v.norm() > EPS {
                        out.push(SurfaceSeed::BSplineControlPoint {
                            index: idx,
                            velocity: v,
                        });
                    }
                }
            }
            _ => {}
        }
        out
    }

    fn approx_eq(&self, other: &Self, tol: f64) -> bool {
        (self.vel - other.vel).norm() <= tol
            && (self.omega - other.omega).norm() <= tol
            && (self.cyl_r - other.cyl_r).abs() <= tol
            && (self.sph_r - other.sph_r).abs() <= tol
            && (self.cone_a - other.cone_a).abs() <= tol
            && (self.torus_maj - other.torus_maj).abs() <= tol
            && (self.torus_min - other.torus_min).abs() <= tol
            && (0..4).all(|c| (self.bilinear_corners[c] - other.bilinear_corners[c]).norm() <= tol)
            && self.nurbs_weights == other.nurbs_weights
            && self.bspline_knots.len() == other.bspline_knots.len()
            && self.bspline_knots.iter().all(|(k, v)| {
                other.bspline_knots.get(k).is_some_and(|r| (r - v).abs() <= tol)
            })
            && self.bspline_cps.len() == other.bspline_cps.len()
            && self
                .bspline_cps
                .iter()
                .zip(&other.bspline_cps)
                .all(|((ia, va), (ib, vb))| ia == ib && (*va - *vb).norm() <= tol)
    }
}

/// Statistics from a seeding pass (for diagnostics and regression benchmarks).
#[derive(Debug, Clone, Copy, Default)]
pub struct SeedingStats {
    pub analytical_steps: usize,
    pub boolean_provenance_steps: usize,
    pub local_probe_steps: usize,
    pub full_fallback_params: usize,
}

#[derive(Debug, Clone, Copy)]
struct DVec3 {
    x: D,
    y: D,
    z: D,
}

impl DVec3 {
    #[inline]
    fn from_real_dual(r: Vec3, d: Vec3) -> Self {
        Self {
            x: Dual::new(r.x, d.x),
            y: Dual::new(r.y, d.y),
            z: Dual::new(r.z, d.z),
        }
    }

    #[inline]
    fn from_arr(a: [D; 3]) -> Self {
        Self {
            x: a[0],
            y: a[1],
            z: a[2],
        }
    }

    #[inline]
    fn real(self) -> Vec3 {
        Vec3::new(self.x.real, self.y.real, self.z.real)
    }

    #[inline]
    fn dual(self) -> Vec3 {
        Vec3::new(self.x.dual, self.y.dual, self.z.dual)
    }

    #[inline]
    fn add(self, o: Self) -> Self {
        Self {
            x: self.x + o.x,
            y: self.y + o.y,
            z: self.z + o.z,
        }
    }

    #[inline]
    fn sub(self, o: Self) -> Self {
        Self {
            x: self.x - o.x,
            y: self.y - o.y,
            z: self.z - o.z,
        }
    }

    #[inline]
    fn scale(self, s: D) -> Self {
        Self {
            x: self.x * s,
            y: self.y * s,
            z: self.z * s,
        }
    }

    #[inline]
    fn dot(self, o: Self) -> D {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    fn cross(self, other: Self) -> Self {
        Self::from_real_dual(
            self.real().cross(other.real()),
            self.dual().cross(other.real()) + self.real().cross(other.dual()),
        )
    }

    #[inline]
    fn normalize(self) -> Option<Self> {
        let n2 = self.dot(self);
        if n2.real <= 1e-24 {
            return None;
        }
        let n = n2.real.sqrt();
        let inv_n = Dual::new(1.0 / n, -n2.dual / (2.0 * n * n2.real));
        Some(self.scale(inv_n))
    }
}

/// Differentiate the normalized sketch frame and its closed polygon.
/// Require structural continuity so reversing the sketch preserves the
/// same vertex derivatives as following its original segment starts.
fn line_vertices(profile: &crate::ProfileSpec, theta: &[f64], k: usize) -> Option<Vec<DVec3>> {
    let frame = sketch_frame(profile, theta, k)?;
    line_loop(frame, &profile.points, &profile.segments, theta, k)
}

fn sketch_frame(profile: &crate::ProfileSpec, theta: &[f64], k: usize) -> Option<[DVec3; 3]> {
    let vector = |v| {
        eval_vec3_dual(v, theta, k)
            .ok()
            .flatten()
            .map(DVec3::from_arr)
    };
    let origin = vector(&profile.origin)?;
    let ex = vector(&profile.x_dir)?.normalize()?;
    let ey = vector(&profile.y_dir)?.normalize()?;
    Some([origin, ex, ey])
}

fn line_loop(
    [origin, ex, ey]: [DVec3; 3],
    points: &[[crate::Expr; 2]],
    segments: &[crate::SegmentSpec],
    theta: &[f64],
    k: usize,
) -> Option<Vec<DVec3>> {
    use crate::SegmentSpec;
    let points: Vec<_> = if segments.is_empty() {
        points.iter().collect()
    } else {
        let mut points = Vec::with_capacity(segments.len());
        for (i, segment) in segments.iter().enumerate() {
            let SegmentSpec::Line { start, end } = segment else {
                return None;
            };
            let next = &segments[(i + 1) % segments.len()];
            if !matches!(next, SegmentSpec::Line { start, .. } if start == end) {
                return None;
            }
            points.push(start);
        }
        points
    };
    points
        .into_iter()
        .map(|[u, v]| {
            let x = u.eval_dual(theta, k).ok().flatten()?;
            let y = v.eval_dual(theta, k).ok().flatten()?;
            Some(origin.add(ex.scale(x)).add(ey.scale(y)))
        })
        .collect()
}

type DMat3 = [[D; 3]; 3];
type Mat3 = [[f64; 3]; 3];

#[inline]
fn d_sin_cos(a: D) -> (D, D) {
    let (s, c) = a.real.sin_cos();
    (Dual::new(s, c * a.dual), Dual::new(c, -s * a.dual))
}

#[inline]
fn d_atan(x: D) -> D {
    Dual::new(x.real.atan(), x.dual / (1.0 + x.real * x.real))
}

fn dmat3_rot_x(a: D) -> DMat3 {
    let (s, c) = d_sin_cos(a);
    let z = Dual::new(0.0, 0.0);
    let o = Dual::new(1.0, 0.0);
    let ns = Dual::new(-s.real, -s.dual);
    [[o, z, z], [z, c, ns], [z, s, c]]
}

fn dmat3_rot_y(a: D) -> DMat3 {
    let (s, c) = d_sin_cos(a);
    let z = Dual::new(0.0, 0.0);
    let o = Dual::new(1.0, 0.0);
    let ns = Dual::new(-s.real, -s.dual);
    [[c, z, s], [z, o, z], [ns, z, c]]
}

fn dmat3_rot_z(a: D) -> DMat3 {
    let (s, c) = d_sin_cos(a);
    let z = Dual::new(0.0, 0.0);
    let o = Dual::new(1.0, 0.0);
    let ns = Dual::new(-s.real, -s.dual);
    [[c, ns, z], [s, c, z], [z, z, o]]
}

/// Exact Rodrigues rotation matrix `R(axis_hat, angle_rad)` in `Dual<f64>`.
fn dmat3_rodrigues(axis: DVec3, angle: D) -> DMat3 {
    let (s, c) = d_sin_cos(angle);
    let one = Dual::new(1.0, 0.0);
    let t = one - c;
    let (x, y, z) = (axis.x, axis.y, axis.z);
    [
        [t * x * x + c, t * x * y - z * s, t * x * z + y * s],
        [t * x * y + z * s, t * y * y + c, t * y * z - x * s],
        [t * x * z - y * s, t * y * z + x * s, t * z * z + c],
    ]
}

fn dmat3_mul(a: &DMat3, b: &DMat3) -> DMat3 {
    let mut out = [[Dual::new(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut sum = Dual::new(0.0, 0.0);
            for k in 0..3 {
                sum = sum + a[i][k] * b[k][j];
            }
            out[i][j] = sum;
        }
    }
    out
}

fn dmat3_split(m: &DMat3) -> (Mat3, Mat3) {
    let mut r = [[0.0; 3]; 3];
    let mut d = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = m[i][j].real;
            d[i][j] = m[i][j].dual;
        }
    }
    (r, d)
}

fn mat3_mul_transpose(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = a[i][0] * b[j][0] + a[i][1] * b[j][1] + a[i][2] * b[j][2];
        }
    }
    out
}

#[inline]
fn mat3_mul_vec(m: &Mat3, v: Vec3) -> Vec3 {
    Vec3::new(
        m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
        m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
        m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
    )
}

#[inline]
fn dmat3_mul_dvec(m: &DMat3, v: DVec3) -> DVec3 {
    DVec3 {
        x: m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
        y: m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
        z: m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
    }
}

/// Affine maps act directly on the controls, including both the incoming
/// deformation and the motion of the map itself. Fold prior translation
/// into the point velocities once so subsequent transforms can compose.
fn transform_patch(
    surface: &dyn Surface,
    prev: &SurfDeriv,
    map: impl Fn(DVec3) -> DVec3,
) -> Option<SurfDeriv> {
    use solidgrad_diff::{lift_surface, DualSurface};
    let kind = surface.surface_type();
    if !matches!(kind, SurfaceKind::Bilinear | SurfaceKind::BSpline) {
        return None;
    }
    let velocity = |p: tang::Point3<D>| map(DVec3::from_arr([p.x, p.y, p.z])).dual();
    let mut result = SurfDeriv::default();
    match lift_surface(surface, &prev.to_seeds(kind)).ok()? {
        DualSurface::Bilinear(b) => {
            result.bilinear_corners = [b.p00, b.p10, b.p01, b.p11].map(velocity);
        }
        DualSurface::BSpline(b) => {
            result.nurbs_weights = prev.nurbs_weights.clone();
            result.bspline_knots = prev.bspline_knots.clone();
            result.bspline_cps = b
                .control_points
                .iter()
                .copied()
                .map(velocity)
                .enumerate()
                .collect();
        }
        _ => return None,
    }
    Some(result)
}

/// Extract angular velocity vector `ω` from a skew-symmetric matrix `W = [ω]_×`.
#[inline]
fn skew_axial(w: &Mat3) -> Vec3 {
    Vec3::new(
        0.5 * (w[2][1] - w[1][2]),
        0.5 * (w[0][2] - w[2][0]),
        0.5 * (w[1][0] - w[0][1]),
    )
}

/// Exact Rodrigues rotation columns and angular-velocity Jacobian columns
/// with respect to `[axis.x, axis.y, axis.z, angle_deg]` (in radians per unit).
pub(crate) fn rodrigues_frame(axis: Vec3, angle_deg: f64) -> Option<([Vec3; 3], [Vec3; 4])> {
    if !axis.norm().is_finite() || axis.norm() < 1e-12 || !angle_deg.is_finite() {
        return None;
    }
    let deg2rad = Dual::new(std::f64::consts::PI / 180.0, 0.0);
    let mut cols = [Vec3::zeros(); 3];
    let mut omega_jac = [Vec3::zeros(); 4];
    let seeds = [
        (Vec3::x(), 0.0),
        (Vec3::y(), 0.0),
        (Vec3::z(), 0.0),
        (Vec3::zeros(), 1.0),
    ];
    for (idx, (d_ax, d_ang)) in seeds.into_iter().enumerate() {
        let ax_hat = DVec3::from_real_dual(axis, d_ax).normalize()?;
        let r_dual = dmat3_rodrigues(ax_hat, Dual::new(angle_deg, d_ang) * deg2rad);
        let (r_mat, dr_mat) = dmat3_split(&r_dual);
        if idx == 0 {
            cols = [
                Vec3::new(r_mat[0][0], r_mat[1][0], r_mat[2][0]),
                Vec3::new(r_mat[0][1], r_mat[1][1], r_mat[2][1]),
                Vec3::new(r_mat[0][2], r_mat[1][2], r_mat[2][2]),
            ];
        }
        let w_mat = mat3_mul_transpose(&dr_mat, &r_mat);
        omega_jac[idx] = skew_axial(&w_mat);
    }
    Some((cols, omega_jac))
}

/// Canonical geometric reference point for an analytic B-rep surface.
pub(crate) fn surface_ref_point(surface: &dyn Surface) -> Option<Point3> {
    match surface.surface_type() {
        SurfaceKind::Plane => surface
            .as_any()
            .downcast_ref::<Plane>()
            .map(|p| p.origin),
        SurfaceKind::Cylinder => surface
            .as_any()
            .downcast_ref::<CylinderSurface>()
            .map(|c| c.center),
        SurfaceKind::Sphere => surface
            .as_any()
            .downcast_ref::<SphereSurface>()
            .map(|s| s.center),
        SurfaceKind::Cone => surface
            .as_any()
            .downcast_ref::<ConeSurface>()
            .map(|c| c.apex),
        SurfaceKind::Torus => surface
            .as_any()
            .downcast_ref::<TorusSurface>()
            .map(|t| t.center),
        _ => None,
    }
}

/// The fixed blind blank retains its source axis, center and radius
/// exactly, but its reference direction follows the cutter.
fn aligned_stock(a: &dyn Surface, b: &dyn Surface) -> bool {
    let (Some(a), Some(b)) = (
        a.as_any().downcast_ref::<CylinderSurface>(),
        b.as_any().downcast_ref::<CylinderSurface>(),
    ) else {
        return false;
    };
    a.center == b.center && a.axis == b.axis && a.radius == b.radius
}

/// Differentiate the normalized projection of the tool onto the
/// stock cross-section. Only its component along y = z cross x
/// contributes to axial spin. Both possible seam signs give the
/// same rate. No independent stock spin survives the cut.
fn align_stock_spin(brep: &BRepSolid, pair: [usize; 2], out: &mut [SurfDeriv]) -> Option<()> {
    let [wall, drill] = pair;
    let cylinder = |i: usize| brep.geometry.surfaces[i].as_any().downcast_ref::<CylinderSurface>();
    let z = *cylinder(wall)?.axis.as_ref();
    let u = *cylinder(drill)?.axis.as_ref();
    let dz = out[wall].omega.cross(z);
    let du = out[drill].omega.cross(u);
    let y = z.cross(u);
    let spin = y.dot(du - dz * z.dot(u)) / y.dot(y);
    let d = &mut out[wall];
    d.omega += z * (spin - d.omega.dot(z));
    d.tool_spin = 0.;
    Some(())
}

/// Check exact geometric identity between a Boolean output surface and a parent
/// operand surface (`solidgrad-booleans::sew` clones surfaces verbatim).
pub(crate) fn surfaces_identical(a: &dyn Surface, b: &dyn Surface) -> bool {
    #[cfg(feature = "architecture-trace")]
    crate::trace::SURFACE_COMPARISONS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let kind = a.surface_type();
    if kind != b.surface_type() {
        return false;
    }
    const PT_TOL: f64 = 1e-11;
    const DIR_TOL: f64 = 1e-11;
    let pt_eq = |p: Point3, q: Point3| (p - q).norm() <= PT_TOL * (1.0 + p.coords().norm().max(q.coords().norm()));
    let dir_eq = |u: Vec3, v: Vec3| (u - v).norm() <= DIR_TOL;
    let sc_eq = |x: f64, y: f64| (x - y).abs() <= PT_TOL * (1.0 + x.abs().max(y.abs()));

    match kind {
        SurfaceKind::Plane => {
            let (Some(pa), Some(pb)) = (
                a.as_any().downcast_ref::<Plane>(),
                b.as_any().downcast_ref::<Plane>(),
            ) else {
                return false;
            };
            pt_eq(pa.origin, pb.origin)
                && dir_eq(*pa.normal_dir.as_ref(), *pb.normal_dir.as_ref())
                && dir_eq(*pa.x_dir.as_ref(), *pb.x_dir.as_ref())
                && dir_eq(*pa.y_dir.as_ref(), *pb.y_dir.as_ref())
        }
        SurfaceKind::Cylinder => {
            let (Some(ca), Some(cb)) = (
                a.as_any().downcast_ref::<CylinderSurface>(),
                b.as_any().downcast_ref::<CylinderSurface>(),
            ) else {
                return false;
            };
            pt_eq(ca.center, cb.center)
                && dir_eq(*ca.axis.as_ref(), *cb.axis.as_ref())
                && dir_eq(*ca.ref_dir.as_ref(), *cb.ref_dir.as_ref())
                && sc_eq(ca.radius, cb.radius)
        }
        SurfaceKind::Sphere => {
            let (Some(sa), Some(sb)) = (
                a.as_any().downcast_ref::<SphereSurface>(),
                b.as_any().downcast_ref::<SphereSurface>(),
            ) else {
                return false;
            };
            pt_eq(sa.center, sb.center)
                && dir_eq(*sa.axis.as_ref(), *sb.axis.as_ref())
                && dir_eq(*sa.ref_dir.as_ref(), *sb.ref_dir.as_ref())
                && sc_eq(sa.radius, sb.radius)
        }
        SurfaceKind::Cone => {
            let (Some(ca), Some(cb)) = (
                a.as_any().downcast_ref::<ConeSurface>(),
                b.as_any().downcast_ref::<ConeSurface>(),
            ) else {
                return false;
            };
            pt_eq(ca.apex, cb.apex)
                && dir_eq(*ca.axis.as_ref(), *cb.axis.as_ref())
                && dir_eq(*ca.ref_dir.as_ref(), *cb.ref_dir.as_ref())
                && sc_eq(ca.half_angle, cb.half_angle)
        }
        SurfaceKind::Torus => {
            let (Some(ta), Some(tb)) = (
                a.as_any().downcast_ref::<TorusSurface>(),
                b.as_any().downcast_ref::<TorusSurface>(),
            ) else {
                return false;
            };
            pt_eq(ta.center, tb.center)
                && dir_eq(*ta.axis.as_ref(), *tb.axis.as_ref())
                && dir_eq(*ta.ref_dir.as_ref(), *tb.ref_dir.as_ref())
                && sc_eq(ta.major_radius, tb.major_radius)
                && sc_eq(ta.minor_radius, tb.minor_radius)
        }
        _ => false,
    }
}

/// Convert a node's `Vec<SurfDeriv>` into `ParamSeeding` for `solidgrad-diff`.
fn derivs_to_seeding(brep: &BRepSolid, derivs: &[SurfDeriv], boolean: bool, line_prism: bool) -> ParamSeeding {
    let mut seeding = ParamSeeding::new();
    let split = solidgrad_tessellate::frozen::split_torus_frames(brep);
    let capped = solidgrad_tessellate::frozen::capped_meridian(brep);
    let roof_bores = roof::bore_walls(brep);
    for (sidx, (surf, d0)) in brep.geometry.surfaces.iter().zip(derivs).enumerate() {
        let mut d = d0.clone();
        // Project out parameterization-gauge components so analytical seeds match
        // `frozen::transport_uv` (and `solidgrad_diff::synthesize`) identically:
        // - Plane: tangential origin slide is absorbed by `Plane::project(anchor)`
        //   (only the normal velocity `v · n` is observable) and in-plane spin
        //   `ω · n` is gauge.
        // - Cylinder: axial center slide `v · axis` is absorbed by `transport_uv`
        //   and axial spin is gauge except on a capped material seam.
        // - Cone / Torus: axial spin is absorbed by transport_uv except
        //   on a split circular rim whose meridians fix its frame.
        match surf.surface_type() {
            SurfaceKind::Plane => {
                if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                    let n = *p.normal_dir.as_ref();
                    // A direct polygon prism also uses the in-plane
                    // motion of its origins to locate sliding corners.
                    if !line_prism {
                        d.vel = n * d.vel.dot(n);
                    }
                    d.omega -= n * d.omega.dot(n);
                }
            }
            // Intact box fillets have a material pole and cylinder
            // midpoint. Spin and axial translation move actual samples.
            SurfaceKind::Sphere if brep.topology.follows_rounded_stock(sidx) => {
                if d.omega.norm() > 1e-15 {
                    seeding.seed(sidx, SurfaceSeed::Rotate { angular_velocity: d.omega });
                }
            }
            SurfaceKind::Cylinder if brep.topology.follows_rounded_stock(sidx) => {}
            SurfaceKind::Cylinder => {
                if let Some(c) = surf.as_any().downcast_ref::<CylinderSurface>() {
                    let a = *c.axis.as_ref();
                    d.vel -= a * d.vel.dot(a);
                    let spin = d.omega.dot(a);
                    // Roof bores and capped meridians carry their own rim frames.
                    // A transverse drilling seam also keeps the tool's
                    // angular velocity. Its other samples use the stock axis.
                    let drill = brep.topology.drill_pairs().any(|[_, i]| i == sidx);
                    let finished = brep.topology.bore_finishes().any(|f| f[1] == sidx);
                    if capped.is_none() && !roof_bores.contains(&sidx) && !drill && !finished {
                        d.omega -= a * spin;
                        // Untreated walls retain the Boolean grid and seam
                        // after a rim or an exterior edge is finished.
                        let t = &brep.topology;
                        let preserved = (t.exterior_blend.is_some() || t.drilled_chain.is_some()
                            || t.bore_finish.is_some())
                            && (t.rounded_bore == Some(sidx) || t.additional_rounded_bores.contains(&sidx));
                        if (boolean || preserved) && (spin != 0. || d.tool_spin != 0.) {
                            // Boolean stations are sampled before the output
                            // transforms. Only the reference seam also tracks
                            // the tool's own rotation about its axis.
                            seeding.seed_cylinder_phase(sidx, spin - d.tool_spin, spin);
                        } else if spin != 0. && t.faces.values().any(|f| {
                            f.surface_index == sidx && f.sketch_arc_steps.is_some()
                        }) {
                            // Adjacent sketch arcs on one support share a material
                            // generator at the start of the second arc. Interior
                            // samples interpolate between the moving trim ends.
                            seeding.seed_cylinder_phase(sidx, 0., spin);
                        }
                    }
                }
            }
            SurfaceKind::Cone | SurfaceKind::Torus
                if brep.topology.bore_finishes().any(|f| f[2] == sidx) =>
            {
                // The transition uses the same material meridians as the wall.
            }
            SurfaceKind::Cone => {
                if let Some(c) = surf.as_any().downcast_ref::<ConeSurface>() {
                    // A retained inner wall on a trimmed cup carries its own
                    // seam. Its rim constraint needs the stock's axial spin.
                    let meridian = solidgrad_tessellate::frozen::opening_meridian(brep, sidx);
                    if brep.topology.drilled_chain.is_none() && !matches!(meridian, Some((carrier, _)) if carrier == sidx) {
                        let a = *c.axis.as_ref();
                        d.omega -= a * d.omega.dot(a);
                    }
                }
            }
            SurfaceKind::Torus if !split.contains_key(&sidx) && brep.topology.drilled_chain.is_none() => {
                if let Some(t) = surf.as_any().downcast_ref::<TorusSurface>() {
                    let a = *t.axis.as_ref();
                    d.omega -= a * d.omega.dot(a);
                }
            }
            _ => {}
        }
        for seed in d.to_seeds(surf.surface_type()) {
            seeding.seed(sidx, seed);
        }
    }
    seeding
}

/// Convert `ParamSeeding` back into a dense `Vec<SurfDeriv>` aligned with `brep.geometry.surfaces`.
fn seeding_to_derivs(brep: &BRepSolid, seeding: &ParamSeeding) -> Vec<SurfDeriv> {
    (0..brep.geometry.surfaces.len())
        .map(|sidx| SurfDeriv::from_seeds(seeding.get(sidx)))
        .collect()
}

/// Synthesize `ParamSeeding` for every parameter in `program.used_params()` in parallel
/// using provenance-tracked analytical seeding with local-node probes only where required.
pub fn synthesize_all_analytical(
    program: &Program,
    theta: &[f64],
    base_solids: &[Solid],
    probe_h: f64,
) -> Result<(Vec<(usize, ParamSeeding)>, SeedingStats), CoreError> {
    synthesize_with_probe_policy(program, theta, base_solids, Some(probe_h), None)
}

/// Continuous observations can require an analytic rate. In that mode
/// refuse an unsupported operation before evaluating any perturbed solid.
pub(crate) fn synthesize_with_probe_policy(
    program: &Program,
    theta: &[f64],
    base_solids: &[Solid],
    probe_h: Option<f64>,
    slot: Option<(usize, &SlotHistory)>,
) -> Result<(Vec<(usize, ParamSeeding)>, SeedingStats), CoreError> {
    synthesize_for_observation(program, theta, base_solids, Observation::Output(probe_h), slot)
}

// Numerical probes are only defined on the final output.
#[derive(Clone, Copy)]
pub(crate) enum Observation<'a> {
    Output(Option<f64>),
    Centroidal {
        node: usize,
        centered: Option<&'a crate::diff::inertia_frame::CenteredSection>,
    },
}

/// A centroidal observation may read the section before trailing
/// translations. Still validate every requested motion through the
/// final output, including parameters shared with those translations.
pub(crate) fn synthesize_for_observation(
    program: &Program,
    theta: &[f64],
    base_solids: &[Solid],
    observation: Observation<'_>,
    slot: Option<(usize, &SlotHistory)>,
) -> Result<(Vec<(usize, ParamSeeding)>, SeedingStats), CoreError> {
    let n_nodes = program.spec().nodes.len();
    let prepared_cache: Vec<OnceLock<Result<PreparedSynthesis, CoreError>>> =
        (0..n_nodes).map(|_| OnceLock::new()).collect();

    let used: Vec<usize> = program.used_params().iter().copied().collect();
    let results: Vec<((usize, ParamSeeding), SeedingStats)> = used
        .into_par_iter()
        .map(|k| {
            let (seeding, stats) =
                synthesize_param_analytical(program, theta, base_solids, &prepared_cache, k, observation, slot)?;
            Ok(((k, seeding), stats))
        })
        .collect::<Result<Vec<_>, CoreError>>()?;

    let mut total = SeedingStats::default();
    let mut seedings = Vec::with_capacity(results.len());
    for (pair, st) in results {
        seedings.push(pair);
        total.analytical_steps += st.analytical_steps;
        total.boolean_provenance_steps += st.boolean_provenance_steps;
        total.local_probe_steps += st.local_probe_steps;
        total.full_fallback_params += st.full_fallback_params;
    }
    Ok((seedings, total))
}

/// Synthesize a single parameter `k` using provenance-tracked analytical seeding.
pub fn synthesize_single_analytical(
    program: &Program,
    theta: &[f64],
    base_solids: &[Solid],
    k: usize,
    probe_h: f64,
) -> Result<(ParamSeeding, SeedingStats), CoreError> {
    synthesize_single_with_probe_policy(program, theta, base_solids, k, Some(probe_h), None)
}

pub(crate) fn synthesize_single_with_probe_policy(
    program: &Program,
    theta: &[f64],
    base_solids: &[Solid],
    k: usize,
    probe_h: Option<f64>,
    slot: Option<(usize, &SlotHistory)>,
) -> Result<(ParamSeeding, SeedingStats), CoreError> {
    let n_nodes = program.spec().nodes.len();
    let prepared_cache: Vec<OnceLock<Result<PreparedSynthesis, CoreError>>> =
        (0..n_nodes).map(|_| OnceLock::new()).collect();
    synthesize_param_analytical(
        program, theta, base_solids, &prepared_cache, k, Observation::Output(probe_h), slot,
    )
}

/// Run an isolated local-node `±h` probe ONLY on node `node_idx`'s ancestor subgraph.
fn local_node_probe(
    program: &Program,
    theta: &[f64],
    base_solids: &[Solid],
    prepared_cache: &[OnceLock<Result<PreparedSynthesis, CoreError>>],
    node_idx: usize,
    k: usize,
    probe_h: f64,
) -> Result<Vec<SurfDeriv>, CoreError> {
    let base_brep = base_solids[node_idx]
        .as_brep()
        .ok_or_else(|| CoreError::DegradedToMesh(format!("node {node_idx} has no B-rep payload")))?;

    let prep_res = prepared_cache[node_idx].get_or_init(|| {
        match catch_unwind(AssertUnwindSafe(|| prepare_synthesis(base_brep))) {
            Ok(res) => res.map_err(|e| CoreError::from_diff(e, format!("prepare_synthesis node[{node_idx}]"))),
            Err(payload) => Err(CoreError::KernelPanic(panic_message(payload))),
        }
    });
    let prepared = match prep_res {
        Ok(p) => p,
        Err(e) => return Err(CoreError::Diff(e.to_string())),
    };

    let (lo, hi, probe_h) = solidgrad_diff::probe_interval(theta[k], probe_h)
        .map_err(|e| CoreError::from_diff(e, format!("local_probe node[{node_idx}] param[{k}]")))?;
    let mut theta_plus = theta.to_vec();
    theta_plus[k] = hi;
    let mut theta_minus = theta.to_vec();
    theta_minus[k] = lo;

    let (plus_res, minus_res) = rayon::join(
        || program.build_node_incremental(&theta_plus, node_idx, k, base_solids),
        || program.build_node_incremental(&theta_minus, node_idx, k, base_solids),
    );
    let plus = plus_res?;
    let minus = minus_res?;

    let mut seeding = match catch_unwind(AssertUnwindSafe(|| {
        synthesize_from_builds(prepared, &plus, &minus, probe_h)
    })) {
        Ok(res) => res.map_err(|e| {
            CoreError::from_diff(e, format!("local_probe node[{node_idx}] param[{k}]"))
        })?,
        Err(payload) => return Err(CoreError::KernelPanic(panic_message(payload))),
    };
    if extrude::line_prism(program, program.spec().output) {
        extrude::restore_tangents(base_brep, &plus, &minus, probe_h, &mut seeding)?;
    }
    Ok(seeding_to_derivs(base_brep, &seeding))
}

fn synthesize_param_analytical(
    program: &Program,
    theta: &[f64],
    base_solids: &[Solid],
    prepared_cache: &[OnceLock<Result<PreparedSynthesis, CoreError>>],
    k: usize,
    observation: Observation<'_>,
    slot: Option<(usize, &SlotHistory)>,
) -> Result<(ParamSeeding, SeedingStats), CoreError> {
    let out_idx = program.spec().output;
    let (observation, probe_h, centered) = match observation {
        Observation::Output(h) => (out_idx, h, None),
        Observation::Centroidal { node, centered } => (node, None, centered),
    };
    let mut stats = SeedingStats::default();
    if !program.node_depends_on(out_idx, k) {
        return Ok((ParamSeeding::new(), stats));
    }

    let mut node_derivs: Vec<Option<Vec<SurfDeriv>>> = vec![None; out_idx + 1];

    for (i, node) in program.spec().nodes.iter().take(out_idx + 1).enumerate() {
        if !program.is_reachable(i) || !program.node_depends_on(i, k) {
            continue;
        }
        #[cfg(feature = "architecture-trace")]
        crate::trace::SEED_NODES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let Some(brep) = base_solids[i].as_brep() else {
            return Err(CoreError::DegradedToMesh(format!(
                "node {i} has no B-rep payload"
            )));
        };

        let computed: Option<Vec<SurfDeriv>> = match node {
            NodeOp::Cube { sx, sy, sz } | NodeOp::BicubicBlock { sx, sy, sz, .. } => {
                if let (Some(dx), Some(dy), Some(dz)) = (
                    sx.eval_dual(theta, k)?,
                    sy.eval_dual(theta, k)?,
                    sz.eval_dual(theta, k)?,
                ) {
                    let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                    for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                        if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                            let n = *p.normal_dir.as_ref();
                            let vx = if n.x > 0.5 && p.origin.x > 0.5 * dx.real {
                                dx.dual
                            } else {
                                0.0
                            };
                            let vy = if n.y > 0.5 && p.origin.y > 0.5 * dy.real {
                                dy.dual
                            } else {
                                0.0
                            };
                            let vz = if n.z > 0.5 && p.origin.z > 0.5 * dz.real {
                                dz.dual
                            } else {
                                0.0
                            };
                            out[sidx].vel = Vec3::new(vx, vy, vz);
                        }
                    }
                    if let NodeOp::BicubicBlock { offsets, .. } = node {
                        use crate::program::bicubic;
                        let mut rates = [0.; 4];
                        for (rate, e) in rates.iter_mut().zip(offsets) {
                            let Some(offset) = e.eval_dual(theta, k)? else {
                                return Err(CoreError::Diff(format!(
                                    "node {i} bicubic_block offset is not differentiable for parameter {k}"
                                )));
                            };
                            *rate = offset.dual;
                        }
                        let net = bicubic::net([dx.dual, dy.dual, dz.dual], rates);
                        out[bicubic::TOP].bspline_cps = net.into_iter().enumerate().collect();
                    }
                    stats.analytical_steps += 1;
                    Some(out)
                } else if matches!(node, NodeOp::BicubicBlock { .. }) {
                    return Err(CoreError::Diff(format!(
                        "node {i} bicubic_block dimension is not differentiable for parameter {k}"
                    )));
                } else {
                    None
                }
            }
            NodeOp::Cylinder { radius, height, .. } => {
                if let (Some(dr), Some(dh)) = (
                    radius.eval_dual(theta, k)?,
                    height.eval_dual(theta, k)?,
                ) {
                    let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                    for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                        match surf.surface_type() {
                            SurfaceKind::Cylinder => {
                                out[sidx].cyl_r = dr.dual;
                            }
                            SurfaceKind::Plane => {
                                if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                                    if p.origin.z > 0.5 * dh.real {
                                        out[sidx].vel = Vec3::new(0.0, 0.0, dh.dual);
                                    }
                                }
                            }
                            _ => {}
                        }
                    }
                    stats.analytical_steps += 1;
                    Some(out)
                } else {
                    None
                }
            }
            NodeOp::Sphere { radius, .. } => {
                if let Some(dr) = radius.eval_dual(theta, k)? {
                    let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                    for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                        if surf.surface_type() == SurfaceKind::Sphere {
                            out[sidx].sph_r = dr.dual;
                        }
                    }
                    stats.analytical_steps += 1;
                    Some(out)
                } else {
                    None
                }
            }
            NodeOp::Cone {
                radius_bottom,
                radius_top,
                height,
                ..
            } => {
                if let (Some(rb), Some(rt), Some(h)) = (
                    radius_bottom.eval_dual(theta, k)?,
                    radius_top.eval_dual(theta, k)?,
                    height.eval_dual(theta, k)?,
                ) {
                    let dr = rb - rt;
                    if dr.real.abs() < 1e-12 {
                        // Degenerate cylinder case: only analytic if both radii move equally.
                        if (rb.dual - rt.dual).abs() <= 1e-12 {
                            let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                            for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                                match surf.surface_type() {
                                    SurfaceKind::Cylinder => out[sidx].cyl_r = rb.dual,
                                    SurfaceKind::Plane => {
                                        if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                                            if p.origin.z > 0.5 * h.real {
                                                out[sidx].vel = Vec3::new(0.0, 0.0, h.dual);
                                            }
                                        }
                                    }
                                    _ => {}
                                }
                            }
                            stats.analytical_steps += 1;
                            Some(out)
                        } else {
                            None
                        }
                    } else {
                        let (tan_a, apex_z) = if dr.real > 0.0 {
                            (dr / h, h * rb / dr)
                        } else {
                            let neg_dr = rt - rb;
                            (neg_dr / h, Dual::new(0.0, 0.0) - (h * rb / neg_dr))
                        };
                        let half_angle = d_atan(tan_a);
                        let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                        for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                            match surf.surface_type() {
                                SurfaceKind::Cone => {
                                    out[sidx].vel = Vec3::new(0.0, 0.0, apex_z.dual);
                                    out[sidx].cone_a = half_angle.dual;
                                }
                                SurfaceKind::Plane => {
                                    if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                                        if p.origin.z > 0.5 * h.real {
                                            out[sidx].vel = Vec3::new(0.0, 0.0, h.dual);
                                        }
                                    }
                                }
                                _ => {}
                            }
                        }
                        stats.analytical_steps += 1;
                        Some(out)
                    }
                } else {
                    None
                }
            }
            NodeOp::Torus {
                major_radius,
                minor_radius,
                ..
            } => {
                if let (Some(d_maj), Some(d_min)) = (
                    major_radius.eval_dual(theta, k)?,
                    minor_radius.eval_dual(theta, k)?,
                ) {
                    let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                    for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                        if surf.surface_type() == SurfaceKind::Torus {
                            out[sidx].torus_maj = d_maj.dual;
                            out[sidx].torus_min = d_min.dual;
                        }
                    }
                    stats.analytical_steps += 1;
                    Some(out)
                } else {
                    None
                }
            }
            NodeOp::SweepHelix {
                profile_radius,
                helix_radius,
                height,
                turns,
                ..
            } => {
                if let (Some(r), Some(radius), Some(h), Some(t)) = (
                    profile_radius.eval_dual(theta, k)?,
                    helix_radius.eval_dual(theta, k)?,
                    height.eval_dual(theta, k)?,
                    turns.eval_dual(theta, k)?,
                ) {
                    let tube = solidgrad_sweep::TubePanels::new(r, radius, h, t)
                        .map_err(|e| CoreError::CadBuild(format!("node {i} sweep_helix: {e}")))?;
                    let mut out = Vec::with_capacity(brep.geometry.surfaces.len());
                    for net in tube.nets() {
                        out.push(SurfDeriv {
                            bspline_cps: net
                                .into_iter()
                                .enumerate()
                                .map(|(j, p)| (j, DVec3::from_arr(p).dual()))
                                .collect(),
                            ..Default::default()
                        });
                    }
                    for (center, tangent) in tube.ends() {
                        let n = DVec3::from_arr(tangent);
                        out.push(SurfDeriv {
                            vel: DVec3::from_arr(center).dual(),
                            omega: n.real().cross(n.dual()),
                            ..Default::default()
                        });
                    }
                    stats.analytical_steps += 1;
                    Some(out)
                } else {
                    None
                }
            }
            NodeOp::SweepCircle {
                profile_radius, path_radius, path_center, path_normal, ..
            } => {
                if let (Some(minor), Some(major), Some(center), Some(normal)) = (
                    profile_radius.eval_dual(theta, k)?,
                    path_radius.eval_dual(theta, k)?,
                    eval_vec3_dual(path_center, theta, k)?,
                    eval_vec3_dual(path_normal, theta, k)?,
                ) {
                    let n = DVec3::from_arr(normal).normalize().ok_or_else(|| {
                        CoreError::CadBuild(format!("node {i} sweep_circle path normal is zero"))
                    })?;
                    stats.analytical_steps += 1;
                    Some(vec![SurfDeriv {
                        vel: DVec3::from_arr(center).dual(),
                        omega: n.real().cross(n.dual()),
                        torus_maj: major.dual,
                        torus_min: minor.dual,
                        ..Default::default()
                    }])
                } else {
                    None
                }
            }
            NodeOp::Wedge { sx, sy, sz } => {
                if let (Some(dx), Some(dy), Some(dz)) = (
                    sx.eval_dual(theta, k)?,
                    sy.eval_dual(theta, k)?,
                    sz.eval_dual(theta, k)?,
                ) {
                    let hyp_n = DVec3 {
                        x: dz,
                        y: Dual::new(0.0, 0.0),
                        z: dx,
                    }
                    .normalize();
                    if let Some(hn) = hyp_n {
                        let hyp_omega = hn.real().cross(hn.dual());
                        let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                        for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                            if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                                let n = *p.normal_dir.as_ref();
                                if n.y > 0.5 && p.origin.y > 0.5 * dy.real {
                                    out[sidx].vel = Vec3::new(0.0, dy.dual, 0.0);
                                } else if n.x > 0.01 && n.z > 0.01 {
                                    out[sidx].vel = Vec3::new(dx.dual, 0.0, 0.0);
                                    out[sidx].omega = hyp_omega;
                                }
                            }
                        }
                        stats.analytical_steps += 1;
                        Some(out)
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::Translate { target, x, y, z } => {
                if let (Some(dx), Some(dy), Some(dz)) = (
                    x.eval_dual(theta, k)?,
                    y.eval_dual(theta, k)?,
                    z.eval_dual(theta, k)?,
                ) {
                    // For a centered centroidal observation, translations after
                    // the intrinsic shape node are uniform rigid shifts that
                    // drop out of centroidal inertia; zeroing `dt` prevents
                    // cancellation across subsequent post-cut rotations while
                    // still validating expression differentiability above.
                    let dt = if centered.is_some_and(|cs| i > cs.origin && i <= cs.node) {
                        Vec3::zeros()
                    } else {
                        Vec3::new(dx.dual, dy.dual, dz.dual)
                    };
                    let n_s = brep.geometry.surfaces.len();
                    let mut out = match &node_derivs[*target] {
                        Some(prev) if prev.len() == n_s => prev.clone(),
                        None => vec![SurfDeriv::default(); n_s],
                        _ => Vec::new(),
                    };
                    if out.len() == n_s {
                        for d in &mut out {
                            d.vel += dt;
                        }
                        stats.analytical_steps += 1;
                        Some(out)
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::Rotate {
                target,
                x_deg,
                y_deg,
                z_deg,
            } => {
                if let (Some(xd), Some(yd), Some(zd)) = (
                    x_deg.eval_dual(theta, k)?,
                    y_deg.eval_dual(theta, k)?,
                    z_deg.eval_dual(theta, k)?,
                ) {
                    let deg2rad = Dual::new(std::f64::consts::PI / 180.0, 0.0);
                    // Matches Solid::rotate: rx.then(&ry).then(&rz) = Rx * Ry * Rz.
                    let rx = dmat3_rot_x(xd * deg2rad);
                    let ry = dmat3_rot_y(yd * deg2rad);
                    let rz = dmat3_rot_z(zd * deg2rad);
                    let r_dual = dmat3_mul(&dmat3_mul(&rx, &ry), &rz);
                    let (r_mat, dr_mat) = dmat3_split(&r_dual);
                    let w_mat = mat3_mul_transpose(&dr_mat, &r_mat);
                    let omega_t = skew_axial(&w_mat);

                    let rot_brep = centered.and_then(|cs| cs.step(i)).unwrap_or(brep);
                    let n_s = rot_brep.geometry.surfaces.len();
                    let prev_slice = node_derivs[*target].as_deref();
                    if prev_slice.is_none_or(|p| p.len() == n_s) {
                        let mut out = Vec::with_capacity(n_s);
                        let mut ok = true;
                        for (sidx, surf) in rot_brep.geometry.surfaces.iter().enumerate() {
                            let prev =
                                prev_slice.map_or_else(SurfDeriv::default, |p| p[sidx].clone());
                            if let Some(d) = base_solids[*target]
                                .as_brep()
                                .and_then(|b| b.geometry.surfaces.get(sidx))
                                .and_then(|s| {
                                    transform_patch(s.as_ref(), &prev, |p| {
                                        dmat3_mul_dvec(&r_dual, p)
                                    })
                                })
                            {
                                out.push(d);
                                continue;
                            }
                            let Some(p_out) = surface_ref_point(surf.as_ref()) else {
                                ok = false;
                                break;
                            };
                            out.push(SurfDeriv {
                                vel: mat3_mul_vec(&r_mat, prev.vel) + omega_t.cross(p_out.coords()),
                                omega: mat3_mul_vec(&r_mat, prev.omega) + omega_t,
                                ..prev
                            });
                        }
                        if ok {
                            stats.analytical_steps += 1;
                            Some(out)
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::Scale { target, x, y, z } => {
                if let (Some(sx), Some(sy), Some(sz)) = (
                    x.eval_dual(theta, k)?,
                    y.eval_dual(theta, k)?,
                    z.eval_dual(theta, k)?,
                ) {
                    let in_brep = base_solids[*target].as_brep();
                    let n_s = brep.geometry.surfaces.len();
                    let prev_slice = node_derivs[*target].as_deref();
                    if let Some(in_b) = in_brep.filter(|b| {
                        b.geometry.surfaces.len() == n_s
                            && prev_slice.is_none_or(|p| p.len() == n_s)
                    }) {
                        let is_uniform_val = (sx.real - sy.real).abs()
                            <= 1e-12 * sx.real.max(sy.real).max(1.0)
                            && (sy.real - sz.real).abs() <= 1e-12 * sy.real.max(sz.real).max(1.0);
                        let is_uniform_dual = (sx.dual - sy.dual).abs() <= 1e-12
                            && (sy.dual - sz.dual).abs() <= 1e-12;
                        let is_uniform = is_uniform_val && is_uniform_dual;
                        // Equal factors at the evaluation point can have
                        // distinct rates. Check the transverse rates too.
                        let circular = |axis: Vec3, omega: Vec3| {
                            if is_uniform {
                                return Some((sx, sx));
                            }
                            let scale = [sx, sy, sz];
                            let (k, i, j) = crate::program::circular_axes(
                                axis, [sx.real, sy.real, sz.real],
                            )?;
                            if (scale[i].dual - scale[j].dual).abs() > 1e-12
                                || (!is_uniform_val && omega.cross(axis).norm() > 1e-12)
                            {
                                return None;
                            }
                            Some((scale[k], scale[i]))
                        };
                        let velocity = |p: Point3, v: Vec3| {
                            Vec3::new(
                                sx.real * v.x + sx.dual * p.x,
                                sy.real * v.y + sy.dual * p.y,
                                sz.real * v.z + sz.dual * p.z,
                            )
                        };

                        let mut out = Vec::with_capacity(n_s);
                        let mut ok = true;
                        for (sidx, in_surf) in in_b.geometry.surfaces.iter().enumerate() {
                            let prev = prev_slice.map_or_else(SurfDeriv::default, |p| p[sidx].clone());
                            match in_surf.surface_type() {
                                SurfaceKind::Bilinear | SurfaceKind::BSpline => {
                                    let Some(d) =
                                        transform_patch(in_surf.as_ref(), &prev, |p| DVec3 {
                                            x: sx * p.x,
                                            y: sy * p.y,
                                            z: sz * p.z,
                                        })
                                    else {
                                        ok = false;
                                        break;
                                    };
                                    out.push(d);
                                }
                                SurfaceKind::Plane => {
                                    let Some(p) = in_surf.as_any().downcast_ref::<Plane>() else {
                                        ok = false;
                                        break;
                                    };
                                    let pin = DVec3::from_real_dual(p.origin.coords(), prev.vel);
                                    let pout = DVec3 {
                                        x: sx * pin.x,
                                        y: sy * pin.y,
                                        z: sz * pin.z,
                                    };
                                    let n_in = *p.normal_dir.as_ref();
                                    let nd = DVec3::from_real_dual(n_in, prev.omega.cross(n_in));
                                    let n_scaled = DVec3 {
                                        x: nd.x / sx,
                                        y: nd.y / sy,
                                        z: nd.z / sz,
                                    };
                                    let Some(n_out) = n_scaled.normalize() else {
                                        ok = false;
                                        break;
                                    };
                                    out.push(SurfDeriv {
                                        vel: pout.dual(),
                                        omega: n_out.real().cross(n_out.dual()),
                                        ..SurfDeriv::default()
                                    });
                                }
                                SurfaceKind::Cylinder => {
                                    let Some(c) =
                                        in_surf.as_any().downcast_ref::<CylinderSurface>()
                                    else {
                                        ok = false;
                                        break;
                                    };
                                    let Some((_, radial)) = circular(*c.axis.as_ref(), prev.omega)
                                    else {
                                        ok = false;
                                        break;
                                    };
                                    out.push(SurfDeriv {
                                        vel: velocity(c.center, prev.vel),
                                        omega: prev.omega,
                                        cyl_r: radial.real * prev.cyl_r + radial.dual * c.radius,
                                        tool_spin: prev.tool_spin,
                                        ..SurfDeriv::default()
                                    });
                                }
                                SurfaceKind::Sphere if is_uniform => {
                                    let Some(s) = in_surf.as_any().downcast_ref::<SphereSurface>()
                                    else {
                                        ok = false;
                                        break;
                                    };
                                    out.push(SurfDeriv {
                                        vel: prev.vel * sx.real + s.center.coords() * sx.dual,
                                        omega: Vec3::zeros(),
                                        sph_r: sx.real * prev.sph_r + sx.dual * s.radius,
                                        ..SurfDeriv::default()
                                    });
                                }
                                SurfaceKind::Cone => {
                                    let Some(c) = in_surf.as_any().downcast_ref::<ConeSurface>()
                                    else {
                                        ok = false;
                                        break;
                                    };
                                    let Some((axial, radial)) = circular(*c.axis.as_ref(), prev.omega)
                                    else {
                                        ok = false;
                                        break;
                                    };
                                    // Derivative of atan2(radial sin(a), axial cos(a)).
                                    let (s, co) = c.half_angle.sin_cos();
                                    let a = radial * Dual::new(s, co * prev.cone_a);
                                    let b = axial * Dual::new(co, -s * prev.cone_a);
                                    let rate = if is_uniform {
                                        prev.cone_a
                                    } else {
                                        (b.real * a.dual - a.real * b.dual)
                                            / (a.real * a.real + b.real * b.real)
                                    };
                                    out.push(SurfDeriv {
                                        vel: velocity(c.apex, prev.vel),
                                        omega: prev.omega,
                                        cone_a: rate,
                                        ..SurfDeriv::default()
                                    });
                                }
                                SurfaceKind::Torus if is_uniform => {
                                    let Some(t) = in_surf.as_any().downcast_ref::<TorusSurface>()
                                    else {
                                        ok = false;
                                        break;
                                    };
                                    out.push(SurfDeriv {
                                        vel: prev.vel * sx.real + t.center.coords() * sx.dual,
                                        omega: prev.omega,
                                        torus_maj: sx.real * prev.torus_maj
                                            + sx.dual * t.major_radius,
                                        torus_min: sx.real * prev.torus_min
                                            + sx.dual * t.minor_radius,
                                        ..SurfDeriv::default()
                                    });
                                }
                                _ => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if ok {
                            stats.analytical_steps += 1;
                            Some(out)
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::Mirror {
                target,
                plane_origin,
                plane_normal,
            } => {
                if let (Some(po_arr), Some(pn_arr)) = (
                    eval_vec3_dual(plane_origin, theta, k)?,
                    eval_vec3_dual(plane_normal, theta, k)?,
                ) {
                    let o_d = DVec3::from_arr(po_arr);
                    let Some(n_d) = DVec3::from_arr(pn_arr).normalize() else {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} mirror plane normal is zero"
                        )));
                    };
                    let n_arr = [n_d.x, n_d.y, n_d.z];
                    let two = Dual::new(2.0, 0.0);
                    let mut m_dual = [[Dual::new(0.0, 0.0); 3]; 3];
                    for r in 0..3 {
                        for c in 0..3 {
                            let delta = Dual::new(if r == c { 1.0 } else { 0.0 }, 0.0);
                            m_dual[r][c] = delta - two * n_arr[r] * n_arr[c];
                        }
                    }
                    let (m_mat, dm_mat) = dmat3_split(&m_dual);
                    let w_mat = mat3_mul_transpose(&dm_mat, &m_mat);
                    let omega_m = skew_axial(&w_mat);

                    let in_brep = base_solids[*target].as_brep();
                    let n_s = brep.geometry.surfaces.len();
                    let prev_slice = node_derivs[*target].as_deref();
                    if let Some(in_b) = in_brep.filter(|b| {
                        b.geometry.surfaces.len() == n_s
                            && prev_slice.is_none_or(|p| p.len() == n_s)
                    }) {
                        let mut out = Vec::with_capacity(n_s);
                        let mut ok = true;
                        for (sidx, in_surf) in in_b.geometry.surfaces.iter().enumerate() {
                            let prev =
                                prev_slice.map_or_else(SurfDeriv::default, |p| p[sidx].clone());
                            if let Some(d) = transform_patch(in_surf.as_ref(), &prev, |p| {
                                o_d.add(dmat3_mul_dvec(&m_dual, p.sub(o_d)))
                            }) {
                                out.push(d);
                                continue;
                            }
                            let Some(p_in) = surface_ref_point(in_surf.as_ref()) else {
                                ok = false;
                                break;
                            };
                            let pin_d = DVec3::from_real_dual(p_in.coords(), prev.vel);
                            let pout_d = o_d.add(dmat3_mul_dvec(&m_dual, pin_d.sub(o_d)));
                            out.push(SurfDeriv {
                                vel: pout_d.dual(),
                                omega: omega_m - mat3_mul_vec(&m_mat, prev.omega),
                                tool_spin: -prev.tool_spin,
                                ..prev
                            });
                        }
                        if ok {
                            stats.analytical_steps += 1;
                            Some(out)
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::Union { a, b }
            | NodeOp::BlindDrill { a, b, .. }
            | NodeOp::Difference { a, b }
            | NodeOp::Intersection { a, b } => {
                // Exact zero-rebuild Boolean surface provenance lookup.
                let (Some(a_brep), Some(b_brep)) =
                    (base_solids[*a].as_brep(), base_solids[*b].as_brep())
                else {
                    return Err(CoreError::DegradedToMesh(format!(
                        "node {i} boolean operand has no B-rep payload"
                    )));
                };
                let a_derivs = node_derivs[*a].as_deref();
                let b_derivs = node_derivs[*b].as_deref();
                if let Some((_, history)) = slot.filter(|(cut, _)| *cut == i) {
                    let mut transferred = plate::trimmed::transfer(
                        history, brep, (a_brep, a_derivs), (b_brep, b_derivs),
                    )?;
                    if let Some(cs) =
                        centered.filter(|cs| cs.origin == i && !cs.stock_shifts.is_empty())
                    {
                        let mut dx_terms = Vec::with_capacity(cs.stock_shifts.len());
                        let mut dy_terms = Vec::with_capacity(cs.stock_shifts.len());
                        let mut dz_terms = Vec::with_capacity(cs.stock_shifts.len());
                        for &shift_node in &cs.stock_shifts {
                            if let NodeOp::Translate { x, y, z, .. } =
                                &program.spec().nodes[shift_node]
                            {
                                if let (Some(dx), Some(dy), Some(dz)) = (
                                    x.eval_dual(theta, k)?,
                                    y.eval_dual(theta, k)?,
                                    z.eval_dual(theta, k)?,
                                ) {
                                    dx_terms.push(dx.dual);
                                    dy_terms.push(dy.dual);
                                    dz_terms.push(dz.dual);
                                }
                            }
                        }
                        let dt_a = Vec3::new(
                            crate::diff::inertia_frame::exact_sum(dx_terms),
                            crate::diff::inertia_frame::exact_sum(dy_terms),
                            crate::diff::inertia_frame::exact_sum(dz_terms),
                        );
                        if dt_a != Vec3::zeros() {
                            for d in &mut transferred {
                                d.vel -= dt_a;
                            }
                        }
                    }
                    node_derivs[i] = Some(transferred);
                    stats.boolean_provenance_steps += 1;
                    continue;
                }
                if matches!(node, NodeOp::Difference { .. }) {
                    if let Some(motion) = roof::derivatives(
                        a_brep, b_brep, brep, a_derivs, b_derivs, k,
                    ) {
                        node_derivs[i] = Some(motion?);
                        stats.boolean_provenance_steps += 1;
                        continue;
                    }
                }

                let aligned = if matches!(node, NodeOp::BlindDrill { .. }) && brep.topology.fixed_blind {
                    brep.topology.transverse_drill
                } else {
                    None
                };
                let live_surfaces: HashSet<usize> = brep
                    .topology
                    .faces
                    .values()
                    .map(|f| f.surface_index)
                    .collect();

                // Subtraction reverses the axial cap. Undo exactly that frame
                // change for the tool lookup. Its origin velocity and angular
                // velocity are unchanged by a constant local half turn.
                let tool_cap = if matches!(node, NodeOp::Difference { .. }) {
                    AxialTorus::from_solid(&brep.topology, &brep.geometry).map(|(chart, _, cap)| {
                        (brep.topology.faces[cap].surface_index, chart.opposite_cap())
                    })
                } else {
                    None
                };
                let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                let mut ok = true;
                for &sidx in &live_surfaces {
                    let c_surf = brep.geometry.surfaces[sidx].as_ref();
                    let mut chosen: Option<SurfDeriv> = None;

                    for (sa, a_surf) in a_brep.geometry.surfaces.iter().enumerate() {
                        if surfaces_identical(c_surf, a_surf.as_ref())
                            || (aligned.is_some_and(|[wall, _]| wall == sidx)
                                && aligned_stock(c_surf, a_surf.as_ref()))
                        {
                            let cand = a_derivs.map_or_else(SurfDeriv::default, |d| d[sa].clone());
                            match chosen {
                                None => chosen = Some(cand),
                                Some(ref prev) if prev.approx_eq(&cand, 1e-10) => {}
                                Some(_) => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                    }
                    if !ok {
                        break;
                    }
                    let tool_surface: &dyn Surface = match &tool_cap {
                        Some((cap_idx, original)) if *cap_idx == sidx => original,
                        _ => c_surf,
                    };
                    for (sb, b_surf) in b_brep.geometry.surfaces.iter().enumerate() {
                        if surfaces_identical(tool_surface, b_surf.as_ref()) {
                            let cand = b_derivs.map_or_else(SurfDeriv::default, |d| d[sb].clone());
                            match chosen {
                                None => chosen = Some(cand),
                                Some(ref prev) if prev.approx_eq(&cand, 1e-10) => {}
                                Some(_) => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                    }
                    if !ok {
                        break;
                    }
                    match chosen {
                        Some(mut d) => {
                            if let Some(c) = c_surf.as_any().downcast_ref::<CylinderSurface>() {
                                d.tool_spin = d.omega.dot(*c.axis.as_ref());
                            }
                            out[sidx] = d;
                        }
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok && aligned.is_none_or(|pair| align_stock_spin(brep, pair, &mut out).is_some()) {
                    stats.boolean_provenance_steps += 1;
                    Some(out)
                } else {
                    None
                }
            }
            NodeOp::RotateAxis {
                target,
                axis,
                angle_deg,
                origin,
            } => {
                if let (Some(ax_arr), Some(ang_d), Some(or_arr)) = (
                    eval_vec3_dual(axis, theta, k)?,
                    angle_deg.eval_dual(theta, k)?,
                    eval_vec3_dual(origin, theta, k)?,
                ) {
                    let Some(ax_hat) = DVec3::from_arr(ax_arr).normalize() else {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} rotate_axis axis vector is zero"
                        )));
                    };
                    let deg2rad = Dual::new(std::f64::consts::PI / 180.0, 0.0);
                    let r_dual = dmat3_rodrigues(ax_hat, ang_d * deg2rad);
                    let (r_mat, dr_mat) = dmat3_split(&r_dual);
                    let w_mat = mat3_mul_transpose(&dr_mat, &r_mat);
                    let omega_t = skew_axial(&w_mat);
                    let o_d = DVec3::from_arr(or_arr);

                    let in_brep = base_solids[*target].as_brep();
                    let n_s = brep.geometry.surfaces.len();
                    let prev_slice = node_derivs[*target].as_deref();
                    if let Some(rot_brep) = centered.and_then(|cs| cs.step(i)) {
                        if rot_brep.geometry.surfaces.len() == n_s
                            && prev_slice.is_none_or(|p| p.len() == n_s)
                        {
                            let mut out = Vec::with_capacity(n_s);
                            let mut ok = true;
                            for (sidx, surf) in rot_brep.geometry.surfaces.iter().enumerate() {
                                let prev =
                                    prev_slice.map_or_else(SurfDeriv::default, |p| p[sidx].clone());
                                let Some(p_out) = surface_ref_point(surf.as_ref()) else {
                                    ok = false;
                                    break;
                                };
                                out.push(SurfDeriv {
                                    vel: mat3_mul_vec(&r_mat, prev.vel)
                                        + omega_t.cross(p_out.coords()),
                                    omega: mat3_mul_vec(&r_mat, prev.omega) + omega_t,
                                    ..prev
                                });
                            }
                            if ok {
                                stats.analytical_steps += 1;
                                Some(out)
                            } else {
                                None
                            }
                        } else {
                            None
                        }
                    } else if let Some(in_b) = in_brep.filter(|b| {
                        b.geometry.surfaces.len() == n_s
                            && prev_slice.is_none_or(|p| p.len() == n_s)
                    }) {
                        let mut out = Vec::with_capacity(n_s);
                        let mut ok = true;
                        for (sidx, in_surf) in in_b.geometry.surfaces.iter().enumerate() {
                            let prev =
                                prev_slice.map_or_else(SurfDeriv::default, |p| p[sidx].clone());
                            if let Some(d) = transform_patch(in_surf.as_ref(), &prev, |p| {
                                o_d.add(dmat3_mul_dvec(&r_dual, p.sub(o_d)))
                            }) {
                                out.push(d);
                                continue;
                            }
                            let Some(p_in) = surface_ref_point(in_surf.as_ref()) else {
                                ok = false;
                                break;
                            };
                            let pin_d = DVec3::from_real_dual(p_in.coords(), prev.vel);
                            let pout_d = o_d.add(dmat3_mul_dvec(&r_dual, pin_d.sub(o_d)));
                            out.push(SurfDeriv {
                                vel: pout_d.dual(),
                                omega: mat3_mul_vec(&r_mat, prev.omega) + omega_t,
                                ..prev
                            });
                        }
                        if ok {
                            stats.analytical_steps += 1;
                            Some(out)
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::LinearPattern {
                target,
                direction,
                count,
                spacing,
            } => {
                if *count <= 1 {
                    let n_s = brep.geometry.surfaces.len();
                    let out = match &node_derivs[*target] {
                        Some(p) if p.len() == n_s => p.clone(),
                        _ => vec![SurfDeriv::default(); n_s],
                    };
                    stats.analytical_steps += 1;
                    Some(out)
                } else if let (Some(d_arr), Some(sp_d)) = (
                    eval_vec3_dual(direction, theta, k)?,
                    spacing.eval_dual(theta, k)?,
                ) {
                    if let (Some(dir_hat), Some(t_brep)) =
                        (DVec3::from_arr(d_arr).normalize(), base_solids[*target].as_brep())
                    {
                        let t_derivs = node_derivs[*target].as_deref();
                        // Build transformed surface descriptors + exact analytical seeds per copy.
                        let mut copy_surfs: Vec<(Box<dyn Surface>, SurfDeriv)> =
                            Vec::with_capacity((*count as usize) * t_brep.geometry.surfaces.len());
                        for c in 0..*count {
                            let cf = Dual::new(c as f64, 0.0);
                            let off_d = dir_hat.scale(sp_d * cf);
                            let off_r = off_d.real();
                            let off_v = off_d.dual();
                            let tf = Transform::translation(off_r.x, off_r.y, off_r.z);
                            for (st, surf) in t_brep.geometry.surfaces.iter().enumerate() {
                                let mut d = t_derivs.map_or_else(SurfDeriv::default, |p| p[st].clone());
                                d.vel += off_v;
                                copy_surfs.push((surf.transform(&tf), d));
                            }
                        }
                        let live_surfaces: HashSet<usize> = brep
                            .topology
                            .faces
                            .values()
                            .map(|f| f.surface_index)
                            .collect();
                        let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                        let mut ok = true;
                        for &sidx in &live_surfaces {
                            let c_surf = brep.geometry.surfaces[sidx].as_ref();
                            let mut chosen: Option<SurfDeriv> = None;
                            for (cand_surf, cand_d) in &copy_surfs {
                                if surfaces_identical(c_surf, cand_surf.as_ref()) {
                                    match chosen {
                                        None => chosen = Some(cand_d.clone()),
                                        Some(ref prev) if prev.approx_eq(cand_d, 1e-10) => {}
                                        Some(_) => {
                                            ok = false;
                                            break;
                                        }
                                    }
                                }
                            }
                            if !ok {
                                break;
                            }
                            match chosen {
                                Some(d) => out[sidx] = d,
                                None => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if ok {
                            stats.boolean_provenance_steps += 1;
                            Some(out)
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::CircularPattern {
                target,
                axis_origin,
                axis_dir,
                count,
                angle_deg,
            } => {
                if *count <= 1 {
                    let n_s = brep.geometry.surfaces.len();
                    let out = match &node_derivs[*target] {
                        Some(p) if p.len() == n_s => p.clone(),
                        _ => vec![SurfDeriv::default(); n_s],
                    };
                    stats.analytical_steps += 1;
                    Some(out)
                } else if let (Some(ao_arr), Some(ad_arr), Some(ang_d)) = (
                    eval_vec3_dual(axis_origin, theta, k)?,
                    eval_vec3_dual(axis_dir, theta, k)?,
                    angle_deg.eval_dual(theta, k)?,
                ) {
                    if let (Some(ax_hat), Some(t_brep)) =
                        (DVec3::from_arr(ad_arr).normalize(), base_solids[*target].as_brep())
                    {
                        let o_d = DVec3::from_arr(ao_arr);
                        let o_r = o_d.real();
                        let dir_primal = Dir3::new_normalize(ax_hat.real());
                        let t_to = Transform::translation(-o_r.x, -o_r.y, -o_r.z);
                        let t_back = Transform::translation(o_r.x, o_r.y, o_r.z);
                        let step_d = ang_d
                            * Dual::new(std::f64::consts::PI / (180.0 * (*count as f64)), 0.0);
                        let t_derivs = node_derivs[*target].as_deref();

                        let mut copy_surfs: Vec<(Box<dyn Surface>, SurfDeriv)> =
                            Vec::with_capacity((*count as usize) * t_brep.geometry.surfaces.len());
                        let mut build_ok = true;
                        for c in 0..*count {
                            let ang_c = step_d * Dual::new(c as f64, 0.0);
                            let r_dual = dmat3_rodrigues(ax_hat, ang_c);
                            let (r_mat, dr_mat) = dmat3_split(&r_dual);
                            let w_mat = mat3_mul_transpose(&dr_mat, &r_mat);
                            let omega_c = skew_axial(&w_mat);
                            let rot_tf = Transform::rotation_about_axis(&dir_primal, ang_c.real);
                            let tf = t_back.then(&rot_tf).then(&t_to);
                            for (st, surf) in t_brep.geometry.surfaces.iter().enumerate() {
                                let Some(p_in) = surface_ref_point(surf.as_ref()) else {
                                    build_ok = false;
                                    break;
                                };
                                let prev = t_derivs.map_or_else(SurfDeriv::default, |p| p[st].clone());
                                let pin_d = DVec3::from_real_dual(p_in.coords(), prev.vel);
                                let pout_d = o_d.add(dmat3_mul_dvec(&r_dual, pin_d.sub(o_d)));
                                let d = SurfDeriv {
                                    vel: pout_d.dual(),
                                    omega: mat3_mul_vec(&r_mat, prev.omega) + omega_c,
                                    ..prev
                                };
                                copy_surfs.push((surf.transform(&tf), d));
                            }
                            if !build_ok {
                                break;
                            }
                        }
                        if build_ok {
                            let live_surfaces: HashSet<usize> = brep
                                .topology
                                .faces
                                .values()
                                .map(|f| f.surface_index)
                                .collect();
                            let mut out = vec![SurfDeriv::default(); brep.geometry.surfaces.len()];
                            let mut ok = true;
                            for &sidx in &live_surfaces {
                                let c_surf = brep.geometry.surfaces[sidx].as_ref();
                                let mut chosen: Option<SurfDeriv> = None;
                                for (cand_surf, cand_d) in &copy_surfs {
                                    if surfaces_identical(c_surf, cand_surf.as_ref()) {
                                        match chosen {
                                            None => chosen = Some(cand_d.clone()),
                                            Some(ref prev) if prev.approx_eq(cand_d, 1e-10) => {}
                                            Some(_) => {
                                                ok = false;
                                                break;
                                            }
                                        }
                                    }
                                }
                                if !ok {
                                    break;
                                }
                                match chosen {
                                    Some(d) => out[sidx] = d,
                                    None => {
                                        ok = false;
                                        break;
                                    }
                                }
                            }
                            if ok {
                                stats.boolean_provenance_steps += 1;
                                Some(out)
                            } else {
                                None
                            }
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
            NodeOp::Extrude { profile, direction, holes } => {
                let result = extrude::derivatives(profile, direction, holes, brep, theta, k);
                if result.is_some() {
                    stats.analytical_steps += 1;
                }
                result
            }
            NodeOp::Revolve { .. } | NodeOp::Loft { .. } => {
                let result = if let NodeOp::Loft { profiles, .. } = node {
                    loft::derivatives(profiles, brep, theta, k)
                } else {
                    revolve::derivatives(node, brep, theta, k)
                };
                if result.is_some() {
                    stats.analytical_steps += 1;
                }
                result
            }
            NodeOp::Fillet { target, radius } => {
                let result = radius.eval_dual(theta, k)?.and_then(|r| {
                    rolling::derivatives(
                        base_solids[*target].as_brep()?,
                        brep,
                        node_derivs[*target].as_deref(),
                        r,
                        &EdgeQuery::All,
                    )
                });
                if result.is_some() {
                    stats.analytical_steps += 1;
                }
                result
            }
            NodeOp::Chamfer { target, distance } => {
                let result = distance.eval_dual(theta, k)?.and_then(|d| {
                    if !chamfer::rigid_box(program, *target) {
                        return None;
                    }
                    chamfer::all_derivatives(
                        base_solids[*target].as_brep()?,
                        brep,
                        node_derivs[*target].as_deref(),
                        d,
                    )
                });
                if result.is_some() {
                    stats.analytical_steps += 1;
                }
                result
            }
            NodeOp::EdgeBlend { target, query, size, shape } => {
                let mut used = std::collections::BTreeSet::new();
                shape.collect_params(&mut used);
                // A certified nearest-rim selection rejects ties. Its point
                // contributes no velocity within that discrete branch.
                // The cap and wall are fingerprinted for frozen replay.
                let fixed_near = used.is_empty()
                    && matches!(query, crate::program::EdgeQuerySpec::Near { .. });
                query.collect_params(&mut used);
                let section = shape.eval(theta)?;
                // A mixed plate retains both certificates. Only the
                // newly appended surface group gets this node's size.
                let t = &brep.topology;
                let outer = t.exterior_blend.map(|f| f[2]).or_else(|| t.drilled_chain.map(|q| q.base));
                let result = if fixed_near && outer.is_some_and(|i| {
                    base_solids[*target].as_brep().is_some_and(|s| i == s.geometry.surfaces.len())
                }) {
                    size.eval_dual(theta, k)?.and_then(|d| {
                        plate::edge_rates(
                            base_solids[*target].as_brep()?,
                            brep,
                            node_derivs[*target].as_deref(),
                            d,
                        )
                    })
                } else if fixed_near && brep.topology.bore_finish.is_some() {
                    size.eval_dual(theta, k)?.and_then(|d| {
                        bore::derivatives(
                            base_solids[*target].as_brep()?,
                            brep,
                            node_derivs[*target].as_deref(),
                            d,
                        )
                    })
                } else if used.is_empty() && section == 1. {
                    let selected = query.resolve(&base_solids[*target], theta, i)?;
                    size.eval_dual(theta, k)?.and_then(|r| {
                        let stock = base_solids[*target].as_brep()?;
                        if !matches!(selected, EdgeQuery::All) {
                            chamfer::selected(stock, query, theta)?;
                        }
                        rolling::derivatives(
                            stock,
                            brep,
                            node_derivs[*target].as_deref(),
                            r,
                            &selected,
                        )
                    })
                } else if used.is_empty() && chamfer::rigid_box(program, *target) {
                    size.eval_dual(theta, k)?.and_then(|d| {
                        if section != 0. {
                            return None;
                        }
                        chamfer::derivatives(
                            base_solids[*target].as_brep()?,
                            brep,
                            node_derivs[*target].as_deref(),
                            d,
                            query,
                            theta,
                        )
                    })
                } else {
                    None
                };
                if result.is_some() {
                    stats.analytical_steps += 1;
                }
                result
            }
            NodeOp::ShellOpen {
                target,
                thickness,
                open_faces,
            } => {
                let result = thickness.eval_dual(theta, k)?.and_then(|t| {
                    shell::derivatives(
                        base_solids[*target].as_brep()?,
                        brep,
                        node_derivs[*target].as_deref(),
                        t,
                        open_faces,
                        k,
                    )
                });
                if result.is_some() {
                    stats.analytical_steps += 1;
                }
                result
            }
            // Derived blend/shell/sketch/sweep ops use an isolated local-node probe so
            // downstream Booleans and transforms never rebuild.
            NodeOp::Prism { .. }
            | NodeOp::Shell { .. } => None,
        };

        let derivs = match computed {
            Some(d) => d,
            None => {
                let probe_h = probe_h.ok_or_else(|| CoreError::InvalidSpec(format!(
                    "observation requires analytic surface rates at node {i} for parameter {k}"
                )))?;
                #[cfg(feature = "architecture-trace")]
                crate::trace::LOCAL_PROBES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                stats.local_probe_steps += 1;
                local_node_probe(program, theta, base_solids, prepared_cache, i, k, probe_h)?
            }
        };
        node_derivs[i] = Some(derivs);
    }

    let out_brep = match centered {
        Some(cs) => cs.section(),
        None => base_solids[observation]
            .as_brep()
            .ok_or_else(|| CoreError::DegradedToMesh("output solid has no B-rep payload".into()))?,
    };
    // Check provenance even when k only enters after the Boolean
    // and synthesis skipped both of its operands.
    let mut source = observation;
    let boolean = loop {
        match &program.spec().nodes[source] {
            NodeOp::Translate { target, .. }
            | NodeOp::Rotate { target, .. }
            | NodeOp::RotateAxis { target, .. }
            | NodeOp::Scale { target, .. }
            | NodeOp::Mirror { target, .. } => source = *target,
            NodeOp::Union { .. } | NodeOp::BlindDrill { .. } | NodeOp::Difference { .. } | NodeOp::Intersection { .. } => break true,
            _ => break false,
        }
    };
    let seeding = match &node_derivs[observation] {
        Some(d) => {
            // The circular chart only persists while the two axes stay parallel.
            // A relative tilt needs a different intersection curve even at first order.
            let t = &out_brep.topology;
            if let Some((chart, wall, cap)) = TorusBand::from_solid(t, &out_brep.geometry) {
                let w = &d[t.faces[wall].surface_index];
                let c = &d[t.faces[cap].surface_index];
                let axis = *chart.wall.axis.as_ref();
                if (w.omega - c.omega).cross(axis).norm()
                    > 1e-11 * (1.0 + w.omega.norm() + c.omega.norm())
                {
                    let tool = match chart.closure {
                        BandClosure::Plane(_) => "cutting plane",
                        BandClosure::Cylinder(_) => "cylinder",
                    };
                    return Err(CoreError::Diff(format!(
                        "parameter {k} tilts the {tool} relative to the torus axis"
                    )));
                }
                if let BandClosure::Cylinder(cyl) = chart.closure {
                    // Compare the two instantaneous axis velocities at the
                    // same point. Axial shifts and independent spins are free.
                    let v = c.vel + c.omega.cross(chart.wall.center - cyl.center);
                    if (v - w.vel).cross(axis).norm() > 1e-11 * (1. + v.norm() + w.vel.norm()) {
                        return Err(CoreError::Diff(format!(
                            "parameter {k} moves the cylinder off the torus axis"
                        )));
                    }
                }
            }
            derivs_to_seeding(out_brep, d, boolean, extrude::line_prism(program, observation))
        }
        None => ParamSeeding::new(),
    };
    Ok((seeding, stats))
}
