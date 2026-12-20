//! M5 — reverse mode: the adjoint seam.
//!
//! Forward mode ([`crate::evaluate_with_sensitivity`]) costs one seam pass
//! **per parameter**: each θ_k needs its own [`ParamSeeding`] and its own
//! velocity field. Reverse mode transposes the seam once: given a mesh
//! functional's gradient `∂J/∂x_i` (from [`crate::volume_gradient`], a
//! physics adjoint, or any other source), [`evaluate_with_pullback`]
//! accumulates the gradient of `J` with respect to every surface's
//! *seed slots* — its translation velocity and radius rate. Contracting
//! those cotangents against any number of seedings
//! ([`MeshCotangents::contract`]) is then a handful of dot products per
//! parameter, with **no further seam evaluations**:
//!
//! ```text
//! dJ/dθ_k = Σ_s ⟨cotangent_s, seeds_k(s)⟩
//! ```
//!
//! The transpose never re-derives a formula the forward path owns. Node
//! velocities are linear in the seed values, through two linear maps:
//!
//! - **Lift-bridge nodes** (`SurfaceUv`): the map's columns are read off by
//!   evaluating the *forward* lift with unit basis seeds (unit translations
//!   and a unit radius rate), so the adjoint is exact by construction.
//! - **Implicit nodes** (`TopoVertex`, `Boundary`): the vertex solve is
//!   linear in the row rhs vector ([`crate::row_pullbacks`] returns
//!   `m_j = ∂ẋ/∂rhs_j`), and each row's rhs is linear in its owning
//!   surface's seeds — columns again read off by re-materializing the row
//!   with unit basis seeds through the same constructors the forward pass
//!   uses ([`RowSource`] keeps the correspondence).
//!
//! Basis probing happens strictly **per row / per surface**, never through
//! a joint vertex solve: seeding one surface at a time through the full
//! solve would trip the consistency check whenever a moving surface has
//! duplicate copies in a boolean's store (each copy's row would contradict
//! the others'), which is precisely the case `seed_where` exists for.

use std::collections::{BTreeMap, HashMap};

#[cfg(feature = "architecture-trace")]
static CHECKED_ROWS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// Dependent residuals actually evaluated across all workers since the last read.
/// Only sample between phases in a dedicated benchmark process.
#[cfg(feature = "architecture-trace")]
pub fn take_checked_rows() -> usize {
    CHECKED_ROWS.swap(0, std::sync::atomic::Ordering::Relaxed)
}

use solidgrad_math::{Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_tessellate::frozen::{refine_boundary_point, FrozenError, FrozenPlan, NodeRecipe};

use crate::implicit::{row_pullbacks_with_checks, CONSISTENCY_TOL};
use crate::seam::{
    assemble_vertex_rows, checked_index, incidence_context, vertex_incident_surfaces, RowSource,
};
use crate::{
    lift_surface, ConstraintRow, DiffError, DualSurface, ParamSeeding, SurfaceSeed,
};
use solidgrad_geom::{Surface, SurfaceKind};

/// Gradient of a mesh functional `J` with respect to one surface's seed
/// slots.
///
/// Every scalar shape parameter a surface kind exposes gets its **own**
/// slot — the torus in particular has two independent radii, so overloading
/// a single `radius` slot would price a major- and a minor-radius parameter
/// against each other. The `ScalarSlot` enum names them; the translation
/// slot (ℝ³) is shared by every kind.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SurfaceCotangent {
    /// ∂J/∂(translation velocity): contract with a
    /// [`SurfaceSeed::Translate`]'s velocity.
    pub translate: Vec3,
    /// ∂J/∂(angular velocity): contract with a
    /// [`SurfaceSeed::Rotate`]'s `angular_velocity`.
    pub rotate: Vec3,
    /// Trim and reference seam phase derivatives on cylindrical supports.
    pub cylinder_phase: [f64; 2],
    /// ∂J/∂(radius rate): contract with a [`SurfaceSeed::CylinderRadius`] /
    /// [`SurfaceSeed::SphereRadius`] rate. Zero for kinds without a radius.
    pub radius: f64,
    /// ∂J/∂(half-angle rate): contract with a [`SurfaceSeed::ConeAngle`]
    /// rate. Zero for non-cone kinds.
    pub cone_angle: f64,
    /// ∂J/∂(major-radius rate): contract with a
    /// [`SurfaceSeed::TorusMajorRadius`] rate. Zero for non-torus kinds.
    pub torus_major: f64,
    /// ∂J/∂(minor-radius rate): contract with a
    /// [`SurfaceSeed::TorusMinorRadius`] rate. Zero for non-torus kinds.
    pub torus_minor: f64,
    /// ∂J/∂(bilinear corner velocity) for `[p00, p10, p01, p11]`.
    pub bilinear_corners: [Vec3; 4],
    /// ∂J/∂(B-spline control point velocity), keyed by row-major CP index.
    pub bspline_cps: BTreeMap<usize, Vec3>,
    /// Gradients by (along U, index in the full knot vector).
    pub bspline_knots: BTreeMap<(bool, usize), f64>,
    /// Gradients with respect to absolute rational weights, by pole index.
    pub nurbs_weights: BTreeMap<usize, f64>,
}

/// A named scalar (non-translation) seed slot of a surface cotangent. Each
/// surface kind reports which slots it has via [`scalar_bases`]; both the
/// lift-bridge and the row pullbacks accumulate into them uniformly, so
/// adding a kind's scalar parameter is one arm here plus one field above.
#[derive(Debug, Clone, Copy)]
enum ScalarSlot {
    Radius,
    ConeAngle,
    TorusMajor,
    TorusMinor,
}

impl SurfaceCotangent {
    fn add_scalar(&mut self, slot: ScalarSlot, value: f64) {
        match slot {
            ScalarSlot::Radius => self.radius += value,
            ScalarSlot::ConeAngle => self.cone_angle += value,
            ScalarSlot::TorusMajor => self.torus_major += value,
            ScalarSlot::TorusMinor => self.torus_minor += value,
        }
    }
}

/// Per-surface cotangents of a mesh functional: the output of one
/// reverse-mode seam pass, contractable against any number of parameter
/// seedings.
#[derive(Debug, Clone, Default)]
pub struct MeshCotangents {
    per_surface: BTreeMap<usize, SurfaceCotangent>,
    rational_sizes: BTreeMap<usize, usize>,
    valid_knots: std::collections::BTreeSet<(usize, bool, usize)>,
    pub(crate) undefined_normals: std::collections::BTreeSet<(usize, bool, usize)>,
    /// Pre-compiled linear consistency-residual functionals for every dropped
    /// dependent constraint row encountered during pullback. Each entry
    /// evaluates the exact Gram–Schmidt residual checked by forward
    /// `solve_vertex_velocity`.
    consistency_checks: Vec<BTreeMap<usize, SurfaceCotangent>>,
}

fn contract_map(map: &BTreeMap<usize, SurfaceCotangent>, seeding: &ParamSeeding) -> (f64, f64) {
    let mut total = 0.0;
    let mut scale = 0.0_f64;
    for (&sidx, cot) in map {
        if let Some(rates) = seeding.cylinder_phase.get(&sidx) {
            for (weight, rate) in cot.cylinder_phase.iter().zip(rates) {
                total += weight * rate;
                scale = scale.max(rate.abs());
            }
        }
        for seed in seeding.get(sidx) {
            let term = match *seed {
                SurfaceSeed::Translate { velocity } => {
                    scale = scale.max(velocity.norm());
                    cot.translate.dot(velocity)
                }
                SurfaceSeed::Rotate { angular_velocity } => {
                    scale = scale.max(angular_velocity.norm());
                    cot.rotate.dot(angular_velocity)
                }
                SurfaceSeed::CylinderRadius { rate } | SurfaceSeed::SphereRadius { rate } => {
                    scale = scale.max(rate.abs());
                    cot.radius * rate
                }
                SurfaceSeed::ConeAngle { rate } => {
                    scale = scale.max(rate.abs());
                    cot.cone_angle * rate
                }
                SurfaceSeed::TorusMajorRadius { rate } => {
                    scale = scale.max(rate.abs());
                    cot.torus_major * rate
                }
                SurfaceSeed::TorusMinorRadius { rate } => {
                    scale = scale.max(rate.abs());
                    cot.torus_minor * rate
                }
                SurfaceSeed::BilinearCorner { corner, velocity } => {
                    scale = scale.max(velocity.norm());
                    if (corner as usize) < 4 {
                        cot.bilinear_corners[corner as usize].dot(velocity)
                    } else {
                        0.0
                    }
                }
                SurfaceSeed::NurbsWeight { index, rate } => {
                    scale = scale.max(rate.abs());
                    cot.nurbs_weights.get(&index).copied().unwrap_or(0.) * rate
                }
                SurfaceSeed::BSplineKnot {
                    along_u,
                    index,
                    rate,
                } => {
                    scale = scale.max(rate.abs());
                    cot.bspline_knots.get(&(along_u, index)).copied().unwrap_or(0.) * rate
                }
                SurfaceSeed::BSplineControlPoint { index, velocity } => {
                    scale = scale.max(velocity.norm());
                    cot.bspline_cps
                        .get(&index)
                        .map_or(0.0, |c| c.dot(velocity))
                }
            };
            total += term;
        }
    }
    (total, scale)
}

impl MeshCotangents {
    /// The cotangent of the surface at `surface_index` (zero if the
    /// functional is insensitive to it).
    pub fn get(&self, surface_index: usize) -> SurfaceCotangent {
        self.per_surface
            .get(&surface_index)
            .cloned()
            .unwrap_or_default()
    }

    /// Surface indices that carry non-zero cotangents.
    pub fn active_surfaces(&self) -> impl Iterator<Item = usize> + '_ {
        self.per_surface.keys().copied()
    }

    /// Merge direct surface cotangents (e.g. from analytical normal gradients)
    /// into this pullback result.
    pub(crate) fn merge_direct(&mut self, extra: &BTreeMap<usize, SurfaceCotangent>) {
        for (&sidx, ec) in extra {
            let dst = self.per_surface.entry(sidx).or_default();
            dst.translate += ec.translate;
            dst.rotate += ec.rotate;
            dst.radius += ec.radius;
            dst.cone_angle += ec.cone_angle;
            dst.torus_major += ec.torus_major;
            dst.torus_minor += ec.torus_minor;
            for c in 0..4 {
                dst.bilinear_corners[c] += ec.bilinear_corners[c];
            }
            for (&index, &g) in &ec.nurbs_weights {
                *dst.nurbs_weights.entry(index).or_default() += g;
            }
            for (&key, &g) in &ec.bspline_knots {
                *dst.bspline_knots.entry(key).or_default() += g;
            }
            for (&cp_idx, &v) in &ec.bspline_cps {
                *dst.bspline_cps
                    .entry(cp_idx)
                    .or_insert_with(|| Vec3::new(0.0, 0.0, 0.0)) += v;
            }
        }
    }

    fn check_splines(&self, seeding: &ParamSeeding) -> Result<(), DiffError> {
        for (&idx, seeds) in &seeding.seeds {
            for &seed in seeds {
                if let SurfaceSeed::NurbsWeight { index, rate } = seed {
                    if !rate.is_finite()
                        || index >= self.rational_sizes.get(&idx).copied().unwrap_or(0)
                    {
                        return Err(DiffError::UnsupportedSeed {
                            kind: SurfaceKind::BSpline,
                            seed,
                        });
                    }
                }
                if let SurfaceSeed::BSplineKnot {
                    along_u,
                    index,
                    rate,
                } = seed
                {
                    let key = (idx, along_u, index);
                    if !rate.is_finite() || !self.valid_knots.contains(&key) {
                        return Err(DiffError::UnsupportedSeed { kind: SurfaceKind::BSpline, seed });
                    }
                    if rate != 0. && self.undefined_normals.contains(&key) {
                        return Err(crate::knot::normal_error());
                    }
                }
            }
        }
        Ok(())
    }

    /// Contract surface rates. Invalid knot or weight seeds give NaN here. Use
    /// [`Self::contract_checked`] to obtain the corresponding diagnostic.
    pub fn contract(&self, seeding: &ParamSeeding) -> f64 {
        if self.check_splines(seeding).is_err() {
            return f64::NAN;
        }
        contract_map(&self.per_surface, seeding).0
    }

    /// Transpose a linear surface motion map into a local coordinate
    /// system. First transpose every dependent constraint through that
    /// same map, independently of the objective. The caller supplies an
    /// upper bound on each absolute residual over its unit motion ball
    /// (for example the L1 norm for componentwise bounded inputs).
    ///
    /// Use only for analytical pose and radius rules whose entire local
    /// space should be admissible. This does not validate spline seeds.
    /// Restricted directions still require [`Self::contract_checked`].
    pub fn project_checked<T>(
        &self,
        project: impl Fn(&BTreeMap<usize, SurfaceCotangent>) -> T,
        unit_bound: impl Fn(&T) -> f64,
    ) -> Result<T, DiffError> {
        for check in &self.consistency_checks {
            #[cfg(feature = "architecture-trace")]
            CHECKED_ROWS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let residual = unit_bound(&project(check));
            if !(0.0..=CONSISTENCY_TOL).contains(&residual) {
                return Err(DiffError::InconsistentConstraints { residual });
            }
        }
        Ok(project(&self.per_surface))
    }

    /// Like [`MeshCotangents::contract`], but also verifies that `seeding`
    /// satisfies every dependent constraint row dropped during vertex solves
    /// (matching forward [`crate::solve_vertex_velocity`] consistency checks).
    pub fn contract_checked(&self, seeding: &ParamSeeding) -> Result<f64, DiffError> {
        for check in &self.consistency_checks {
            #[cfg(feature = "architecture-trace")]
            CHECKED_ROWS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let (residual, scale) = contract_map(check, seeding);
            let tol = CONSISTENCY_TOL * (1.0 + scale);
            if residual.abs() > tol {
                return Err(DiffError::InconsistentConstraints {
                    residual: residual.abs(),
                });
            }
        }
        self.check_splines(seeding)?;
        Ok(contract_map(&self.per_surface, seeding).0)
    }
}

/// The unit basis seeds for a surface kind's scalar (non-translation) slots,
/// each paired with the [`ScalarSlot`] its column accumulates into. Plane
/// has none; cylinder/sphere have a radius; cone a half-angle; torus two
/// independent radii. Probing happens per basis seed, so a kind with several
/// scalars (the torus) prices each independently.
fn scalar_bases(kind: SurfaceKind) -> &'static [(SurfaceSeed, ScalarSlot)] {
    match kind {
        SurfaceKind::Cylinder => &[(
            SurfaceSeed::CylinderRadius { rate: 1.0 },
            ScalarSlot::Radius,
        )],
        SurfaceKind::Sphere => &[(SurfaceSeed::SphereRadius { rate: 1.0 }, ScalarSlot::Radius)],
        SurfaceKind::Cone => &[(SurfaceSeed::ConeAngle { rate: 1.0 }, ScalarSlot::ConeAngle)],
        SurfaceKind::Torus => &[
            (
                SurfaceSeed::TorusMajorRadius { rate: 1.0 },
                ScalarSlot::TorusMajor,
            ),
            (
                SurfaceSeed::TorusMinorRadius { rate: 1.0 },
                ScalarSlot::TorusMinor,
            ),
        ],
        _ => &[],
    }
}

fn translate_bases() -> [Vec3; 3] {
    [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
}

fn has_rotate(kind: SurfaceKind) -> bool {
    matches!(
        kind,
        SurfaceKind::Plane
            | SurfaceKind::Cylinder
            | SurfaceKind::Cone
            | SurfaceKind::Sphere
            | SurfaceKind::Torus
    )
}

/// Re-materialize one vertex-system row from its source with a single
/// basis seed on its owning curved/primary surface and read its rhs.
fn row_rhs_column(
    brep: &BRepSolid,
    source: &RowSource,
    seed: SurfaceSeed,
    x: &Point3,
) -> Result<f64, DiffError> {
    match *source {
        RowSource::Crossing(_) | RowSource::Station { .. } | RowSource::Prism { .. } => unreachable!("stations split in accumulate_row"),
        RowSource::Constraint { surface } => {
            let s = brep.geometry.surfaces[surface].as_ref();
            Ok(crate::constraint_row(s, &[seed], x)?.rhs)
        }
        RowSource::Tangency {
            plane_normal,
            surface,
            index,
            ..
        } => {
            let s = brep.geometry.surfaces[surface].as_ref();
            let rows = crate::implicit::tangency_rows_with_plane_seeds(
                plane_normal,
                &[],
                s,
                &[seed],
                x,
            )?;
            Ok(rows[index].rhs)
        }
        RowSource::Carry { surface, direction } => {
            let s = brep.geometry.surfaces[surface].as_ref();
            crate::seam::carry_rhs(s, &[seed], x, direction)
        }
        RowSource::Rim { tangent, offset, .. } => Ok(crate::seam::rim_rhs(seed, tangent, offset)),
    }
}

fn source_surface(source: &RowSource) -> usize {
    match *source {
        RowSource::Crossing(_) | RowSource::Station { .. } | RowSource::Prism { .. } => unreachable!("stations split in accumulate_row"),
        RowSource::Constraint { surface }
        | RowSource::Tangency { surface, .. }
        | RowSource::Rim { surface, .. }
        | RowSource::Carry { surface, .. } => surface,
    }
}

/// Accumulate `grad_s · ∂S(u, v)/∂(corners / control_points)` into `cot`.
pub(crate) fn accumulate_parametric_uv(
    surface: &dyn Surface,
    u: f64,
    v: f64,
    grad_s: Vec3,
    cot: &mut SurfaceCotangent,
) -> Result<(), DiffError> {
    match surface.surface_type() {
        SurfaceKind::Bilinear => {
            let u1 = 1.0 - u;
            let v1 = 1.0 - v;
            cot.bilinear_corners[0] += grad_s * (u1 * v1);
            cot.bilinear_corners[1] += grad_s * (u * v1);
            cot.bilinear_corners[2] += grad_s * (u1 * v);
            cot.bilinear_corners[3] += grad_s * (u * v);
            Ok(())
        }
        SurfaceKind::BSpline => {
            let (grid, rational) = crate::knot::data(surface)?;
            let bs = grid.as_ref();
            for (key, seed) in crate::knot::unit_seeds(bs, u, v) {
                let uv = solidgrad_math::Point2::new(u, v);
                let (_, velocity) = lift_surface(surface, &[seed])?.evaluate_with_velocity(uv);
                *cot.bspline_knots.entry(key).or_default() += grad_s.dot(velocity);
            }
            let basis = bs.basis_weights(u, v);
            if let Some(n) = rational {
                // S = sum(B_i w_i P_i) / W. Holding the Cartesian poles
                // fixed gives dS/dw_i = B_i (P_i - S) / W.
                let p = n.eval(u, v);
                let scale = basis
                    .iter()
                    .map(|&(i, _)| n.control_points[i].weight)
                    .fold(0., f64::max);
                let denom: f64 = basis
                    .iter()
                    .map(|&(i, b)| b * (n.control_points[i].weight / scale))
                    .sum();
                for (i, b) in basis {
                    let cp = &n.control_points[i];
                    let factor = b / denom;
                    *cot.bspline_cps.entry(i).or_insert_with(Vec3::zeros) +=
                        grad_s * (factor * (cp.weight / scale));
                    *cot.nurbs_weights.entry(i).or_default() +=
                        grad_s.dot(cp.point - p) * factor / scale;
                }
                return Ok(());
            }
            for (cp_idx, w) in basis {
                *cot.bspline_cps
                    .entry(cp_idx)
                    .or_insert_with(|| Vec3::new(0.0, 0.0, 0.0)) += grad_s * w;
            }
            Ok(())
        }
        _ => Ok(()),
    }
}

/// Accumulate `λ · ∂rhs/∂seeds` of one row into its surface's cotangent.
fn accumulate_row(
    brep: &BRepSolid,
    source: &RowSource,
    lambda: f64,
    x: &Point3,
    cots: &mut BTreeMap<usize, SurfaceCotangent>,
) -> Result<(), DiffError> {
    if lambda == 0.0 {
        return Ok(());
    }
    if let RowSource::Crossing(station) = *source {
        for (i, t, w, r) in station.terms(brep, x) {
            let cot = cots.entry(i).or_default();
            cot.translate += t * lambda;
            cot.rotate += w * lambda;
            cot.radius += r * lambda;
        }
        return Ok(());
    }
    if let RowSource::Prism { point, direction } = *source {
        for (surface, weight) in point.terms() {
            cots.entry(surface).or_default().translate += direction * (weight * lambda);
        }
        return Ok(());
    }
    if let RowSource::Station { terms } = *source {
        for (surface, weight) in terms {
            accumulate_row(
                brep,
                &RowSource::Constraint { surface },
                lambda * weight,
                x,
                cots,
            )?;
        }
        return Ok(());
    }
    let sidx = source_surface(source);
    let surf = brep.geometry.surfaces[sidx].as_ref();
    let kind = surf.surface_type();
    if matches!(kind, SurfaceKind::Bilinear | SurfaceKind::BSpline) {
        // Exact closed-form parametric row sensitivity:
        //   Constraint row: rhs = n_hat · ∂S/∂θ(uv) -> grad wrt S(uv) is (lambda * n_hat)
        //   Carry row:      rhs = dir   · ∂S/∂θ(uv) -> grad wrt S(uv) is (lambda * dir)
        let dir_vec = match *source {
            RowSource::Constraint { .. } => {
                let row = crate::constraint_row(surf, &[], x)?;
                row.gradient * lambda
            }
            RowSource::Carry { direction, .. } => direction * lambda,
            RowSource::Crossing(_) | RowSource::Station { .. } | RowSource::Prism { .. } | RowSource::Tangency { .. } | RowSource::Rim { .. } => {
                return Ok(())
            }
        };
        let uv = solidgrad_tessellate::frozen::invert_uv(surf, x)?;
        let cot = cots.entry(sidx).or_default();
        cot.translate += dir_vec;
        accumulate_parametric_uv(surf, uv.x, uv.y, dir_vec, cot)?;
        return Ok(());
    }
    let mut translate = Vec3::new(0.0, 0.0, 0.0);
    for (axis, e) in translate_bases().iter().enumerate() {
        let col = row_rhs_column(brep, source, SurfaceSeed::Translate { velocity: *e }, x)?;
        match axis {
            0 => translate.x = col,
            1 => translate.y = col,
            _ => translate.z = col,
        }
    }
    let mut rotate = Vec3::new(0.0, 0.0, 0.0);
    if has_rotate(kind) {
        for (axis, e) in translate_bases().iter().enumerate() {
            let col = row_rhs_column(
                brep,
                source,
                SurfaceSeed::Rotate {
                    angular_velocity: *e,
                },
                x,
            )?;
            match axis {
                0 => rotate.x = col,
                1 => rotate.y = col,
                _ => rotate.z = col,
            }
        }
    }
    let cot = cots.entry(sidx).or_default();
    cot.translate += translate * lambda;
    cot.rotate += rotate * lambda;
    if let RowSource::Carry { direction, .. } = *source {
        if let Some((slot, arm)) = crate::seam::cylinder_phase(surf, x) {
            cot.cylinder_phase[slot] += lambda * direction.dot(arm);
        }
    }
    for &(seed, slot) in scalar_bases(kind) {
        let col = row_rhs_column(brep, source, seed, x)?;
        cot.add_scalar(slot, col * lambda);
    }

    // Pull the interpolated angular motion back to both meridian planes.
    if let RowSource::Rim { spin: Some(spin), .. } = *source {
        for (plane, arm) in spin.arms() {
            cots.entry(plane).or_default().rotate += arm * lambda;
        }
    }

    // Tangency rows also depend linearly on the incident plane's rotation.
    if let RowSource::Tangency {
        plane,
        plane_normal,
        surface,
        index,
    } = *source
    {
        let s = brep.geometry.surfaces[surface].as_ref();
        let mut plane_rot = Vec3::new(0.0, 0.0, 0.0);
        for (axis, e) in translate_bases().iter().enumerate() {
            let rows = crate::implicit::tangency_rows_with_plane_seeds(
                plane_normal,
                &[SurfaceSeed::Rotate {
                    angular_velocity: *e,
                }],
                s,
                &[],
                x,
            )?;
            let col = rows[index].rhs;
            match axis {
                0 => plane_rot.x = col,
                1 => plane_rot.y = col,
                _ => plane_rot.z = col,
            }
        }
        cots.entry(plane).or_default().rotate += plane_rot * lambda;
    }
    Ok(())
}

/// Reverse-mode seam evaluation: pull a mesh functional's gradient
/// `∂J/∂x` back to per-surface seed cotangents in **one pass**.
///
/// `brep` must be the capture-time B-rep, exactly as for
/// [`crate::evaluate_with_sensitivity`] — the same signature and anchor
/// checks are enforced. `mesh_gradient` is indexed like the plan's nodes
/// (one gradient per node, e.g. from [`crate::volume_gradient`]).
///
/// The returned cotangents satisfy, for every seeding the forward path
/// accepts on this B-rep,
///
/// ```text
/// cotangents.contract(seeding) == contract_sensitivity(forward(seeding), mesh_gradient)
/// ```
///
/// so `n` parameters cost one pullback plus `n` dot products instead of
/// `n` forward passes.
pub fn evaluate_with_pullback(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    mesh_gradient: &[Vec3],
) -> Result<MeshCotangents, DiffError> {
    if mesh_gradient.len() != plan.nodes.len() {
        return Err(DiffError::GradientLengthMismatch {
            expected: plan.nodes.len(),
            got: mesh_gradient.len(),
        });
    }
    let ci = checked_index(brep, plan)?;
    let topo = &brep.topology;
    let ctx = incidence_context(brep, &ci.faces);
    let empty = ParamSeeding::new();

    // Forward-lifted surfaces with one unit basis seed each, cached per
    // (face slot, basis): 0..=2 are unit translations, 3 the radius rate.
    let mut lifted: HashMap<(u32, u8), DualSurface> = HashMap::new();

    let anchor_check = |node: usize, p: &Point3, anchor: &Point3| -> Result<(), DiffError> {
        let d2 = (*p - *anchor).norm_squared();
        if d2 > crate::seam::ANCHOR_TOL * crate::seam::ANCHOR_TOL {
            return Err(FrozenError::CorrespondenceLost {
                node,
                distance: d2.sqrt(),
            }
            .into());
        }
        Ok(())
    };

    let mut cots: BTreeMap<usize, SurfaceCotangent> = BTreeMap::new();
    let mut consistency_checks: Vec<BTreeMap<usize, SurfaceCotangent>> = Vec::new();

    let mut weights = std::borrow::Cow::Borrowed(mesh_gradient);
    for sample in plan.cylinder_fans() {
        let (i, slot, rim) = sample?;
        let (idx, wall) = crate::fan::support(brep, &ci, slot)?;
        let mean = solidgrad_tessellate::frozen::disk_mean(rim, &plan.base_positions);
        let cot = cots.entry(idx).or_default();
        let g = crate::fan::pullback(wall, mean, weights[i], cot)? / rim.len() as f64;
        for &j in rim {
            weights.to_mut()[j] += g;
        }
    }
    for sample in plan.disk_centers() {
        let (i, rim) = sample?;
        let w = weights[i] / rim.len() as f64;
        for &j in rim {
            weights.to_mut()[j] += w;
        }
    }
    for sample in plan.rulings() {
        let (i, a, b, t) = sample?;
        let w = weights[i];
        weights.to_mut()[a] += w * (1.0 - t);
        weights.to_mut()[b] += w * t;
    }
    for ray in plan.cone_rays() {
        crate::rim::scatter_cone(ray?, &plan.base_positions, weights.to_mut());
    }
    for ray in plan.ring_rays() {
        let ray = ray?;
        let id = *ci
            .faces
            .get(ray.face as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let idx = topo.faces[id].surface_index;
        let surface = brep.geometry.surfaces[idx].as_ref();
        crate::slide::reverse(
            ray,
            plan,
            surface,
            weights.to_mut(),
            cots.entry(idx).or_default(),
        )?;
    }
    // Edge samples depend on sketch stations, which depend on trim ends.
    for sample in plan.rim_samples().rev() {
        let s = sample?;
        let (idx, wall) = crate::rim::support(brep, &ci, s)?;
        let [a, b] = s.ends;
        let ends = [
            plan.nodes[a].vertex_sample(brep, &ci)?.1,
            plan.nodes[b].vertex_sample(brep, &ci)?.1,
        ];
        crate::rim::scatter(s, wall, ends, weights.to_mut(), cots.entry(idx).or_default())?;
    }
    let axial = crate::band::AxialFrame::new(brep);
    for (i, recipe) in plan.nodes.iter().enumerate() {
        let w = weights[i];
        match *recipe {
            NodeRecipe::Ruling { .. } | NodeRecipe::DiskCenter { .. } | NodeRecipe::CylinderFan { .. } => continue,
            NodeRecipe::TopoVertex { .. } | NodeRecipe::PartialRim { .. } => {
                let (vid, x, station) = recipe.vertex_sample(brep, &ci)?;
                anchor_check(i, &x, &plan.base_positions[i])?;
                let incident = vertex_incident_surfaces(brep, &ctx, vid, &x);
                let sourced = assemble_vertex_rows(brep, vid, station, plan.line_prism, &incident, &empty, &x)?;
                let rows: Vec<ConstraintRow> = sourced.iter().map(|(_, row)| *row).collect();
                let (m, dep_alphas) = row_pullbacks_with_checks(&rows);
                for ((source, _), mj) in sourced.iter().zip(&m) {
                    accumulate_row(brep, source, w.dot(*mj), &x, &mut cots)?;
                }
                for alpha in dep_alphas {
                    let mut check: BTreeMap<usize, SurfaceCotangent> = BTreeMap::new();
                    for ((source, _), &aj) in sourced.iter().zip(&alpha) {
                        if aj.abs() > 1e-15 {
                            accumulate_row(brep, source, aj, &x, &mut check)?;
                        }
                    }
                    if !check.is_empty() {
                        consistency_checks.push(check);
                    }
                }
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
                let kind = brep.geometry.surfaces[surface_index].surface_type();
                let uv = solidgrad_math::Point2::new(u, v);
                if kind == SurfaceKind::BSpline {
                    let surf = brep.geometry.surfaces[surface_index].as_ref();
                    anchor_check(i, &surf.evaluate(uv), &plan.base_positions[i])?;
                    let cot = cots.entry(surface_index).or_default();
                    cot.translate += w;
                    accumulate_parametric_uv(surf, u, v, w, cot)?;
                    continue;
                }
                // Basis index layout per face slot:
                //   0..=2: unit translations
                //   3..=5: unit rotations (for analytic kinds with `has_rotate`)
                //   6..  : scalar seeds in `scalar_bases` order.
                let mut basis_velocity = |basis: u8| -> Result<(Point3, Vec3), DiffError> {
                    if let std::collections::hash_map::Entry::Vacant(e) =
                        lifted.entry((face, basis))
                    {
                        let seed = match basis {
                            0..=2 => SurfaceSeed::Translate {
                                velocity: translate_bases()[basis as usize],
                            },
                            3..=5 => SurfaceSeed::Rotate {
                                angular_velocity: translate_bases()[(basis - 3) as usize],
                            },
                            _ => scalar_bases(kind)[(basis - 6) as usize].0,
                        };
                        let surface = brep.geometry.surfaces[surface_index].as_ref();
                        e.insert(lift_surface(surface, &[seed])?);
                    }
                    Ok(lifted[&(face, basis)].evaluate_with_velocity(uv))
                };
                let (p, vx) = basis_velocity(0)?;
                anchor_check(i, &p, &plan.base_positions[i])?;
                if let NodeRecipe::AxialTorus { uv, fraction, .. } = *recipe {
                    let motion = axial.as_ref()
                        .ok_or(solidgrad_tessellate::frozen::FrozenError::RecipeOutOfRange)?
                        .at(uv, fraction);
                    motion.pullback(&mut cots, w);
                }
                if let NodeRecipe::TangentBand(band) = *recipe {
                    crate::band::Motion::new(brep, &ci, band, p)?.pullback(&mut cots, w);
                }
                let (_, vy) = basis_velocity(1)?;
                let (_, vz) = basis_velocity(2)?;
                let rot_cot = if has_rotate(kind) {
                    let (_, rx) = basis_velocity(3)?;
                    let (_, ry) = basis_velocity(4)?;
                    let (_, rz) = basis_velocity(5)?;
                    Vec3::new(w.dot(rx), w.dot(ry), w.dot(rz))
                } else {
                    Vec3::new(0.0, 0.0, 0.0)
                };
                let cot = cots.entry(surface_index).or_default();
                cot.translate += Vec3::new(w.dot(vx), w.dot(vy), w.dot(vz));
                cot.rotate += rot_cot;
                for (k, &(_, slot)) in scalar_bases(kind).iter().enumerate() {
                    let (_, vk) = basis_velocity(6 + k as u8)?;
                    cot.add_scalar(slot, w.dot(vk));
                }
                if matches!(kind, SurfaceKind::Bilinear | SurfaceKind::BSpline) {
                    let surf = brep.geometry.surfaces[surface_index].as_ref();
                    accumulate_parametric_uv(surf, u, v, w, cot)?;
                }
            }
            NodeRecipe::Boundary { face_a, face_b, .. } => {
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
                let mut sourced = vec![
                    (
                        RowSource::Constraint { surface: sidx_a },
                        crate::constraint_row(sa, &[], &x)?,
                    ),
                    (
                        RowSource::Constraint { surface: sidx_b },
                        crate::constraint_row(sb, &[], &x)?,
                    ),
                ];
                if let Some(row) = crate::seam::rim_row(brep, sidx_a, sidx_b, &empty, &x) {
                    sourced.push(row);
                }
                let rows: Vec<ConstraintRow> = sourced.iter().map(|(_, row)| *row).collect();
                let (m, dep_alphas) = row_pullbacks_with_checks(&rows);
                for ((source, _), mj) in sourced.iter().zip(&m) {
                    accumulate_row(brep, source, w.dot(*mj), &x, &mut cots)?;
                }
                for alpha in dep_alphas {
                    let mut check: BTreeMap<usize, SurfaceCotangent> = BTreeMap::new();
                    for ((source, _), &aj) in sourced.iter().zip(&alpha) {
                        if aj.abs() > 1e-15 {
                            accumulate_row(brep, source, aj, &x, &mut check)?;
                        }
                    }
                    if !check.is_empty() {
                        consistency_checks.push(check);
                    }
                }
            }
        }
    }

    let mut rational_sizes = BTreeMap::new();
    let mut valid_knots = std::collections::BTreeSet::new();
    for (idx, surface) in brep.geometry.surfaces.iter().enumerate() {
        if surface.surface_type() == SurfaceKind::BSpline {
            let (b, rational) = crate::knot::data(surface.as_ref())?;
            if let Some(n) = rational {
                rational_sizes.insert(idx, n.control_points.len());
            }
            for (u, k, p) in [
                (true, &b.knots_u, b.degree_u),
                (false, &b.knots_v, b.degree_v),
            ] {
                for i in p + 1..k.len() - p - 1 {
                    if crate::knot::supported(k, p, i) {
                        valid_knots.insert((idx, u, i));
                    }
                }
            }
        }
    }
    Ok(MeshCotangents {
        per_surface: cots,
        rational_sizes,
        valid_knots,
        undefined_normals: Default::default(),
        consistency_checks,
    })
}
