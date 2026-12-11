//! Split-corner analytical B-rep surface normals and exact `dL/dn → dL/dθ`
//! reverse-mode pullback for shaded RGB / normal-map / PBR inverse rendering.
//!
//! Every corner `(node_idx, face_slot)` in [`FrozenPlan::corners`] pairs a
//! watertight welded vertex position with its owning B-rep face, preserving
//! crisp 90° creases while producing exact smooth analytical normals on curved
//! quadrics and tori even at coarse tessellation.

use std::collections::BTreeMap;

use tang::{Dual, Scalar};
use vcad_kernel_geom::{
    ConeSurface, CylinderSurface, Plane, SphereSurface, Surface, SurfaceKind, TorusSurface,
};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::frozen::{FrozenError, FrozenPlan};
use vcad_kernel_topo::Orientation;

use crate::seam::checked_index;
use crate::{
    downcast, evaluate_with_pullback, DiffError, MeshCotangents, ParamSeeding, SeamMesh,
    SurfaceCotangent, SurfaceSeed,
};

type D = Dual<f64>;
type DVec3 = tang::Vec3<D>;

#[inline]
fn dvec(p: Vec3, dp: Vec3) -> DVec3 {
    DVec3::new(
        Dual::new(p.x, dp.x),
        Dual::new(p.y, dp.y),
        Dual::new(p.z, dp.z),
    )
}

#[inline]
fn dpt(p: Point3, dp: Vec3) -> DVec3 {
    DVec3::new(
        Dual::new(p.x, dp.x),
        Dual::new(p.y, dp.y),
        Dual::new(p.z, dp.z),
    )
}

#[inline]
fn ddot(a: DVec3, b: DVec3) -> D {
    a.x * b.x + a.y * b.y + a.z * b.z
}

#[inline]
fn dscale(v: DVec3, s: D) -> DVec3 {
    DVec3::new(v.x * s, v.y * s, v.z * s)
}

#[inline]
fn dsub(a: DVec3, b: DVec3) -> DVec3 {
    DVec3::new(a.x - b.x, a.y - b.y, a.z - b.z)
}

#[inline]
fn dadd(a: DVec3, b: DVec3) -> DVec3 {
    DVec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}

#[inline]
fn dnormalize(v: DVec3) -> Option<DVec3> {
    let n2 = ddot(v, v);
    if n2.real <= 1e-24 {
        return None;
    }
    let inv = Dual::new(1.0, 0.0) / n2.sqrt();
    Some(dscale(v, inv))
}

#[inline]
fn split_dvec(v: DVec3, sign: f64) -> (Vec3, Vec3) {
    (
        Vec3::new(v.x.real * sign, v.y.real * sign, v.z.real * sign),
        Vec3::new(v.x.dual * sign, v.y.dual * sign, v.z.dual * sign),
    )
}

/// Evaluate exact unit outward normal `n(x; θ)` and its first-order velocity
/// `dn/dθ` (combining both `∂n/∂x · v` and `∂n/∂θ_s`) at point `(x, v)` on an
/// analytic B-rep surface.
pub(crate) fn dual_surface_normal(
    surface: &dyn Surface,
    reversed: bool,
    seeds: &[SurfaceSeed],
    x: Point3,
    v: Vec3,
) -> Result<(Vec3, Vec3), DiffError> {
    let sign = if reversed { -1.0 } else { 1.0 };
    let kind = surface.surface_type();
    let xd = dpt(x, v);

    let mut vel = Vec3::new(0.0, 0.0, 0.0);
    let mut omega = Vec3::new(0.0, 0.0, 0.0);
    let mut cone_rate = 0.0;
    let mut torus_major_rate = 0.0;
    for seed in seeds {
        match *seed {
            SurfaceSeed::Translate { velocity } => vel += velocity,
            SurfaceSeed::Rotate { angular_velocity } => omega += angular_velocity,
            SurfaceSeed::CylinderRadius { .. }
            | SurfaceSeed::SphereRadius { .. }
            | SurfaceSeed::TorusMinorRadius { .. } => {
                // Uniform radius growth does not directly alter the implicit normal formula
                // at a fixed point `x` (normal changes only through `x(θ)`).
            }
            SurfaceSeed::ConeAngle { rate } => cone_rate += rate,
            SurfaceSeed::TorusMajorRadius { rate } => torus_major_rate += rate,
        }
    }

    match kind {
        SurfaceKind::Plane => {
            let p = downcast::<Plane>(surface, kind)?;
            let n0 = *p.normal_dir.as_ref();
            let dn = omega.cross(n0);
            Ok((n0 * sign, dn * sign))
        }
        SurfaceKind::Cylinder => {
            let c = downcast::<CylinderSurface>(surface, kind)?;
            let a0 = *c.axis.as_ref();
            let cd = dpt(c.center, vel);
            let ad = dvec(a0, omega.cross(a0));
            let d = dsub(xd, cd);
            let h = ddot(d, ad);
            let r_vec = dsub(d, dscale(ad, h));
            match dnormalize(r_vec) {
                Some(n) => Ok(split_dvec(n, sign)),
                None => Ok((*c.ref_dir.as_ref() * sign, Vec3::new(0.0, 0.0, 0.0))),
            }
        }
        SurfaceKind::Sphere => {
            let s = downcast::<SphereSurface>(surface, kind)?;
            let cd = dpt(s.center, vel);
            let d = dsub(xd, cd);
            match dnormalize(d) {
                Some(n) => Ok(split_dvec(n, sign)),
                None => Ok((Vec3::z() * sign, Vec3::new(0.0, 0.0, 0.0))),
            }
        }
        SurfaceKind::Cone => {
            let c = downcast::<ConeSurface>(surface, kind)?;
            let a0 = *c.axis.as_ref();
            let pd = dpt(c.apex, vel);
            let ad = dvec(a0, omega.cross(a0));
            let alpha = Dual::new(c.half_angle, cone_rate);
            let d = dsub(xd, pd);
            let h = ddot(d, ad);
            let r_vec = dsub(d, dscale(ad, h));
            match dnormalize(r_vec) {
                Some(r_hat) => {
                    let n = dsub(dscale(r_hat, alpha.cos()), dscale(ad, alpha.sin()));
                    Ok(split_dvec(n, sign))
                }
                // Exact cone apex point: fall back cleanly to `-axis` without division by zero.
                None => Ok(split_dvec(dscale(ad, Dual::new(-1.0, 0.0)), sign)),
            }
        }
        SurfaceKind::Torus => {
            let t = downcast::<TorusSurface>(surface, kind)?;
            let a0 = *t.axis.as_ref();
            let cd = dpt(t.center, vel);
            let ad = dvec(a0, omega.cross(a0));
            let big_r = Dual::new(t.major_radius, torus_major_rate);
            let d = dsub(xd, cd);
            let h = ddot(d, ad);
            let r_vec = dsub(d, dscale(ad, h));
            let Some(tube_dir) = dnormalize(r_vec) else {
                return Ok((a0 * sign, Vec3::new(0.0, 0.0, 0.0)));
            };
            let tube_center = dadd(cd, dscale(tube_dir, big_r));
            let rel = dsub(xd, tube_center);
            match dnormalize(rel) {
                Some(n) => Ok(split_dvec(n, sign)),
                None => Ok(split_dvec(tube_dir, sign)),
            }
        }
        other => Err(DiffError::UnsupportedConstraint(other)),
    }
}

/// Evaluate exact primal analytical unit outward normals for every split corner
/// in `plan.corners` at `plan.base_positions`.
pub fn evaluate_corner_normals(
    brep: &BRepSolid,
    plan: &FrozenPlan,
) -> Result<Vec<Vec3>, DiffError> {
    evaluate_corner_normals_at(brep, plan, &plan.base_positions)
}

/// Evaluate exact analytical unit outward normals for every split corner in
/// `plan.corners` at caller-supplied node `positions` (e.g. from
/// `evaluate_plan(&perturbed_brep, plan)` for same-plan FD verification).
pub fn evaluate_corner_normals_at(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    positions: &[Point3],
) -> Result<Vec<Vec3>, DiffError> {
    let ci = checked_index(brep, plan)?;
    let topo = &brep.topology;
    let mut normals = Vec::with_capacity(plan.corners.len());
    for &(node_idx, face_slot) in &plan.corners {
        let face_id = *ci
            .faces
            .get(face_slot as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let face = &topo.faces[face_id];
        let surface = brep.geometry.surfaces[face.surface_index].as_ref();
        let reversed = face.orientation == Orientation::Reversed;
        let x = *positions
            .get(node_idx as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let (n, _) = dual_surface_normal(surface, reversed, &[], x, Vec3::new(0.0, 0.0, 0.0))?;
        normals.push(n);
    }
    Ok(normals)
}

/// Evaluate analytical corner normals `(n, dn/dθ)` given a forward-mode
/// [`SeamMesh`] and its [`ParamSeeding`].
pub fn evaluate_corner_normals_with_sensitivity(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    seam: &SeamMesh,
    seeding: &ParamSeeding,
) -> Result<(Vec<Vec3>, Vec<Vec3>), DiffError> {
    let ci = checked_index(brep, plan)?;
    let topo = &brep.topology;
    let mut normals = Vec::with_capacity(plan.corners.len());
    let mut normal_vels = Vec::with_capacity(plan.corners.len());
    for &(node_idx, face_slot) in &plan.corners {
        let face_id = *ci
            .faces
            .get(face_slot as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let face = &topo.faces[face_id];
        let sidx = face.surface_index;
        let surface = brep.geometry.surfaces[sidx].as_ref();
        let reversed = face.orientation == Orientation::Reversed;
        let ni = node_idx as usize;
        let x = seam.positions[ni];
        let v = seam.velocities[ni];
        let (n, dn) = dual_surface_normal(surface, reversed, seeding.get(sidx), x, v)?;
        normals.push(n);
        normal_vels.push(dn);
    }
    Ok((normals, normal_vels))
}

/// Reverse-mode pullback combining **both** per-vertex position gradients
/// (`dL/dx`, length `plan.nodes.len()`) and per-corner analytical normal
/// gradients (`dL/dn`, length `plan.corners.len()`) in a single seam pass.
pub fn evaluate_with_normals_pullback(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    mesh_gradient: &[Vec3],
    normal_gradient: &[Vec3],
) -> Result<MeshCotangents, DiffError> {
    if mesh_gradient.len() != plan.nodes.len() {
        return Err(DiffError::GradientLengthMismatch {
            expected: plan.nodes.len(),
            got: mesh_gradient.len(),
        });
    }
    if normal_gradient.len() != plan.corners.len() {
        return Err(DiffError::GradientLengthMismatch {
            expected: plan.corners.len(),
            got: normal_gradient.len(),
        });
    }

    let ci = checked_index(brep, plan)?;
    let topo = &brep.topology;
    let mut eff_mesh_grad = mesh_gradient.to_vec();
    let mut direct_cots: BTreeMap<usize, SurfaceCotangent> = BTreeMap::new();
    let axes = [Vec3::x(), Vec3::y(), Vec3::z()];
    let zero = Vec3::new(0.0, 0.0, 0.0);

    for (&(node_idx, face_slot), &wn) in plan.corners.iter().zip(normal_gradient) {
        if wn.x == 0.0 && wn.y == 0.0 && wn.z == 0.0 {
            continue;
        }
        let face_id = *ci
            .faces
            .get(face_slot as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let face = &topo.faces[face_id];
        let sidx = face.surface_index;
        let surface = brep.geometry.surfaces[sidx].as_ref();
        let kind = surface.surface_type();
        let reversed = face.orientation == Orientation::Reversed;
        let x = plan.base_positions[node_idx as usize];

        // 1. Position-mediated normal chain rule: (∂N/∂x)^T · wn -> eff_mesh_grad[node_idx].
        if kind != SurfaceKind::Plane {
            let (_, dnx) = dual_surface_normal(surface, reversed, &[], x, axes[0])?;
            let (_, dny) = dual_surface_normal(surface, reversed, &[], x, axes[1])?;
            let (_, dnz) = dual_surface_normal(surface, reversed, &[], x, axes[2])?;
            eff_mesh_grad[node_idx as usize] +=
                Vec3::new(wn.dot(dnx), wn.dot(dny), wn.dot(dnz));
        }

        // 2. Direct surface-seed dependence: (∂N/∂θ_s)^T · wn -> direct_cots[sidx].
        let cot = direct_cots.entry(sidx).or_default();
        if kind != SurfaceKind::Plane {
            let mut tr = Vec3::new(0.0, 0.0, 0.0);
            for (ax_i, &ax) in axes.iter().enumerate() {
                let seed = [SurfaceSeed::Translate { velocity: ax }];
                let (_, dn) = dual_surface_normal(surface, reversed, &seed, x, zero)?;
                match ax_i {
                    0 => tr.x = wn.dot(dn),
                    1 => tr.y = wn.dot(dn),
                    _ => tr.z = wn.dot(dn),
                }
            }
            cot.translate += tr;
        }
        if kind != SurfaceKind::Sphere {
            let mut rot = Vec3::new(0.0, 0.0, 0.0);
            for (ax_i, &ax) in axes.iter().enumerate() {
                let seed = [SurfaceSeed::Rotate {
                    angular_velocity: ax,
                }];
                let (_, dn) = dual_surface_normal(surface, reversed, &seed, x, zero)?;
                match ax_i {
                    0 => rot.x = wn.dot(dn),
                    1 => rot.y = wn.dot(dn),
                    _ => rot.z = wn.dot(dn),
                }
            }
            cot.rotate += rot;
        }
        match kind {
            SurfaceKind::Cone => {
                let seed = [SurfaceSeed::ConeAngle { rate: 1.0 }];
                let (_, dn) = dual_surface_normal(surface, reversed, &seed, x, zero)?;
                cot.cone_angle += wn.dot(dn);
            }
            SurfaceKind::Torus => {
                let seed = [SurfaceSeed::TorusMajorRadius { rate: 1.0 }];
                let (_, dn) = dual_surface_normal(surface, reversed, &seed, x, zero)?;
                cot.torus_major += wn.dot(dn);
            }
            _ => {}
        }
    }

    let mut cots = evaluate_with_pullback(brep, plan, &eff_mesh_grad)?;
    cots.merge_direct(&direct_cots);
    Ok(cots)
}
