//! Split-corner analytical B-rep surface normals and exact `dL/dn → dL/dθ`
//! reverse-mode pullback for shaded RGB / normal-map / PBR inverse rendering.
//!
//! Every corner `(node_idx, face_slot)` in [`FrozenPlan::corners`] pairs a
//! watertight welded vertex position with its owning B-rep face, preserving
//! crisp 90° creases while producing exact smooth analytical normals on curved
//! quadrics and tori even at coarse tessellation.

use std::collections::BTreeMap;

use tang::{Dual, Scalar};
use solidgrad_geom::{
    BilinearSurface, ConeSurface, CylinderSurface, Plane, SphereSurface, Surface, SurfaceKind,
    TangentFrame, TorusSurface,
};
use solidgrad_math::{Point2, Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_tessellate::frozen::{invert_uv, FrozenError, FrozenPlan};
use solidgrad_topo::Orientation;

use crate::seam::checked_index;
use crate::{
    downcast, evaluate_with_pullback, lift_surface, DiffError, DualSurface, MeshCotangents,
    ParamSeeding, SeamMesh, SurfaceCotangent, SurfaceSeed,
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
fn dcross(a: DVec3, b: DVec3) -> DVec3 {
    DVec3::new(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    )
}

/// Solve the 2×2 surface first-fundamental-form system for `(du/dθ, dv/dθ)` given
/// point velocity `v` and fixed-uv surface velocity `s_theta`.
fn solve_uv_rate(su: Vec3, sv: Vec3, rhs: Vec3) -> (f64, f64) {
    let a = su.dot(su);
    let b = su.dot(sv);
    let c = sv.dot(sv);
    let det = a * c - b * b;
    if det.abs() <= 1e-24 {
        return (0.0, 0.0);
    }
    let g0 = su.dot(rhs);
    let g1 = sv.dot(rhs);
    ((c * g0 - b * g1) / det, (a * g1 - b * g0) / det)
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

// Use the same rank test for position-dependent, material and reverse normals.
fn spline_normal(su: DVec3, sv: DVec3, sign: f64) -> (Vec3, Vec3) {
    let (u, du) = split_dvec(su, 1.);
    let (v, dv) = split_dvec(sv, 1.);
    match TangentFrame::new(u, v) {
        Some(f) => (f.normal * sign, f.normal_velocity(du, dv) * sign),
        None => (Vec3::z() * sign, Vec3::zeros()),
    }
}

fn cone_center(
    brep: &BRepSolid,
    face: solidgrad_topo::FaceId,
    surface: &dyn Surface,
) -> Option<Point3> {
    let cone = surface.as_any().downcast_ref::<ConeSurface>()?;
    solidgrad_tessellate::frozen::local_cone_center(&brep.topology, face, cone)
}

/// Evaluate exact unit outward normal `n(x; θ)` and its first-order velocity
/// `dn/dθ` (combining both `∂n/∂x · v` and `∂n/∂θ_s`) at point `(x, v)` on an
/// analytic B-rep surface.
pub(crate) fn dual_surface_normal(
    surface: &dyn Surface,
    cone_center: Option<Point3>,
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
            SurfaceSeed::BilinearCorner { .. }
            | SurfaceSeed::NurbsWeight { .. }
            | SurfaceSeed::BSplineKnot { .. }
            | SurfaceSeed::BSplineControlPoint { .. } => {}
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
            // The normal depends on distance to the axis, independent of
            // the chosen axial origin. Transport the local point at a fixed
            // axial offset from the apex so rotation seeds stay consistent.
            let da = omega.cross(a0);
            let center = cone_center.unwrap_or(c.apex);
            let pd = dpt(center, vel + da * (center - c.apex).dot(a0));
            let ad = dvec(a0, da);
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
            // Subtract in the torus-local frame `d = x - c` rather than adding
            // `tube_dir * R` back onto a distant world center `c`, which would
            // discard low bits of `R` before subtracting `x`.
            let rel = dsub(d, dscale(tube_dir, big_r));
            match dnormalize(rel) {
                Some(n) => Ok(split_dvec(n, sign)),
                None => Ok(split_dvec(tube_dir, sign)),
            }
        }
        SurfaceKind::Bilinear => {
            let uv = invert_uv(surface, &x)?;
            let su = surface.d_du(uv);
            let sv = surface.d_dv(uv);
            let ds = lift_surface(surface, seeds)?;
            let (_, s_theta) = ds.evaluate_with_velocity(uv);
            let (du_r, dv_r) = solve_uv_rate(su, sv, v - s_theta);
            let uv_d = tang::Point2::new(Dual::new(uv.x, du_r), Dual::new(uv.y, dv_r));
            let DualSurface::Bilinear(bs) = ds else {
                return Err(DiffError::DowncastFailed(kind));
            };
            let du_d = bs.d_du(uv_d);
            let dv_d = bs.d_dv(uv_d);
            match dnormalize(dcross(du_d, dv_d)) {
                Some(n) => Ok(split_dvec(n, sign)),
                None => Ok((Vec3::z() * sign, Vec3::new(0.0, 0.0, 0.0))),
            }
        }
        SurfaceKind::BSpline => {
            let uv = invert_uv(surface, &x)?;
            let su = surface.d_du(uv);
            let sv = surface.d_dv(uv);
            let ds = lift_surface(surface, seeds)?;
            let (_, s_theta) = ds.evaluate_with_velocity(uv);
            let (du_r, dv_r) = TangentFrame::new(su, sv)
                .map_or((0., 0.), |frame| frame.rates(v - s_theta));
            let DualSurface::BSpline(bs) = ds else {
                return Err(DiffError::DowncastFailed(kind));
            };
            if seeds.iter().any(|&seed| crate::knot::normal_break(&bs, uv.x, uv.y, seed)) {
                return Err(crate::knot::normal_error());
            }
            let (_, su_d, sv_d, suu_d, suv_d, svv_d) = bs.eval_derivs(uv.x, uv.y);
            let du_d = DVec3::new(
                su_d.x + Dual::new(0.0, suu_d.x.real * du_r + suv_d.x.real * dv_r),
                su_d.y + Dual::new(0.0, suu_d.y.real * du_r + suv_d.y.real * dv_r),
                su_d.z + Dual::new(0.0, suu_d.z.real * du_r + suv_d.z.real * dv_r),
            );
            let dv_d = DVec3::new(
                sv_d.x + Dual::new(0.0, suv_d.x.real * du_r + svv_d.x.real * dv_r),
                sv_d.y + Dual::new(0.0, suv_d.y.real * du_r + svv_d.y.real * dv_r),
                sv_d.z + Dual::new(0.0, suv_d.z.real * du_r + svv_d.z.real * dv_r),
            );
            Ok(spline_normal(du_d, dv_d, sign))
        }
    }
}

/// Evaluate exact primal analytical unit outward normals for every split corner
/// in `plan.corners` at `plan.base_positions`.
pub fn evaluate_corner_normals(
    brep: &BRepSolid,
    plan: &FrozenPlan,
) -> Result<Vec<Vec3>, DiffError> {
    corner_normals_at(brep, plan, &plan.base_positions, false)
}

// When a cut destroys the sector strips, the traversal order of the
// surviving faces can change without a change of topology. Recover each
// face by incidence with its replayed topology vertices. A face normal
// alone cannot distinguish the two meridians at a half turn.
fn clipped_faces(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    positions: &[Point3],
    faces: &mut [solidgrad_topo::FaceId],
) -> Result<(), FrozenError> {
    use std::collections::{BTreeSet, HashMap};
    use solidgrad_tessellate::frozen::NodeRecipe;
    let topo = &brep.topology;
    if !topo
        .partial_turn
        .as_ref()
        .is_some_and(|t| t.strips.is_empty())
    {
        return Ok(());
    }
    // Topology nodes in a replay are copied directly from the rebuilt
    // vertex table. Canonicalize signed zero without rounding coordinates.
    let key = |p: Point3| [p.x, p.y, p.z].map(|x| if x == 0. { 0 } else { x.to_bits() });
    let mut owners = HashMap::new();
    for &id in faces.iter() {
        let f = &topo.faces[id];
        for ring in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            for h in topo.loop_half_edges(ring) {
                let p = topo.vertices[topo.half_edges[h].origin].point;
                owners
                    .entry(key(p))
                    .or_insert_with(BTreeSet::new)
                    .insert(id);
            }
        }
    }
    // Callers may be sampling normals away from the actual vertices.
    // Recover incidence from the B-rep replay in that case, still
    // evaluating the normals themselves at the supplied coordinates.
    let replay;
    let positions = if plan.nodes.iter().zip(positions).any(|(r, &p)| {
        matches!(r, NodeRecipe::TopoVertex { .. }) && !owners.contains_key(&key(p))
    }) {
        replay = solidgrad_tessellate::frozen::evaluate_plan(brep, plan)?;
        &replay.positions[..]
    } else {
        positions
    };
    let missing = || FrozenError::UnsupportedFace {
        reason: "clipped sector face lacks a unique vertex correspondence",
    };
    let mut candidates = vec![None; faces.len()];
    for &(node, slot) in &plan.corners {
        if !matches!(
            plan.nodes.get(node as usize),
            Some(NodeRecipe::TopoVertex { .. })
        ) {
            continue;
        }
        let p = positions
            .get(node as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let adjacent = owners.get(&key(*p)).ok_or_else(missing)?;
        let set = candidates
            .get_mut(slot as usize)
            .ok_or(FrozenError::RecipeOutOfRange)?;
        set.get_or_insert_with(|| adjacent.clone())
            .retain(|id| adjacent.contains(id));
    }
    // Some patches share all vertices of a smaller neighbor. A face
    // already forced by another slot cannot also own this one. Propagate
    // singletons until the entire bijection is forced or the remaining
    // slots are ambiguous. Never break a tie by iteration order.
    let mut used = BTreeSet::new();
    while used.len() < faces.len() {
        let previous = used.len();
        for (slot, candidate) in candidates.iter_mut().enumerate() {
            let Some(ids) = candidate else { continue };
            ids.retain(|id| !used.contains(id));
            if ids.len() == 1 {
                let id = *ids.first().unwrap();
                faces[slot] = id;
                used.insert(id);
                *candidate = None;
            }
        }
        if used.len() == previous {
            return Err(missing());
        }
    }
    Ok(())
}

/// Evaluate exact analytical unit outward normals for every split corner in
/// `plan.corners` at caller-supplied node `positions` (e.g. from
/// `evaluate_plan(&perturbed_brep, plan)` for same-plan FD verification).
pub fn evaluate_corner_normals_at(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    positions: &[Point3],
) -> Result<Vec<Vec3>, DiffError> {
    corner_normals_at(brep, plan, positions, true)
}

/// Reuse the same 5-by-5 initial guesses as frozen::invert_uv for
/// every sliding corner on a support. A new evaluation gets a new grid.
#[derive(Default)]
struct SplineProjection(BTreeMap<usize, Vec<(Point2, Point3)>>);

impl SplineProjection {
    fn uv(&mut self, index: usize, surface: &dyn Surface, x: &Point3) -> Result<Point2, DiffError> {
        use std::collections::btree_map::Entry;
        let domain = surface.domain();
        let grid = match self.0.entry(index) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => {
                // Keep the dual evaluator's validation of rational weights.
                crate::knot::data(surface)?;
                e.insert(solidgrad_geom::surface_sample_grid(surface, domain, 4))
            }
        };
        Ok(solidgrad_geom::invert_surface_point(surface, domain, x, None, grid, 1e-10).0)
    }
}

fn corner_normals_at(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    positions: &[Point3],
    replay: bool,
) -> Result<Vec<Vec3>, DiffError> {
    let mut ci = crate::seam::primal_index(brep, plan)?;
    if replay {
        clipped_faces(brep, plan, positions, &mut ci.faces)?;
    }
    let topo = &brep.topology;
    let mut projection = SplineProjection::default();
    let mut normals = Vec::with_capacity(plan.corners.len());
    for (corner, &(node_idx, face_slot)) in plan.corners.iter().enumerate() {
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
        if surface.surface_type() == SurfaceKind::BSpline {
            let uv = match plan.patch_uv.get(corner) {
                Some(Some(uv)) => *uv,
                _ => projection.uv(face.surface_index, surface, &x)?,
            };
            let n = *surface.normal(uv);
            normals.push(if reversed { -n } else { n });
            continue;
        }
        let center = cone_center(brep, face_id, surface);
        let (n, _) = dual_surface_normal(surface, center, reversed, &[], x, Vec3::new(0.0, 0.0, 0.0))?;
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
    for (corner, &(node_idx, face_slot)) in plan.corners.iter().enumerate() {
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
        if let Some(Some(uv)) = plan.patch_uv.get(corner) {
            let DualSurface::BSpline(bs) = lift_surface(surface, seeding.get(sidx))? else {
                return Err(DiffError::DowncastFailed(surface.surface_type()));
            };
            if seeding.get(sidx).iter().any(|&seed| crate::knot::normal_break(&bs, uv.x, uv.y, seed)) {
                return Err(crate::knot::normal_error());
            }
            let (_, su, sv, ..) = bs.eval_derivs(uv.x, uv.y);
            let sign = if reversed { -1.0 } else { 1.0 };
            let (n, dn) = spline_normal(su, sv, sign);
            normals.push(n);
            normal_vels.push(dn);
            continue;
        }
        let center = cone_center(brep, face_id, surface);
        let (n, dn) = dual_surface_normal(surface, center, reversed, seeding.get(sidx), x, v)?;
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
    let mut projection = SplineProjection::default();
    let mut eff_mesh_grad = mesh_gradient.to_vec();
    let mut undefined_normals = std::collections::BTreeSet::new();
    let mut direct_cots: BTreeMap<usize, SurfaceCotangent> = BTreeMap::new();
    let axes = [Vec3::x(), Vec3::y(), Vec3::z()];
    let zero = Vec3::new(0.0, 0.0, 0.0);

    for (corner, (&(node_idx, face_slot), &wn)) in
        plan.corners.iter().zip(normal_gradient).enumerate()
    {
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

        // Transpose normalize(Su x Sv) once per corner, including the
        // implicit coordinate motion of a sample sliding on the patch.
        if kind == SurfaceKind::BSpline {
            let fixed = plan.patch_uv.get(corner).copied().flatten();
            let uv = match fixed {
                Some(uv) => uv,
                None => projection.uv(sidx, surface, &x)?,
            };
            let (grid, rational) = crate::knot::data(surface)?;
            let bs = grid.as_ref();
            let (p, su, sv, suu, suv, svv) = match rational {
                Some(n) => n.eval_derivs(uv.x, uv.y),
                None => bs.eval_derivs(uv.x, uv.y),
            };
            if let Some(frame) = TangentFrame::new(su, sv) {
                let sign = if reversed { -1.0 } else { 1.0 };
                let (gu, gv) = frame.normal_pullback(wn * sign);
                // du,dv = frame.rates(dx - dS). The adjoint of dx goes
                // to the mesh and its negative to the fixed-UV surface
                // position, in addition to the two tangent adjoints.
                let gx = if fixed.is_none() {
                    let qu = gu.dot(suu) + gv.dot(suv);
                    let qv = gu.dot(suv) + gv.dot(svv);
                    let g = frame.reciprocal_u * qu + frame.reciprocal_v * qv;
                    eff_mesh_grad[node_idx as usize] += g;
                    g
                } else {
                    zero
                };
                let cot = direct_cots.entry(sidx).or_default();
                cot.translate -= gx;
                for (key, seed) in crate::knot::unit_seeds(bs, uv.x, uv.y) {
                    if crate::knot::normal_break(bs, uv.x, uv.y, seed) {
                        // Defer rejection to contraction, when the active seeds are known.
                        undefined_normals.insert((sidx, key.0, key.1));
                        continue;
                    }
                    let DualSurface::BSpline(moving) = lift_surface(surface, &[seed])? else {
                        return Err(DiffError::DowncastFailed(kind));
                    };
                    let (point, u, v, ..) = moving.eval_derivs(uv.x, uv.y);
                    let dual = |x: DVec3| Vec3::new(x.x.dual, x.y.dual, x.z.dual);
                    let dp = Vec3::new(point.x.dual, point.y.dual, point.z.dual);
                    *cot.bspline_knots.entry(key).or_default() +=
                        gu.dot(dual(u)) + gv.dot(dual(v)) - gx.dot(dp);
                }
                let partials = bs.basis_with_partials(uv.x, uv.y);
                if let Some(r) = rational {
                    // For f_i = B_i/W, differentiate f_i*(P_i-S) in
                    // material coordinates to get the tangent dependence on weight i.
                    let scale = partials
                        .iter()
                        .map(|&(i, ..)| r.control_points[i].weight)
                        .fold(0., f64::max);
                    let (mut w, mut wu, mut wv) = (0., 0., 0.);
                    for &(i, b, du, dv) in &partials {
                        let a = r.control_points[i].weight / scale;
                        w += a * b;
                        wu += a * du;
                        wv += a * dv;
                    }
                    for (i, b, du, dv) in partials {
                        let cp = &r.control_points[i];
                        let f = b / w;
                        let grad = (gu * (du - f * wu) + gv * (dv - f * wv)) / w - gx * f;
                        *cot.bspline_cps.entry(i).or_insert(zero) += grad * (cp.weight / scale);
                        *cot.nurbs_weights.entry(i).or_default() +=
                            (grad.dot(cp.point - p) - f * (gu.dot(su) + gv.dot(sv))) / scale;
                    }
                    continue;
                }
                for (idx, b, du, dv) in partials {
                    *cot.bspline_cps.entry(idx).or_insert(zero) += gu * du + gv * dv - gx * b;
                }
            }
            continue;
        }

        let center = cone_center(brep, face_id, surface);
        let normal = |seeds: &[SurfaceSeed], velocity| {
            dual_surface_normal(surface, center, reversed, seeds, x, velocity)
        };
        // 1. Position-mediated normal chain rule: (∂N/∂x)^T · wn -> eff_mesh_grad[node_idx].
        if kind != SurfaceKind::Plane {
            let (_, dnx) = normal(&[], axes[0])?;
            let (_, dny) = normal(&[], axes[1])?;
            let (_, dnz) = normal(&[], axes[2])?;
            eff_mesh_grad[node_idx as usize] +=
                Vec3::new(wn.dot(dnx), wn.dot(dny), wn.dot(dnz));
        }

        // 2. Direct surface-seed dependence: (∂N/∂θ_s)^T · wn -> direct_cots[sidx].
        let cot = direct_cots.entry(sidx).or_default();
        if kind != SurfaceKind::Plane {
            let mut tr = Vec3::new(0.0, 0.0, 0.0);
            for (ax_i, &ax) in axes.iter().enumerate() {
                let seed = [SurfaceSeed::Translate { velocity: ax }];
                let (_, dn) = normal(&seed, zero)?;
                match ax_i {
                    0 => tr.x = wn.dot(dn),
                    1 => tr.y = wn.dot(dn),
                    _ => tr.z = wn.dot(dn),
                }
            }
            cot.translate += tr;
        }
        if !matches!(
            kind,
            SurfaceKind::Sphere | SurfaceKind::Bilinear | SurfaceKind::BSpline
        ) {
            let mut rot = Vec3::new(0.0, 0.0, 0.0);
            for (ax_i, &ax) in axes.iter().enumerate() {
                let seed = [SurfaceSeed::Rotate {
                    angular_velocity: ax,
                }];
                let (_, dn) = normal(&seed, zero)?;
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
                let (_, dn) = normal(&seed, zero)?;
                cot.cone_angle += wn.dot(dn);
            }
            SurfaceKind::Torus => {
                let seed = [SurfaceSeed::TorusMajorRadius { rate: 1.0 }];
                let (_, dn) = normal(&seed, zero)?;
                cot.torus_major += wn.dot(dn);
            }
            SurfaceKind::Bilinear => {
                let _ = downcast::<BilinearSurface>(surface, kind)?;
                for c in 0..4u8 {
                    let mut g = Vec3::new(0.0, 0.0, 0.0);
                    for (ax_i, &ax) in axes.iter().enumerate() {
                        let seed = [SurfaceSeed::BilinearCorner {
                            corner: c,
                            velocity: ax,
                        }];
                        let (_, dn) = normal(&seed, zero)?;
                        match ax_i {
                            0 => g.x = wn.dot(dn),
                            1 => g.y = wn.dot(dn),
                            _ => g.z = wn.dot(dn),
                        }
                    }
                    cot.bilinear_corners[c as usize] += g;
                }
            }
            _ => {}
        }
    }

    let mut cots = evaluate_with_pullback(brep, plan, &eff_mesh_grad)?;
    cots.undefined_normals = undefined_normals;
    cots.merge_direct(&direct_cots);
    Ok(cots)
}
