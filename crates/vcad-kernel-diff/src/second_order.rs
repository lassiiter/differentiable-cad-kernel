//! M10 — exact directional second derivatives of the volume QoI.
//!
//! The seam already prices `dx/dθ` (velocities) and, through them,
//! `dV/dθ = Σ_i (∂V/∂x_i)·ẋ_i`. The honest second derivative of the volume
//! along one parameter is
//!
//! ```text
//! d²V/dθ² = Σ_ij (∂²V/∂x_i∂x_j) ẋ_i ẋ_j  +  Σ_i (∂V/∂x_i) ẍ_i,
//! ```
//!
//! two contributions this module carries in full:
//!
//! - the **curvature of `V` in the node positions**, contracted with the
//!   velocities twice — nonzero even when every node moves at constant speed
//!   (the boolean hole's `V(r)` is quadratic in `r` with *zero* node
//!   acceleration, yet `d²V/dr² ≠ 0`); and
//! - the **node accelerations** `ẍ_i = d²x_i/dθ²`.
//!
//! Both fall out of one pass of the shared generic volume integral
//! [`crate::mesh_volume`] over the nested scalar `Dual<Dual<f64>>`: seed each
//! node coordinate as `((x, ẋ), (ẋ, ẍ))` and read `V`, `dV/dθ`, `d²V/dθ²`
//! off the value / first-tangent / second-tangent slots. `Dual<Dual<f64>>`
//! satisfies `tang::Scalar` (every `Dual<S: Scalar>` does), so `mesh_volume`
//! compiles at that type unchanged — the genericity that was always the
//! second-order on-ramp.
//!
//! # Node accelerations
//!
//! - **Lift nodes** (`SurfaceUv`): the surface point `x(θ) = S(u, v;
//!   fields(θ))` is evaluated through the nested-dual lift
//!   ([`crate::lift_surface_second`]) with every seeded field packed as
//!   `((f, ḟ), (ḟ, f̈))`, so `ẍ = ∂x/∂field·field̈ + ∂²x/∂field²·fielḋ ²`
//!   includes the centripetal and mixed terms of rotating frames.
//!   Tangent bands additionally follow their moving angular limits.
//! - **Vertex / Boundary nodes** solve the second-order implicit system
//!   ([`crate::constraint_row_2`]): the same row gradients as the velocity
//!   solve, the frozen tangential completion reused verbatim, only the
//!   right-hand side carries the curvature — including the cone/torus
//!   non-constant curvature terms. The same row sources supply material
//!   carries, rotating tangent contacts and moving meridian constraints.
//!
//! The result is a directional second derivative on a fixed branch.
//! Polynomial patches include motion in parameter space at intersections.
//! At a crossed knot the neighboring limits must agree.

use std::collections::HashMap;

use tang::Dual;
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::frozen::{refine_boundary_point, FrozenError, FrozenPlan, NodeRecipe};

use crate::seam::{
    assemble_vertex_rows, checked_index, incidence_context, vertex_incident_surfaces, RowSource,
};
use crate::{
    constraint_row, constraint_row_2, lift_surface_second, mesh_volume, solve_vertex_velocity,
    ConstraintRow, DiffError, DualSurface2, ParamSeeding,
};

/// A parameter's first- **and** second-order seeding: how θ moves each
/// surface's fields to first order (`velocity`) and to second order
/// (`acceleration`).
///
/// Use world-space derivatives for reference points. For Rotate seeds
/// supply spatial angular velocity and its time derivative in radians.
/// Constant angular velocity gives nonzero centripetal acceleration even
/// with an empty acceleration seeding.
#[derive(Debug, Clone, Default)]
pub struct SecondOrderSeeding {
    /// First-order seeding (`d field/dθ`) — identical to the forward seam's
    /// [`ParamSeeding`], so a first-order problem lifts to second order by
    /// adding accelerations and nothing else.
    pub velocity: ParamSeeding,
    /// Second-order seeding (`d² field/dθ²`), reusing the same
    /// [`crate::SurfaceSeed`] vocabulary with each rate/velocity read as the
    /// field's acceleration. Empty for fields linear in θ.
    pub acceleration: ParamSeeding,
}

impl SecondOrderSeeding {
    /// A seeding whose field velocities are `velocity` and whose field
    /// accelerations are all zero (the θ-linear case).
    pub fn linear(velocity: ParamSeeding) -> Self {
        Self {
            velocity,
            acceleration: ParamSeeding::new(),
        }
    }
}

/// A frozen mesh with first- and second-order sensitivities: node `i` of
/// `positions` has velocity `velocities[i]` (`dx/dθ`) and acceleration
/// `accelerations[i]` (`d²x/dθ²`).
#[derive(Debug, Clone)]
pub struct SeamMeshSecond {
    /// Node positions `x(θ)`.
    pub positions: Vec<Point3>,
    /// Node velocities `dx/dθ`.
    pub velocities: Vec<Vec3>,
    /// Node accelerations `d²x/dθ²`.
    pub accelerations: Vec<Vec3>,
    /// Frozen connectivity (copied from the plan).
    pub triangles: Vec<[u32; 3]>,
    /// Recipes (copied from the plan) so callers can select node classes.
    pub recipes: Vec<NodeRecipe>,
}

fn translation(s: &ParamSeeding, i: usize) -> Vec3 {
    s.get(i).iter().fold(Vec3::zeros(), |v, seed| match seed {
        crate::SurfaceSeed::Translate { velocity } => v + *velocity,
        _ => v,
    })
}

// The Newton branch is pinned by t(theta) . (x(theta)-B(theta)) = 0.
// B is the moving anchor and t the intersection tangent evaluated at B,
// not at the final intersection. Its derivative matters even when B is
// fixed, e.g. when the cap tilts independently of the cylinder.
fn boundary_row(
    brep: &BRepSolid,
    indices: [usize; 2],
    seeding: &SecondOrderSeeding,
    x: Point3,
    v: Vec3,
) -> Result<ConstraintRow, DiffError> {
    use crate::lift::angular;
    use vcad_kernel_geom::ConeSurface;
    use vcad_kernel_tessellate::frozen::face_frame;
    let [a, b] = indices;
    let vel = &seeding.velocity;
    let mut db = Vec3::zeros();
    let mut ddb = Vec3::zeros();
    if let Some((source @ RowSource::Rim { surface: i, spin, .. }, row)) =
        crate::seam::rim_row(brep, a, b, vel, &x)
    {
        if spin.is_some() {
            return acceleration_row(brep, source, row.gradient, seeding, &x, v);
        }
        let (o, u) = face_frame(brep.geometry.surfaces[i].as_ref())
            .axis_line()
            .ok_or(FrozenError::RecipeOutOfRange)?;
        let h = (x - o).dot(u);
        let w = angular(vel.get(i));
        let du = w.cross(u);
        let ddu = angular(seeding.acceleration.get(i)).cross(u) + w.cross(du);
        let dc = translation(vel, i);
        let ddc = translation(&seeding.acceleration, i);
        // B = anchor + (projection of the original rim center
        // onto the current axis - original rim center).
        db = dc + du * h - u * u.dot(dc);
        ddb = ddc + ddu * h
            - du * (2. * u.dot(dc))
            - u * (u.dot(ddc) + 2. * du.dot(dc) + h * du.norm_squared());
    }
    let normal = |i: usize| -> Result<_, DiffError> {
        let s = brep.geometry.surfaces[i].as_ref();
        if let Some(c) = s.as_any().downcast_ref::<ConeSurface>() {
            // At an off-surface anchor use the implicit gradient instead
            // of the parameterized cone normal (which assumes rho=h*tan).
            let axis = *c.axis.as_ref();
            let du = angular(vel.get(i)).cross(axis);
            let d = x - c.apex;
            let dd = db - translation(vel, i);
            let h = d.dot(axis);
            let dh = dd.dot(axis) + d.dot(du);
            let rate: f64 = vel
                .get(i)
                .iter()
                .map(|seed| match seed {
                    crate::SurfaceSeed::ConeAngle { rate } => *rate,
                    _ => 0.,
                })
                .sum();
            let t = c.half_angle.tan();
            let k = 1. + t * t;
            return Ok((
                d - axis * (k * h),
                dd - du * (k * h) - axis * (k * (dh + 2. * t * rate * h)),
            ));
        }
        crate::normals::dual_surface_normal(s, None, false, vel.get(i), x, db)
    };
    let (na, dna) = normal(a)?;
    let (nb, dnb) = normal(b)?;
    let t = na.cross(nb);
    let dt = dna.cross(nb) + na.cross(dnb);
    Ok(ConstraintRow {
        gradient: t,
        rhs: t.dot(ddb) - 2. * dt.dot(v - db),
    })
}

// Differentiate precisely the constraints chosen by the first-order
// solve. This retains material carries and the meridian interpolation
// of a partial turn even if two incidence rows are dependent.
fn acceleration_row(
    brep: &BRepSolid,
    source: RowSource,
    gradient: Vec3,
    seeding: &SecondOrderSeeding,
    x: &Point3,
    xdot: Vec3,
) -> Result<ConstraintRow, DiffError> {
    use crate::lift::angular;
    use vcad_kernel_geom::{CylinderSurface, SphereSurface};
    use vcad_kernel_tessellate::frozen::{face_frame, invert_uv};
    let vel = &seeding.velocity;
    let acc = &seeding.acceleration;
    let omega = |i| angular(vel.get(i));
    let alpha = |i| angular(acc.get(i));
    let rhs = match source {
        RowSource::Crossing(station) => station.acceleration(brep, x, xdot, vel, acc),
        RowSource::Prism { point, direction } => direction.dot(point.motion(acc)),
        RowSource::Station { terms } => {
            let mut rhs = 0.;
            for (i, weight) in terms {
                let plane = brep.geometry.surfaces[i].as_ref();
                let row = constraint_row_2(plane, vel.get(i), acc.get(i), x, &xdot)?;
                rhs += weight * row.rhs;
            }
            rhs
        }
        RowSource::Constraint { surface: i } => {
            return constraint_row_2(
                brep.geometry.surfaces[i].as_ref(),
                vel.get(i),
                acc.get(i),
                x,
                &xdot,
            );
        }
        RowSource::Carry { surface: i, .. } => {
            let s = brep.geometry.surfaces[i].as_ref();
            let uv = invert_uv(s, x)?;
            let mut v = std::borrow::Cow::Borrowed(vel.get(i));
            let mut a = std::borrow::Cow::Borrowed(acc.get(i));
            if let Some((slot, _)) = crate::seam::cylinder_phase(s, x) {
                let rate = vel.cylinder_phase.get(&i).map_or(0., |r| r[slot]);
                let drift = acc.cylinder_phase.get(&i).map_or(0., |r| r[slot]);
                if rate != 0. || drift != 0. {
                    let axis = *s.as_any().downcast_ref::<CylinderSurface>().unwrap().axis.as_ref();
                    v.to_mut().push(crate::SurfaceSeed::Rotate { angular_velocity: axis * rate });
                    a.to_mut().push(crate::SurfaceSeed::Rotate {
                        angular_velocity: axis * drift + omega(i).cross(axis) * rate,
                    });
                }
            }
            let (_, _, a) = lift_surface_second(s, &v, &a)?.evaluate_with_acceleration(uv);
            gradient.dot(a)
        }
        RowSource::Tangency {
            plane,
            plane_normal: n,
            surface: i,
            ..
        } => {
            let s = brep.geometry.surfaces[i].as_ref();
            let v = xdot - translation(vel, i);
            let a = translation(acc, i);
            let wn = omega(plane);
            if let Some(c) = s.as_any().downcast_ref::<CylinderSurface>() {
                // q = axis x n, q . (x - center) = 0. Differentiate
                // unnormalized, then scale to the first-order unit row.
                let u = *c.axis.as_ref();
                let du = omega(i).cross(u);
                let dn = wn.cross(n);
                let ddu = alpha(i).cross(u) + omega(i).cross(du);
                let ddn = alpha(plane).cross(n) + wn.cross(dn);
                let dq = du.cross(n) + u.cross(dn);
                let ddq = ddu.cross(n) + du.cross(dn) * 2. + u.cross(ddn);
                gradient.dot(a) - (ddq.dot(*x - c.center) + 2. * dq.dot(v)) / u.cross(n).norm()
            } else {
                // At a sphere contact the radius vector rides with
                // the plane normal, even if the sphere frame spins.
                let s = s
                    .as_any()
                    .downcast_ref::<SphereSurface>()
                    .ok_or(DiffError::UnsupportedConstraint(s.surface_type()))?;
                let d = *x - s.center;
                gradient.dot(a + alpha(plane).cross(d) + wn.cross(v * 2. - wn.cross(d)))
            }
        }
        RowSource::Rim {
            surface: i, spin, ..
        } => {
            let s = brep.geometry.surfaces[i].as_ref();
            let (origin, axis) = face_frame(s)
                .axis_line()
                .ok_or(FrozenError::RecipeOutOfRange)?;
            let d = *x - origin;
            let v = xdot - translation(vel, i);
            let a = translation(acc, i);
            let w = omega(i);
            if let Some(spin) = spin {
                // Only the component about the moving axis changes
                // longitude. The plane may also spin arbitrarily about
                // its own normal without changing the cut.
                let du = w.cross(axis);
                let ddu = alpha(i).cross(axis) + w.cross(du);
                let mut spin_rate = 0.;
                let mut spin_acc = 0.;
                for (j, arm, derivative) in spin.axes(axis, du, omega) {
                    spin_rate += arm.dot(omega(j));
                    spin_acc += derivative.dot(omega(j)) + arm.dot(alpha(j));
                }
                let rate = axis.cross(du) + axis * spin_rate;
                let accel = axis.cross(ddu) + du * spin_rate + axis * spin_acc;
                gradient.dot(a + accel.cross(d) + rate.cross(v * 2. - rate.cross(d)))
            } else {
                // An axial station can slide along its rotating line.
                gradient.dot(a + alpha(i).cross(d) + w.cross(v * 2. - w.cross(d)))
            }
        }
    };
    Ok(ConstraintRow { gradient, rhs })
}

/// Evaluate a frozen plan against its capture-time B-rep with **first- and
/// second-order** analytic sensitivities.
///
/// `brep` must be the capture-time B-rep, exactly as for
/// [`crate::evaluate_with_sensitivity`] (the same signature and anchor checks
/// hold). The first-order path is identical to that function; the addition is
/// the per-node acceleration `ẍ` (see the module docs for the kinematics).
/// Supports analytic quadrics, tori, bilinear surfaces and polynomial
/// or rational spline patches on smooth branches with fixed knots or
/// moving simple interior knots of degree at least three.
pub fn evaluate_with_second_derivative(
    brep: &BRepSolid,
    plan: &FrozenPlan,
    seeding: &SecondOrderSeeding,
) -> Result<SeamMeshSecond, DiffError> {
    let ci = checked_index(brep, plan)?;
    let topo = &brep.topology;
    let ctx = incidence_context(brep, &ci.faces);
    let vel = &seeding.velocity;
    let acc = &seeding.acceleration;

    // Lift each referenced face surface once to the nested-dual scalar with
    // both seedings applied — shared by every sample on the face.
    let mut lifted: HashMap<u32, DualSurface2> = HashMap::new();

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

    let mut positions = Vec::with_capacity(plan.nodes.len());
    let mut velocities = Vec::with_capacity(plan.nodes.len());
    let mut accelerations = Vec::with_capacity(plan.nodes.len());

    let axial = crate::band::AxialFrame::new(brep);
    for (i, recipe) in plan.nodes.iter().enumerate() {
        match *recipe {
            NodeRecipe::Ruling { .. } | NodeRecipe::DiskCenter { .. } | NodeRecipe::CylinderFan { .. } => {
                positions.push(plan.base_positions[i]);
                velocities.push(Vec3::zeros());
                accelerations.push(Vec3::zeros());
            }
            NodeRecipe::TopoVertex { .. } | NodeRecipe::PartialRim { .. } => {
                let (vid, x, station) = recipe.vertex_sample(brep, &ci)?;
                anchor_check(i, &x, &plan.base_positions[i])?;
                let incident = vertex_incident_surfaces(brep, &ctx, vid, &x);
                let rows = assemble_vertex_rows(brep, vid, station, plan.line_prism, &incident, vel, &x)?;
                let rows1: Vec<_> = rows.iter().map(|(_, row)| *row).collect();
                let xdot = solve_vertex_velocity(&rows1)?;
                let rows2 = rows
                    .into_iter()
                    .map(|(source, row)| {
                        acceleration_row(brep, source, row.gradient, seeding, &x, xdot)
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                let xddot = solve_vertex_velocity(&rows2)?;
                positions.push(x);
                velocities.push(xdot);
                accelerations.push(xddot);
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
                let uv = Point2::new(u, v);
                if let std::collections::hash_map::Entry::Vacant(e) = lifted.entry(face) {
                    let surface = brep.geometry.surfaces[surface_index].as_ref();
                    e.insert(lift_surface_second(
                        surface,
                        vel.get(surface_index),
                        acc.get(surface_index),
                    )?);
                }
                let (p, mut vx, mut ax) = lifted[&face].evaluate_with_acceleration(uv);
                if let NodeRecipe::AxialTorus { uv, fraction, .. } = *recipe {
                    let motion = axial.as_ref()
                        .ok_or(vcad_kernel_tessellate::frozen::FrozenError::RecipeOutOfRange)?
                        .at(uv, fraction);
                    ax += motion.second(vel, acc);
                    vx += motion.velocity(vel);
                }
                if let NodeRecipe::TangentBand(band) = *recipe {
                    let motion = crate::band::Motion::new(brep, &ci, band, p)?;
                    ax += motion.second(vel, acc, vx);
                    vx += motion.velocity(vel);
                }
                anchor_check(i, &p, &plan.base_positions[i])?;
                positions.push(p);
                velocities.push(vx);
                accelerations.push(ax);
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
                let mut rows1 = vec![
                    constraint_row(sa, vel.get(sidx_a), &x)?,
                    constraint_row(sb, vel.get(sidx_b), &x)?,
                ];
                if let Some((_, row)) = crate::seam::rim_row(brep, sidx_a, sidx_b, vel, &x) {
                    rows1.push(row);
                }
                let xdot = solve_vertex_velocity(&rows1)?;
                let mut rows2 = vec![
                    constraint_row_2(sa, vel.get(sidx_a), acc.get(sidx_a), &x, &xdot)?,
                    constraint_row_2(sb, vel.get(sidx_b), acc.get(sidx_b), &x, &xdot)?,
                ];
                rows2.push(boundary_row(brep, [sidx_a, sidx_b], seeding, x, xdot)?);
                let xddot = solve_vertex_velocity(&rows2)?;
                positions.push(x);
                velocities.push(xdot);
                accelerations.push(xddot);
            }
        }
    }

    for sample in plan.rim_samples() {
        let s = sample?;
        let (idx, wall) = crate::rim::support(brep, &ci, s)?;
        let (x, v, a) = crate::rim::second(
            s,
            wall,
            [vel.get(idx), acc.get(idx)],
            s.ends
                .map(|i| (positions[i], velocities[i], accelerations[i])),
        )?;
        anchor_check(s.node, &x, &plan.base_positions[s.node])?;
        positions[s.node] = x;
        velocities[s.node] = v;
        accelerations[s.node] = a;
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
        crate::slide::second(
            ray,
            plan,
            surface,
            patch,
            &mut velocities,
            &mut accelerations,
        )?;
    }
    for ray in plan.cone_rays() {
        use tang::Dual;
        let s = ray?;
        let pack = |x, v, a| Dual::new(Dual::new(x, v), Dual::new(v, a));
        let q = s.point(s.inputs.map(|i| {
            let (p, v, a) = (positions[i], velocities[i], accelerations[i]);
            tang::Point3::new(
                pack(p.x, v.x, a.x),
                pack(p.y, v.y, a.y),
                pack(p.z, v.z, a.z),
            )
        }));
        let x = Point3::new(q.x.real.real, q.y.real.real, q.z.real.real);
        anchor_check(s.node, &x, &plan.base_positions[s.node])?;
        positions[s.node] = x;
        velocities[s.node] = Vec3::new(q.x.real.dual, q.y.real.dual, q.z.real.dual);
        accelerations[s.node] = Vec3::new(q.x.dual.dual, q.y.dual.dual, q.z.dual.dual);
    }
    for sample in plan.rulings() {
        let (i, a, b, t) = sample?;
        positions[i] = positions[a] + (positions[b] - positions[a]) * t;
        velocities[i] = velocities[a] * (1.0 - t) + velocities[b] * t;
        accelerations[i] = accelerations[a] * (1.0 - t) + accelerations[b] * t;
    }
    for sample in plan.disk_centers() {
        use vcad_kernel_tessellate::frozen::{disk_mean, disk_mean_vector};
        let (i, rim) = sample?;
        positions[i] = disk_mean(rim, &positions);
        velocities[i] = disk_mean_vector(rim, &velocities);
        accelerations[i] = disk_mean_vector(rim, &accelerations);
    }
    for sample in plan.cylinder_fans() {
        use vcad_kernel_tessellate::frozen::{disk_mean, disk_mean_vector};
        let (i, slot, rim) = sample?;
        let (idx, wall) = crate::fan::support(brep, &ci, slot)?;
        let (p, v, a) = crate::fan::second(
            wall, [vel.get(idx), acc.get(idx)], disk_mean(rim, &positions),
            disk_mean_vector(rim, &velocities), disk_mean_vector(rim, &accelerations),
        )?;
        anchor_check(i, &p, &plan.base_positions[i])?;
        positions[i] = p;
        velocities[i] = v;
        accelerations[i] = a;
    }
    Ok(SeamMeshSecond {
        positions,
        velocities,
        accelerations,
        triangles: plan.triangles.clone(),
        recipes: plan.nodes.clone(),
    })
}

/// Volume, `dV/dθ`, and `d²V/dθ²` of a second-order seam mesh, in one pass of
/// the shared generic integral over `Dual<Dual<f64>>`.
///
/// Each node coordinate is packed as `((x, ẋ), (ẋ, ẍ))` — the standard
/// nested-dual seeding of a scalar function of one variable — so the returned
/// triple is `(V, dV/dθ, d²V/dθ²)` read off the value, first-tangent, and
/// second-tangent slots. The result is **exact** for the frozen mesh: both
/// the `∂²V/∂x²:ẋẋ` position-curvature term and the `∂V/∂x·ẍ`
/// node-acceleration term are carried (see the module docs).
pub fn volume_with_second_derivative(seam: &SeamMeshSecond) -> (f64, f64, f64) {
    type Dd = Dual<Dual<f64>>;
    let pack = |x: f64, v: f64, a: f64| -> Dd { Dual::new(Dual::new(x, v), Dual::new(v, a)) };
    let pts: Vec<tang::Point3<Dd>> = seam
        .positions
        .iter()
        .zip(&seam.velocities)
        .zip(&seam.accelerations)
        .map(|((p, v), a)| {
            tang::Point3::new(
                pack(p.x, v.x, a.x),
                pack(p.y, v.y, a.y),
                pack(p.z, v.z, a.z),
            )
        })
        .collect();
    let vol = mesh_volume(&pts, &seam.triangles);
    (vol.real.real, vol.real.dual, vol.dual.dual)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `Dual<Dual<f64>>` satisfies `tang::Scalar`, and the nested-dual seeding
    /// recovers `f`, `f'`, `f''` of a scalar polynomial — the on-ramp probe.
    #[test]
    fn nested_dual_recovers_second_derivative() {
        type Dd = Dual<Dual<f64>>;
        // f(θ) = θ³ at θ = 2, with θ seeded as the variable.
        let theta = 2.0;
        let seed: Dd = Dual::new(Dual::new(theta, 1.0), Dual::new(1.0, 0.0));
        let f = seed * seed * seed;
        assert!((f.real.real - 8.0).abs() < 1e-12); // 2³
        assert!((f.real.dual - 12.0).abs() < 1e-12); // 3·2²
        assert!((f.dual.dual - 12.0).abs() < 1e-12); // 6·2
    }
}
