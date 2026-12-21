//! Differentiation of an all-edge rectangular box fillet. The input is a
//! cube with rigid placements before or after a single fillet. The local
//! variables are three lengths, center velocity, spatial angular velocity
//! and rolling radius. Every combination preserves tangency in the open
//! interval certified by the history.
mod replay;
use super::{
    history::RecordedBuild,
    linear::{Linearization, Value},
    traversal::Traversal,
    NodeOp, Program,
};
use solidgrad_brep::BRepSolid;
use solidgrad_diff::{
    evaluate_with_pullback, evaluate_with_sensitivity, DiffError, ParamSeeding, SurfaceCotangent,
    SurfaceSeed,
};
use solidgrad_fillet::history::{FaceRef, Generator, HistoryError};
use solidgrad_geom::{CylinderSurface, Plane, SphereSurface};
use solidgrad_math::{Transform, Vec3};
use solidgrad_tessellate::{
    frozen::{capture_plan, FrozenPlan},
    TessellationParams,
};
use std::collections::BTreeMap;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum FilletError {
    #[error("unverified box fillet: {0:?}")]
    History(HistoryError),
    #[error("unsupported box placement or scalar expression at node {0}")]
    UnsupportedNode(usize),
    #[error("stock and rounded surface frames disagree")]
    Frame,
    #[error("fillet trial belongs to a different program or node")]
    ForeignCapture,
    #[error("fillet settings, topology or mesh layout changed")]
    ChangedLayout,
    #[error("fillet trim or generating walls changed")]
    ChangedGenerator,
    #[error("fillet material correspondence changed at sample {0}")]
    ChangedSample(usize),
    #[error("invalid tessellation dimensions")]
    Resolution,
    #[error("expected {expected} parameter rates, got {got}")]
    Direction { expected: usize, got: usize },
    #[error("non-finite fillet motion or cotangent")]
    NonFinite,
    #[error(transparent)]
    Solve(#[from] DiffError),
}

type Result<T> = std::result::Result<T, FilletError>;

fn vector([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}
fn components(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}
fn finite(v: Vec3) -> bool {
    components(v).into_iter().all(f64::is_finite)
}

// Columns of a rotation, or angular velocities per authored Euler angle.
#[derive(Clone, Copy)]
struct Columns([Vec3; 3]);
impl Columns {
    fn apply(self, v: Vec3) -> Vec3 {
        let [x, y, z] = self.0;
        x * v.x + y * v.y + z * v.z
    }
    fn transpose(self, v: Vec3) -> Vec3 {
        vector(self.0.map(|axis| axis.dot(v)))
    }
}

#[derive(Clone, Copy)]
enum Op {
    Box([Value; 3]),
    Shift([Value; 3]),
    Turn {
        angles: [Value; 3],
        rotation: Columns,
        axes: Columns,
        center: Vec3,
    },
    Round(Value),
}

#[derive(Clone, Copy, Default)]
struct Motion {
    size: [f64; 3],
    center: Vec3,
    omega: Vec3,
    radius: f64,
}

impl Motion {
    fn bound(&self) -> f64 {
        self.size
            .into_iter()
            .chain(components(self.center))
            .chain(components(self.omega))
            .map(f64::abs)
            .sum::<f64>()
            + self.radius.abs()
    }
}

#[derive(Clone, Copy)]
struct Wall {
    // Signed axis of the original primitive, before any placement.
    side: usize,
    normal: Vec3,
}

#[derive(Clone, Copy)]
enum Support {
    Plane([Wall; 1]),
    Strip([Wall; 2]),
    Corner([Wall; 3]),
}

struct Patch {
    support: Support,
    arm: Vec3,
}

impl Patch {
    fn walls(&self) -> &[Wall] {
        match &self.support {
            Support::Plane(w) => w,
            Support::Strip(w) => w,
            Support::Corner(w) => w,
        }
    }

    // Frozen plane projection discards tangential slide and normal spin.
    // Strips and spheres have material frames and retain all six rates.
    // This projection is self-adjoint.
    fn project(&self, v: Vec3, omega: Vec3) -> (Vec3, Vec3) {
        if let Support::Plane([Wall { normal: n, .. }]) = self.support {
            (n * v.dot(n), omega - n * omega.dot(n))
        } else {
            (v, omega)
        }
    }

    fn seed(&self, i: usize, m: Motion, out: &mut ParamSeeding) -> Result<()> {
        let mut v = m.center + m.omega.cross(self.arm);
        let inset = match self.support {
            Support::Plane(_) => 0.,
            Support::Strip(_) => {
                out.seed(i, SurfaceSeed::CylinderRadius { rate: m.radius });
                m.radius
            }
            Support::Corner(_) => {
                out.seed(i, SurfaceSeed::SphereRadius { rate: m.radius });
                m.radius
            }
        };
        for w in self.walls() {
            v += w.normal * (0.5 * m.size[w.side / 2] - inset);
        }
        let (velocity, angular_velocity) = self.project(v, m.omega);
        if !finite(velocity) || !finite(angular_velocity) {
            return Err(FilletError::NonFinite);
        }
        out.seed(i, SurfaceSeed::Translate { velocity });
        out.seed(i, SurfaceSeed::Rotate { angular_velocity });
        Ok(())
    }

    fn transpose(&self, c: &SurfaceCotangent, m: &mut Motion) {
        let (force, torque) = self.project(c.translate, c.rotate);
        m.center += force;
        m.omega += torque + self.arm.cross(force);
        let mut radial = c.radius;
        for w in self.walls() {
            let load = w.normal.dot(force);
            m.size[w.side / 2] += 0.5 * load;
            radial -= load;
        }
        if !matches!(self.support, Support::Plane(_)) {
            m.radius += radial;
        }
    }
}

/// Frozen position observation tied to the single build that supplied
/// the generating faces. Separate from the legacy per-parameter seeder.
pub struct FilletGraph<'a> {
    program: &'a Program,
    output: usize,
    params: TessellationParams,
    graph: Traversal<Op>,
    body: &'a BRepSolid,
    patches: Vec<Patch>,
    plan: FrozenPlan,
}

impl RecordedBuild<'_> {
    /// Bind one rectangular roundover and capture its positions. A new
    /// evaluation, even at identical dimensions, requires its own binding.
    pub fn fillet_graph(
        &self,
        output: usize,
        params: &TessellationParams,
    ) -> Result<FilletGraph<'_>> {
        // A rigid placement clones the topology and transforms the surface
        // frames in place. Follow only those edges back to the record owner.
        // In particular, never skip a scale or a second fillet.
        if !self.program.is_reachable(output) {
            return Err(FilletError::History(HistoryError::Unsupported));
        }
        let mut round = output;
        while let Some(NodeOp::Translate { target, .. } | NodeOp::Rotate { target, .. }) =
            self.program.spec().nodes.get(round)
        {
            round = *target;
        }
        let history = self.box_fillet(round).map_err(FilletError::History)?;
        if params.circle_segments < 3 || params.height_segments == 0 {
            return Err(FilletError::Resolution);
        }
        let mut scalars = Linearization::shared(self.theta.len());
        let mut nodes = Vec::new();
        let mut center = Vec3::default();
        let mut cube = None;
        let mut stock = None;
        let mut after_round: Option<Columns> = None;
        for (i, node) in self.ancestors(output) {
            let mut bind = |e| {
                scalars
                    .expr(e, &self.theta)
                    .ok_or(FilletError::UnsupportedNode(i))
            };
            let op = match node {
                NodeOp::Cube { sx, sy, sz } => {
                    let size = [bind(sx)?, bind(sy)?, bind(sz)?];
                    center = vector(size.map(|s| s.value)) * 0.5;
                    cube = self.solids()[i].as_brep();
                    Op::Box(size)
                }
                NodeOp::Translate { x, y, z, .. } => {
                    let offset = [bind(x)?, bind(y)?, bind(z)?];
                    center += vector(offset.map(|s| s.value));
                    Op::Shift(offset)
                }
                NodeOp::Rotate {
                    x_deg,
                    y_deg,
                    z_deg,
                    ..
                } => {
                    let angles = [bind(x_deg)?, bind(y_deg)?, bind(z_deg)?];
                    let [x, y, z] = angles.map(|a| a.value.to_radians());
                    let rx = Transform::rotation_x(x);
                    let r = rx
                        .then(&Transform::rotation_y(y))
                        .then(&Transform::rotation_z(z));
                    let rotation =
                        Columns([Vec3::x(), Vec3::y(), Vec3::z()].map(|n| r.apply_vec(&n)));
                    // Spatial angular columns of Rx Ry Rz in radians per degree.
                    let axes = Columns(
                        [Vec3::x(), rx.apply_vec(&Vec3::y()), rotation.0[2]]
                            .map(|axis| axis * 1_f64.to_radians()),
                    );
                    center = rotation.apply(center);
                    if i > round {
                        // The record's generating planes belong to the stock
                        // at the fillet. Rotate their normals into the final
                        // frame. The graph already carries the angular rates.
                        after_round = Some(match after_round {
                            Some(previous) => Columns(previous.0.map(|axis| rotation.apply(axis))),
                            None => rotation,
                        });
                    }
                    Op::Turn {
                        angles,
                        rotation,
                        axes,
                        center,
                    }
                }
                NodeOp::Fillet { target, radius } if i == round => {
                    stock = self.solids()[*target].as_brep();
                    Op::Round(bind(radius)?)
                }
                _ => return Err(FilletError::UnsupportedNode(i)),
            };
            nodes.push((i, op));
        }
        scalars.finish();
        if !scalars.finite() || !finite(center) {
            return Err(FilletError::NonFinite);
        }
        let graph = Traversal {
            nodes,
            scalars,
            params: self.theta.len(),
        };
        let cube = cube.ok_or(FilletError::Frame)?;
        let stock = stock.ok_or(FilletError::Frame)?;
        let body = self.solids()[output].as_brep().ok_or(FilletError::Frame)?;
        // Rigid placements preserve face keys. Only the original cube
        // assigns a dimension to a wall. No search among output surfaces.
        let wall = |key: FaceRef| -> Result<Wall> {
            let normal = |solid: &BRepSolid| -> Result<Vec3> {
                let face = solid
                    .topology
                    .faces
                    .get(key.key())
                    .ok_or(FilletError::Frame)?;
                let p = solid.geometry.surfaces[face.surface_index]
                    .as_any()
                    .downcast_ref::<Plane>()
                    .ok_or(FilletError::Frame)?;
                Ok(*p.normal_dir.as_ref())
            };
            let local = normal(cube)?;
            let axis = [Vec3::x(), Vec3::y(), Vec3::z()]
                .into_iter()
                .position(|a| local == a || local == -a)
                .ok_or(FilletError::Frame)?;
            let n = normal(stock)?;
            Ok(Wall {
                side: 2 * axis + usize::from(components(local)[axis] > 0.),
                normal: after_round.map_or(n, |r| r.apply(n)),
            })
        };
        let mut patches: Vec<_> = (0..body.geometry.surfaces.len()).map(|_| None).collect();
        for patch in history.patches() {
            let i = body.topology.faces[patch.output.key()].surface_index;
            let surface = body.geometry.surfaces[i].as_any();
            let (support, origin) = match patch.generator {
                Generator::Wall(a) => (
                    Support::Plane([wall(a)?]),
                    surface
                        .downcast_ref::<Plane>()
                        .ok_or(FilletError::Frame)?
                        .origin,
                ),
                Generator::Strip { walls: [a, b], .. } => {
                    // History verified this center at the offset midpoint
                    // of the ordered endpoints. About the box center the
                    // axial length changes at opposite ends cancel.
                    (
                        Support::Strip([wall(a)?, wall(b)?]),
                        surface
                            .downcast_ref::<CylinderSurface>()
                            .ok_or(FilletError::Frame)?
                            .center,
                    )
                }
                Generator::Corner {
                    walls: [a, b, c], ..
                } => (
                    Support::Corner([wall(a)?, wall(b)?, wall(c)?]),
                    surface
                        .downcast_ref::<SphereSurface>()
                        .ok_or(FilletError::Frame)?
                        .center,
                ),
            };
            patches[i] = Some(Patch {
                support,
                arm: origin.coords() - center,
            });
        }
        let patches = patches
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or(FilletError::Frame)?;
        let plan = capture_plan(body, params).map_err(DiffError::from)?;
        Ok(FilletGraph {
            program: self.program,
            output,
            params: *params,
            graph,
            body,
            patches,
            plan,
        })
    }
}

impl FilletGraph<'_> {
    pub fn plan(&self) -> &FrozenPlan {
        &self.plan
    }

    /// Surface rates in the exact gauge used by the frozen plan.
    pub fn surface_motion(&self, direction: &[f64]) -> Result<ParamSeeding> {
        let g = &self.graph;
        if direction.len() != g.params {
            return Err(FilletError::Direction {
                expected: g.params,
                got: direction.len(),
            });
        }
        let rates = g.scalars.forward(direction);
        if !rates.iter().all(|x| x.is_finite()) {
            return Err(FilletError::NonFinite);
        }
        let rate = |v: Value| rates[v.slot];
        let mut m = Motion::default();
        for op in g.forward_ops() {
            match op {
                Op::Box(size) => {
                    m.size = size.map(rate);
                    m.center = vector(m.size) * 0.5;
                }
                Op::Shift(offset) => m.center += vector(offset.map(rate)),
                Op::Turn {
                    angles,
                    rotation,
                    axes,
                    center,
                } => {
                    let omega = axes.apply(vector(angles.map(rate)));
                    m.center = rotation.apply(m.center) + omega.cross(center);
                    m.omega = rotation.apply(m.omega) + omega;
                }
                Op::Round(radius) => m.radius = rate(radius),
            }
        }
        if !m.bound().is_finite() {
            return Err(FilletError::NonFinite);
        }
        let mut seeds = ParamSeeding::new();
        for (i, patch) in self.patches.iter().enumerate() {
            patch.seed(i, m, &mut seeds)?;
        }
        Ok(seeds)
    }

    /// Velocity of every frozen position in the supplied direction.
    pub fn jvp(&self, direction: &[f64]) -> Result<Vec<Vec3>> {
        let rates = self.surface_motion(direction)?;
        let result = evaluate_with_sensitivity(self.body, &self.plan, &rates)?;
        if !result.velocities.iter().all(|&v| finite(v)) {
            return Err(FilletError::NonFinite);
        }
        Ok(result.velocities)
    }

    fn project(&self, cots: &BTreeMap<usize, SurfaceCotangent>) -> Motion {
        let mut result = Motion::default();
        for (&i, c) in cots {
            self.patches[i].transpose(c, &mut result);
        }
        result
    }

    /// Transpose the full mesh loss once. Check every dropped constraint
    /// over the ten independent local inputs before accumulating the loss
    /// into possibly repeated scalar parameters.
    pub fn vjp(&self, weights: &[Vec3]) -> Result<Vec<f64>> {
        if !weights.iter().all(|&v| finite(v)) {
            return Err(FilletError::NonFinite);
        }
        let pb = evaluate_with_pullback(self.body, &self.plan, weights)?;
        let mut g = pb.project_checked(|c| self.project(c), Motion::bound)?;
        let mut seeds = Vec::new();
        for (_, op) in self.graph.reverse_ops() {
            if !g.bound().is_finite() {
                return Err(FilletError::NonFinite);
            }
            match op {
                Op::Round(radius) => seeds.push((radius, g.radius)),
                Op::Turn {
                    angles,
                    rotation,
                    axes,
                    center,
                } => {
                    let angle_loads = axes.transpose(g.omega + center.cross(g.center));
                    seeds.extend(angles.into_iter().zip(components(angle_loads)));
                    g.center = rotation.transpose(g.center);
                    g.omega = rotation.transpose(g.omega);
                }
                Op::Shift(offset) => seeds.extend(offset.into_iter().zip(components(g.center))),
                Op::Box(size) => seeds.extend(
                    size.into_iter()
                        .zip(components(vector(g.size) + g.center * 0.5)),
                ),
            }
        }
        if !seeds.iter().all(|(_, s)| s.is_finite()) {
            return Err(FilletError::NonFinite);
        }
        let gradient = self.graph.scalars.reverse(&seeds);
        if !gradient.iter().all(|x| x.is_finite()) {
            return Err(FilletError::NonFinite);
        }
        Ok(gradient)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Program;

    #[test]
    fn reject_a_bad_corner_frame_before_zero_loss_can_cancel_it() {
        let p = Program::from_json(include_str!("../../tests/fixtures/fillet_all.json")).unwrap();
        let build = p.build_with_history(&[10., 1.5]).unwrap();
        let mut graph = build
            .fillet_graph(
                1,
                &TessellationParams {
                    circle_segments: 24,
                    height_segments: 2,
                    ..Default::default()
                },
            )
            .unwrap();
        let zeros = vec![Vec3::default(); graph.plan.nodes.len()];
        assert_eq!(graph.vjp(&zeros).unwrap(), [0., 0.]);
        let mut count = 0;
        for i in 0..graph.patches.len() {
            if !matches!(graph.patches[i].support, Support::Corner(_)) {
                continue;
            }
            let saved = graph.patches[i].support;
            if let Support::Corner(w) = &mut graph.patches[i].support {
                w[0].side = w[1].side;
            }
            assert!(matches!(
                graph.vjp(&zeros),
                Err(FilletError::Solve(
                    DiffError::InconsistentConstraints { .. }
                ))
            ));
            graph.patches[i].support = saved;
            count += 1;
        }
        assert_eq!(count, 8);
    }
}
