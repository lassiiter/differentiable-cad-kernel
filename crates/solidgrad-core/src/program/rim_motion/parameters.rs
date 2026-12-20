//! Bind an individual rim to a plate cap and a placed cylinder. The
//! parameter order is the program's. Shared traversal across observations
//! belongs to the graph evaluator, outside this local adapter.
use super::{HistoryError, RecordedBuild, RimError, RimMotion, RimRule};
use crate::program::linear::{Linearization, Value};
use crate::{Expr, NodeOp};
use solidgrad::solidgrad_booleans::history::{Rim, Space};
use solidgrad_math::{Point3, Vec3};
use solidgrad_topo::VertexId;
use tang::Scalar;

type Result<T> = std::result::Result<T, RimError>;

/// Local map from authored parameter rates to one rim's final stations.
pub struct ParameterRim<'a> {
    rule: &'a RimRule<'a>,
    params: usize,
    map: Linearization,
    cap_z: Value,
    tool: [Value; 3],
    radius: Value,
    spin: Value,
}

pub(super) fn scalar(
    map: &mut Linearization,
    theta: &[f64],
    node: usize,
    e: &Expr,
) -> Result<Value> {
    map.expr(e, theta)
        .ok_or(RimError::UnsupportedExpression(node))
}

// A variable tilt at zero still has an unsupported derivative. Refuse
// that placement even if the current dimensions give a valid through-cut.
pub(super) fn axial(x: &Expr, y: &Expr) -> bool {
    matches!(
        (x, y),
        (Expr::Const { value: 0. }, Expr::Const { value: 0. })
    )
}

impl RecordedBuild<'_> {
    /// Bind only to the evaluation that recorded the original cut. A
    /// rebuild at identical parameter values has different face identities.
    pub fn bind_rim<'a>(&self, rule: &'a RimRule<'a>) -> Result<ParameterRim<'a>> {
        let rim = rule.rim();
        if !self.cut(rim.created_at).is_ok_and(|cut| {
            cut.rims()
                .iter()
                .any(|r| r.wall == rim.original.wall && r.cap == rim.original.cap)
        }) {
            return Err(RimError::StaleBuild);
        }
        let mut map = Linearization::new(self.theta.len());
        let cap_z = self.cap_height(rule, &mut map)?;
        let (_, cutter) = rule.inputs();
        let nodes = &self.program.spec().nodes;
        let NodeOp::Cylinder { radius, .. } = &nodes[cutter.base] else {
            return Err(RimError::UnsupportedNode(cutter.base));
        };
        let radius = scalar(&mut map, &self.theta, cutter.base, radius)?;
        let mut chain = Vec::new();
        let mut node = cutter.operand;
        while node != cutter.base {
            chain.push(node);
            node = match nodes[node] {
                NodeOp::Translate { target, .. } | NodeOp::Rotate { target, .. } => target,
                _ => return Err(RimError::UnsupportedNode(node)),
            };
        }
        let mut tool = [Value::constant(0.); 3];
        let mut spin = Value::constant(0.);
        for i in chain.into_iter().rev() {
            match &nodes[i] {
                NodeOp::Translate { x, y, z, .. } => {
                    for (axis, e) in tool.iter_mut().zip([x, y, z]) {
                        let delta = scalar(&mut map, &self.theta, i, e)?;
                        *axis = map.add(*axis, delta);
                    }
                }
                NodeOp::Rotate {
                    x_deg,
                    y_deg,
                    z_deg,
                    ..
                } if axial(x_deg, y_deg) => {
                    let degrees = scalar(&mut map, &self.theta, i, z_deg)?;
                    let angle = map.mul(degrees, Value::constant(1_f64.to_radians()));
                    // Rotation after translation moves the cylinder axis
                    // as well as the material direction on the wall.
                    let c = map.unary(angle, |d| d.cos());
                    let s = map.unary(angle, |d| d.sin());
                    let [x, y, _] = tool;
                    let (cx, sy) = (map.mul(c, x), map.mul(s, y));
                    let (sx, cy) = (map.mul(s, x), map.mul(c, y));
                    tool[0] = map.sub(cx, sy);
                    tool[1] = map.add(sx, cy);
                    spin = map.add(spin, angle);
                }
                _ => return Err(RimError::UnsupportedNode(i)),
            }
        }
        if !map.finite() || !spin.value.is_finite() {
            return Err(RimError::NonFinite);
        }
        let center = Point3::new(tool[0].value, tool[1].value, tool[2].value);
        if !((center - rule.cylinder.center).norm() <= Rim::POSITION_TOLERANCE
            && (radius.value - rule.cylinder.radius).abs() <= Rim::POSITION_TOLERANCE
            && (cap_z.value - rule.plane.origin.z).abs() <= Rim::POSITION_TOLERANCE)
        {
            return Err(HistoryError::IncompleteLineage.into());
        }
        Ok(ParameterRim {
            rule,
            params: self.theta.len(),
            map,
            cap_z,
            tool,
            radius,
            spin,
        })
    }

    fn cap_height(&self, rule: &RimRule<'_>, map: &mut Linearization) -> Result<Value> {
        // Follow each inherited cap through the operation that copied it.
        let mut node = rule.rim().created_at;
        let mut cap = rule.rim().original.cap;
        let mut node = loop {
            let source = self
                .cut(node)?
                .origin(cap)
                .ok_or(HistoryError::IncompleteLineage)?
                .source;
            if source.space() != Space::Stock {
                return Err(HistoryError::IncompleteLineage.into());
            }
            let input = self.input(node, source)?;
            let Some(parent) = input.previous else {
                break input.operand;
            };
            if input.base != input.operand {
                return Err(RimError::UnsupportedNode(input.operand));
            }
            cap = parent;
            node = input.base;
        };
        // The cube is anchored at z=0. An axial placement preserves its
        // outward normals. Only the upper face carries the height rate.
        let mut shifts = Vec::new();
        let mut z = loop {
            match &self.program.spec().nodes[node] {
                NodeOp::Cube { sz, .. } => {
                    break if rule.plane.normal_dir.z > 0. {
                        scalar(map, &self.theta, node, sz)?
                    } else {
                        Value::constant(0.)
                    };
                }
                NodeOp::Translate { target, z, .. } => {
                    shifts.push((node, z));
                    node = *target;
                }
                NodeOp::Rotate {
                    target,
                    x_deg,
                    y_deg,
                    ..
                } if axial(x_deg, y_deg) => node = *target,
                _ => return Err(RimError::UnsupportedNode(node)),
            }
        };
        for (i, e) in shifts.into_iter().rev() {
            let dz = scalar(map, &self.theta, i, e)?;
            z = map.add(z, dz);
        }
        Ok(z)
    }
}

pub(super) fn check_direction(direction: &[f64], expected: usize) -> Result<()> {
    if direction.len() != expected {
        return Err(RimError::DirectionLength {
            expected,
            got: direction.len(),
        });
    }
    if !direction.iter().all(|x| x.is_finite()) {
        return Err(RimError::NonFinite);
    }
    Ok(())
}

impl ParameterRim<'_> {
    /// Station velocities in the same order as the bound local rule.
    pub fn jvp(&self, direction: &[f64]) -> Result<Vec<Vec3>> {
        check_direction(direction, self.params)?;
        let rates = self.map.forward(direction);
        let [x, y, z] = self.tool.map(|a| rates[a.slot]);
        self.rule.jvp(RimMotion {
            plane: Vec3::z() * rates[self.cap_z.slot],
            tool: Vec3::new(x, y, z),
            radius: rates[self.radius.slot],
            spin: rates[self.spin.slot],
        })
    }

    /// Preserve seam admissibility separately from the loss. A parameter
    /// can appear in several rotations with canceling coefficients.
    pub fn vjp(&self, weights: &[Vec3]) -> Result<ParameterPullback<'_>> {
        let local = self.rule.vjp(weights)?;
        let g = local.coefficients;
        let [x, y, z] = self.tool;
        let seeds = [
            (self.cap_z, g.plane.z),
            (x, g.tool.x),
            (y, g.tool.y),
            (z, g.tool.z),
            (self.radius, g.radius),
            (self.spin, g.spin),
        ];
        ParameterPullback::new(&self.map, &seeds, local.coincident.map(|v| (v, self.spin)))
    }
}

/// The objective is transposed once. A welded seam with a variable angle
/// also needs an input-motion check, independent of the objective.
pub struct ParameterPullback<'a> {
    gradient: Vec<f64>,
    map: &'a Linearization,
    constraints: Vec<(VertexId, Value)>,
}

impl<'a> ParameterPullback<'a> {
    pub(super) fn new(
        map: &'a Linearization,
        seeds: &[(Value, f64)],
        constraints: impl IntoIterator<Item = (VertexId, Value)>,
    ) -> Result<Self> {
        if !seeds.iter().all(|(_, g)| g.is_finite()) {
            return Err(RimError::NonFinite);
        }
        let gradient = map.reverse(seeds);
        if !gradient.iter().all(|x| x.is_finite()) {
            return Err(RimError::NonFinite);
        }
        let constraints = constraints
            .into_iter()
            .filter(|(_, spin)| spin.slot != 0)
            .collect();
        Ok(Self {
            gradient,
            map,
            constraints,
        })
    }

    /// Only expose all partials if the seam is free or spin is structurally
    /// constant. Further cancellations can still pass a directional check.
    pub fn gradient(&self) -> Result<&[f64]> {
        if let Some(&(vertex, _)) = self.constraints.first() {
            return Err(RimError::RestrictedGradient(vertex));
        }
        Ok(&self.gradient)
    }

    /// Evaluate spin in forward order. Distributing the degree conversion
    /// over a subtraction can round a nonzero angular rate to zero, or
    /// reject a shared motion that cancels exactly in the authored graph.
    pub fn contract_checked(&self, direction: &[f64]) -> Result<f64> {
        check_direction(direction, self.gradient.len())?;
        if !self.constraints.is_empty() {
            let rates = self.map.forward(direction);
            for &(vertex, spin) in &self.constraints {
                let rate = rates[spin.slot];
                if !rate.is_finite() {
                    return Err(RimError::NonFinite);
                }
                if rate != 0. {
                    return Err(RimError::ConflictingSeam(vertex));
                }
            }
        }
        let value: f64 = self
            .gradient
            .iter()
            .zip(direction)
            .map(|(x, y)| x * y)
            .sum();
        value
            .is_finite()
            .then_some(value)
            .ok_or(RimError::NonFinite)
    }
}
