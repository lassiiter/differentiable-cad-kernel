//! Shared traversal for the rim position observation. Each reached program
//! node has one record. A cut owns its two new rims even if a later cut
//! copied those stations. All their vertex keys belong to the final solid.
use super::parameters::{axial, check_direction, scalar};
use super::{HistoryError, ParameterPullback, RecordedBuild, Rim, RimError, RimMotion, RimRule};
use crate::program::linear::{Linearization, Value};
use crate::NodeOp;
use solidgrad_math::{Point3, Vec3};

type Result<T> = std::result::Result<T, RimError>;

/// Only the components that affect through-cut positions. For stock these
/// are the lower and upper cap heights, for cutters the center and radius.
/// The angle is an independent scalar since its admissibility must survive
/// a zero objective gradient.
#[derive(Clone, Copy, Default)]
struct State {
    center: Vec3,
    radius: f64,
    caps: [f64; 2],
}

impl State {
    fn accumulate(&mut self, other: Self) {
        self.center += other.center;
        self.radius += other.radius;
        for (z, dz) in self.caps.iter_mut().zip(other.caps) {
            *z += dz;
        }
    }
    fn finite(self) -> bool {
        super::finite(self.center)
            && self.radius.is_finite()
            && self.caps.iter().all(|z| z.is_finite())
    }
}

#[derive(Clone, Copy)]
struct Rotation {
    sin: f64,
    cos: f64,
}

impl Rotation {
    fn apply(self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.cos * v.x - self.sin * v.y,
            self.sin * v.x + self.cos * v.y,
            v.z,
        )
    }
    fn transpose(self, v: Vec3) -> Vec3 {
        Self {
            sin: -self.sin,
            ..self
        }
        .apply(v)
    }
}

#[derive(Clone, Copy)]
enum Op {
    Stock {
        height: Value,
    },
    Cylinder {
        radius: Value,
    },
    ShiftPlate {
        source: usize,
        z: Value,
    },
    ShiftTool {
        source: usize,
        offset: [Value; 3],
    },
    TurnTool {
        source: usize,
        angle: Value,
        rotation: Rotation,
        arm: Vec3,
    },
    Difference {
        stock: usize,
        tool: usize,
        spin: Value,
        first: usize,
    },
}

#[derive(Clone, Copy)]
struct Support {
    state: State,
    // Present only on the cylindrical tool path.
    spin: Option<Value>,
}

/// A projection of one recorded evaluation onto all final through-cut rims.
/// A new evaluation must create its own graph, even at identical inputs.
pub struct RimGraph<'a> {
    rules: Vec<RimRule<'a>>,
    nodes: Vec<(usize, Op)>,
    params: usize,
    scalars: Linearization,
}

impl RecordedBuild<'_> {
    /// Compile the ancestor subgraph in validated program order. Each
    /// placement refers to an earlier record, never to a matched surface.
    pub fn rim_graph(&self, output: usize) -> Result<RimGraph<'_>> {
        let rules = self.rim_rules(output)?;
        let mut reached = vec![false; output + 1];
        reached[output] = true;
        for i in (0..=output).rev() {
            if reached[i] {
                for &parent in &self.program.parents[i] {
                    reached[parent] = true;
                }
            }
        }
        let mut indices = vec![0; output + 1];
        let mut scalars = Linearization::shared(self.theta.len());
        let mut nodes = Vec::new();
        let mut supports: Vec<Support> = Vec::new();
        let mut first = 0;
        let zero = Value::constant(0.);
        for (i, op) in self
            .program
            .spec()
            .nodes
            .iter()
            .enumerate()
            .take(output + 1)
        {
            if !reached[i] {
                continue;
            }
            let mut bind = |e| scalar(&mut scalars, &self.theta, i, e);
            let (record, support) = match op {
                NodeOp::Cube { sz, .. } => {
                    let height = bind(sz)?;
                    let state = State {
                        caps: [0., height.value],
                        ..State::default()
                    };
                    (Op::Stock { height }, Support { state, spin: None })
                }
                NodeOp::Cylinder { radius, .. } => {
                    let radius = bind(radius)?;
                    let state = State {
                        radius: radius.value,
                        ..State::default()
                    };
                    (
                        Op::Cylinder { radius },
                        Support {
                            state,
                            spin: Some(zero),
                        },
                    )
                }
                NodeOp::Translate { target, x, y, z } => {
                    let source = indices[*target];
                    let mut body = supports[source];
                    if body.spin.is_some() {
                        let offset = [bind(x)?, bind(y)?, bind(z)?];
                        body.state.center += vector(offset.map(|v| v.value));
                        (Op::ShiftTool { source, offset }, body)
                    } else {
                        let z = bind(z)?;
                        for h in &mut body.state.caps {
                            *h += z.value;
                        }
                        (Op::ShiftPlate { source, z }, body)
                    }
                }
                NodeOp::Rotate {
                    target,
                    x_deg,
                    y_deg,
                    z_deg,
                } if axial(x_deg, y_deg) => {
                    let source = indices[*target];
                    let mut body = supports[source];
                    if let Some(spin) = body.spin {
                        let degrees = bind(z_deg)?;
                        let angle = scalars.mul(degrees, Value::constant(1_f64.to_radians()));
                        let (sin, cos) = angle.value.sin_cos();
                        let rotation = Rotation { sin, cos };
                        body.state.center = rotation.apply(body.state.center);
                        let arm = Vec3::z().cross(body.state.center);
                        body.spin = Some(scalars.add(spin, angle));
                        (
                            Op::TurnTool {
                                source,
                                angle,
                                rotation,
                                arm,
                            },
                            body,
                        )
                    } else {
                        // Axial rotation leaves both cap heights unchanged.
                        (Op::ShiftPlate { source, z: zero }, body)
                    }
                }
                NodeOp::Difference { a, b } => {
                    let (stock, tool) = (indices[*a], indices[*b]);
                    let (plate, cutter) = (supports[stock], supports[tool]);
                    let spin = cutter.spin.ok_or(RimError::UnsupportedNode(i))?;
                    if plate.spin.is_some() {
                        return Err(RimError::UnsupportedNode(i));
                    }
                    for (j, height) in plate.state.caps.into_iter().enumerate() {
                        let rule = rules
                            .get(first + j)
                            .ok_or(HistoryError::IncompleteLineage)?;
                        let (p, t) = rule.inputs();
                        let c = cutter.state.center;
                        let center = Point3::new(c.x, c.y, c.z);
                        if !(rule.rim().created_at == i
                            && p.operand == *a
                            && t.operand == *b
                            && (rule.plane.origin.z - height).abs() <= Rim::POSITION_TOLERANCE
                            && (rule.cylinder.center - center).norm() <= Rim::POSITION_TOLERANCE
                            && (rule.cylinder.radius - cutter.state.radius).abs()
                                <= Rim::POSITION_TOLERANCE)
                        {
                            return Err(HistoryError::IncompleteLineage.into());
                        }
                    }
                    let record = Op::Difference {
                        stock,
                        tool,
                        spin,
                        first,
                    };
                    first += 2;
                    (record, plate)
                }
                _ => return Err(RimError::UnsupportedNode(i)),
            };
            if !support.state.finite() || support.spin.is_some_and(|v| !v.value.is_finite()) {
                return Err(RimError::NonFinite);
            }
            indices[i] = nodes.len();
            nodes.push((i, record));
            supports.push(support);
        }
        if first != rules.len() {
            return Err(HistoryError::IncompleteLineage.into());
        }
        scalars.finish();
        if !scalars.finite() {
            return Err(RimError::NonFinite);
        }
        Ok(RimGraph {
            nodes,
            scalars,
            rules,
            params: self.theta.len(),
        })
    }
}

fn vector([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

impl<'a> RimGraph<'a> {
    /// Order for the outer dimension of velocities and cotangents. The
    /// inner arrays follow the stations on each resolved rim.
    pub fn rules(&self) -> &[RimRule<'a>] {
        &self.rules
    }

    pub fn jvp(&self, direction: &[f64]) -> Result<Vec<Vec<Vec3>>> {
        check_direction(direction, self.params)?;
        let rates = self.scalars.forward(direction);
        let rate = |v: Value| rates[v.slot];
        let mut states: Vec<State> = Vec::with_capacity(self.nodes.len());
        let mut out = Vec::with_capacity(self.rules.len());
        for &(_id, op) in &self.nodes {
            #[cfg(feature = "architecture-trace")]
            crate::trace::GRAPH_FORWARD.lock().unwrap().push(_id);
            let state = match op {
                Op::Stock { height } => State {
                    caps: [0., rate(height)],
                    ..State::default()
                },
                Op::Cylinder { radius } => State {
                    radius: rate(radius),
                    ..State::default()
                },
                Op::ShiftPlate { source, z } => {
                    let mut s = states[source];
                    for h in &mut s.caps {
                        *h += rate(z);
                    }
                    s
                }
                Op::ShiftTool { source, offset } => {
                    let mut s = states[source];
                    s.center += vector(offset.map(rate));
                    s
                }
                Op::TurnTool {
                    source,
                    angle,
                    rotation,
                    arm,
                } => {
                    let mut s = states[source];
                    s.center = rotation.apply(s.center) + arm * rate(angle);
                    s
                }
                Op::Difference {
                    stock,
                    tool,
                    spin,
                    first,
                } => {
                    for j in 0..2 {
                        out.push(self.rules[first + j].jvp(RimMotion {
                            plane: Vec3::z() * states[stock].caps[j],
                            tool: states[tool].center,
                            radius: states[tool].radius,
                            spin: rate(spin),
                        })?);
                    }
                    states[stock]
                }
            };
            if !state.finite() {
                return Err(RimError::NonFinite);
            }
            states.push(state);
        }
        Ok(out)
    }

    /// Transpose each cut once, including both the newly created rims and
    /// the cap loads received from later cuts. All consumers contribute to
    /// a placement or primitive before its pullback runs.
    pub fn vjp(&self, weights: &[Vec<Vec3>]) -> Result<ParameterPullback<'_>> {
        if weights.len() != self.rules.len() {
            return Err(RimError::RimCount {
                expected: self.rules.len(),
                got: weights.len(),
            });
        }
        let mut adj = vec![State::default(); self.nodes.len()];
        let mut seeds = Vec::new();
        let mut constraints = Vec::new();
        for (index, &(_id, op)) in self.nodes.iter().enumerate().rev() {
            #[cfg(feature = "architecture-trace")]
            crate::trace::GRAPH_REVERSE.lock().unwrap().push(_id);
            let mut g = adj[index];
            if !g.finite() {
                return Err(RimError::NonFinite);
            }
            match op {
                Op::Stock { height } => seeds.push((height, g.caps[1])),
                Op::Cylinder { radius } => seeds.push((radius, g.radius)),
                Op::ShiftPlate { source, z } => {
                    seeds.push((z, g.caps[0] + g.caps[1]));
                    adj[source].accumulate(g);
                }
                Op::ShiftTool { source, offset } => {
                    seeds.extend(offset.into_iter().zip([g.center.x, g.center.y, g.center.z]));
                    adj[source].accumulate(g);
                }
                Op::TurnTool {
                    source,
                    angle,
                    rotation,
                    arm,
                } => {
                    seeds.push((angle, g.center.dot(arm)));
                    g.center = rotation.transpose(g.center);
                    adj[source].accumulate(g);
                }
                Op::Difference {
                    stock,
                    tool,
                    spin,
                    first,
                } => {
                    let mut cutter = State::default();
                    for j in 0..2 {
                        let pb = self.rules[first + j].vjp(&weights[first + j])?;
                        let c = pb.coefficients;
                        g.caps[j] += c.plane.z;
                        cutter.center += c.tool;
                        cutter.radius += c.radius;
                        seeds.push((spin, c.spin));
                        if let Some(vertex) = pb.coincident {
                            constraints.push((vertex, spin));
                        }
                    }
                    adj[stock].accumulate(g);
                    adj[tool].accumulate(cutter);
                }
            }
        }
        ParameterPullback::new(&self.scalars, &seeds, constraints)
    }
}
