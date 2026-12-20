//! Shared construction traversal for fixed-axis through cuts. A position
//! query attaches each pair of final rims to its creating difference.
//! The continuous observation consumes stock and tool supports directly.
mod mesh;
mod moments;
use super::parameters::{axial, check_direction, scalar};
use super::{HistoryError, ParameterPullback, RecordedBuild, Rim, RimError, RimMotion, RimRule};
use crate::program::linear::{Linearization, Value};
use crate::NodeOp;
pub use mesh::{MeshGraph, MeshWithMoments};
use moments::Moments;
pub use moments::{PlateGraph, PlateWithRims};
use solidgrad_math::{Point3, Vec3};

type Result<T> = std::result::Result<T, RimError>;

/// A stock carries cap heights and optionally a footprint (dimensions,
/// yaw and XY center). A cylindrical tool carries axis origin and radius.
/// The angle is an independent scalar since its admissibility must survive
/// a zero objective gradient.
#[derive(Clone, Copy, Default)]
struct State {
    center: Vec3,
    radius: f64,
    span: [f64; 2],
    yaw: f64,
    caps: [f64; 2],
}

impl State {
    fn accumulate(&mut self, other: Self) {
        self.center += other.center;
        self.radius += other.radius;
        self.span[0] += other.span[0];
        self.span[1] += other.span[1];
        self.yaw += other.yaw;
        for (z, dz) in self.caps.iter_mut().zip(other.caps) {
            *z += dz;
        }
    }
    fn finite(self) -> bool {
        super::finite(self.center)
            && self.radius.is_finite()
            && self.span.iter().all(|v| v.is_finite())
            && self.yaw.is_finite()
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
        xy: [Value; 2],
    },
    Cylinder {
        radius: Value,
    },
    ShiftPlate {
        source: usize,
        offset: [Value; 3],
    },
    ShiftTool {
        source: usize,
        offset: [Value; 3],
    },
    Turn {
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
    graph: Traversal,
}

struct Traversal {
    nodes: Vec<(usize, Op)>,
    params: usize,
    scalars: Linearization,
}

impl RecordedBuild<'_> {
    /// Compile the ancestor subgraph in validated program order. Each
    /// placement refers to an earlier record, never to a matched surface.
    pub fn rim_graph(&self, output: usize) -> Result<RimGraph<'_>> {
        let rules = self.rim_rules(output)?;
        let graph = self.traversal(output, Some(&rules), None)?;
        Ok(RimGraph { rules, graph })
    }

    fn traversal(
        &self,
        output: usize,
        rules: Option<&[RimRule<'_>]>,
        mut moments: Option<&mut Moments>,
    ) -> Result<Traversal> {
        self.cut(output)?;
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
                NodeOp::Cube { sx, sy, sz } => {
                    let height = bind(sz)?;
                    // Keep expressions irrelevant to a rim-only observation out of its domain.
                    let xy = if moments.is_some() {
                        [bind(sx)?, bind(sy)?]
                    } else {
                        [zero; 2]
                    };
                    let [x, y] = xy.map(|v| v.value);
                    let state = State {
                        caps: [0., height.value],
                        span: [x, y],
                        center: Vec3::new(x / 2., y / 2., 0.),
                        ..State::default()
                    };
                    (Op::Stock { height, xy }, Support { state, spin: None })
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
                        let mut offset = [zero, zero, bind(z)?];
                        if moments.is_some() {
                            offset[..2].copy_from_slice(&[bind(x)?, bind(y)?]);
                            body.state.center += Vec3::new(offset[0].value, offset[1].value, 0.);
                        }
                        for h in &mut body.state.caps {
                            *h += offset[2].value;
                        }
                        (Op::ShiftPlate { source, offset }, body)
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
                    if body.spin.is_some() || moments.is_some() {
                        let degrees = bind(z_deg)?;
                        let angle = scalars.mul(degrees, Value::constant(1_f64.to_radians()));
                        let (sin, cos) = angle.value.sin_cos();
                        let rotation = Rotation { sin, cos };
                        body.state.center = rotation.apply(body.state.center);
                        body.state.yaw += angle.value;
                        let arm = Vec3::z().cross(body.state.center);
                        body.spin = body.spin.map(|spin| scalars.add(spin, angle));
                        (
                            Op::Turn {
                                source,
                                angle,
                                rotation,
                                arm,
                            },
                            body,
                        )
                    } else {
                        // Axial rotation leaves both cap heights unchanged.
                        (
                            Op::ShiftPlate {
                                source,
                                offset: [zero; 3],
                            },
                            body,
                        )
                    }
                }
                NodeOp::Difference { a, b } => {
                    let (stock, tool) = (indices[*a], indices[*b]);
                    let (plate, cutter) = (supports[stock], supports[tool]);
                    let spin = cutter.spin.ok_or(RimError::UnsupportedNode(i))?;
                    if plate.spin.is_some() {
                        return Err(RimError::UnsupportedNode(i));
                    }
                    if let Some(obs) = &mut moments {
                        obs.cut(self, i, *a, plate.state, (tool, cutter.state))?;
                    }
                    if let Some(rules) = rules {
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
                                && (rule.cylinder.center - center).norm()
                                    <= Rim::POSITION_TOLERANCE
                                && (rule.cylinder.radius - cutter.state.radius).abs()
                                    <= Rim::POSITION_TOLERANCE)
                            {
                                return Err(HistoryError::IncompleteLineage.into());
                            }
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
        if rules.is_some_and(|r| first != r.len()) {
            return Err(HistoryError::IncompleteLineage.into());
        }
        scalars.finish();
        if !scalars.finite() {
            return Err(RimError::NonFinite);
        }
        Ok(Traversal {
            nodes,
            scalars,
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
        Ok(self.graph.forward(direction, &self.rules)?.1)
    }

    pub fn vjp(&self, weights: &[Vec<Vec3>]) -> Result<ParameterPullback<'_>> {
        self.graph
            .reverse(&self.rules, weights, self.graph.adjoints())
    }
}

impl Traversal {
    fn forward(
        &self,
        direction: &[f64],
        rules: &[RimRule<'_>],
    ) -> Result<(Vec<State>, Vec<Vec<Vec3>>)> {
        check_direction(direction, self.params)?;
        let rates = self.scalars.forward(direction);
        let rate = |v: Value| rates[v.slot];
        let mut states: Vec<State> = Vec::with_capacity(self.nodes.len());
        let mut out = Vec::with_capacity(rules.len());
        for &(_id, op) in &self.nodes {
            #[cfg(feature = "architecture-trace")]
            crate::trace::GRAPH_FORWARD.lock().unwrap().push(_id);
            let state = match op {
                Op::Stock { height, xy } => State {
                    caps: [0., rate(height)],
                    span: xy.map(rate),
                    center: Vec3::new(rate(xy[0]) / 2., rate(xy[1]) / 2., 0.),
                    ..State::default()
                },
                Op::Cylinder { radius } => State {
                    radius: rate(radius),
                    ..State::default()
                },
                Op::ShiftPlate { source, offset } => {
                    let mut s = states[source];
                    s.center += Vec3::new(rate(offset[0]), rate(offset[1]), 0.);
                    for h in &mut s.caps {
                        *h += rate(offset[2]);
                    }
                    s
                }
                Op::ShiftTool { source, offset } => {
                    let mut s = states[source];
                    s.center += vector(offset.map(rate));
                    s
                }
                Op::Turn {
                    source,
                    angle,
                    rotation,
                    arm,
                } => {
                    let mut s = states[source];
                    s.center = rotation.apply(s.center) + arm * rate(angle);
                    s.yaw += rate(angle);
                    s
                }
                Op::Difference {
                    stock,
                    tool,
                    spin,
                    first,
                } => {
                    for (j, rule) in rules.iter().skip(first).take(2).enumerate() {
                        out.push(rule.jvp(RimMotion {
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
        Ok((states, out))
    }

    fn adjoints(&self) -> Vec<State> {
        vec![State::default(); self.nodes.len()]
    }

    /// Transpose each cut once, including both the newly created rims and
    /// the cap loads received from later cuts. All consumers contribute to
    /// a placement or primitive before its pullback runs.
    fn reverse(
        &self,
        rules: &[RimRule<'_>],
        weights: &[Vec<Vec3>],
        mut adj: Vec<State>,
    ) -> Result<ParameterPullback<'_>> {
        if weights.len() != rules.len() {
            return Err(RimError::RimCount {
                expected: rules.len(),
                got: weights.len(),
            });
        }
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
                Op::Stock { height, xy } => seeds.extend([
                    (height, g.caps[1]),
                    (xy[0], g.center.x / 2. + g.span[0]),
                    (xy[1], g.center.y / 2. + g.span[1]),
                ]),
                Op::Cylinder { radius } => seeds.push((radius, g.radius)),
                Op::ShiftPlate { source, offset } => {
                    seeds.extend(offset.into_iter().zip([
                        g.center.x,
                        g.center.y,
                        g.caps[0] + g.caps[1],
                    ]));
                    adj[source].accumulate(g);
                }
                Op::ShiftTool { source, offset } => {
                    seeds.extend(offset.into_iter().zip([g.center.x, g.center.y, g.center.z]));
                    adj[source].accumulate(g);
                }
                Op::Turn {
                    source,
                    angle,
                    rotation,
                    arm,
                } => {
                    seeds.push((angle, g.center.dot(arm) + g.yaw));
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
                    for (j, rule) in rules.iter().skip(first).take(2).enumerate() {
                        let pb = rule.vjp(&weights[first + j])?;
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
