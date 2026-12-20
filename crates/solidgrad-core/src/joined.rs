//! Experimental solidgrad binding for two overlapping parallel through-bores.
//! Never used as a fallback by ordinary exact-mode evaluation.
mod graph;

use crate::{CoreError, Expr, Program};
use std::{collections::BTreeSet, sync::Arc};
use solidgrad::joined_replay::{
    Capture, Parameters, Placement, Rounds, Stock, StockInputs, StockProgram,
};
pub use solidgrad::joined_replay::{Fields, Refusal, Settings};
pub use solidgrad_math::Vec3;
pub use solidgrad_tessellate::frozen::TopologySignature;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("unsupported joined-bore operation at node {0}")]
    Graph(usize),
    #[error("expected both cylinder heights to be stock height plus 2 mm")]
    Depth,
    #[error("near selector must lie strictly inside the vertical edge at the origin")]
    Selection,
    #[error("unsupported scalar expression or nonsmooth branch")]
    Expression,
    #[error("missing expression derivative for parameter {0}")]
    Derivative(usize),
    #[error(transparent)]
    Scalar(#[from] CoreError),
    #[error("joined-bore kernel refused the operation: {0:?}")]
    Kernel(Refusal),
}

impl From<Refusal> for Error {
    fn from(value: Refusal) -> Self {
        Self::Kernel(value)
    }
}

// The same slot order is used for values, tangent vectors and cotangents.
fn unpack([w, d, h, r, b, u, v, c, s, t, rx, rz, x, y, z]: [f64; 15]) -> StockInputs {
    StockInputs {
        stock: Stock {
            lengths: [w, d, h],
            radius: r,
        },
        operation: Parameters {
            tools: [[b, u, v], [c, s, t]],
            pose: Placement {
                angles: [rx, rz],
                shift: [x, y, z],
            },
        },
    }
}

fn pack(x: StockInputs) -> [f64; 15] {
    let [w, d, h] = x.stock.lengths;
    let [[b, u, v], [c, s, t]] = x.operation.tools;
    let [rx, rz] = x.operation.pose.angles;
    let [tx, ty, tz] = x.operation.pose.shift;
    [
        w,
        d,
        h,
        x.stock.radius,
        b,
        u,
        v,
        c,
        s,
        t,
        rx,
        rz,
        tx,
        ty,
        tz,
    ]
}

// Keep the first binding conservative. In particular do not infer local
// smoothness at a branch boundary from zero first derivatives of its inputs.
fn supported(e: &Expr, theta: &[f64]) -> Result<(), Error> {
    use Expr::*;
    match e {
        Const { .. } | Param { .. } => Ok(()),
        Neg { a } | Sin { a } | Cos { a } | Exp { a } | Log { a } => supported(a, theta),
        Add { a, b } | Sub { a, b } | Mul { a, b } | Div { a, b } => {
            supported(a, theta)?;
            supported(b, theta)
        }
        Min { a, b } | Max { a, b } => {
            supported(a, theta)?;
            supported(b, theta)?;
            if a.eval(theta)? == b.eval(theta)? {
                return Err(Error::Expression);
            }
            Ok(())
        }
        _ => Err(Error::Expression),
    }
}

/// The original program and the sparse Jacobian of its dimensional parameters.
/// Each row contains only the parameters referenced by one physical input.
pub struct Binding {
    program: Arc<Program>,
    theta: Vec<f64>,
    kind: Rounds,
    inputs: StockInputs,
    rows: [Vec<(usize, f64)>; 15],
}

impl Binding {
    /// Validate the graph and scalar domain before constructing a solid.
    pub fn new(program: Arc<Program>, theta: Vec<f64>) -> Result<Self, Error> {
        if theta.len() != program.num_params() {
            return Err(CoreError::ParamCountMismatch {
                expected: program.num_params(),
                got: theta.len(),
            }
            .into());
        }
        if theta.iter().any(|x| !x.is_finite()) {
            return Err(CoreError::NonFiniteValue("joined parameters".into()).into());
        }
        let graph = graph::match_graph(program.spec())?;
        let kind = graph.kind;
        let mut values = [0.; 15];
        let mut rows: [Vec<_>; 15] = std::array::from_fn(|_| Vec::new());
        let mut used = BTreeSet::new();
        for (i, e) in graph.fields.into_iter().enumerate() {
            supported(e, &theta)?;
            values[i] = e.eval(&theta)?;
            used.clear();
            e.collect_params(&mut used);
            for &k in &used {
                let rate = e.eval_dual(&theta, k)?.ok_or(Error::Derivative(k))?;
                rows[i].push((k, rate.dual));
            }
        }
        let h = values[2];
        if !(h + 2. - 1. > h) {
            return Err(Error::Depth);
        }
        if let Some(z) = graph.near_z {
            // The solidgrad query uses distance to segments. On this open
            // interval only the origin vertical has distance zero.
            supported(z, &theta)?;
            let point = z.eval(&theta)?;
            if point <= 1e-7 || h - point <= 1e-7 {
                return Err(Error::Selection);
            }
        }
        Ok(Self {
            program,
            theta,
            kind,
            inputs: unpack(values),
            rows,
        })
    }

    /// Capture at these absolute inputs. A value-only handle cannot run backward.
    pub fn capture(
        self,
        settings: Settings,
        expected: Option<TopologySignature>,
        retain: bool,
    ) -> Result<ProgramCapture, Error> {
        let x = self.inputs;
        let source = Arc::new(StockProgram::new(self.kind, x.stock, x.operation.tools)?);
        let kernel = source.capture_owned(x, settings, expected, retain)?;
        Ok(ProgramCapture {
            binding: self,
            kernel,
            source,
        })
    }
}

/// Structural observations for the joined-opening study.
pub struct Boundary {
    pub paired: bool,
    pub shells: usize,
    pub half_edges: usize,
    pub inner: Vec<usize>,
    pub reversed_cylinders: usize,
    pub independent: bool,
}

/// Retains the originating program even when parameters are shared or unused.
pub struct ProgramCapture {
    binding: Binding,
    kernel: Capture,
    source: Arc<StockProgram>,
}

impl ProgramCapture {
    /// Read the retained solid's mesh, signature or STEP data.
    pub fn geometry(&self) -> &Capture {
        &self.kernel
    }

    /// Match the ordinary solidgrad mesh-volume contract at native precision.
    pub fn volume(&self) -> f64 {
        let (triangles, rest) = self.kernel.sample().mesh.indices.as_chunks::<3>();
        debug_assert!(rest.is_empty());
        solidgrad_diff::mesh_volume(self.kernel.positions(), triangles)
    }

    pub fn census(&self) -> crate::SurfaceCensus {
        crate::SurfaceCensus::from_brep(self.kernel.brep())
    }

    /// Return shell counts and reciprocal incidence from the accepted
    /// analytic solid. A topology signature alone does not verify twins.
    pub fn boundary(&self) -> Boundary {
        let solid = self.kernel.brep();
        let t = &solid.topology;
        let paired = t.half_edges.iter().all(|(id, h)| {
            h.twin.is_some_and(|other| {
                let twin = &t.half_edges[other];
                other != id
                    && twin.twin == Some(id)
                    && h.edge.is_some()
                    && h.edge == twin.edge
                    && twin.origin == t.half_edge_dest(id)
            })
        });
        Boundary {
            paired,
            shells: t.shells.len(),
            half_edges: t.half_edges.len(),
            inner: t
                .faces
                .values()
                .map(|face| face.inner_loops.len())
                .filter(|&n| n > 0)
                .collect(),
            reversed_cylinders: t
                .faces
                .values()
                .filter(|face| {
                    face.orientation == solidgrad_topo::Orientation::Reversed
                        && solid.geometry.surfaces[face.surface_index].surface_type()
                            == solidgrad_geom::SurfaceKind::Cylinder
                })
                .count(),
            independent: t.rounded_bore.is_some() || !t.additional_rounded_bores.is_empty(),
        }
    }

    pub fn parameters(&self) -> &[f64] {
        &self.binding.theta
    }

    /// Recheck selection and recompute the expression Jacobian on every edit.
    pub fn trial(&self, theta: Vec<f64>, retain: bool) -> Result<Self, Error> {
        let binding = Binding::new(self.binding.program.clone(), theta)?;
        let kernel = self.kernel.trial(binding.inputs, retain)?;
        Ok(Self {
            binding,
            kernel,
            source: self.source.clone(),
        })
    }

    /// Analytic volume in cubic mm of the accepted stock minus the opening.
    pub fn solid_volume(&self) -> Result<f64, Error> {
        Ok(self.kernel.solid_volume()?)
    }

    /// Forward volume derivative in declared graph parameter order.
    pub fn solid_volume_rate(&self, direction: &[f64]) -> Result<f64, Error> {
        let rates = self.input_rates(direction)?;
        let gradient = pack(self.kernel.solid_volume_gradient()?);
        let rate: f64 = rates.into_iter().zip(gradient).map(|(v, g)| v * g).sum();
        if !rate.is_finite() {
            return Err(Refusal::Seed.into());
        }
        Ok(rate)
    }

    /// Pull back an upstream scalar through the volume and graph expressions.
    pub fn solid_volume_pullback(&self, seed: f64) -> Result<Vec<f64>, Error> {
        if !seed.is_finite() {
            return Err(Refusal::Seed.into());
        }
        self.parameter_gradient(pack(self.kernel.solid_volume_gradient()?).map(|g| seed * g))
    }

    fn input_rates(&self, direction: &[f64]) -> Result<[f64; 15], Error> {
        if direction.len() != self.parameters().len() || direction.iter().any(|x| !x.is_finite()) {
            return Err(Refusal::Seed.into());
        }
        let rates: [f64; 15] = self
            .binding
            .rows
            .each_ref()
            .map(|row| row.iter().map(|&(k, v)| direction[k] * v).sum());
        if rates.iter().any(|v| !v.is_finite()) {
            return Err(Refusal::Seed.into());
        }
        Ok(rates)
    }

    pub fn push(&self, direction: &[f64]) -> Result<Fields, Error> {
        Ok(self.kernel.push(unpack(self.input_rates(direction)?))?)
    }

    pub fn pull(&self, forces: &Fields) -> Result<Vec<f64>, Error> {
        self.parameter_gradient(pack(self.kernel.pull(forces)?))
    }

    fn parameter_gradient(&self, dual: [f64; 15]) -> Result<Vec<f64>, Error> {
        if dual.iter().any(|v| !v.is_finite()) {
            return Err(Refusal::Seed.into());
        }
        let mut gradient = vec![0.; self.parameters().len()];
        for (g, row) in dual.into_iter().zip(&self.binding.rows) {
            for &(k, v) in row {
                gradient[k] += g * v;
            }
        }
        if gradient.iter().any(|v| !v.is_finite()) {
            return Err(Refusal::Seed.into());
        }
        Ok(gradient)
    }

    pub fn validate_reuse(
        &self,
        program: &Arc<Program>,
        theta: &[f64],
        settings: Settings,
        expected: Option<TopologySignature>,
        retain: bool,
    ) -> Result<(), Error> {
        if !Arc::ptr_eq(&self.binding.program, program)
            || !self
                .parameters()
                .iter()
                .map(|x| x.to_bits())
                .eq(theta.iter().map(|x| x.to_bits()))
        {
            return Err(Refusal::Context.into());
        }
        self.kernel.validate_reuse(
            &self.source,
            self.binding.inputs,
            settings,
            expected,
            retain,
        )?;
        Ok(())
    }
}

#[cfg(test)]
mod tests;
