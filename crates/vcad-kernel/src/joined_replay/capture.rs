//! Persistent solver handles for the opt-in construction. A trial shares
//! the original binding but always owns its accepted world-space shell.
mod volume;
use super::*;
use vcad_kernel_tessellate::frozen::{topology_signature, TopologySignature};

/// Explicit display settings. The staged builder uses one axial span.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Settings {
    /// Requested circle density (24 or 48).
    pub circle: u32,
    /// Only one axial span is supported.
    pub height: u32,
}

enum Output {
    Active {
        plan: Arc<StockPlan<'static>>,
        state: Box<StockState<'static>>,
    },
    Value {
        positions: Vec<Point3>,
        sample: Sample,
    },
}

/// An immutable accepted parameter vector, indexed mesh and analytic solid.
pub struct Capture {
    program: Arc<StockProgram>,
    x: StockInputs,
    settings: Settings,
    signature: TopologySignature,
    solid: Solid,
    shell_ms: f64,
    output: Output,
}

fn bits(x: StockInputs) -> impl Iterator<Item = u64> {
    x.stock
        .lengths
        .into_iter()
        .chain([x.stock.radius])
        .chain(x.operation.tools.into_iter().flatten())
        .chain(x.operation.pose.angles)
        .chain(x.operation.pose.shift)
        .map(f64::to_bits)
}

impl StockProgram {
    /// Bind the original program and evaluate an absolute set of inputs.
    /// Retaining gradients also enables subsequent immutable trials.
    pub fn capture_owned(
        self: &Arc<Self>,
        x: StockInputs,
        settings: Settings,
        expected: Option<TopologySignature>,
        retain: bool,
    ) -> Result<Capture, Refusal> {
        if settings.height != 1 {
            return Err(Refusal::Context);
        }
        let plan = Program::bind(Source::Shared(self.local.clone()), settings.circle)?;
        let bound = Arc::new(self.bind(plan)?);
        Capture::evaluate(self.clone(), bound, x, settings, expected, retain, None)
    }
}

impl Capture {
    fn evaluate(
        program: Arc<StockProgram>,
        plan: Arc<StockPlan<'static>>,
        x: StockInputs,
        settings: Settings,
        expected: Option<TopologySignature>,
        retain: bool,
        prior: Option<Arc<Evaluation<'static>>>,
    ) -> Result<Self, Refusal> {
        let tools = x.operation.tools;
        let evaluation = match prior {
            Some(e) => e,
            None => {
                plan.stock.check(program.kind, tools)?;
                Arc::new(Plan::evaluate_from(
                    Source::Shared(plan.plan.clone()),
                    &program.local,
                    settings.circle,
                    tools,
                )?)
            }
        };
        let state = plan.evaluate_from(Source::Shared(evaluation), x)?;
        // Construct the actual accepted solid, rather than exporting the
        // unedited local stock from the linearization.
        let start = std::time::Instant::now();
        let world = Program {
            stock: x.stock.build(program.kind)?,
            height: x.stock.lengths[2],
            base: tools,
            angles: x.operation.pose.angles,
            shift: x.operation.pose.shift,
        };
        let solid = world.build(tools)?;
        let shell_ms = start.elapsed().as_secs_f64() * 1e3;
        let brep = solid.as_brep().ok_or(Refusal::Opening)?;
        let signature = topology_signature(brep);
        if expected.is_some_and(|s| s != signature) {
            return Err(Refusal::Layout);
        }
        let (owners, rim) = wires(brep)?;
        if owners != plan.plan.owners
            || rim.len() != plan.plan.stations.len()
            || rim
                .iter()
                .zip(&plan.plan.stations)
                .any(|(p, &i)| (*p - state.positions()[i]).norm() > 1e-7)
        {
            return Err(Refusal::Layout);
        }
        let output = if retain {
            Output::Active {
                plan,
                state: Box::new(state),
            }
        } else {
            Output::Value {
                positions: state.placed.positions,
                sample: state.placed.sample,
            }
        };
        Ok(Self {
            program,
            x,
            settings,
            signature,
            solid,
            shell_ms,
            output,
        })
    }

    fn active(&self) -> Result<(&Arc<StockPlan<'static>>, &StockState<'static>), Refusal> {
        match &self.output {
            Output::Active { plan, state } => Ok((plan, state)),
            Output::Value { .. } => Err(Refusal::Context),
        }
    }

    /// Evaluate an edit without invalidating this handle. Reuse the local
    /// tool evaluation only when both ordered tools are bitwise unchanged.
    pub fn trial(&self, x: StockInputs, retain: bool) -> Result<Self, Refusal> {
        let (plan, state) = self.active()?;
        let same = x
            .operation
            .tools
            .iter()
            .flatten()
            .zip(self.x.operation.tools.iter().flatten())
            .all(|(a, b)| a.to_bits() == b.to_bits());
        let prior = match &state.placed.source {
            Source::Shared(e) if same => Some(e.clone()),
            _ => None,
        };
        Self::evaluate(
            self.program.clone(),
            plan.clone(),
            x,
            self.settings,
            Some(self.signature),
            retain,
            prior,
        )
    }

    /// Reusing an existing forward result requires the exact originating call.
    pub fn validate_reuse(
        &self,
        program: &Arc<StockProgram>,
        x: StockInputs,
        settings: Settings,
        expected: Option<TopologySignature>,
        retain: bool,
    ) -> Result<(), Refusal> {
        if !Arc::ptr_eq(&self.program, program)
            || self.settings != settings
            || !bits(x).eq(bits(self.x))
            || (retain && self.active().is_err())
        {
            return Err(Refusal::Context);
        }
        if expected.is_some_and(|s| s != self.signature) {
            return Err(Refusal::Layout);
        }
        Ok(())
    }

    /// Compare ordered buffers. This alone never authorizes forward reuse.
    pub fn same_mesh_layout(&self, other: &Self) -> bool {
        let a = &self.sample().mesh;
        let b = &other.sample().mesh;
        Arc::ptr_eq(&self.program, &other.program)
            && self.settings == other.settings
            && self.signature == other.signature
            && self.positions().len() == other.positions().len()
            && self.sample().normals.len() == other.sample().normals.len()
            && a.indices == b.indices
            && a.face_ids == b.face_ids
            && a.face_kinds == b.face_kinds
    }

    /// Time spent building the final analytic shell, excluding mesh replay.
    pub fn shell_ms(&self) -> f64 {
        self.shell_ms
    }

    /// Analytic geometry checked during acceptance and retained for exchange.
    pub fn brep(&self) -> &BRepSolid {
        self.solid
            .as_brep()
            .expect("capture requires a checked B-rep")
    }

    /// Topology of the accepted analytic shell.
    pub fn signature(&self) -> TopologySignature {
        self.signature
    }
    /// Absolute inputs of this result.
    pub fn inputs(&self) -> StockInputs {
        self.x
    }
    /// Unrounded world positions, in material order.
    pub fn positions(&self) -> &[Point3] {
        match &self.output {
            Output::Active { state, .. } => state.positions(),
            Output::Value { positions, .. } => positions,
        }
    }
    /// Display mesh and split normals for the forward result.
    pub fn sample(&self) -> &Sample {
        match &self.output {
            Output::Active { state, .. } => state.sample(),
            Output::Value { sample, .. } => sample,
        }
    }
    /// Native directional derivative without rebuilding any solid.
    pub fn push(&self, d: StockInputs) -> Result<Fields, Refusal> {
        let (plan, state) = self.active()?;
        plan.push(state, self.x, d)
    }
    /// Native reverse contraction without rebuilding any solid.
    pub fn pull(&self, f: &Fields) -> Result<StockInputs, Refusal> {
        let (plan, state) = self.active()?;
        plan.pull(state, self.x, f)
    }
    /// Serialize the retained analytic shell directly.
    pub fn export_step_bytes(&self) -> Result<Vec<u8>, crate::StepExportError> {
        self.solid.to_step_buffer()
    }
}
