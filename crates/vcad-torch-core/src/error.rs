use thiserror::Error;
use vcad_kernel_diff::DiffError;
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_tessellate::frozen::{FrozenError, TopologySignature};

/// Serializable copy of `vcad_kernel_tessellate::frozen::TopologySignature`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub struct TopoSig {
    pub vertices: usize,
    pub edges: usize,
    pub faces: usize,
    pub loops: usize,
    pub connectivity_hash: u64,
}

impl From<TopologySignature> for TopoSig {
    fn from(s: TopologySignature) -> Self {
        Self {
            vertices: s.vertices,
            edges: s.edges,
            faces: s.faces,
            loops: s.loops,
            connectivity_hash: s.connectivity_hash,
        }
    }
}

/// Errors produced by `vcad-torch-core`.
#[derive(Debug, Error)]
pub enum CoreError {
    #[error("invalid program specification: {0}")]
    InvalidSpec(String),

    #[error("parameter index {index} out of bounds for length {len}")]
    ParamIndexOutOfBounds { index: usize, len: usize },

    #[error("parameter count mismatch: program expects {expected}, got {got}")]
    ParamCountMismatch { expected: usize, got: usize },

    #[error("non-finite scalar value encountered while evaluating expression: {0}")]
    NonFiniteValue(String),

    #[error("CAD build failed: {0}")]
    CadBuild(String),

    #[error("solid degraded out of exact B-rep representation: {0}")]
    DegradedToMesh(String),

    #[error("kernel panic caught while building B-rep: {0}")]
    KernelPanic(String),

    #[error("topology changed (expected {expected:?}, actual {actual:?}): {context}")]
    TopologyChanged {
        expected: TopoSig,
        actual: TopoSig,
        context: String,
    },

    #[error("surface kind {kind:?} is not supported by vcad-kernel-diff: {context}")]
    UnsupportedSurface { kind: SurfaceKind, context: String },

    #[error("gradient length mismatch: expected {expected} vertices, got {got}")]
    GradientLengthMismatch { expected: usize, got: usize },

    #[error("differentiation failed: {0}")]
    Diff(String),

    #[error("STEP export failed: {0}")]
    StepExport(String),
}

impl CoreError {
    pub fn from_diff(err: DiffError, context: impl Into<String>) -> Self {
        let context = context.into();
        match err {
            DiffError::Frozen(FrozenError::TopologyChanged { expected, actual }) => {
                CoreError::TopologyChanged {
                    expected: expected.into(),
                    actual: actual.into(),
                    context,
                }
            }
            DiffError::Frozen(FrozenError::UnsupportedSurface { kind })
            | DiffError::UnsupportedSynthesis(kind)
            | DiffError::UnsupportedConstraint(kind) => {
                CoreError::UnsupportedSurface { kind, context }
            }
            DiffError::GradientLengthMismatch { expected, got } => {
                CoreError::GradientLengthMismatch { expected, got }
            }
            other => CoreError::Diff(format!("{context}: {other}")),
        }
    }
}
