use thiserror::Error;

/// How a solid is connected. It does not change when faces only move.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub struct TopoSig {
    pub vertices: usize,
    pub edges: usize,
    pub faces: usize,
    pub loops: usize,
    pub connectivity_hash: u64,
}

/// Errors produced by `solidgrad-core`.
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

    #[error("kernel panic caught while building B-rep: {0}")]
    KernelPanic(String),

    #[error("topology changed (expected {expected:?}, actual {actual:?}): {context}")]
    TopologyChanged {
        expected: TopoSig,
        actual: TopoSig,
        context: String,
    },

    #[error("gradient length mismatch: expected {expected} vertices, got {got}")]
    GradientLengthMismatch { expected: usize, got: usize },

    #[error("differentiation failed: {0}")]
    Diff(String),

    #[error("STEP export failed: {0}")]
    StepExport(String),
}
