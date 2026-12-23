//! Parametric CAD programs with exact derivatives: the layer between the Python
//! package and the geometry core, `solidgrad-kernel`.

pub mod capture;
pub mod error;
mod evaluate;
pub mod expr;
pub mod mass;
pub mod measured;
pub mod pick;
pub mod precision;
pub mod program;
mod second;
mod solve;

pub use capture::{export_step_bytes, Capture, Cut, ShapeChange, SurfaceCensus, CUT, INTEGRALS};
pub use error::{CoreError, TopoSig};
pub use expr::Expr;
pub use mass::MassProperties;
pub use measured::Measured;
pub use precision::{checked_f32_positions, MeshPrecisionError};
pub use program::{NodeOp, PlaneSpec, Program, ProgramSpec};
pub use solidgrad_kernel::{list_step, read_solid, Listed};
pub use solve::{solve, Freedom, Solved};
