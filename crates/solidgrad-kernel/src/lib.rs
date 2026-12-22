//! Prototype geometry core for SolidGrad.
//!
//! Edges are defined by the surfaces that meet there, decisions are bounded by
//! signed distances, and construction carries derivatives. The design, its
//! limits and its acceptance criteria are in `docs/architecture/new-core.md`.

mod boolean;
mod curve;
mod error;
mod intersect;
mod measure;
mod primitive;
mod scalar;
mod solid;
mod spline;
mod step;
mod surface;
mod vec3;

pub use boolean::{boolean, Op};
pub use curve::Curve;
pub use error::{Error, Result};
pub use intersect::intersect;
pub use measure::{Measure, Quantity};
pub use primitive::{block, cone, cylinder, sphere, terrain};
pub use scalar::{Jet, Real, Var};
pub use solid::{Coedge, Edge, Face, Kink, Place, Solid, SurfaceRecord, Tolerance, Vertex};
pub use surface::{Projection, Surface};
pub use vec3::Bounds;
