//! Editable boundary representation shared by constructors and consumers.
//! Construction records live alongside the solid and may be discarded.

#![warn(missing_docs)]

mod identity;
pub use identity::{BuildId, BuildScope, FaceRef};

use solidgrad_geom::GeometryStore;
use solidgrad_topo::{SolidId, Topology};

/// A solid in a topology with its supporting surfaces and curves.
#[derive(Debug, Clone)]
pub struct BRepSolid {
    /// The topological structure.
    pub topology: Topology,
    /// The geometric data (surfaces, curves).
    pub geometry: GeometryStore,
    /// The solid entity.
    pub solid_id: SolidId,
}
