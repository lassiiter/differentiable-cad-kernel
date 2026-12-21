//! Process-wide work counts for the architecture benchmark. All Rayon workers
//! contribute. Read only between synchronous phases in an isolated process.

use std::sync::atomic::{AtomicUsize, Ordering};

pub(crate) static FULL_BUILDS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static BUILT_NODES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static SEED_NODES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static FILLET_WALL_TESTS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static SLOT_RECAPTURES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static SLOT_TRANSFERS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static SURFACE_COMPARISONS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static LOCAL_PROBES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static OUTPUT_PROBES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static CONTRACTIONS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static MOMENT_COLUMNS: AtomicUsize = AtomicUsize::new(0);

pub(crate) static RIM_SOLVES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static RIM_TRANSPOSES: AtomicUsize = AtomicUsize::new(0);

pub(crate) static SCALAR_FORWARD: AtomicUsize = AtomicUsize::new(0);
pub(crate) static SCALAR_REVERSE: AtomicUsize = AtomicUsize::new(0);

// Only the opt-in graph pushes IDs. Keep repeated visits observable.
pub(crate) static GRAPH_FORWARD: std::sync::Mutex<Vec<usize>> = std::sync::Mutex::new(Vec::new());
pub(crate) static GRAPH_REVERSE: std::sync::Mutex<Vec<usize>> = std::sync::Mutex::new(Vec::new());

fn zero(n: &usize) -> bool {
    *n == 0
}

/// Counters include partial work before a refusal. Probe counts are pairs
/// of requested perturbations. Built nodes include incremental builds.
#[derive(Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct Work {
    pub full_builds: usize,
    pub built_nodes: usize,
    pub seed_nodes: usize,
    pub surface_comparisons: usize,
    #[serde(skip_serializing_if = "zero")]
    pub slot_transfers: usize,
    #[serde(skip_serializing_if = "zero")]
    pub slot_recaptures: usize,
    #[serde(skip_serializing_if = "zero")]
    pub fillet_wall_tests: usize,
    pub local_probes: usize,
    pub output_probes: usize,
    pub contractions: usize,
    pub checked_rows: usize,
    pub moment_columns: usize,
    // Keep the archived format for runs that never use the local rule.
    #[serde(skip_serializing_if = "zero")]
    pub rim_solves: usize,
    #[serde(skip_serializing_if = "zero")]
    pub rim_transposes: usize,
    #[serde(skip_serializing_if = "zero")]
    pub scalar_forward: usize,
    #[serde(skip_serializing_if = "zero")]
    pub scalar_reverse: usize,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub graph_forward: Vec<usize>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub graph_reverse: Vec<usize>,
}

/// Read and reset all counts. Concurrent readers would split the counts.
pub fn take() -> Work {
    let read = |counter: &AtomicUsize| counter.swap(0, Ordering::Relaxed);
    Work {
        full_builds: read(&FULL_BUILDS),
        built_nodes: read(&BUILT_NODES),
        seed_nodes: read(&SEED_NODES),
        surface_comparisons: read(&SURFACE_COMPARISONS),
        slot_transfers: read(&SLOT_TRANSFERS),
        slot_recaptures: read(&SLOT_RECAPTURES),
        fillet_wall_tests: read(&FILLET_WALL_TESTS),
        local_probes: read(&LOCAL_PROBES),
        output_probes: read(&OUTPUT_PROBES),
        contractions: read(&CONTRACTIONS),
        checked_rows: solidgrad_diff::take_checked_rows(),
        moment_columns: read(&MOMENT_COLUMNS),
        rim_solves: read(&RIM_SOLVES),
        rim_transposes: read(&RIM_TRANSPOSES),
        scalar_forward: read(&SCALAR_FORWARD),
        scalar_reverse: read(&SCALAR_REVERSE),
        graph_forward: std::mem::take(&mut *GRAPH_FORWARD.lock().unwrap()),
        graph_reverse: std::mem::take(&mut *GRAPH_REVERSE.lock().unwrap()),
    }
}
