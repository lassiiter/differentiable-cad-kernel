//! Process-wide work counts for the architecture benchmark. All Rayon workers
//! contribute. Read only between synchronous phases in an isolated process.

use std::sync::atomic::{AtomicUsize, Ordering};

pub(crate) static FULL_BUILDS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static BUILT_NODES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static SEED_NODES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static SURFACE_COMPARISONS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static LOCAL_PROBES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static OUTPUT_PROBES: AtomicUsize = AtomicUsize::new(0);
pub(crate) static CONTRACTIONS: AtomicUsize = AtomicUsize::new(0);
pub(crate) static MOMENT_COLUMNS: AtomicUsize = AtomicUsize::new(0);

/// Counters include partial work before a refusal. Probe counts are pairs
/// of requested perturbations. Built nodes include incremental builds.
#[derive(Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct Work {
    pub full_builds: usize,
    pub built_nodes: usize,
    pub seed_nodes: usize,
    pub surface_comparisons: usize,
    pub local_probes: usize,
    pub output_probes: usize,
    pub contractions: usize,
    pub checked_rows: usize,
    pub moment_columns: usize,
}

/// Read and reset all counts. Concurrent readers would split the counts.
pub fn take() -> Work {
    let read = |counter: &AtomicUsize| counter.swap(0, Ordering::Relaxed);
    Work {
        full_builds: read(&FULL_BUILDS),
        built_nodes: read(&BUILT_NODES),
        seed_nodes: read(&SEED_NODES),
        surface_comparisons: read(&SURFACE_COMPARISONS),
        local_probes: read(&LOCAL_PROBES),
        output_probes: read(&OUTPUT_PROBES),
        contractions: read(&CONTRACTIONS),
        checked_rows: solidgrad_diff::take_checked_rows(),
        moment_columns: read(&MOMENT_COLUMNS),
    }
}
