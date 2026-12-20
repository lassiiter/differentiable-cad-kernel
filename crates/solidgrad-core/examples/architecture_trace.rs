//! Isolated A0 work and Rust heap measurements. Run via the architecture driver.
//! The counting allocator lives only in this executable. Never time this build.

use serde::{Deserialize, Serialize};
use solidgrad_core::{trace, Capture, CoreError, Program, ProgramSpec};
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::Arc;

struct CountingSystem;

#[global_allocator]
static ALLOCATOR: CountingSystem = CountingSystem;
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

fn add(size: usize) {
    let old = LIVE.fetch_add(size, Relaxed);
    PEAK.fetch_max(old.wrapping_add(size), Relaxed);
}

// SAFETY: All calls forward the original arguments to System. No allocation,
// locking or panicking is permitted in the accounting code. Count logical
// requested bytes, excluding allocator overhead and realloc's internal copies.
unsafe impl GlobalAlloc for CountingSystem {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(layout) };
        if !p.is_null() {
            add(layout.size());
        }
        p
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(layout) };
        if !p.is_null() {
            add(layout.size());
        }
        p
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        LIVE.fetch_sub(layout.size(), Relaxed);
        unsafe { System.dealloc(ptr, layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        let p = unsafe { System.realloc(ptr, layout, size) };
        if !p.is_null() {
            if size > layout.size() {
                add(size - layout.size());
            } else {
                LIVE.fetch_sub(layout.size() - size, Relaxed);
            }
        }
        p
    }
}

#[derive(Deserialize)]
struct Input {
    spec: ProgramSpec,
    theta: Vec<f64>,
    weights: Vec<[f64; 3]>,
    moments: bool,
}

#[derive(Serialize)]
struct Phase {
    work: trace::Work,
    live_bytes: isize,
    peak_bytes: isize,
}

impl Phase {
    // All values are relative to the same pre-capture baseline. Include the
    // retained capture during backward. Drop caller-owned outputs before reading.
    fn finish(base: usize) -> Self {
        let live = LIVE.load(Relaxed);
        let peak = PEAK.swap(live, Relaxed);
        Self {
            work: trace::take(),
            live_bytes: live as isize - base as isize,
            peak_bytes: peak as isize - base as isize,
        }
    }
}

#[derive(Serialize)]
struct Sample {
    capture: Phase,
    first: Phase,
    cached: Phase,
    moments: Option<Phase>,
    after_drop_bytes: isize,
}

fn run(
    program: &Arc<Program>,
    theta: &[f64],
    weights: &[[f64; 3]],
    mesh: &mut [f64],
    moments: Option<&mut [[f64; 4]]>,
) -> Result<Sample, CoreError> {
    trace::take();
    let base = LIVE.load(Relaxed);
    PEAK.store(base, Relaxed);
    let cap = Capture::new(program.clone(), theta.to_vec(), 24, 2, None)?;
    let capture = Phase::finish(base);
    mesh.copy_from_slice(&cap.backward(weights, 1e-6)?.0);
    let first = Phase::finish(base);
    assert_eq!(mesh, cap.backward(weights, 1e-6)?.0.as_slice());
    let cached = Phase::finish(base);
    let moments = if let Some(rows) = moments {
        rows.copy_from_slice(&cap.plate_moments_jacobian()?);
        Some(Phase::finish(base))
    } else {
        None
    };
    drop(cap);
    Ok(Sample {
        capture,
        first,
        cached,
        moments,
        after_drop_bytes: LIVE.load(Relaxed) as isize - base as isize,
    })
}

// Compare like-for-like builds retaining all intermediates. Resolving
// the rims is a separate query, with the history still live.
fn shared_history() -> Result<(), CoreError> {
    let program = Program::from_json(include_str!("../tests/fixtures/shared_tool.json"))?;
    let theta = [1.5, 4.];
    for i in 0..5 {
        trace::take();
        let base = LIVE.load(Relaxed);
        PEAK.store(base, Relaxed);
        let plain = program.build_all_solids(&theta)?;
        let ordinary = Phase::finish(base);
        drop(plain);
        let after_plain = LIVE.load(Relaxed);
        PEAK.store(after_plain, Relaxed);
        let graph = program.build_with_history(&theta)?;
        let recorded = Phase::finish(after_plain);
        let rims = graph.rims(program.spec().output).expect("shared-tool rims");
        let resolved = Phase::finish(after_plain);
        let stations: usize = rims.iter().map(|r| r.stations.len()).sum();
        assert_eq!(rims.len(), 4);
        drop(rims);
        drop(graph);
        let end = LIVE.load(Relaxed);
        assert_eq!(ordinary.work, recorded.work);
        assert_eq!(recorded.work.full_builds, 1);
        assert_eq!(recorded.work.built_nodes, 6);
        assert_eq!(resolved.work, trace::Work::default());
        if i >= 2 {
            println!(
                "{}",
                serde_json::json!({
                    "ordinary": ordinary, "recorded": recorded, "resolved": resolved,
                    "stations": stations,
                    "ordinary_after_drop": after_plain as isize - base as isize,
                    "recorded_after_drop": end as isize - after_plain as isize,
                })
            );
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args().nth(1).as_deref() == Some("--shared-history") {
        return Ok(shared_history()?);
    }
    let input: Input = serde_json::from_reader(std::io::stdin().lock())?;
    let program = Arc::new(Program::from_spec(input.spec)?);
    let mut mesh = vec![0.0; program.num_params()];
    let mut moments = input.moments.then(|| vec![[0.0; 4]; program.num_params()]);
    let mut sample = || {
        run(
            &program,
            &input.theta,
            &input.weights,
            &mut mesh,
            moments.as_deref_mut(),
        )
    };
    let samples = if std::env::args().nth(1).as_deref() == Some("--once") {
        vec![sample()?]
    } else {
        // A single warm-up can leave first-use allocations on a worker.
        for _ in 0..2 {
            sample()?;
        }
        vec![sample()?, sample()?, sample()?]
    };
    println!(
        "{}",
        serde_json::json!({"mesh": mesh, "moments": moments, "samples": samples})
    );
    Ok(())
}
