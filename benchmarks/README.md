# Gradient benchmarks

Run `python benchmarks/gradients/audit_ops.py` from the repository root
after [installing SolidGrad](../README.md#cpu-quick-start). The driver times
the forward and reverse passes and checks 19 operations against central
differences of signed mesh volume on the captured plan. The per-parameter
error is `abs(reverse - FD) / max(1, abs(FD))` with a limit of 1e-4.
Nonfinite values and exceptions fail the run. The same cases are
[pytest regressions](../tests/differentiation/test_operation_audit.py).

A frozen plan can agree with its own finite differences while missing a
topology change or a continuous geometry error. Use [independent checks](../validation/README.md)
to investigate these separately. Save new measurements under
`target/review/` and follow the [evidence policy](../AGENTS.md#repository-and-evidence-policy).

## Architecture baseline

Run the A0 controls from the repository root with a release extension.

```bash
mkdir -p target/review
RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m benchmarks.gradients.architecture > target/review/architecture.json
python -m pytest -q tests/differentiation/test_architecture.py
```

The [driver](gradients/architecture.py) reuses the audit's cylindrical cut
and box fillet and adds two cuts sharing one cylinder. It compares a weighted
mesh pullback with forward velocities and frozen differences. Plate controls
also check raw moments and rates against formulas, fresh builds and a second
mesh with a different vertex count. Errors use the maximum component
`abs(actual - reference) / max(1, abs(reference))`. Limits and step sizes
are included in the output. A diagnostic seeding call repeats work outside
the timed pass.

The translation sweep fixes the output mesh, varies history depth at one
parameter and varies parameter count at depth 64. It checks analytical
moment derivatives for all seven configurations. All translations are
collinear. This measures the cost of redundant parameterizations.

Each workload uses two warm-ups and 15 samples in alternating order. Each
sample builds a fresh capture. Build, capture and mesh backward are native
timers in milliseconds. The second backward reuses the capture. The moment
Jacobian uses wall time around the Python binding. Compare distributions
on like hardware. These times exclude model authoring and process startup.

## Native work and memory

Use the same checkout for the release Python extension and Rust executable.
The optional `architecture-trace` feature counts work in the actual program,
seed propagation and mesh contraction. Run the face trace separately so
debug output and allocations stay out of memory measurements.

```bash
mkdir -p target/review
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cargo test --locked --release -p solidgrad-core --features architecture-trace \
  --test trace_work --test trace_rim_motion --test trace_fillet_history --test trace_plate_inertia
cargo build --locked --release -p solidgrad-core -p solidgrad-booleans \
  --features solidgrad-core/architecture-trace,solidgrad-booleans/debug-boolean \
  --example architecture_trace
python -m benchmarks.gradients.native_trace target/release/examples/architecture_trace \
  --faces 2> target/review/faces.txt
cargo build --locked --release -p solidgrad-core --features architecture-trace \
  --example architecture_trace
python -m benchmarks.gradients.native_trace target/release/examples/architecture_trace \
  > target/review/native.json
```

For the nine [recorded through-cut workloads](../docs/benchmarks/frozen-plate.md),
repeat the final command with `--recorded-mesh` before redirecting to a
separate file. This mode checks a joint position and moment gradient as
well as the two mesh passes. It verifies the reverse visit order before
discarding the trace IDs. Peak bytes include the temporary ID storage.
Live bytes exclude it. Use `--recorded-fillet` instead to trace the A5
box fillet with the same position weights. This mode has no continuous
observation. It checks 120 dependent rows on the full local motion
space in each reverse pass and requires zero wall searches.

The [acceptance report](../docs/benchmarks/architecture-acceptance.md)
links the workloads, cancellation tests and paired cost measurements.
Run the fillet motion check with
`cargo test --release --locked -p solidgrad-diff --test m13_soundness_regressions`.

The [driver](gradients/native_trace.py) sends each program and loss weights
to a separate [process](../crates/solidgrad-core/examples/architecture_trace.rs).
It checks mesh and moment derivatives against the release extension. It also
checks a regular prism that should trigger a local probe pair. Process-wide
counters include all workers. Only read them between completed phases.
`seed_nodes` counts active (node, parameter) evaluations, `surface_comparisons`
counts calls to `surfaces_identical`, `slot_transfers` counts direct
face transfers across active inertia columns, and `checked_rows` counts individual
dependent residuals evaluated by `contract_checked`. The legacy fillet
seeder compares each output surface with every stock plane separately.
`fillet_wall_tests` counts those tests and is omitted when zero.

Run the release trace executable directly with `--shared-history` or
`--fillet-history` to compare ordinary and recorded construction on
the [native fixtures](../crates/solidgrad-core/tests/fixtures/README.md).
Both retain intermediate solids. The shared-tool run also measures rim
resolution. The separate `trace_fillet_history` test checks the old wall
search and rejects incompatible corner motions even at zero loss weight.

After two warm-ups the executable records three samples. Each sample starts
before a fresh capture. Phase peaks and live bytes are relative to that
same starting point. They include the retained solids, tessellation and
cached seedings. Caller-owned result vectors are dropped before each live
reading. The executable tracks requested Rust heap bytes, excluding the
already loaded program, weights, allocator overhead, native stacks and
Python. Check the residual after dropping the capture. Measure elapsed
time separately with the ordinary release extension.
