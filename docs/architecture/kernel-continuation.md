# Kernel development checkpoint

Resume on `codex/kernel-development`. Check both remote branches, the
local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.136 matrix](../kernel-targets.md) and the latest results. The owner
has authorized pushing each verified checkpoint to both
`codex/kernel-development` and `main`. Preserve intervening commits and
verify that both remote branches point to the same checkpoint.

## Repository migration

The [evidence archive](https://github.com/lassiiter/solidgrad-benchmarks/tree/83223eb9fbb6e97648541fead7c3dcf3992f5554)
contains the original studies through SolidGrad `0ddbd2714`. Use the
[replay instructions](../../validation/README.md) for old scripts.
Keep new raw runs outside the kernel. See [Contributing](../../CONTRIBUTING.md)
for the current test commands. The architecture milestone remains open.

## Last modeling checkpoint

[Round 136](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-moments.md) uses `9f5c3d1cd` for the kernel and
`b74ee8448` for replay. See the [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/slot-moments/manifest.json)
and [commands](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-moments.md#reproduction). Replay the original study using the [archive instructions](../../validation/README.md).
All 304 programs pass first moments and paired STEP. Preserve
the 28 clearance successes and 28 construction errors. Side-wall
crossings remain open. Rust passed 1,230 with four ignored.
Python passed 1,103 with 18 skipped. The optional run passed
113. GPU and production kernel parity remain unverified.

The [adOCCT comparison](../benchmarks/adocct.md) at `122a57748` confirmed all 400
SolidGrad first-moment and gradient cases. adOCCT matched 200/208 continuous
inertia cases and built all eight wall-crossing solids. Four of those
crossings passed the volume gradient check. Preserve both construction
orders when repeating the comparison. The benchmark is optional.

## Next milestone

Follow the [unified roadmap](../../KERNEL_GOAL.md#architecture-milestone).
The [hybrid methods](../../KERNEL_GOAL.md#extend-the-existing-hybrid-approach)
apply throughout. Update this table in place with verified evidence.

| Phase | Status | Evidence needed to advance |
| --- | --- | --- |
| A0 | Active | [First controls](../benchmarks/architecture.md) passed. Native counters, memory and cost budgets remain open |
| A1 | Pending | Native Boolean history verified on final entities |
| A2 | Pending | Shared B-rep types, compatible callers and export |
| A3 | Pending | Primitive, transform and cut JVP/VJP rules, including invalid motions under cancellation |
| A4 | Pending | Shared reverse pass on a branching graph, independent mesh and continuous validity |
| A5 | Pending | Fillet reuse, edits and events, regressions and comparison with A0 |
| A6 | Gated | All [acceptance checks](../../KERNEL_GOAL.md#when-to-resume-feature-expansion) verified before expansion |

**A0 progress.** The [first controls](../benchmarks/architecture.md) use
driver `c492e83c` and kernel `26133613c`. All three mesh controls, both plate
comparisons and seven translation configurations passed. The installed
release extension was `python/solidgrad/_solidgrad.abi3.so` (hash in the
[manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/58ca69694c757db2f4c7bcd5acb0f70b6320ec28/results/architecture/a0-controls-c492e83c/manifest.json)).
Run the [baseline commands](../../benchmarks/README.md#architecture-baseline)
and `python -m pytest -q -rs tests` (1,127 passed, 18 skipped for the optional
joined-bore build and CUDA/nvdiffrast). No native code changed in this round.

**Next action for A0.** Instrument the executed through-cut path from split
and sewing maps to final entities, actual matching and node visits, dependent
rows, probes and rebuilds. The public statistics method reruns synthesis.
Measure retained and peak memory across the same workloads. Set cost budgets
before A1. Keep the driver tolerances and all A6 acceptance checks active.

## Feature backlog

1. [Continuous centroidal inertia](../kernel-targets.md#continuous-centroidal-inertia).
   In the historical replay checkout, extract [inertia136.py](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/slot-moments/inertia136.py.gz),
   `sections.py.gz` and `contact.py.gz` from [Round 134](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-clearance.md)
   plus [original](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/slot-moments/after/original.json.gz) and
   [confirmation](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/slot-moments/after/confirmation.json.gz) JSON files
   to one directory. Run
   `PYTHONPATH=tests:scripts python path/to/inertia136.py path/to/inertia136.json`.
   The 208 formulas use centered second moments, xx, yy, zz,
   xy, xz and yz inertia components. Compare all rates. Extend
   the [section flux](../../crates/solidgrad-core/src/seed/plate/trimmed.rs)
   with position products in the moving midplane. Start with
   the slot families. Preserve existing plate and simulation
   interfaces. Track costs separately. Reserve seed 137218 until
   the method is fixed.
2. The blind rotation result is limited to a single complete
   cylinder with ample cap clearance. Preserve the previous
   invalid inputs, partition boundaries, angular variation and
   early failed trial. More general trims, cost of dense grids,
   deeper histories and noisy recovery remain open.
3. Keep the optional joined measurements and mesh slopes
   separate. The initial and reserved cohorts are regression
   data. Coarse slope bias, ordinary near-contact misses and
   the 32 fresh mesh switches remain open.
4. Track explicit material correspondence for more general
   surfaces and Boolean features. The line prism flag relies
   on intact plane order and origin motion. Do not infer it
   from locally flat faces alone.
5. [Fresh mesh stability](../kernel-targets.md#fresh-tessellation-and-local-motion)
   remains open. All nine cost alternatives moved switches to
   earlier stocks. The solver guard protects the loss and leaves
   geometry unchanged. Retain the two strict failures on stock 7,
   the wider screens and the 180 passing radius cases. Prefer an
   explicit material correspondence strategy over more cost tuning.
   Keep seed 375219 for a new tessellation candidate. The [layout
   tests](../../tests/geometry/test_mesh_layout.py) currently use the actual
   stock 7 flip to exercise rollback. Preserve that coverage when
   changing the tessellator.
6. Deeper histories, general curved Boolean
   operations, multi-step recovery, thin axial gaps and external
   parity remain open. CUDA and nvdiffrast are needed for the GPU
   checks.

See [earlier checkpoints](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/kernel-continuation.md#earlier-results) for individual rounds.
