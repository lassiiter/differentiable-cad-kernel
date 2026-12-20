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
| A0 | Verified | [Trace and controls](../benchmarks/architecture.md), [migration budgets](../benchmarks/architecture.md#migration-budgets) |
| A1 | Active | Face ancestry and [rim records](../benchmarks/through-cut-rims.md) verified on supported cuts. Near-alignment failures and shared input links remain open. |
| A2 | Pending | Shared B-rep types, compatible callers and export |
| A3 | Pending | Primitive, transform and cut JVP/VJP rules, including invalid motions under cancellation |
| A4 | Pending | Shared reverse pass on a branching graph, independent mesh and continuous validity |
| A5 | Pending | Fillet reuse, edits and events, regressions and comparison with A0 |
| A6 | Gated | All [acceptance checks](../../KERNEL_GOAL.md#when-to-resume-feature-expansion) verified before expansion |

**A0 verified.** Use the [baseline](../benchmarks/architecture.md) and
[native commands](../../benchmarks/README.md#native-work-and-memory).
Revision `99004d31` adds opt-in diagnostics. All ten workloads passed with
no derivative probes or rebuilds. The separate prism control detected the
expected probe. The [native manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/fab52144593be06eda17018297a2e673419a193f/results/architecture/a0-native-99004d31/manifest.json)
records the hashes, including the rebuilt release extension
`python/solidgrad/_solidgrad.abi3.so`.

- `cargo test --release --locked --no-fail-fast` passed 1,231 with five
  ignored. The opt-in trace test passed separately. Two ignored STEP tests
  passed via `python validation/occt/void_exchange.py` (seven round trips).
  Two diagnostic tests and the long flywheel canary remain unrun.
- `python -m pytest -q -rs tests` passed 1,127 with 18 skips for the optional
  joined-bore build and CUDA/nvdiffrast. The [revolution check](../../KERNEL_GOAL.md#2-start-or-resume-a-session)
  passed 30 solids and 42 derivative rows.

**A1 face ancestry verified.** Revision `a36afe01f` adds [optional history](../decisions/0002-through-cut-history.md)
to the Rust exact difference. The [initial five regressions](../../crates/solidgrad-booleans/tests/through_cut_history.rs)
cover edits, rotated plates, successive holes, a disjoint shortcut and a
touching-bore refusal. All three edited configurations tracked 13 fragments
through selection and repair to seven output faces. The stock disk and tool
wall with the same local key remained distinct. Mesh positions, normals,
indices and face IDs matched ordinary builds exactly.

**A1 rim correspondence.** Revision `56fc9c5c` carries both intersection
circles, finite tool bounds, tolerances and final grid and seam points.
The [eight tests](../../crates/solidgrad-booleans/tests/through_cut_history.rs)
include cutter spin, repeated cuts and flush-end ambiguity. The
[174-case sweep](../benchmarks/through-cut-rims.md) preserved ordinary mesh
and checked diagnostics on every case. It verified 48 histories and
refused 86 analytic results and all 40 triangle fallbacks near contact.
The graph and gradient paths still use their existing implementations.

- `cargo test --release --locked --offline --no-fail-fast` passed 1,239
  with five ignored. Both ignored STEP tests passed separately across seven
  round trips. Two diagnostics and the flywheel canary remain unrun.
- After `maturin develop --locked --release --uv`, Python loaded
  `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `7ae166618b2c4547fdc25b1e8dea5882ae29884fc449cec1f51235476d6a2d42`.
  `python -m pytest -q -rs tests` passed 1,127 with 18 skips for the optional
  joined-bore build and CUDA/nvdiffrast. The revolution check passed 30/30
  solids and 42/42 derivative rows.
- All three `python -m benchmarks.gradients.architecture` cases passed.
  With recording disabled, the ten native workloads and prism control
  reproduced [A0 native output](https://github.com/lassiiter/solidgrad-benchmarks/blob/fab52144593be06eda17018297a2e673419a193f/results/architecture/a0-native-99004d31/native.json)
  byte for byte. Recorder overhead remains unmeasured.

**Next action for A1.** Resolve the [directional seam failure](../benchmarks/through-cut-rims.md#where-correspondence-fails)
before relying on this record. Minimize the opposite spins on the same
cylinder. Inspect the `SPIKE_U` chain split in
[band parsing](../../crates/solidgrad-booleans/src/cyl_band.rs), both
seam endpoints, fine merge and coarse boundary repair. Preserve separate grid and seam witnesses when
geometrically resolvable. Refuse ambiguous motion at coincidence. Replay
all 174 rows, including cutter-end cases, against the archived baseline.
Then link the two differences in the shared-tool graph through explicit
build identities. Verify the final entities and incompatible motions
before extracting shared types in A2.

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
