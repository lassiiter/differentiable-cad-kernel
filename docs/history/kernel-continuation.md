# Kernel development checkpoint

> History. This describes the core that `solidgrad-kernel` replaced in December 2026.

Resume on `codex/kernel-development`. Check both remote branches, the
local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.165 matrix](kernel-targets.md) and the latest results. The owner
has authorized pushing each verified checkpoint to both
`codex/kernel-development` and `main`. Preserve intervening commits and
verify that both remote branches point to the same checkpoint.

## IDR integration

Adopted the [IDR handoff rules](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#idr-integration)
from `dddf2a25` in `6e4e566d`. IDR runs reconstruction, selects
the kernel version and scores results. SolidGrad verifies reusable
CAD programs through the installed Python API and native exports.
Check the [current IDR checkpoint](https://github.com/lassiiter/inverse-differentiable-renderer/blob/main/docs/architecture/idr-continuation.md)
at each milestone. Prioritize reproducible correctness and delivery
failures alongside the general roadmap.

The [IDR milestone review](https://github.com/lassiiter/inverse-differentiable-renderer/blob/31d68ee52a27cc9f17c57b4460e41f732f422abd/docs/architecture/idr-continuation.md#l5-and-solidgrad-handoff)
at `31d68ee5` reviewed SolidGrad `e68f9a83` and reports no pending
kernel defect. Its local solids do not exercise these tilted slot cuts. [Downstream replay](https://github.com/lassiiter/inverse-differentiable-renderer/blob/343168a55630a737b689357890a5e2af86227f56/docs/results/kernel-ca557f1.json)
confirmed both v1 programs and the step, cup and loop controls on
`ca557f1f` in isolation. Image replay
is pending on that candidate. L5 stays on `592d0be6` and U2 on
`890a8d55`. IDR owns image fitting and independent evaluation.
Later kernel builds have local compatibility results only.

| Case, v1 | Height probes, mm | Kernel result |
| --- | --- | --- |
| IDR-RBOX-001 | 72, 90, 99 | Recovered 90 mm, verified +10% edit |
| IDR-SLOT-001 | 8, 10, 11 | Recovered 10 mm, verified +10% edit |

Use the [build and replay commands](../../validation/idr/README.md)
and run `python -I validation/idr/compatibility.py`. The Linux
wheel at `eb510ad4` had SHA-256
`9ae0eefb497caba6b160561cb98035ad0203c2d41711fbbcfd182d83ae93185a`.
The installed wheel and editable extension gave identical
[measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/idr.json). Both recovered a scalar height
from known span at a 20% low start. Mesh volume rates agreed with
fresh ±0.01 mm rebuilds within 2.4 × 10⁻¹² of section area.
Continuous rates matched analytic area. Normal rates were zero,
triangle face IDs stayed stable, plain stock signatures were
rejected and all 12 direct and captured STEP files passed local
bounds, center and volume checks. No local probes or full fallback
parameters. The cases cover a vertically rounded extrusion and a
centered through slot. Photo inference and simulation remain with IDR.

## Repository migration

The [evidence archive](https://github.com/lassiiter/solidgrad-benchmarks/tree/83223eb9fbb6e97648541fead7c3dcf3992f5554)
contains the original studies through SolidGrad `0ddbd2714`. Use the
[replay instructions](../../validation/README.md) for old scripts.
Keep new raw runs outside the kernel. See [Contributing](../../CONTRIBUTING.md)
for the current test commands. The [architecture review](../benchmarks/architecture-acceptance.md)
cleared the two example families for A6.

## Earlier modeling results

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

Follow the [unified roadmap](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#architecture-milestone).
The [hybrid methods](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#extend-the-existing-hybrid-approach)
apply throughout. Update this table in place with verified evidence.

| Phase | Status | Evidence needed to advance |
| --- | --- | --- |
| A0 | Verified | [Trace and controls](../benchmarks/architecture.md), [migration budgets](../benchmarks/architecture.md#migration-budgets) |
| A1 | Verified for independent through-cuts | [Rim records](../benchmarks/through-cut-rims.md), [shared inputs and final remapping](../benchmarks/shared-tool-history.md). Motion validity belongs to A3. |
| A2 | Verified | [Shared B-rep, construction identity and compatibility](../benchmarks/brep-compatibility.md) |
| A3 | Verified for fixed-axis rim positions | [Local rim motion](../benchmarks/rim-motion.md), [primitive, placement and scalar rules](../benchmarks/rim-parameters.md) |
| A4 | Verified for fixed-axis plate positions and moments | [Shared rim traversal](../benchmarks/shared-rim-pass.md) and [plate moments](../benchmarks/plate-moments.md) verified together with [full mesh, replay and joint gradients](../benchmarks/frozen-plate.md). |
| A5 | Verified for both examples | [Box fillet history](../benchmarks/fillet-history.md), [motion](../benchmarks/fillet-motion.md) and [mesh closure, edit replay and rollback](../benchmarks/fillet-replay.md) verified. [Seam validity and tangency rank](../benchmarks/motion-validity.md) verified for these controls. [Equivalent orders](../benchmarks/construction-order.md) verified within scope. [Acceptance review](../benchmarks/architecture-acceptance.md) passed. |
| A6 | Active | [Continuous slot inertia](../benchmarks/plate-inertia.md) verified on the development inputs. [Recorded ownership](../benchmarks/slot-history.md) verified. [Shared reverse](../benchmarks/inertia-reverse.md) and [96 reserved programs](../benchmarks/inertia-confirmation.md) verified. [Side-wall failure diagnosis](../benchmarks/slot-wall.md) verified. [48 exits](../benchmarks/slot-notch.md) verified. [40 circular junction cases](../benchmarks/slot-junction.md) verified. [72 of 96 wider edits](../benchmarks/slot-replay.md) replay and 24 require recapture. [Replay memory targets](../benchmarks/slot-replay-memory.md) passed. [64 regular straight and circular exits](../benchmarks/slot-mixed.md) verified. [32 exact changes of support](../benchmarks/slot-support.md) verified. [320 of 384 offsets](../benchmarks/slot-strips.md) verified. [28 unpaired translated cuts](../benchmarks/slot-closure.md) now refuse. [438 STEP imports](../benchmarks/slot-step.md) now pass. [Translated inertia](../benchmarks/slot-frame.md) improved from 27 to 20 misses. [Tilted cylinders](../benchmarks/cylinder-orientation.md) now retain positive volume across 436 imports. [Shared cap circles](../benchmarks/slot-stations.md) match all 76 affected rims. [Standalone placements](../benchmarks/slot-placement.md) match OCCT for 78 translations and 80 rotations. [Matching cap directions](../benchmarks/slot-cap-frames.md) recovered five more programs. [Explicit wall curves](../benchmarks/slot-trim-closure.md) left the same 15 misses. [Short transverse arcs](../benchmarks/slot-short-arcs.md) now follow their cylinders. [Sweep recovery](../benchmarks/slot-volume.md) retained eight more cuts. [Split arc motion](../benchmarks/slot-meridian.md) passed 240 checks. [Stock translations](../benchmarks/slot-stock.md) now return all 60 pullbacks. [Centroidal inertia](../benchmarks/slot-centroid.md) passed 164 transpose checks. [Tilted mesh closure](../benchmarks/slot-tilted-mesh.md) passed 384 captures and restored eight inertia cases. [Angular motion](../benchmarks/slot-tilted-spin.md) passed 192 placed and 48 oblique checks. [Fresh layout stability](../benchmarks/slot-tilted-layout.md) passed 192 placed, 192 local, 48 oblique and 144 unseen `seed 159` checks with 192/192 local-to-placed parity. [Distant operand-first construction](../benchmarks/slot-distant-construction.md) recovered all 20 prior build failures in the 192 inertia controls (192/192), recovered `10⁸ mm` cases 52 and 64 (156/337) and passed 48/48 unseen `seed 160` distant cuts (32 tilted). [Operand-first and pre-rotation distant centroidal inertia](../benchmarks/slot-operand-inertia.md) passed all 192/192 transpose (`5.43 × 10⁻¹⁴`), exact-program (`2.23 × 10⁻¹³`) and quadrature (`4.54 × 10⁻¹³`) checks, 192/192 separate-`Translate` controls (`4.15 × 10⁻¹³`), 48/48 unseen `common = ±10⁷, ±10⁸` 15-parameter tilted variants (`9.15 × 10⁻¹³`), 48/48 `seed 160` cuts (`0.0` parity) and 24/24 unseen `seed 161` `Translate -> Rotate/RotateAxis` cuts and prisms (`8.03 × 10⁻¹²`). [Certified drilled-plate inertia](../benchmarks/drilled-plate-inertia.md) passed all 18/18 feature-matrix cases across all six families (`≤ 6.40 × 10⁻¹²` OCCT, `0.00` resolution/inference parity, 18/18 `gradcheck`), 18/18 distant `10⁸ mm` cases (`8.64 × 10⁻¹⁶` val / `4.55 × 10⁻¹³` Jac) and 48/48 unseen `seed 162` 3D-posed multi-feature plates (`≤ 8.19 × 10⁻¹²` OCCT, `5.49 × 10⁻⁹` FD) with zero probes/fallbacks and `0 B` heap delta. [Shared reverse drilled-plate inertia](../benchmarks/drilled-inertia-reverse.md) passed all 18/18 feature-matrix (`≤ 1.59 × 10⁻¹⁵`, 18/18 `gradcheck`), 18/18 distant `10⁸ mm` (`7.66 × 10⁻¹⁶` vs origin), 48/48 `seed 162` (`≤ 1.41 × 10⁻¹⁵`) and 48/48 unseen `seed 163` (`≤ 8.63 × 10⁻¹⁵`, `4.77 × 10⁻¹⁶` shared-shift cancellation) transpose checks, all 5 zero-load soundness refusals, and O(1) `P = 8, 32, 128` scaling (`17.9×` first / `403.6×` repeat speedup at `P = 128`, `0 B` heap delta). [Distant tilted drilled-plate mesh closure and motion](../benchmarks/drilled-distant-mesh.md) passed all 54/54 `v1.162` captures at `n ∈ {24, 48, 128}` (`0` open / `0` bad-winding edges, exact count parity, `≤ 2.45 × 10⁻⁷ mm` position / `≤ 3.96 × 10⁻⁸` dim / `≤ 3.48 × 10⁻⁸` centered all-param / `≤ 3.03 × 10⁻⁷` normal), 24/24 all-12-family `10⁸ mm` captures (`trailing_1e8` and `post_euler_1e8`, `≤ 1.6 × 10⁻⁷` origin FD, `12/12` distant frozen replays) and 48/48 unseen `seed 164` `10⁶–10⁸ mm` 3D-tilted plates (`≤ 1.25 × 10⁻⁷ mm`, `0` probes/fallbacks) while eliminating the `O(scale² · ε)` coaxial `Cylinder ∩ Cone` gauge leak (`1.985 × 10⁻³ -> 1.942 × 10⁻⁹ mm/deg`) with `0 B` A5 heap delta. Next, add continuous mass properties and an O(1) shared reverse pass for intact full-turn revolved solids (`v1.165`). Preserve the [A5 regression limits](../benchmarks/architecture.md#migration-budgets). |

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
  joined-bore build and CUDA/nvdiffrast. The [revolution check](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#2-start-or-resume-a-session)
  passed 30 solids and 42 derivative rows.

**A1 face ancestry verified.** Revision `a36afe01f` adds [optional history](../decisions/0002-through-cut-history.md)
to the Rust exact difference. The [initial five regressions](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/tests/through_cut_history.rs)
cover edits, rotated plates, successive holes, a disjoint shortcut and a
touching-bore refusal. All three edited configurations tracked 13 fragments
through selection and repair to seven output faces. The stock disk and tool
wall with the same local key remained distinct. Mesh positions, normals,
indices and face IDs matched ordinary builds exactly.

**A1 rim correspondence.** Revision `56fc9c5c` records the circles, tool
bounds, tolerances and final grid and seam points. The [174-case replay](../benchmarks/through-cut-rims.md)
at `9fbbdeee` eliminated all 28 seam fallbacks. History is verified on
108/174 cases. The 36 sub-tolerance seam offsets explicitly refuse
correspondence. All 36 tool-end results are unchanged, including 12
triangle fallbacks. The [spin checks](../benchmarks/through-cut-rims.md#spin-and-replay)
passed 22/27 replay probes with five event refusals. The [A5 validity check](../benchmarks/motion-validity.md)
supersedes the original spin result at exact alignment.
Differently sampled meshes at opposite spins of magnitude 5.5e-7 rad
remain open. The gradient path does not yet consume the optional record.

- `cargo test --release --locked --offline --no-fail-fast` passed 1,242
  with five ignored. The trace control passed separately. Both ignored STEP
  tests passed across seven round trips. Two diagnostics and the flywheel
  canary remain unrun.
- After `maturin develop --locked --release --uv`, Python loaded
  `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `b444d7064fe520fc399d012fe171a676e5fd98ff555f13f7f9ddb8a723d50607`.
  `python -m pytest -q -rs tests` passed 1,142 with 18 skips for CUDA,
  nvdiffrast and the optional joined-bore study. The 16 arc-phase tests
  passed again after adding normal checks. The revolution comparison
  passed 30/30 solids and 42/42 derivative rows.
- `python -m benchmarks.gradients.architecture` passed all three cases.
  The ten [A0 workloads](../benchmarks/architecture.md#migration-budgets)
  and prism control preserved mesh and moment outputs and phase work
  counts. Live and peak requested bytes increased by at most 160 bytes,
  within budget. All samples released their measured allocations.

**A1 graph composition verified.** Revision `7c5adf75` adds an optional
[recorded build](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/history.rs).
All seven stock inputs to the second cut resolve to the first result.
The [native tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/shared_tool_history.rs)
cover both orders, stale references, coincident placements with opposite
rates, earlier seams, a third cut and failures. In the [seeded comparison](../benchmarks/shared-tool-history.md),
all 80 ordinary and recorded builds agreed. The 64 regular cases preserved
23,216 points. All 16 sub-tolerance offsets explicitly refused history.
The six-node build retained 25,728 extra bytes with recording enabled.
Resolving four rims did no additional builds. General face merges and
moving a drilled plate between cuts are outside this proof.

- The release Rust suite passed 1,247 with five ignored. The trace
  control passed separately. Both ignored STEP tests passed across seven
  round trips. Two diagnostics and the flywheel canary remain unrun.
- After `maturin develop --release --locked --uv`, Python loaded
  `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `fae626869e492ce6dbfd96203566c650d07872ae428108849eef9d14e37ff799`.
  Pytest passed 1,143 with 18 CUDA, nvdiffrast or optional joined-bore
  skips. OCCT passed 30/30 solids and 42/42 derivative rows.
- All three architecture comparisons passed. The ten A0 workloads and
  prism control produced the same work, derivative and heap results
  as the prior seam checkpoint with history disabled.

**A2 shared representation.** `386e92bb` moved the editable solid to
[solidgrad-brep](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-brep/src/lib.rs) with an identical
re-export. `5fc1566e` moved execution identity and scoped face references
there. Keep Boolean spaces, splits, wall maps and rim witnesses local.
The [reader inventory](../decisions/0003-shared-brep.md#topology-fields-still-in-use)
covers all 21 feature fields. No field was removed.

- [Compatibility checks](../benchmarks/brep-compatibility.md) passed
  selection, tessellation and STEP after dropping history. All three
  serialized programs, topology signatures, mesh buffers and STEP files
  matched A1. Both construction sweeps, spin results, native derivative
  outputs, work counters and heap samples also matched.
- The full release suite passed 1,250 Rust tests with five ignored. The
  trace test passed separately. Both ignored STEP tests passed across
  seven round trips. Two diagnostics and the flywheel canary remain
  unrun. All workspace targets checked. Clippy passed for the new crate.
- Rebuilt `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `79162a775c84da310508fa6bf670e731612de7f8cc0361cd193f1ad6cf85de35`.
  The first Python run exceeded the circular-pattern synthesis time
  limit during compilation. The focused and full repeats passed.
  Pytest passed 1,145 with 18 GPU or optional joined-bore skips.
  OCCT passed 30 solids and 42 derivative rows, plus both shared-tool edits.

**A3 local rule.** [Local rim motion](../benchmarks/rim-motion.md)
at `5ab78374` binds final vertices to their original cap and wall.
It takes explicit local rates. Forward and reverse agreed with the
checked mesh path in 1,312 point comparisons across four directions. All 56
comparable edit pairs passed. The remaining pair crossed a grid boundary.
Keep that case, both near-seam refusals and the tool-end refusal.
A zero cotangent still carries the shared grid and meridian constraint.

- The six-node control took 348 implicit solves and 348 transposes,
  with no derivative probes or rebuilds. A2 measurements of A0 work and heap use,
  A1 shared history and A2 compatibility reproduced exactly.
- Default Rust passed 1,254 with five ignored. Both trace tests and
  both separately invoked STEP tests passed, covering seven round trips.
  Two diagnostics and the flywheel canary remain unrun.
- Rebuilt `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `0f114cdff268dd9b8ae96940211db19f294e6a62a6c0d1533359607eaa6ffbd2`.
  Pytest passed 1,145 with 18 GPU or optional joined-bore skips.
  OCCT passed 30 solids and 42 derivative rows.

**A3 verified for fixed-axis rim positions.** [Parameter adapters](../benchmarks/rim-parameters.md)
at `d636779a` bind to the original evaluation and differentiate the plate,
tool and their axial placements. All 1,312 checked point comparisons
reproduced the local result. The five-direction rotation-after-translation
case passed 1,750 fresh and analytic comparisons. Replaying the scalar
rates in authored order fixed a false acceptance and a false rejection
at a welded seam. Preserve that check even with zero downstream weights.
The ordinary Python and Rust gradient paths remain unchanged.

- The two local rim adapters each traverse their placement chain. At
  depth 64 they took 128 scalar steps in each direction for 1, 8, 32
  and 64 parameters. The opt-in history retained 16 additional heap
  bytes for the two input values. Default native measurements and the
  geometry, mesh and STEP controls matched the previous checkpoint.
- Rust passed 1,258 with five ignored. Both trace tests and both separately
  invoked STEP tests passed, covering seven round trips. Two diagnostics
  and the flywheel canary remain unrun. All workspace targets checked.
- Rebuilt `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `0966375520f3dc414142576afe5f49426e88edbe9bca613100519b2b25b61d1a`.
  Pytest passed 1,145 with 18 GPU or optional joined-bore skips.
  OCCT passed 30 solids and 42 derivative rows.

**A4 rim positions verified.** [Shared rim traversal](../benchmarks/shared-rim-pass.md)
at `7d734055` is opt-in. It sums the four final rim contributions in
one traversal. The two placements accumulate at their common cylinder.
Both branching programs visited each of six nodes once per direction.
The worst weighted error on 56 fresh edit pairs was 2.43e-8. One pair
still changed sampling. Keep the independent spin and cancellation
regressions. This checkpoint covers rim positions only.
Setup was faster on eight of nine plate controls. Reverse medians were
roughly unchanged to 8.4% slower. Measure station and graph costs
separately, including new working memory, before the A5 budget check.

- Release Rust passed 1,259 with five ignored. Both trace tests and
  both separate STEP tests passed across seven round trips. Two diagnostics
  and the flywheel canary remain unrun. All workspace targets checked.
- Rebuilt `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `6d1608afe81683b4b365546be8484dc18c52827981c01750e31e8748613ac06e`.
  Pytest passed 1,145 with 18 GPU or optional joined-bore skips.
  OCCT passed 30 solids and 42 derivative rows.

**A4 continuous observation verified on recorded through-cuts.**
[Plate moments and joint rim loss](../benchmarks/plate-moments.md) at
`9233204b` use the final B-rep for values and accumulate signed section
derivatives in the shared traversal. Nine captures agreed exactly with
the existing Jacobian. All 57 continuous and 56 comparable joint edit
pairs passed. The 91-to-92 sample change still has no joint comparison.
Pure spin at a welded seam is valid for moments alone. Preserve the
joint refusal even for zero position weights. Ambiguous construction
records remain unsupported. Both branching traces visited each node
once per direction. The public Python path is unchanged.

- Release Rust passed 1,261 with five ignored. Both trace tests passed.
  Two separate STEP tests verified seven round trips. Two diagnostics
  and the flywheel canary remain unrun. All workspace targets checked.
- Rebuilt `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `caba10a33c32cd01e88320b2fc8df45d6bd68d00ef679cf53de6e53997adbe05`.
  Pytest passed 1,145 with 18 GPU or optional joined-bore skips.
  OCCT passed 30 solids and 42 derivative rows.

**A4 verified for through-cut positions and moments.**
[Full position traversal](../benchmarks/frozen-plate.md) at `43c6005c`
uses all frozen positions, including stock corners, arc samples and wall
interiors. Across four resolutions all 19,024 checked position rates
passed. The seeded sweep passed all 56 comparable edit pairs and refused
the changed grid. Replay also refused a seam crossing with unchanged
signature. Both branching traces visited each graph and scalar operation
once per direction for a combined 1,748-position and four-moment loss.

- All nine plate inputs met the A0 timing and heap limits. On the shared
  cutter, first position backward took about 0.10 ms against 1.00–1.04 ms
  for Capture. Construction still took about 20 ms. This opt-in Rust
  position path excludes normals. Python and the optimizer are unchanged.
- Release Rust passed 1,264 with five ignored. Two trace tests and two
  separate STEP tests passed, covering seven round trips. Two diagnostics
  and the flywheel canary remain unrun. All workspace targets checked.
- Rebuilt `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `942191e704a42313cd1ad67c74ac1ac88d6f76e1d13633fb2c77bf9ce7a4384e`.
  Pytest passed 1,145 with 18 GPU or optional joined-bore skips.
  OCCT passed 30 solids and 42 derivative rows.

**A5 recorded motion verified.** [Construction](../benchmarks/fillet-history.md)
at `b8292b97` links all 26 faces and 24 welded trims to the original
stock. [Motion](../benchmarks/fillet-motion.md) at `ec5df08a` shares
node traversal and scalar linearization with the plate graph. The new
Rust position VJP visits both A0 box nodes once, eliminates 312 wall
tests and checks 120 dependent rows over the entire local motion space,
even at zero loss. The ordinary Python path remains the reference.

- All 244 directions passed checked forward, reverse, adjoint and rebuilt
  comparisons. A false incidence fix recovered three near-contact cases.
  Radius 4.9999 on a side-10 cube passes independent fresh differences
  but generic replay refuses four perturbations. Builds still refuse
  4.99999, 4.999999, 5 and 5.0001. Preserve these distinctions.
- Both paired timing runs and the separate heap run met all ten A0
  workload budgets. Nine plate traces matched A4. Keep the coverage
  difference between ordinary capture with normals and recorded positions.
- Release Rust passed 1,274 with five ignored. Three instrumented tests
  and both separate exchange tests passed, including seven STEP round
  trips. Two diagnostics and the long flywheel canary remain unrun.
- Pytest passed 1,146 with 18 GPU or optional joined-bore skips using
  `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `b586487d351b2ba400cdfdaf6438a6b6b0910dde7d9ac1f9e3a62922c4136e1e`.
  OCCT passed 30 solids and 42 derivative rows.

**A5 box replay and optimizer checks.** The [closure sweep and replay](../benchmarks/fillet-replay.md)
at `7e1d1e6d` supersede the near-contact mesh evidence above. The
local rates were accurate even with open edges. Using a common weld
tolerance for precise rounded-box samples reduced defective meshes
from 31/56 to 0/56. Recorded replay verifies ordered generating walls,
trim loops and samples on a fresh graph. It accepted all 240 edits
and all 32 near-contact perturbations. Generic replay still refused
the latter. The Python optimizer now rejects nonfinite gradients in
all groups before Adam. Two invalid trials restored both variables,
then a new run accepted a smaller step inside the contact limit.

- All ten workloads met the A0 timing and heap limits in the paired
  comparisons. Nine plate traces matched the previous checkpoint.
- Release Rust passed 1,280 with five ignored. All three instrumented
  tests and two separate exchange tests passed across seven STEP
  round trips. Two diagnostics and the long flywheel remain unrun.
- Pytest passed 1,149 with 18 GPU or optional joined-bore skips using
  `python/solidgrad/_solidgrad.abi3.so` with SHA-256
  `a28209fa1f52858c9f473686097251c60201d40cdd6d9cf40dee9fc5054cd889`.
  OCCT passed 30 solids and 42 derivative rows.

**A5 motion validity.** [Bore seams and fillet tangency](../benchmarks/motion-validity.md)
at `d34b4c42` connect recorded through-cut restrictions to ordinary
captures. A welded or ambiguous spin now stops a full mesh gradient
even under zero load. Independent radius motion and continuous moments
remain available. A free seam needs retained solids to differentiate
spin. The optimizer rejects a restricted initial capture before the
loss and backtracks from a restricted trial. All 504 valid rank-one
fillet systems recovered the expected motion with tangency constraints
and rejected a contradictory row.

- The 29-angle sweep produced 29 closed meshes, 29 zero volume rates
  and three refusals before replay. Of 78 attempted differences, 76
  passed and two changed topology. Preserve the sampling asymmetry.
- Release Rust passed 1,280 with five ignored. The two motion suites
  then passed all 11 including two new tests. Three instrumented tests
  and both separate STEP tests passed with seven round trips. Two
  diagnostics and the long flywheel remain unrun. All ten A0 workloads
  met the time and memory limits.
- Pytest passed 1,161 with 18 optional joined-bore or GPU skips after
  a timing failure during concurrent compilation. The rebuilt extension
  `python/solidgrad/_solidgrad.abi3.so` has SHA-256
  `8cfdfd01277607a3571a06c88acb8616ab8cbcc888535cd5473c2ffb101d3823`.
  OCCT passed 30 solids and 42 derivative rows.

**A5 equivalent orders.** At `f266e8be`, [construction order](../benchmarks/construction-order.md)
checks cover 132 reordered fillets and 54 drilled plates. All 132
fillet graphs now bind through rigid placement. The 45 reordered
plates changed triangle indices while preserving the tested moments
and joint gradients. [Permanent Rust tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/construction_order.rs)
keep foreign capture replay separate from agreement across programs.

- [Slot gradients](../../tests/geometry/test_slot_moments.py) now account
  for endpoints that rotate together. Both orders passed the same 36
  side-wall cases with analytical volume derivatives and valid single-solid
  STEP. Both refused the same 28 builds. Side-wall crossings remain open.
- Release Rust passed 1,285 with five ignored. Three trace tests passed
  separately. Two ignored STEP tests passed with seven round trips. Two
  diagnostics and the long flywheel remain unrun. All ten A0 workloads
  passed both paired timing runs and the Rust heap limits.
- Pytest passed 1,173 with 18 optional joined-bore or GPU skips. OCCT
  passed 30 solids and 42 derivative rows. Rebuilt extension
  `python/solidgrad/_solidgrad.abi3.so` has SHA-256
  `d28d88e3990060e4ca19e34251c48059fcb049a8c4990b836c18a15bfa919cde`.

**A5 acceptance.** All four [architecture checks](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#when-to-resume-feature-expansion)
passed for recorded plate positions and moments and box fillet positions.
The [report](../benchmarks/architecture-acceptance.md) links each
implementation, permanent tests, archive and reproducer. The new
[M13 test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/tests/m13_soundness_regressions.rs)
at `7ecee511` accepts rigid translation and rejects moving a tangent
plane alone even when opposite loads cancel. All 87 recorded reverse
phases used zero probes, rebuilds and surface matching. All 30 heap
checks and 49 time comparisons per run passed. The time comparison
reuses the two runs at `f266e8be` with unchanged runtime code.

- Release Rust passed 1,286 with five ignored. Three instrumented tests
  passed separately. Two ignored STEP tests passed over seven exchanges.
  Two diagnostics and the flywheel canary remain unrun.
- Pytest passed 1,173 with 18 optional joined-bore or GPU skips. The
  extension hash matches the order checkpoint. OCCT passed 30 solids and
  42 derivative comparisons. Ordinary Python backward still uses Capture.
- The [independent evaluation](kernel-targets.md#independent-evaluation)
  and general migration remain open.

**A6 continuous centroidal inertia.** At `d0023465` the [checked
reference](../benchmarks/plate-inertia.md) integrates second moments on
the moving line-and-arc section. All 208 original and confirmation
programs passed tensors, analytical Jacobians and reverse contractions
at 48 and 128 segments with fresh and retained captures. Maximum
scaled error was below 1.21e-12 across 832 observations. Additional
measurements cover tapered slots, rigid motion, STEP, finite
differences and 16 noiseless fits. Inertia raised the rank from two
to four. A half turn remains indistinguishable.

- Retain the 59 cases exceeding 1e-6 at step 1e-5 and both cases
  refused at displacement 1e8 as diagnostics. The checked path refuses
  changing arc sweeps before invoking a probe.
- Release Rust passed 1,286 with five ignored. Four instrumented tests
  passed separately. Both ignored STEP tests passed over seven exchanges.
  Two diagnostics and the flywheel canary remain unrun. Pytest
  passed 1,188 with 18 optional joined-bore or GPU skips. OCCT
  passed 30 solids and 42 derivative rows. Release extension
  `python/solidgrad/_solidgrad.abi3.so` has SHA-256
  `52be73035cf8634fd773278a81ddf90a9fd4755dcbb3b2ac1424359225c0849f`.

**A6 recorded slot history.** At `81008313`, [native matching
checks](../benchmarks/slot-history.md) verified 112 cuts and 104 prism
controls. Inertia gradients now follow recorded face keys. All 832
Python evaluations matched the reference. The 128 wall controls
retained the same 72 successes and 56 construction errors. Both A0
timing runs and all heap checks passed.

- Whole and split cuts used 40 and 48 direct transfers across four
  active columns, replacing 480 and 672 surface comparisons. Capture
  heap increased by 480 and 576 bytes respectively. The centered
  [work trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_plate_inertia.rs)
  still shows 13 seed visits and four moment columns.
- Rust passed 1,289 with five ignored. All four trace tests and both
  ignored STEP tests passed separately. Python passed 1,188 with 18
  skips. The report lists the unrun tests and existing Clippy failure.
  Release extension SHA-256 is
  `bb4890f116bbb6060584e77e71140df18225eb9b100dfae94cde56f986fd3164`.

**A6 shared inertia reverse pass.** At `9d742691` the
[opt-in pullback](../benchmarks/inertia-reverse.md) passed all 832
Python checks. It visited each reached operation once on 216 native
inputs with zero columns, searches, probes or rebuilds. It binds
fixed XY sketches, normal extrusions, in-plane tool placements,
unplaced box stock and final Euler poses. The default retains
the analytical Jacobian. Both architecture timing runs and all
heap checks passed.

- The 64-parameter, 64-translation development case measured 173 µs
  for the first shared backward versus 2,859 µs for columns, and
  44 versus 54 µs on repeat. Keep the 59 small-step discrepancies,
  two large-offset refusals and 56 rejected wall controls visible.
- Rust passed 1,289 with five ignored. Four trace tests and two
  ignored STEP tests passed separately. Pytest passed 1,205 with
  18 skips. OCCT passed 30 solids and 42 derivative checks. See
  the report for unrun cases and limits. The release extension
  SHA-256 is
  `246b3de42df0e474240ccbb43f0adc21852b3de467de2201a483379dabbff7c5`.

**A6 reserved slot confirmation.** Both paths at `9d742691` passed
all 384 pairs and 96 STEP reimports on the [first run](../benchmarks/inertia-confirmation.md).
The extension is unchanged. The 64 focused Python tests and four
trace tests passed. Ordinary architecture checks matched A5. Keep
the 35 small-step discrepancies visible. Seed 137218 is consumed.
Independent evaluation remains open.

**A6 side-wall diagnosis.** At `955e49f1` the [native trace](../benchmarks/slot-wall.md)
found the two correct intersection locations on all 48 exits.
The cap and wall intervals already disagreed before sewing on both
caps. All 24 shallow exits also had three uses of each generator.
The original 128 rows matched A5. All 20 independent OCCT shapes
and external STEP reimports passed. The release extension is unchanged.
The eight new guard tests bring the focused Python count to 94.
Pytest passed 1,213 with 18 optional skips. Four traced Rust tests
passed. The full Rust suite was not rerun. This checkpoint isolated the defect.

**A6 transverse slot repair.** At `8386d5c2` a [single trimmed
contour](../benchmarks/slot-notch.md) pairs each cap with the surviving
walls. Directed source intervals distinguish multiple fragments on a
support. All 48 exits and 88 enclosed controls build. The same 40
near-contact trials remain uncertified. All 272 meshes and 320 STEP
reimports passed. The largest scaled continuous Jacobian error was
4.46 × 10⁻¹². Native traces showed no probes or rebuilds. Finite
differences of inertia still show cancellation at small steps.
Both A5 timing runs and the heap checks passed.

The rebuilt release extension `python/solidgrad/_solidgrad.abi3.so`
had SHA-256 `6f2b7f8d433d59e15ad910d589683e232ab9eeb798b98faf435c061dd5524852`.
Rust passed 1,290 with five ignored. The two ignored exchange tests
passed separately. The five trace tests passed. Python passed 1,226
with 18 optional skips. OCCT passed the 30 revolved solids, 42 rates
and seven void exchanges. The 96 earlier confirmation programs and
832 development rows kept their accuracy. See [replay commands](https://github.com/lassiiter/solidgrad-benchmarks/blob/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2/manifest.json).

**A6 arc junction repair.** At `c86a9091` the [paired circular
intervals](../benchmarks/slot-junction.md) resolve all 12 construction
failures. All 40 programs and 40 more posed cuts passed. All
160 STEP reimports were valid single solids. Both derivative paths
reject independent arc motion. The largest scaled Jacobian error
was 1.08 × 10⁻¹¹. Small-step continuous differences remain noisy.
All 640 central pairs retained the mesh layout. Previous single-wall
controls and all A5 heap limits passed. One depth-eight build
exceeded its timing limit on the first run. Three full repeats
passed all 49 timing comparisons.

The release extension `python/solidgrad/_solidgrad.abi3.so` had
SHA-256 `7681ef9c0ad530a564f5f121aa9855d75de14a9a14c4cb020f06ad212f24e881`.
Rust passed 1,291 with five ignored and five trace tests passed
separately. Python passed 1,231 with 18 optional skips. The OCCT
checks passed for 30 revolved solids, 42 rates and seven void
exchanges including the two ignored STEP tests. See the
[commands and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/21959fda2e73cf1f8a98f91ca6690c4638b56b69/results/architecture/a6-junction-c86a9091/manifest.json).

**A6 wider slot edits.** At `dacdaf15` the [replay checks](../benchmarks/slot-replay.md)
recover 32 distance refusals and preserve the 40 previous successes.
Eight triangle switches and 16 topology changes require recapture.
Of 64 posed neighbors, 55 replay, eight change topology and one
changes angular sampling despite identical indices. All 160 edited
STEP files reimported as valid single solids. On 16 short faces the
first displaced sample agreed with a high-precision derivative
within 3.76 × 10⁻⁹. Keep the larger finite-difference errors visible.

The rebuilt release extension SHA-256 was
`1937b934451ececcbf9fc77e96770d387c64ca68c0e7eea0d2311f9cae3054a5`.
Rust passed 1,292 with five ignored and five trace tests passed
separately. Python passed 1,232 with 18 optional skips. OCCT passed
30 revolved checks, 42 rates and seven exchanges including the two
ignored STEP tests. Both A5 timing screens and all heap checks passed.
Run the [archived commands](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/manifest.json)
sequentially to keep temporary examples out of workspace checks.

**A6 replay cost.** At `7444ec77`, [releasing operands and temporary
samples](../benchmarks/slot-replay-memory.md) reduced median peak heap
on ordinary slot replay from 141,506 bytes to 72,667 for positions
and 80,720 for normals. All eight heap and 16 paired timing limits
passed. Every call used one edited solid build. The 32 wider
recoveries still require a fresh tessellation. All previous 96 edits
and 64 poses matched. The 128 additional translations passed.

Release extension SHA-256
`5d95a5746603a91273f8ca59ac30e6df35f78d2c32f51851f7d3bf4646f16247`.
Rust passed 1,292 with five ignored and five trace tests verified
separately. Python passed 1,232 with 18 optional skips. OCCT passed
30 revolved checks, 42 rates and seven void exchanges, including
both ignored STEP tests. The two A5 timing runs and 30 heap checks
passed. Use the [commands and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/ca40e2b4d80a3118a13250c0976484f403320120/results/architecture/a6-memory-7444ec77/manifest.json).

**A6 mixed exits.** At `afae0450`, [directed line clipping](../benchmarks/slot-mixed.md)
raised regular builds from 32 to 64 and complete continuous rates
from 16 to 64. All 256 STEP checks passed. The 48 additional
crossings rejected 192 stale replays. Preserve the small-step
discrepancies and the circular control timing increase. Release
extension `python/solidgrad/_solidgrad.abi3.so` SHA-256
`585e9c582ae14cd81d8af969cb5e46adc3f3599caf319eb868aca02f218c8689`.
Rust passed 1,294 with five ignored and five trace tests separately.
Python passed 1,238 with 18 optional skips. OCCT passed 30 revolved
checks, 42 rates and seven void STEP exchanges including two ignored
Rust tests. A5 and wider replay cost limits passed. See the
[commands and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/manifest.json).

**A6 exact changes of support.** At `9281ad39`, all [32 exact
junctions](../benchmarks/slot-support.md) build, export and return
continuous derivatives. Preserve refusal of mesh motion through
the cut on both capture paths, including 128 layout matches across
the event. Release extension `python/solidgrad/_solidgrad.abi3.so`
SHA-256 `7db4ad34127c4773aba237a1e7e8e3d8201f736deb83d8cf368c2056143115f2`.
Rust passed 1,297 with five ignored and five trace tests separately.
Python passed 1,243 after compilation with 18 optional skips.
OCCT passed 30 revolved checks, 42 rates and seven STEP exchanges
including two ignored tests. A5 and replay gates passed. See the
[commands and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/manifest.json).

**A6 short circular walls.** At `0f596bdf`, [320 of 384 offsets](../benchmarks/slot-strips.md)
pass trim ownership, continuous and mesh rates, up from 192. Preserve
352 solids and 1,056 native STEP reimports. At −10⁻⁸ and −10⁻¹⁰ mm,
32 builds fail and the remaining 32 have no certified motion. Keep
all 88 cap reorders and 640 crossings blocked on replay. The 96
earlier wider motion records are unchanged. See the [raw controls
and commands](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/manifest.json). Release and isolated wheel
extension SHA-256 `0fab9d2f9e1f68ad46914af0791d95eb4a6f5725bd6b8891d75aeccae862867e`.
Both IDR v1 results matched the prior binary. Rust passed 1,299
with five ignored and five isolated trace tests. Python passed
1,243 with 18 optional skips. OCCT passed 30 revolved checks, 42
rates and seven STEP exchanges including two ignored Rust tests.
A5 and wider replay cost limits passed.

**A6 translated slot closure.** The [boundary check](../benchmarks/slot-closure.md)
at `a0b5f546` rejects all 28 unpaired results. Preserve the 146
closed solids, 292 paired meshes and 191 explicit failures.

**A6 narrow cylindrical STEP faces.** At `51f1d244` the
[length-scaled extrusion](../benchmarks/slot-step.md) preserves
all 337 native records. Of 169 focused cases 167 built, all within
the area and edge budgets. Two failed at construction.

**A6 translated inertia.** At `ecd83056`, [open cylinder trims](../benchmarks/slot-frame.md)
preserve all coordinates of 8,404 vertices. All 438 imports
remain valid. Seven of 27 property misses recovered. The other
20 remain open.

**A6 tilted cylinders.** At `4b954a88` the [cap ordering change](../benchmarks/cylinder-orientation.md)
preserves positive volume on all 436 imports and all 108 boundary
controls. Five world-position volume magnitudes still miss the
tolerance before undoing the pose.

**A6 shared cap circles.** At `d25265e2`, [all 76 affected rims](../benchmarks/slot-stations.md)
match their walls. Worst error across the 20 inertia misses fell
from 2.63 × 10⁻⁶ to 7.82 × 10⁻⁷. All remain outside tolerance.
Of 160 additional offsets, 35 pass, up from two. All 80 rotated
probes miss. Cases 98 and 106 have larger peak errors. Across
six rounds on the 22 affected captures, the median export time
grew by 9.6%. Retain the timing comparison.

**A6 STEP placement.** At `1c54c472`, [both readers](../benchmarks/slot-placement.md)
agree on all 78 translation and 80 rotation trials for standalone
and assembly poses. The old standalone reader lost 76 nonzero
translations. Flat reads now reject known nonidentity poses.
Mapped items remain unsupported. The original 20 inertia misses
remain. Using local geometry with a placement adds a physical
inverse miss on 320. Keep the world representation for export.

**A6 signed face contributions.** At `e76135fb` [common cap directions](../benchmarks/slot-cap-frames.md)
recovered 66, 74, 82, 90 and 328 on the physical inverse check.
Fifteen programs still miss. The worst component fell from
7.81 × 10⁻⁷ to 1.80 × 10⁻⁷. The peaks on 330 and 336 increased.
Direct world measurement still misses on 57 of 78, with a larger
peak of 0.253. Of 160 signed offsets, 108 now pass. Of 80 Y and Z
placements, 28 pass. The 80 oblique rotations are unchanged and
all miss. The STEP placement test now selects the box by product ID.

The [wheel and editable builds](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/manifest.json) loaded extension
`467430891413b45d260d4a96197c213147497cb2e83dc798e4af124f88b2e073`.
Rust passed 1,306 with five ignored and five separate trace tests.
Python passed 1,251 with 18 optional skips. OCCT passed 30 revolved,
42 rates and seven STEP checks. Both IDR cases, 96 confirmations,
A5 and replay budgets passed. Set `RAYON_NUM_THREADS=1` for heap
and timing runs. Repeat the paired export timings because separate
processes gave a larger apparent slowdown.

**A6 trim closure.** At `42ba75b9`, [explicit wall curves](../benchmarks/slot-trim-closure.md)
left the same 15 misses and increased the largest endpoint gap from
9.57 × 10⁻⁹ to 9.39 × 10⁻⁸. Both readers retained the 3D geometry.
On 122 the chord midpoint misses its cylinder by 3.53 × 10⁻⁸.
Replacing 32 chords by arcs in edited files reduced the largest
sampled gap below 10⁻⁸. Six affected peak errors rose and eight
fell. No change in pass membership. No native code changed.
The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/manifest.json) matched all exchange and IDR controls
and passed the 32 focused tests. Retain the previous full suite
results and binaries. Repeat separate and paired export timings.

**A6 transverse rims.** At `7144d700` the [writer](../benchmarks/slot-short-arcs.md)
restored 58 circular edges on 29 solids, including all 32 from the
prototype. All 438 imports passed and the largest sampled gap across
2,340 shared edges fell below 10⁻⁸. No physical inertia pass was lost.
Cases 98, 106, 114 and 122 got worse. Keep all 15 misses, 57 direct
world misses, 80 oblique misses and five tilted cylinder discrepancies.
Correcting oblique side plane origins did not recover any real export.

The [wheel and editable extension](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/manifest.json) loaded
`7db1dc0c063e2696d8441f394f657a817d3cb0cf084d9614be93348280d124f3`.
Rust passed 1,308 with five ignored and five extra trace tests.
Python passed 1,253 with 18 optional skips. OCCT passed 30 revolved,
42 rates and seven STEP checks. Both local IDR cases, 96 confirmations,
A5 and replay passed. Set `RAYON_NUM_THREADS=1` for budget checks.
The [replay commands](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/replay.sh) use `3edeb483` as parent.

**A6 translated construction.** At `fa2556c5` the [volume trace](../benchmarks/slot-volume.md)
found open native candidates on all 21 targeted inversions. A
better resolved sweep recovered eight cuts with history. All
146 prior successes kept identical STEP bytes. Of 337 attempts
154 built and 462 imports passed validity and volume. The new
eight miss inertia, in addition to the earlier 15 inverse and
57 direct world misses. Keep 42 local-only builds open, including
13 inversions. The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/manifest.json) uses `0f19a8af`
as parent. The editable and installed wheel extension SHA-256 was
`6b9b8dd68f49497fc3d166dc4835fb114217842ccfae104db9bf6b812cb7afb5`.
Rust passed 1,310 with five ignored and five extra trace passes.
Python passed 1,253 with 18 optional skips. OCCT passed 30 revolved,
42 rates and seven STEP checks. IDR v1, 96 confirmations, A5 and
replay passed. Use one Rayon thread for budgets.

**A6 split arc motion.** At `6812f67c`, [shared edge selection](../benchmarks/slot-meridian.md)
restored the rotation on 108 of 240 captures. The other 132 kept
their derivatives. All 33,504 stations passed the angular check.
The [manifest and replay commands](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/manifest.json) use
`bc9fbbbd` as parent. The installed wheel and editable extension
shared SHA-256
`f5cdd31b108f617174fd2f6b4d20c250eb9994719a8b3f44cc2070bd3d922ac4`.
Rust passed 1,311 with five ignored and five extra trace passes.
Python passed 1,253 with 18 optional skips. OCCT passed 30 revolved,
42 rates and seven STEP checks. All 2,344 regression records, 337
build decisions, 462 imports and 192 inertia outcomes matched.
Both IDR cases, 96 confirmations, A5 and replay passed. Use one
Rayon thread for budgets.

**A6 translated stock.** At `64872309`, [weighted inertia](../benchmarks/slot-stock.md)
returned 164 of 164 eligible gradients, up from 104. All 60 new
cases passed the signed transpose threshold. Twenty construction
failures and eight closure refusals remained. All 24 new tilted
internal slots passed independent quadrature. The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/manifest.json)
uses `c0b98d92` as parent. The installed wheel and editable extension
shared SHA-256
`ad117ce9642b685b402bafb6e67b08694734510bf94340bddd2fe0d5a81dc10d`.
Rust passed 1,312 with five ignored and five extra trace tests.
Python passed 1,253 with 18 optional skips. OCCT passed 30 revolved,
42 rates and seven STEP checks. All 2,344 regression records, 240
mesh motion checks, 337 construction outcomes and 462 imports
matched. Both IDR cases, 96 confirmations, A5 and replay passed.
Use one Rayon thread for budgets.

**A6 final translation.** At `16f6e5b1`, [centroidal inertia](../benchmarks/slot-centroid.md)
passed both transpose checks on all 164 eligible captures. All 88
finished cuts passed independent quadrature. Eight signed and ten
component misses remain on the operand-first cases. Inference
stores the pretranslation tensor before releasing the operands.
The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/manifest.json) uses `e68f9a83` as parent.
The installed wheel and editable extension shared SHA-256
`b81f4733872877eb8ade185f49c49df29c1464b1d2616f83046bd4904f782bc6`.
Rust passed 1,313 with five ignored and five extra trace tests.
Python passed 1,253 with 18 optional skips. OCCT passed 30 revolved,
42 rates and seven STEP checks. The 2,248 nonconfirmation records,
240 angular checks, 337 construction outcomes and 462 imports
matched. All 832 development evaluations and 96 confirmations passed
with numerical differences documented. Local IDR, A5 and replay
passed. Use one Rayon thread for budgets.

**A6 tilted mesh closure.** At `07d2377f`, [twin rim stations](../benchmarks/slot-tilted-mesh.md)
closed all 384 meshes. All 192 paired tensors and gradients agreed.
All 192 STEP reimports were valid. The original 192 inertia attempts
now include 172 successful transposes and 20 build failures.
Operand-first errors against quadrature remain. The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/manifest.json)
uses `fb6bac07` as parent. Installed wheel and editable SHA-256
`e872317064390966dda0e6a931710ef3133b981d451fb0c24e5cb26bf5672485`.
Rust passed 1,314 with five ignored and five additional trace tests.
Python passed 1,253 with 18 optional skips. OCCT passed 30 revolved,
42 rates and seven STEP checks. The 2,344 regression records,
832 development results excluding timing, 240 station checks,
337 construction outcomes and 462 earlier imports matched.
Local IDR, A5 and replay budgets passed with one Rayon thread
for costs.

**A6 tilted slot angular motion.** At `eb510ad4`, [station recovery](../benchmarks/slot-tilted-spin.md)
resolved 82 angular velocity failures and passed all 48 arbitrary-axis
checks. All 384 meshes stayed closed, with 192 paired inertia
results and 192 STEP imports. The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/manifest.json)
uses `c5dd5ce3` as parent. Installed wheel and editable SHA-256
`19b7cc158b03fefcd20cd1b29c9d7b2c6b0ca35956a245969ebfa13853c749f6`.
Rust passed 1,315 with five ignored and five additional trace tests.
Python passed 1,253 with 18 skips. OCCT passed 30 revolved, 42 rates
and seven STEP checks. All 2,344 regression records, 832 development
results excluding timing, 240 station checks, 337 construction
outcomes and 462 earlier imports matched. Local IDR and replay
budgets passed. One A5 repeat exceeded the fillet build limit.
Both repeats on CPU 2 passed with the same binary and limits.
Use one Rayon thread for costs.

**A6 tilted slot layout stability.** At `726d410c` on `neon/solidgrad-goal`
(Windows CPU baseline `69e208af`: `rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `cadquery 2.8.0`), [perpendicular-cap flatness
and scaled fan ties](../benchmarks/slot-tilted-layout.md) stabilized all
192 placed stencils (down from 6 count changes and 117 fixed-count switches),
all 192 local controls, all 48 oblique cases (up from 7/48) and 144 unseen
`seed 159` arbitrary-axis confirmations, with 192/192 local-to-placed layout
parity and preserved `hs = 1, 2, 4` multi-step stability. All 384 closures,
192 paired inertia tensors/Jacobians, 192 STEP imports and strict `0.01°`/`0.1°`
frozen correspondence refusals held. Rebuilt `_solidgrad.pyd` SHA-256
`fc148a18fd67588388ce3de0a18f2375917065168b1d7a0f78a1fbe68613bdb6` (baseline
`39b7823e2ceb1cbd61364c943cf55ac7e93f45725c1bb8e61f2142a683f2b2e1`).
Rust passed 1,318 with five ignored (+3 regressions), 5/5 trace tests and
2/2 void STEP tests (7 round trips). Python passed 1,253 with 18 skips
(5 CUDA/nvdiffrast, 13 optional `joined-bore-study`). OCCT passed 30 revolved
solids and 42 rates. Local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed with
zero probes/fallbacks (IDR checkpoint reviewed: no pending kernel defect).
All 79/79 A5 timing checks and 30/30 Rust heap checks passed (`0 B` heap
delta, `RAYON_NUM_THREADS=1`). Raw outputs retained locally under ignored
`target/review/v1.159/` (`solidgrad-benchmarks` publication pending).

**A6 distant operand-first slot construction.** At `0c3c1b17` on
`neon/solidgrad-goal` (Windows CPU: `rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `cadquery 2.8.0`), [componentwise binary64
roundoff bounds and unified `resolved_step` refinement](../benchmarks/slot-distant-construction.md)
recovered all **20 / 20** previously failing operand-first cuts in the 192
translated slot inertia controls (**192 / 192** built, 0 mesh/probe/OCCT
failures), recovered well-clear `10⁸ mm` cases **52** and **64** (**156 / 337**,
154/154 prior preserved, 16/16 guard/zero-gap/non-tangent controls refused),
and passed **48 / 48** unseen `seed 160` distant cuts (32 3D-tilted at
`10⁶–10⁸ mm`) for closure, OCCT STEP (`max vol rel err = 9.97 × 10⁻¹⁰`),
`plate_moments`/`plate_inertia` (48/48) and angular velocity parity
(`3.58 × 10⁻⁸`, after fixing tilted split-arc generator roundoff in
`solidgrad-diff/src/seam.rs`, down from `1.97 × 10⁻²`). Rebuilt `_solidgrad.pyd`
SHA-256 `527ceb2ee3bd47dec570ec4b79a2c09fa53d1726110a94233fb7246a1d907c05`.
Rust passed 1,321 default tests with five ignored (+3 regressions), 5/5
`architecture-trace` tests and 2/2 void STEP tests (7 round trips). Python
`pytest` passed 1,253 with 18 skips (5 CUDA/nvdiffrast, 13 optional
`joined-bore-study`). OCCT revolved solids passed 30/30 solids and 42/42 rates;
`audit_ops.py` passed 19/19; local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed
(IDR checkpoint reviewed: no pending kernel defect). All `v1.159` stability
checks held (192/192 placed, 192/192 local, 192/192 parity, 48/48 oblique,
144/144 `seed 159`). All 79/79 A5 timing checks (`worst ratio = 0.859`) and
30/30 Rust heap checks (`[0, 0] B` delta, `RAYON_NUM_THREADS=1`) passed. Raw
outputs retained locally under ignored `target/review/v1.160/`
(`solidgrad-benchmarks` publication pending).

**A6 operand-first and pre-rotation distant centroidal inertia.** At
`f77e3571` on `neon/solidgrad-goal` (Windows CPU: `rustc 1.97.1`, `cargo 1.97.1`,
Python `3.12.11`, `torch 2.16.0+cpu`, `cadquery 2.8.0`), [centered section
integration with Shewchuk expansion cancellation and strict world-cut
equivalence verification](../benchmarks/slot-operand-inertia.md) passed all
**192 / 192** translated slot inertia controls for transpose (`5.43 × 10⁻¹⁴`,
down from `7.59 × 10⁻⁸`), exact evaluated program (`2.23 × 10⁻¹³`, down from
`1.10 × 10⁻⁷`), independent 64-point Gauss quadrature (`4.54 × 10⁻¹³`) and
bit-for-bit inference (`0.0`), while preserving `Expr::eval` semantics
(honestly reporting `design.py`'s `1.70 × 10⁻⁷` authored `Expr::Add` input
rounding). All **192 / 192** clean separate-`Translate` controls (`4.15 × 10⁻¹³`),
all **24 / 24** original and **48 / 48** unseen `common = ±10⁷, ±10⁸`
15-parameter tilted `variants()` (`9.15 × 10⁻¹³`, exact `0.0` on common,
vertical and final shifts), all **48 / 48** `seed 160` 3D-tilted cuts (`0.0`
bit-for-bit parity) and all **24 / 24** unseen `seed 161` distant post-origin
`Translate -> Rotate/RotateAxis` cuts and prisms (`8.03 × 10⁻¹²` Jac,
`2.64 × 10⁻¹⁴` pullback, `0.0` inference) passed with zero probes/fallbacks
and all negative/world-frame controls intact. Rebuilt `_solidgrad.pyd` SHA-256
`6214d651fefcd6188486ac5c89828e8fb8c013c3ee36be7c38b47919488d2ba7`. Rust passed
**1,323** default tests with five ignored (+2 regressions), 5/5
`architecture-trace` tests and 2/2 void STEP tests (7 round trips). Python
`pytest` passed **1,253** with 18 skips (5 CUDA/nvdiffrast, 13 optional
`joined-bore-study`). OCCT revolved solids passed 30/30 solids and 42/42 rates;
`audit_ops.py` passed 19/19; local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed
(IDR checkpoint reviewed: no pending kernel defect). All `v1.159` layout
stability (`192 + 192 + 48 + 144`) and `v1.160` construction (`156/337`,
`154/154` prior, `16/16` guards, `48/48 seed 160`) checks held. All 79/79 A5
timing checks (`worst ratio = 0.847`) and 30/30 Rust heap checks (`[0, 0] B`
delta, `RAYON_NUM_THREADS=1`) passed. Raw outputs retained locally under
ignored `target/review/v1.161/` (`solidgrad-benchmarks` publication pending).

**A6 continuous centroidal inertia for certified drilled plates.** At
`878a4b4d` on `neon/solidgrad-goal` (Windows CPU: `rustc 1.97.1`, `cargo
1.97.1`, Python `3.12.11`, `torch 2.16.0+cpu`, `cadquery 2.8.0`), [exact
closed-form `Dual<f64>` centroidal inertia integration](../benchmarks/drilled-plate-inertia.md)
extended `plate_inertia` and `plate_inertia_jacobian` to all six certified
drilled and vertically rounded plate families (rectangular/rounded stocks,
independent cylindrical through bores, blind/stepped coaxial cavities, bore rim
fillets/chamfers, single straight-edge exterior blends and eight-segment
perimeter cap chains) under arbitrary 3D poses and `10⁸ mm` distant
translations (`InertiaFrame`). All **18 / 18** feature-matrix cases passed OCCT
STEP centroidal inertia (`≤ 6.40 × 10⁻¹²`, volume `≤ 8.84 × 10⁻¹⁶`), mesh
resolution invariance (`24, 48, 128`: `0.00`), inference parity (`0.00`) and
PyTorch `gradcheck` (18/18); all **18 / 18** distant `10⁸ mm` translations and
post-origin `Rotate`/`RotateAxis` placements matched origin values
(`8.64 × 10⁻¹⁶`) and Jacobians (`4.55 × 10⁻¹³`); all **48 / 48** unseen
`seed 162` multi-feature plates in 3D poses passed OCCT (`≤ 8.19 × 10⁻¹²`),
central differences (`5.49 × 10⁻⁹` at `h = 10⁻⁴`) and resolution invariance
(`0.00`) with zero probes/fallbacks and all negative controls explicitly
refused. Rebuilt `_solidgrad.pyd` SHA-256
`9e88db58ec99429ce7f222da057f098359d95fb9d4835901481a7b626f8af981`. Rust passed
**1,324** default tests with five ignored (+1 integration regression), 5/5
`architecture-trace` tests and 2/2 void STEP tests (7 round trips). Python
`pytest` passed **1,260** with 18 skips (+7 tests; 5 CUDA/nvdiffrast, 13
optional `joined-bore-study`). OCCT revolved solids passed 30/30 solids and
42/42 rates; `audit_ops.py` passed 19/19; local IDR (`IDR-RBOX-001`,
`IDR-SLOT-001`) passed (`sha256: 9e88db58...`; IDR checkpoint reviewed: no
pending kernel defect). All `v1.159` layout stability (`192 + 192 + 48 + 144`)
and `v1.161` distant slot inertia checks held. All 79/79 A5 timing checks
(`worst ratio = 0.889`) and 30/30 Rust heap checks (`[0, 0] B` delta,
`RAYON_NUM_THREADS=1`) passed. Raw outputs retained locally under ignored
`target/review/v1.162/` (`solidgrad-benchmarks` publication pending).

**A6 shared reverse pass for certified drilled-plate inertia.** At `074fdf57`
on `neon/solidgrad-goal` (Windows CPU: `rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `cadquery 2.8.0`), [O(1) shared reverse
propagation (`plate_inertia_pullback` / `shared_reverse=True`)](../benchmarks/drilled-inertia-reverse.md)
extended to all six certified drilled and vertically rounded plate families,
arbitrary 3D `Rotate`/`RotateAxis` poses, coupled smooth scalar expressions and
`10⁸ mm` `InertiaFrame` centering. All **18 / 18** feature-matrix plates
(`≤ 1.59 × 10⁻¹⁵` transpose, 18/18 PyTorch `gradcheck`), **18 / 18** distant
`10⁸ mm` plates (`1.32 × 10⁻¹⁵` transpose, `7.66 × 10⁻¹⁶` vs origin, exact
`0.0` shift), **48 / 48** `seed 162` plates (`≤ 1.41 × 10⁻¹⁵`), and **48 / 48**
unseen `seed 163` coupled/`RotateAxis`/shared-shift/shared-rotation plates
(`≤ 8.63 × 10⁻¹⁵` transpose, `4.77 × 10⁻¹⁶` shared-shift cancellation,
`2.94 × 10⁻⁸` directional FD) passed with all 5 zero-load soundness controls
explicitly refused (independent drill tilt, `Abs(0)` trailing and `RotateAxis`
origin, `NaN` weights, plain `Cube`). At `P ∈ {8, 32, 128}` active parameters
(`RAYON_NUM_THREADS=1`), `architecture-trace` confirmed `10` DAG node visits,
`0` moment columns/seed nodes/probes/rebuilds, `0` repeat surface comparisons,
`2P + 1` scalar reverse steps, and `17.9×` first (`110.3 µs`) / `403.6×` repeat
(`4.9 µs`) speedup over forward Jacobian columns (`1,977.5 µs`) at `P = 128`.
Rebuilt `_solidgrad.pyd` SHA-256
`36ee3254964e7e51262226d13402aad6ee7972423f0e33c3dc336a0aa6672e23`. Rust passed
**1,325** default tests with five ignored (+1 regression), **6 / 6**
`architecture-trace` tests (+1 scaling trace) and 2/2 void STEP tests (7 round
trips). Python `pytest` passed **1,267** with 18 skips (+7 `shared_reverse=True`
tests). OCCT revolved solids passed 30/30 solids and 42/42 rates;
`audit_ops.py` passed 19/19; local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed
(`sha256: 36ee3254...`; IDR checkpoint reviewed: no pending kernel defect). All
`v1.159` layout stability (`192 + 192`) and `v1.161` distant slot inertia
checks held. All **79 / 79** A5 timing phases (`worst ratio = 0.871`) and
**84 / 84** native Rust heap checks (`[0, 0] B` delta, `work_diff = 0`,
`RAYON_NUM_THREADS=1`) passed. Raw outputs retained locally under ignored
`target/review/v1.163/` (`solidgrad-benchmarks` publication pending).

**A6 distant tilted drilled-plate mesh closure and motion.** On
`neon/solidgrad-goal` (Windows CPU: `rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `cadquery 2.8.0`), [distant tilted drilled-plate
mesh closure and motion](../benchmarks/drilled-distant-mesh.md) eliminated all
`273–891` open edges, `127` `f32`-quantized torus winding flips, `+210` `n = 128`
`n_v` count jumps, `+278–416` bore sliver triangles, `25`-bit torus split-normal
cancellation and the `O(scale² · ε)` coaxial `Cylinder ∩ Cone` axial gauge leak
(`1.985 × 10⁻³ -> 1.942 × 10⁻⁹ mm/deg`) at `10⁸ mm` without loosening `vertex_tol`
(`1e-8` / `1e-10`). All **54 / 54** `v1.162` Part 2 captures at `n ∈ {24, 48, 128}`
(`0` open edges, `0` bad-winding edges, exact vertex/triangle/corner count parity,
`Euler = 0`, `worst_vol = 3.84 × 10⁻¹⁰`, `worst_dp = 2.45 × 10⁻⁷ mm`,
`worst_dv_dim = 3.96 × 10⁻⁸`, `worst_dv_centered_all = 3.48 × 10⁻⁸`,
`worst_dn_all = 3.03 × 10⁻⁷`, `worst_fwd_v = 3.66 × 10⁻⁸`), **24 / 24**
all-12-family `10⁸ mm` captures (`trailing_1e8` and `post_euler_1e8`,
`dp ≤ 5.6 × 10⁻⁷ mm`, `dv ≤ 8.9 × 10⁻⁸`, `dn ≤ 1.6 × 10⁻⁷`, origin FD `h = 1e-5`
`≤ 8.9 × 10⁻⁸` / `≤ 1.6 × 10⁻⁷`, `12 / 12` distant frozen replays at `h = 5e-4`),
and **48 / 48** unseen `seed 164` `10⁶–10⁸ mm` 3D-tilted multi-feature plates
across all 6 families and 3 pose modes (`0` open / `0` bad-winding edges, exact
count parity, `worst_vol = 7.52 × 10⁻¹⁰`, `worst_dp = 1.25 × 10⁻⁷ mm`,
`worst_dv = 2.21 × 10⁻⁸`, `worst_dn = 3.06 × 10⁻⁷`) passed with `0` local probes
and `0` full fallbacks, alongside the `10⁸ mm` topology-change refusal, genuinely
open 5-face box control (retaining `4` open edges) and `0.024 mm` tight-ligament
rounded bore control (`533v / 1066t`, `dp = 2.50 × 10⁻⁷ mm`). Rebuilt
`_solidgrad.pyd` SHA-256
`18252070cbf80fa0722206b1d906d5ded553c18b6eab2f56443476c011fa1121`. Rust passed
**1,328** default tests with five ignored (+3 regressions in
`distant_drilled_mesh.rs`), **6 / 6** `architecture-trace` tests and `2 / 2` void
STEP tests (7 round trips). Python `pytest` passed **1,285** with 18 skips (+18
tests in `test_distant_drilled_mesh.py`; 2 wall-clock-sensitive `test_gradcheck.py`
tests that timed high under concurrent CPU load in the full sweep passed `2 / 2`
isolated). OCCT revolved solids passed `30 / 30` solids and `42 / 42` rates;
`audit_ops.py` passed `19 / 19`; local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed
(`sha256: 18252070...`; IDR checkpoint reviewed: no pending kernel defect). All
`v1.159` layout stability (`192 + 192`), `v1.161` distant slot inertia and `v1.163`
shared reverse drilled-plate inertia checks held. All **79 / 79** A5 timing phases
(`worst ratio = 0.842`, `tests/differentiation/test_architecture.py` `5 / 5`) and
**159 / 159** live plus **126 / 126** peak native Rust heap checks (`[0, 0] B`
delta, `work_diff = 0`, `RAYON_NUM_THREADS=1`) passed. Raw outputs retained
locally under ignored `target/review/v1.164/` (`solidgrad-benchmarks` publication
pending).

**Next action for A6 / Feature Expansion.** Add [continuous mass properties and
O(1) shared reverse for revolved solids](kernel-targets.md#continuous-inertia-for-revolved-solids)
(`v1.165`): implement exact continuous volume, centroid, centroidal inertia tensor
and analytic O(1) shared reverse pullbacks for intact full-turn revolved solids
(closed polygonal and line-and-arc profiles, plus smooth 3D pose placements and
`InertiaFrame` `10⁸ mm` centering), validated against exact Pappus/annular
integrals, OpenCASCADE `GProp_GProps` and directional finite differences while
preserving all A5 budgets and prior A6 checks.

## Feature backlog

1. Preserve the [single-wall controls](kernel-targets.md#slots-through-one-side-wall),
   the 48 tilted neighbors and the [slot regressions](kernel-targets.md#continuous-centroidal-inertia).
   Keep the near-contact refusals distinct from the new junction cases.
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
5. [Fresh mesh stability](kernel-targets.md#fresh-tessellation-and-local-motion)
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
