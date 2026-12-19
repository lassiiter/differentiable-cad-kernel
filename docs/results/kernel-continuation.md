# Kernel development checkpoint

Resume on `codex/kernel-development`. Check both remote branches, the
local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.13 matrix](../kernel-targets.md) and the latest results. The owner
has authorized pushing each verified checkpoint to both
`codex/kernel-development` and `main`. Preserve intervening commits and
verify that both remote branches point to the same checkpoint.

## Latest checkpoint

[Round 13](roof-clearance.md), kernel `0e84701e`, protocol `62bc6153`
and confirmation seed `6eebe6eb`. The 22 supported development cuts
improved from three passes to 22. Two cuts inside the clearance margin
remained explicit refusals. The first candidate scored 27/32 on seed
871623. Correcting the order of the circular grid samples restored
32/32. All 32 independent confirmation cuts passed, including the
1% scaled derivative gate. The 86 accepted cuts passed 172 STEP imports.
The [42 rechecks](roof-clearance/regressions.json) include all 100 earlier
cuts. Rust passed 1,143 tests with four ignored. Python passed 141
with five CUDA skips. See the [reproduction commands](roof-clearance.md#reproduce) and
[raw results](roof-clearance/). Use published inputs only for regression.

## Next milestone

Resolve the [replay regression](roof-clearance.md#where-replay-still-fails)
before widening the modeling domain. Keep all four failures visible.
Fresh builds are valid at the affected clearances. Frozen replay can
silently invert triangles with unchanged B-rep signature and indices.

1. Rebuild the release extension, run
   `python scripts/probe_clearance_transitions.py target/transitions.json`
   and compare all 16 rows with the [recorded run](roof-clearance/transitions.json).
   Motion from 3.1e-5 to 1.1e-5 mm leaves the gap narrower than the
   frozen inset. Squares flip 60 and 68 triangles at 24 and 48, circles
   two at each resolution. The old binary changed indices more often
   but showed no inversions in this probe.
2. Freeze the [v1.13 generator and gates](../kernel-targets.md#frozen-replay-near-a-moving-opening)
   before tuning. Keep seed 971362 unseen until the candidate commit.
   Check the relation between material padding in `opening.rs`, the
   1e-5 mm geometric guard in `roof.rs` and replay in `frozen.rs`.
   Preserve ordinary f32 mesh quality. Test position and normal entry
   points separately. Compare a bound based on the certified gap with
   a replay check that reports when a plan must be recaptured.
3. Next, tackle [second through cuts](roof-clearance.md#a-second-opening).
   Reproduce with `scripts/probe_paired_openings.py`. Plain blocks allow
   all four pairings. Flat and raised graph blocks refuse all eight.
   Start with separated rectangular openings. Preserve exact trims and
   the coverage checks for the original cut. Later priorities include
   general curved intersections, joined patches, multi-parameter
   recovery and deeper histories. GPU integration and external kernel
   parity remain unverified.

## Earlier results

- [Round 1](torus-planes.md), code `f8baa8bb`, stopped silent wrong solids
  on 36 unresolved plane crossings and preserved 18 controls.
- [Round 2](axial-torus.md), code `cbb43772`, added intersection of a ring
  torus and a box with one reachable perpendicular face.
- [Round 3](torus-difference.md), kernel `8bdcfd5f`, added torus minus box
  and an indexed grid. Both operations passed 20 development and 48
  reserved evaluations each. The 40 stress cases included 16 refusals.
  Keep the coarse derivative failures and the refined analytical results.
- [Round 4](coaxial-torus.md), kernel `c2563504`, validation `43228da4`,
  derivative optimization `9ffe7b14`,
  adds coaxial cylinder intersection in both orders. All 20 development
  and 48 reserved evaluations passed. The radial stress set had 24 passes
  and 16 explicit refusals. Volume-based radius recovery succeeded on
  12/12 reserved shapes using two grids and 0/12 with one. See the
  [commands](coaxial-torus.md#reproduce) and [evidence](coaxial-torus/).
  Treat published inputs as seen. Run GPU inverse tests when CUDA and
  nvdiffrast are available. General parity remains open.
- [Round 5](coaxial-difference.md), kernel `61fe86e8`, validation
  `e456b65c`, added torus minus a coaxial cylinder. Passed 20/20
  development and 48/48 reserved evaluations, with 24 passes and
  16 explicit refusals on the radial stress set. Two-grid radius
  recovery passed 12/12 reserved cases. The single-grid method passed
  0/12. All 15 earlier reports matched. Rust passed 1,126 tests with
  four ignored. Python passed 110 with five CUDA skips. See
  [commands](coaxial-difference.md#reproduce) and
  [evidence](coaxial-difference/).
- [Round 6](spline-scales.md), kernel `383c7b0b`, validation
  `31e418e3`. Fixed spline basis evaluation, normals, sensitivities
  and scaled STEP exchange. Passed 42/42 development and 192/192
  reserved probes, all eight edited and original transfers and 32/32
  reserved solids through both STEP paths. The [20 rechecks](spline-scales/regressions.json)
  matched. Rust passed 1,131 tests with four ignored. Python passed
  110 with five CUDA skips. [Reproduction commands](spline-scales.md#reproduce).
  General surface trimming, singular frames and the public Python
  freeform API remain open.
- [Round 7](loft-sections.md), kernel `d703a72a`. Eliminated all six
  silent collapsed lofts and passed the off-center development tests.
  Preserved 24/24 regular reserved inputs and refused 24/24 collapsed
  ones before building or exporting a solid. Fixed pairing at large
  translations. Rust passed 1,136 tests with four ignored. Python
  passed 113 with five CUDA skips. All [25 rechecks](loft-sections/regressions.json)
  matched. [Reproduction commands](loft-sections.md#reproduce).
- [Round 8](loft-motion.md), kernel `916ab007`, validation `e39a3e23`
  and `85663681`. Stable line-profile lofts use analytical surface
  motion. Smooth gradients improved from 27/36 to 36/36 with zero
  probes, preserving three surface transitions and nine construction
  refusals. All 8 development and 24 reserved shapes passed, including
  edited STEP, velocities and split normals. Rust passed 1,138 tests
  with four ignored. Python passed 118 with five skips. All 25 prior
  reports and 75 section checks retained their expected outcomes.
  See the [commands](loft-motion.md#reproduce)
  and [regression record](loft-motion/regressions.json). Treat published
  cases as seen. CUDA and nvdiffrast tests remain outstanding.
- [Round 9](bicubic-block.md), kernel `9dc19818`. Added public
  `Model.bicubic_block`, analytical control-net velocities, shared
  boundary samples and stable side triangulation. Passed 6/6 development,
  16/16 regression and 16/16 new confirmation cases with both original
  and edited STEP. Preserve the initial 11/16 result and intermediate
  0/6 pose correspondence result. See [commands](bicubic-block.md#reproduce)
  and [regressions](bicubic-block/regressions.json). All 31 rechecks
  matched, 1,139 Rust and 129 Python tests passed. Four Rust tests were
  ignored and five Python tests require CUDA and nvdiffrast. The STEP
  timing increase in one batch remains unresolved. Treat all published
  cases as regression inputs.
- [Round 10](roof-cuts.md), kernel `6275a6d6`, validation `56309cc4`.
  Added support provenance and fixed square normal motion and circular
  rim rotation. Passed all 12 clearance calls without probes, 4/4
  development and 16/16 reserved cuts and all 40 STEP imports. All
  [35 reports](roof-cuts/regressions.json) matched. Rust passed 1,140
  with four ignored. Python passed 137 with five CUDA and nvdiffrast
  skips. See [commands](roof-cuts.md#reproduce). Wider-range stress
  found outer boundary disagreements on 10 of 32 cuts.
- [Round 11](sliding-normals.md), kernel `b19a6ea9`, protocol `ca9768c4`.
  The analytical normal pullback now transposes the projection once
  per corner. Combined reverse times improved by 12.0–54.5× against
  `6275a6d6` across the four measured workloads. All 20 regression
  and 16 new confirmation shapes passed. All [36 reports](sliding-normals/regressions.json)
  matched, including the wider-range failures. Rust passed 1,141 with
  four ignored. Python passed 137 with five CUDA skips. Treat all
  published shapes as regression cases.
- [Round 12](steep-cuts.md), kernel `91a4257c`, protocol `06dbfbff`.
  Outside edges of marked trimmed graph faces now share samples with
  planar sides. Passed 32/32 regression cuts (previously 22), 32/32
  new independent cuts and all 36 earlier moderate cuts, including
  200 STEP imports. All [35 reports](steep-cuts/regressions.json)
  matched. Rust passed 1,142 with four ignored. Python passed 139
  with five CUDA skips. Square capture at 24 segments cost 17% more
  in the repeat. The wider [lateral sweep](steep-cuts.md#narrow-gaps)
  passed 3/12 on both revisions. Keep all failures and the increased
  fallback gradient errors visible. See [commands](steep-cuts.md#reproduce).
