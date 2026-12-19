# Kernel development checkpoint

Resume on `codex/kernel-development` based on `61c2fb0c`. Check the latest
remote branch, local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.9 matrix](../kernel-targets.md) and the latest results. Keep all
checkpoints on the dedicated branch until the owner authorizes a merge.

## Verified work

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

## Next milestone

Carry analytical motion through rectangular and circular through cuts
in polynomial roofs. Start with the [clearance failure](bicubic-block.md#follow-up-on-curved-through-cuts).
Run `python scripts/probe_bicubic_cuts.py target/clearance.json --clearance`.
At 24 and 48 segments all six original builds and transfers worked,
but four of twelve backward calls failed on the neighboring 1e-4 probe.

1. Audit `vcad-kernel-booleans/src/roof.rs`, `roof/bore.rs` and
   `dcad-core/src/seed.rs`. The Boolean output inherits a spline but
   the generic identity matcher omits splines. Rectangular cut walls
   have their own frames. Check the implicit constraints and rim
   velocities as well as the support seeds. Preserve clearance and
   ambiguous provenance guards.
2. Freeze a new generator and acceptance gates before implementation.
   Validate offset tool centers, independent lifts, pose and edits.
   Require zero local probes on supported stable cases and accurate
   gradients on all 12 clearance calls. Compare positions and split
   normals to fresh and frozen differences. Validate STEP, cost and
   failure behavior around contact. Use the v1.9 matrix.
3. Run the prior block checks and `bash scripts/recheck_kernel.sh` with
   a fresh output directory. Later priorities include general curved
   cuts, rational and joined patches, deep histories and inverse recovery
   of several parameters. Parity with other kernels remains unverified.
