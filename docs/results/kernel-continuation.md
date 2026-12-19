# Kernel development checkpoint

Resume on `codex/kernel-development` based on `61c2fb0c`. Check the latest
remote branch, local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.6 matrix](../kernel-targets.md) and the latest results. Keep all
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

## Next milestone

Address invalid ruled lofts. Test winding and section collapse while
preserving valid twists. Other priorities include off-axis cuts,
general spline modeling, composed histories and multi-parameter recovery.

[Baseline and repro](loft-sections.md) at `31e418e3` yielded six
correct controls and six silent invalid successes. Run
`python scripts/validate_loft_sections.py target/loft/before.json`
after making the directory. Freeze fresh cases and criteria before
implementation. Start with open stacks of parallel convex polygon
sections. Inspect the signed area and local side orientation over each
full interval, including interior repeated roots, unequal scales,
opposed winding, off-center collapses and true quarter twists.
Preserve vertex correspondence and check errors on build and export,
gradients and edited STEP for valid cases. Keep valid closed and
nonparallel lofts in regression coverage. The minimum safety gate is
zero silent invalid successes and preservation of all controls.
