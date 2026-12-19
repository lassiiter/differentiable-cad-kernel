# Kernel development checkpoint

Resume on `codex/kernel-development` based on `61c2fb0c`. Check the latest
remote branch, local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.4 matrix](../kernel-targets.md) and the latest results. Keep all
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

## Next milestone

Audit the freeform foundations, starting with parameter scale invariance
of B-spline and NURBS evaluations. Check the geometry, normals, first
and second partials against closed forms before testing downstream
trims. Other priorities include off-axis curved cuts, composed feature
histories and recovery with multiple unknowns.

The [parameter-scale baseline](spline-scales.md) at `e456b65c` passed
6/42. The first minimized failure is a +Z normal on a regular patch
with a +X normal when both knot domains are [0,1e9]. Small nonzero knot
spans can disappear in the basis or derivative routines. Run
`python scripts/validate_spline_scales.py target/scales/dev.json` after
creating the output directory. Preserve the development failures.
Check repeated knots, a rational circle and higher degrees, then require
all errors below 1e-10 for the 42 development and 192 reserved probes.
Run `--reserved` only after committing a passing candidate. Verify
downstream derivative paths, STEP, performance and the CPU regression
suites. The last tested Python extension is recorded in
[regressions.json](coaxial-difference/regressions.json).
