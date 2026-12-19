# Kernel development checkpoint

Resume on `codex/kernel-development` based on `61c2fb0c`. Check the latest
remote branch, local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.7 matrix](../kernel-targets.md) and the latest results. Keep all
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

## Next milestone

Remove unnecessary local parameter probes for smooth ruled lofts.
[Motion failures](loft-sections.md#remaining-limitations) use upper
vertices (rx−ky, kx+ry) and base area 24 mm². Reproduce with
`python scripts/probe_loft_motion.py target/loft/probes.json`. The
[48 calls](loft-sections/probes.json) include 39 successful base builds,
six subsequent derivative errors and six inaccurate gradients. Separate
the three k = 0, r = 2 calls where planar sides can become bilinear.
Keep refusing the nine initial singular or numerically unresolved calls.

1. Trace `dcad-core/src/seed.rs` and `seed/revolve.rs`, the sketch
   frame normalization, winding, side corner ordering, cap motion and
   fresh versus frozen tessellation. Preserve public compatibility.
2. Freeze a new seed for height, pose, scale and twist derivatives
   before implementation. Test all three probe sizes and both signs.
   Require zero local probes for supported smooth cases, absolute volume
   gradient error below 1e-6 on all 36 smooth calls, and validation of
   split normals and vertex motion against fresh and frozen differences.
   Reject undefined changes explicitly. Preserve the collapse guard.
3. Check STEP after edits, regression suites and multi-parameter cost.
   Subsequent priorities include general curved cuts, freeform authoring,
   composed histories and recovery with multiple unknown dimensions.
