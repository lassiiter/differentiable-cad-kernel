# Kernel development checkpoint

Resume on `codex/kernel-development` based on `61c2fb0c`. Check the latest
remote branch, local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.2 matrix](../kernel-targets.md) and the latest results. Keep all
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

## Next milestone

Support **ring torus minus a coaxial cylinder** in the same long-tool domain.
Complete this complementary trim before moving to the broader curved
surface and freeform audit. Preserve exact-mode rejection for unvalidated
operations. In particular, cylinder minus torus needs different topology.

1. Reproduce with R = 5, r = 2, C = 3.23 and 6.5 mm and both cap directions.
   Measure the baseline. Freeze fresh criteria, reference cases and an unseen
   seed before tuning. Inspect `torus_clip.rs`, `torus_band.rs`, `axial_grid.rs`,
   `vcad-kernel-diff/src/band.rs`, STEP seam handling and material frames.
2. The cylinder is now an inward face. Keep its material frame and derivative
   mapping intact. Check both seam directions, split normals, independent spin,
   tool travel, stale captures, edited STEP reimport and negative controls.
   The complementary volume equals 2π²Rr² minus the inner segment volume in
   round 4. Its radius derivative is −4πC√(r²−(C−R)²).
3. Apply the v1.2 gates, partition volumes, repeat both radial contact
   sweeps and measure unchanged work. Rerun earlier geometry and derivative
   suites. Separate timing-sensitive Python tests from compilation.
   Subsequent priorities include off-axis curved trims, B-spline and NURBS
   coverage, composed histories and recovery with multiple unknowns.
