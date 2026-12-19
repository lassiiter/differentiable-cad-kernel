# Kernel development checkpoint

Resume on `codex/kernel-development` based on `61c2fb0c`. Fetch the latest
branch and inspect local changes before editing. Read [KERNEL_GOAL.md](../../KERNEL_GOAL.md),
[AGENTS.md](../../AGENTS.md) and the [v1 matrix](../kernel-targets.md).
Keep checkpoints on this branch until the owner explicitly authorizes a merge.

## Verified through round 2

- [Round 1](torus-planes.md), code `f8baa8bb`, stopped silent wrong solids
  on plane cuts of ring tori. It preserved 18 controls and refused 36
  unresolved crossings.
- [Round 2](axial-torus.md), code `cbb43772`, supports an axial box
  intersection with one reachable perpendicular face. The 54-case safety
  suite now builds 18 cuts, rejects 18 and preserves all 18 controls.
  The separate construction suite passed 20/20 development and 48/48
  reserved evaluations, including derivatives. Reproduce with the
  [recorded commands](axial-torus.md#reproduce) and compare against the
  [raw results](axial-torus/). Do not reuse these cases as unseen inputs.
- Rust passed 1,120 tests with four ignored. Python passed 66 with five
  CUDA skips. Run the GPU inverse-rendering tests on a suitable host.
  Performance parity, general Boolean coverage and inverse recovery remain open.

## Next milestone

Support **ring torus minus box** for the same one-plane domain. This builds
the complementary material, a common trimming operation, and tests whether
the chart can handle reversed cap orientation and derivative provenance.
Reproduce the current refusal using the difference cases in
`tests/test_boolean_intersections.py`. Measure the baseline and freeze a
new independent generator before changing behavior.

1. Audit `torus_plane::apply`, plane orientation and the Boolean support
   mapping in `dcad-core/src/seed.rs`. Preserve the cap origin and the
   actual motion of the tool. Keep box minus torus, union, relative tilt
   and slab cases as negative controls until separately supported.
2. Require one valid STEP solid, directed paired edges, both rim radii,
   matching bounds, volume and center under the v1 gates. Check that the
   two complementary volumes sum to 2π²Rr². Require dV/dh = −4πR√(r²−h²)
   for a box below the plane, convergence under refinement, forward and
   reverse checks at both step sizes, and rejection at topology changes.
3. Rerun the round 2 checks, profile unchanged workloads and record all failures.
   Oblique trims require a different intersection representation. Keep them
   open alongside curved tools, freeform geometry and feature histories.
