# Kernel development checkpoint

**Branch** `codex/kernel-development` based on `61c2fb0c`. The first implementation
is `f8baa8bb`. Fetch this branch before resuming from a saved workspace.
Read [KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md) and
the [v1 target matrix](../kernel-targets.md). Preserve unrelated changes.
Keep development on the branch until the owner approves a merge.

## Round 1

[Plane and torus safety](torus-planes.md) records the baseline, raw cases,
reference, test commands and limitations. No wrong meshes escaped in the
36 crossing cases. All 18 controls were preserved. The operation still needs
a solid builder. Do not count a refusal as successful modeling. No GPU was
available for live inverse rendering. No speedup or broad parity is claimed.

## Next milestone

Build a valid, differentiable solid for a ring torus intersected by a large
box with just one reachable planar face perpendicular to the torus axis.
Support both operand orders. Keep the explicit failure for other unresolved
pairs. The two boundary radii are R ± √(r²−h²). Keep |h| < r with positive
clearance from the other box faces. Check bounds and finite trims before
choosing a specialized path.

1. Freeze the independent set before tuning. Use Python 3.12
   `random.Random(681934)` and 24 ordered cases. Draw r uniformly from
   [0.5, 8] mm, R/r from [1.3, 6], h/r from [−0.85, 0.85], then two common
   pose angles from [−70, 70] degrees. Rotate about X then Y. Place the box
   top at h before rotation and use side length and depth 6(R+r). Exercise
   both operand orders. Reserve these outputs until development gates pass.
2. Inspect `crates/vcad-kernel-fillet/src/revolved.rs` for periodic seam
   construction and `torus_seam_band_range` in the tessellator. It follows
   the short meridian arc. A retained arc of at least half a turn needs
   explicit orientation or subdivision. Verify that the planar annulus and
   curved bands reuse the same rim samples. Check STEP seam edges separately.
3. Start with the existing axial fixtures. Require the construction gates in
   the matrix, both rings, expected connected components and valid directed
   edge pairs. Check moving boundaries under changes to h, R, r and pose,
   including fresh builds and frozen reverse derivatives. Preserve previously
   unsupported cases as negative tests until each is independently validated.
4. Extend the benchmark to distinguish supported solid checks from coarse
   volume screens. Record time and memory before and after implementation.
   Later priorities include oblique trims, curved Boolean coverage, second-order
   derivatives and independent freeform-surface evaluation.
