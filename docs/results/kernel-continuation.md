# Kernel development checkpoint

Resume on `codex/kernel-development` based on `61c2fb0c`. Check the latest
remote branch, local diff and installed extension before editing.
Read [KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md) and
the [v1.1 matrix](../kernel-targets.md). Keep checkpoints on the dedicated
branch until the owner explicitly authorizes a merge.

## Verified work

- [Round 1](torus-planes.md), code `f8baa8bb`, stopped silent wrong solids
  on 36 unresolved torus crossings and preserved 18 controls.
- [Round 2](axial-torus.md), code `cbb43772`, added intersection of a ring
  torus and a box with one reachable perpendicular face.
- [Round 3](torus-difference.md), kernel `8bdcfd5f`, validation `9273dff5`,
  adds torus minus box and a structured grid with shared rim indices.
  Intersection and subtraction each passed 20 development and 48 reserved
  evaluations. Treat those cases as seen. See [raw evidence](torus-difference/)
  and [commands](torus-difference.md#reproduce). Keep the two historical
  comparisons and the unmodified performance limits.
- Both operations refuse very near tangencies. The stress set has 24 passes,
  16 explicit refusals and zero inaccurate returns. Four of six supplemental
  derivative sweeps miss the coarse difference threshold. Analytical velocities
  and refined steps agree. Rerun GPU inverse tests when CUDA and nvdiffrast
  are available. General parity and recovery remain open.

## Next milestone

Target **coaxial cylinder and ring torus**. This replaces an unsupported
curved tool with an analytical construction, a building block for grooves
and shoulders. Reproduce the existing rejection in
`tests/test_boolean_intersections.py::test_shallow_torus_cylinder_intersection_is_uncertified`.
The generic dispatch in `vcad-kernel-booleans/src/ssi.rs` uses the fallback
for this pair. Keep exact mode conservative outside the validated domain.

1. Record baseline outcomes and cost. Freeze fresh reference cases and a new
   reserved seed before tuning. Require both cylinder caps to clear the
   entire torus, coincident axes, R > r > 0 and |C−R| < r away from tangency,
   where C is cylinder radius. Include C = 3.23 for R = 5, r = 2. Exercise
   both intersection orders. Keep short tools, lateral shifts and oblique
   axes as controls. Review subtraction separately.
2. The shared circles have radius C and axial positions ±d about the torus
   center with d = √(r²−u²) and u = C−R. The inner circular segment has
   area A = r² acos(−u/r) + ud. Integrating the radial first moment gives
   V = 2π(RA − 2d³/3) and dV/dC = 4πCd. Verify these independently.
3. Apply v1.1 solid, derivative, convergence, export and cost gates. Check
   material spin, axial shifts of a long tool, changing C and tangencies.
   Investigate reusing the periodic grid and cylindrical strip with separate
   motion laws for the curved tool. Preserve clipping results, the explicit
   failures and the broader CPU suites. Subsequent priorities include
   oblique trims, freeform geometry and composed feature histories.
