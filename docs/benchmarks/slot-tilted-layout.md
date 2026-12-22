# A6 · Tilted slot fresh layout stability

At `726d410c` (on `neon/solidgrad-goal`, branched from `69e208af`), all
**192 placed stencils, 192 local controls and 48 arbitrary-axis oblique
cases** retain identical fresh mesh layouts across small angle edits.
The parent `69e208af` had 69 stable placements (6 changed triangle counts
and 117 fixed-count switches) and 7/48 stable oblique cases. Local and
placed layouts now match byte for byte on all **192/192** pairs (up from
65/192). An unseen confirmation cohort of 48 arbitrary-axis placements
across three resolutions (`seed 159`, 144 cases) also passed **144/144**.

## Why fresh layouts switched

Inspecting the 192 baseline stencils and 48 oblique cases isolated two
independent causes in [solidgrad-tessellate](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/lib.rs):

1. **Cylindrical wall row loss and zipper diagonal flips.** On tilted
   walls translated by `10⁷–10⁸ mm`, world-coordinate rounding creates
   axial `v`-spread up to `4.22 × 10⁻⁸ mm` (`2.28 × ε · world`), exceeding
   the fixed `10⁻⁹ mm` check in `tessellate_ruled_two_chain::flat`.
   Walls dropped randomly from 2 height rows (94 / 190 / 254 triangles)
   into the 1-row zipper (48 / 96 / 128 triangles), producing all six
   count switches (`original prism 1`, `additional cut 3`, `additional
   prism 12`, `additional prism 16`). Once in the 1-row zipper,
   longitude roundoff exceeded `RUN_EPS = 10⁻⁹ rad`, flipping diagonals
   on every cut failure (`original cut 0`, etc.). Whenever both walls
   kept two rows, **0 cut layouts** and **0 prism wall layouts** failed.
2. **Symmetric planar cap fan-center swaps.** On uncut prisms where both
   walls kept two rows, 100% of the remaining 62 failures were on the
   two planar caps (faces 4 and 5). In `find_best_fan_center`, coordinate
   quantization at `10⁸ mm` perturbed the score of the four symmetric
   tangent junctions by up to `1.93 × 10⁻⁷` relative, exceeding the
   fixed `10⁻¹⁰` tie-grouping tolerance and swapping the fan anchor.

## What changed

- Added zero-allocation `perpendicular_planar_caps(topo, geom, face_id, cyl)`
  using translation-invariant surface directions (`Plane::normal_dir × cyl.axis`)
  and safe `.get(...)` B-rep twin lookups to prove when a cylindrical wall's
  outer loop consists of two contiguous rails on distinct perpendicular
  planar caps joined by two single non-cap half-edges. Only with that
  proof does `tessellate_ruled_two_chain` scale axial flatness `v_tol`
  to `(16 · ε · world).min(0.01 · height).max(10⁻⁹)` and step paired
  single-row columns deterministically (`i <= j`). Slanted planes, curved
  intersections, stepped caps, split generators and unsewn loops keep the
  unchanged `10⁻⁹` path.
- Updated `find_best_fan_center` to compute corner angles via
  `atan2(|a × b|, a · b)` and scale its tie-grouping band against the
  first-principles per-vertex coordinate-quantization uncertainty
  (`dp = 4 · ε · world`, clamped to `[10⁻¹⁰, 10⁻⁴]`), selecting the
  smallest valid index inside the tie band. Local polygons stay at
  `10⁻¹⁰`; genuinely asymmetric corners remain separated.

## Measurements

All measurements ran on Windows CPU (`rustc 1.97.1`, `cargo 1.97.1`,
Python `3.12.11`, `torch 2.16.0+cpu`, `numpy 2.5.5`, `cadquery 2.8.0`,
`cadquery-ocp 7.9.3.1.1`) using rebuilt `_solidgrad.pyd` SHA-256
`fc148a18fd67588388ce3de0a18f2375917065168b1d7a0f78a1fbe68613bdb6`
against baseline `69e208af` (`39b7823e2ceb1cbd61364c943cf55ac7e93f45725c1bb8e61f2142a683f2b2e1`).
Raw local outputs are retained under ignored `target/review/v1.159/`
(publication to `solidgrad-benchmarks` pending).

| Check | Baseline `69e208af` | Candidate `726d410c` |
| --- | ---: | ---: |
| Placed 192 stencils (±10⁻⁴ deg), stable | 69 / 192 | 192 / 192 |
| Placed 192, changed triangle counts | 6 | 0 |
| Placed 192, fixed-count layout switches | 117 | 0 |
| Local 192 controls (±10⁻⁴ deg), stable | 192 / 192 | 192 / 192 |
| Local vs placed identical layout | 65 / 192 | 192 / 192 |
| Oblique 48 (n = 96, ±10⁻⁴ deg), stable | 7 / 48 | 48 / 48 |
| Multi-step (±10⁻⁵, ±10⁻⁴, ±10⁻³ deg), `hs = 1` | — | 192 / 192 |
| Multi-step, `hs = 2`, both offset signs | — | 384 / 384 |
| Multi-step, `hs = 4` | — | 192 / 192 |
| Unseen `seed 159` oblique (48 × 3 res., multi-step) | — | 144 / 144 |

- **Geometry, motion, inertia and STEP.** Across all 384 meshes (192
  local + 192 placed): 0 open edges, expected Euler characteristic
  (0 cuts / 2 prisms), 0 duplicate triangles, positive signed volume,
  `min_tri_area = 2.986 × 10⁻⁵ mm²`, `max_residual = 2.155 × 10⁻⁸ mm`,
  `max_jvp = 6.745 × 10⁻¹⁰ mm/deg` (`7.852 × 10⁻¹⁰` oblique 48,
  `7.949 × 10⁻¹⁰` seed 159), `max_bwd_pos = 4.479 × 10⁻¹¹`,
  `max_bwd_nrm = 9.272 × 10⁻¹²`, `max_bwd_mix = 4.501 × 10⁻¹¹`,
  0 local probes and 0 full fallbacks. All 192 paired centroidal inertia
  tensors and Jacobians match exactly between local and placed builds.
  All 192 native STEP exports (48 segments) reimported into OCCT as
  single valid solids with relative volume error below `10⁻⁶`.
- **Rounding and strict refusal.** At `±10⁻⁴ deg`, max placed component
  errors were `1.490 × 10⁻⁴` for rigid translation, `2.309 × 10⁻⁴` for
  frozen spin and `2.309 × 10⁻⁴` for fresh spin. Strict frozen replay
  correspondence refusal is unchanged: `local@0.01°` passed 192/192,
  `placed@0.01°` refused 192/192, and both refused 192/192 at `0.1°`.
- **Cost and regressions (`RAYON_NUM_THREADS=1`).** All **79/79** A5
  timing phase checks passed (`closest ratio to limit = 0.884`). All
  **30/30** A5 Rust heap checks passed with **0-byte delta** across all
  ten workloads (`delta range = [0, 0] B`, `residual_bad = 0`).
  Rust passed **1,318** default tests with 5 ignored (+3 permanent
  regressions in [lib.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/lib.rs)
  and [slot_history.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)),
  5/5 `architecture-trace` tests and 2/2 void STEP tests (7 round trips).
  Python `pytest` passed **1,253** with 18 skips (5 CUDA/nvdiffrast, 13
  optional `joined-bore-study`). OCCT revolved solids passed 30/30 solids
  and 42/42 derivative rows. Local IDR compatibility (`IDR-RBOX-001` and
  `IDR-SLOT-001`) passed with 0 probes/fallbacks.

## Limitations

Operand-first distant slot construction failures (e.g. tool plane checks
at `10⁸ mm` in `arc_opening/tangent.rs`), the 8 signed / 10 component
operand-first inertia discrepancies against quadrature, earlier STEP
world-frame inertia misses, five tilted cylinder direct volume misses,
GPU checks and independent final evaluation remain open.
