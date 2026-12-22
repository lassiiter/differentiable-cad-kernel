# A6 · Operand-first and pre-rotation distant centroidal inertia

At `f77e3571` (on `neon/solidgrad-goal`, branched from `69e208af`), recovering
a strictly verified centered section near the origin eliminates all kernel
coordinate-cancellation and forward-vs-reverse transpose errors in continuous
centroidal inertia when stock and tool share a large pre-cut translation or
when a large translation precedes a post-origin `Rotate` or `RotateAxis`.
Across all **192 / 192** translated slot inertia controls, peak
reverse-vs-Jacobian transpose error drops from `7.59 × 10⁻⁸` to
**`5.43 × 10⁻¹⁴`** (**0 / 192** misses at `10⁻⁸`) and peak kernel error
against the exact evaluated program drops from `1.10 × 10⁻⁷` to
**`2.23 × 10⁻¹³`** (**`4.54 × 10⁻¹³`** against independent 64-point Gauss
quadrature). Across all **192 / 192** clean separate-`Translate` controls,
all **48 / 48** unseen `common = ±10⁷, ±10⁸` 15-parameter tilted `variants()`,
all **48 / 48** `seed 160` 3D-tilted distant cuts, and all **24 / 24** unseen
`seed 161` distant `Translate -> Rotate/RotateAxis` cuts and prisms, every
check passes at machine precision (`≤ 8.03 × 10⁻¹²`) with zero local probes,
zero full fallbacks and **0 B** A5 Rust heap delta.

## Root-cause decomposition

Decomposing the operand-first `10⁷–10⁸`-radius discrepancies across the 192
translated slot inertia controls isolated three distinct effects:

1. **Forward-vs-reverse lever-arm transpose error (`7.59 × 10⁻⁸` signed,
   `1.88 × 10⁻⁸` componentwise on `ang`).** In forward mode
   ([seed.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed.rs)), `Rotate` evaluated
   `d.vel` on the unshifted cutter, `Translate(+10⁸)` rounded `p.origin`, and
   `Frame::relative` ([trimmed.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/trimmed.rs))
   evaluated `d.vel + d.omega × (pt_world − p.origin_world)` on rounded
   `10⁸ mm` coordinates, whereas reverse mode
   ([program/inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs))
   summed `tool_torque` on the unrounded pre-translation cutter.
2. **World-frame coordinate quantization in both modes (`1.10 × 10⁻⁷` signed,
   `3.95 × 10⁻⁸` componentwise; `1.52 × 10⁻⁷` on clean separate-`Translate`
   controls).** Cutting at `10⁸ mm` perturbed `c.center`, straight-wall
   endpoints, and notch `trim.interval` fractions by `~7.5 × 10⁻⁹ mm`,
   amplified by `~57.5 mm⁻¹` load cancellation under `LOAD = [1, −0.7, 0.4,
   0.3, −0.5, 0.2]`. Post-cut `Rotate` / `RotateAxis` after a `10⁸` shift also
   injected `omega × (R · T_a) ~ 10⁸` into `SurfDeriv::vel`.
3. **Irreducible input-expression rounding in `design.py` JSON (`expr_s`, up
   to `1.70 × 10⁻⁷` at `s = 0.001, radii = 10⁸` and `1.15 × 10⁻⁷` at `s = 1`).**
   `design.py` pre-baked `10·s + dx` into a single JSON `Const` inside
   `Expr::Add(Const(10·s + dx), Param(3))`, shifting the authored geometry by
   up to `8.55 × 10⁻⁹` radii before B-rep construction. `Expr::eval` semantics
   remain unchanged so `plate_inertia` always differentiates the exact solid
   defined by the program.

## What changed

- Added [inertia_frame.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff/inertia_frame.rs)
  implementing `InertiaFrame::Centered(Box<CenteredSection>)` (keeping
  `Capture` size unchanged at 16 bytes for `InertiaFrame`).
- On certified `Trim::Cut` (with `split_arc_opening`) and `Trim::Prism`
  captures, after walking back trailing `Translate`s to `obs_node`, `try_center`
  activates **only** when a scale-invariant trigger fires
  (`‖T_a‖ > 16 · diag` and `base_mag < 0.25 · world_mag`, checked before
  closure or any heap allocation so near-origin captures pay zero cost):
  - Walks pure `Translate` chains on stock (`a -> a0`) and tool (`b -> b0`),
    computes `ΔT = Σ t_tool − Σ t_stock` per axis using Shewchuk error-free
    expansion arithmetic (`exact_sum`), and builds the centered difference on
    `(solids[a0], translate(solids[b0], ΔT))`.
  - Verifies strict 1-to-1 topological and `SlotHistory` provenance
    equivalence (`same_slot_cut`: `split_arc_opening`, face/surface counts and
    kinds, `at_support_change`, `joined_arcs`, `discarded_walls`, face source
    keys, output surface indices and orientations, and trim provenance)
    against the already-certified world cut; any mismatch declines centering.
  - Replays only pure origin-centered rotations (`Rotate` and origin-zeroed
    `RotateAxis`) for any post-origin rigid chain.
  - On `retain_for_grad = false` captures, integrates `plate_inertia` on the
    transient centered section and drops it immediately (`Inference`), while
    [history.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/history.rs) defers
    filtering `build.slot` until after `InertiaFrame::select` so inference
    captures match retained captures bit for bit with zero extra retained heap.
- Updated [seed.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed.rs) (`Observation::Centroidal`)
  to subtract `dT_a` uniformly at a centered `Difference` (cancelling shared
  stock+tool translation parameters to exact `0.0`), zero post-origin
  `Translate` velocity while still validating `eval_dual`, and use centered
  `p_out` reference points on post-origin `Rotate` / `RotateAxis` steps.
- Updated [program/inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs)
  (`Graph::bind` / `Cut::bind`) to bind against the centered cut B-rep and
  centered `SlotHistory` while preserving all refusal guards (e.g. stock
  rotation before cut).
- World-frame `canonical` B-rep, mesh positions/triangles/normals,
  `plate_moments`, closure guards and STEP exports remain 100% in the world
  frame.

## Measurements

All measurements ran on Windows CPU (`rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `numpy 2.5.5`, `cadquery 2.8.0`,
`cadquery-ocp 7.9.3.1.1`) using rebuilt `_solidgrad.pyd` SHA-256
`6214d651fefcd6188486ac5c89828e8fb8c013c3ee36be7c38b47919488d2ba7`.
Raw local outputs are retained under ignored `target/review/v1.161/`
(publication to `solidgrad-benchmarks` pending).

| Cohort | Count | Before (`0c3c1b17`) | Candidate (`f77e3571`) | Misses (`≥ 10⁻⁸`) |
| --- | ---: | ---: | ---: | ---: |
| 192 controls: signed transpose (`R` vs `J·w`) | 192 | `7.59 × 10⁻⁸` | `5.43 × 10⁻¹⁴` | 0 / 192 |
| 192 controls: 6-component transpose (`R` vs `J`) | 192 | `1.88 × 10⁻⁸` | `1.22 × 10⁻¹⁴` | 0 / 192 |
| 192 controls: signed vs exact program (`h_adj`) | 192 | `1.10 × 10⁻⁷` | `2.23 × 10⁻¹³` | 0 / 192 |
| 192 controls: signed vs 64-pt Gauss quadrature (`t_adj`) | 192 | — | `4.54 × 10⁻¹³` | 0 / 192 |
| 192 clean separate-`Translate`: vs `x = 0` / quadrature | 192 | `1.52 × 10⁻⁷` | `1.62 × 10⁻¹³` / `4.15 × 10⁻¹³` | 0 / 192 |
| `study.py` `variants()` original (`common ∈ [−25, 25]`) | 24 | `8.22 × 10⁻¹³` | `8.22 × 10⁻¹³` | 0 / 24 |
| Unseen `variants()` at `common = ±10⁷, ±10⁸` (15 params, tilted) | 48 | — | `9.15 × 10⁻¹³` (quad), `0.0` (`common`) | 0 / 48 |
| Unseen `seed 160` distant 3D-tilted cuts (`10⁶–10⁸ mm`) | 48 | `1.37 × 10⁻⁸` | `0.0` (val, Jac, infer) | 0 / 48 |
| Unseen `seed 161` `Translate(10⁸) -> Rotate/RotateAxis` (cuts + prisms) | 24 | — | `8.03 × 10⁻¹²` (Jac), `2.64 × 10⁻¹⁴` (pb) | 0 / 24 |

- **Inference parity & negative controls.** Across all 192 controls, 72
  `variants()`, 48 `seed 160`, and 24 `seed 161` cases, `retain_for_grad = False`
  matches retained `plate_inertia()` bit for bit (`0.0` difference) while
  refusing `plate_inertia_pullback` and `plate_inertia_jacobian` (`192/192`).
  World vertices and `plate_moments` stay at `~10⁸ mm`. Stock rotation before
  cut remains refused by `plate_inertia_pullback`, and non-differentiable
  `Abs(0)` expressions on stock `Translate`, post-cut `Translate`, and
  `RotateAxis` `origin` remain rejected by `plate_inertia_jacobian`.
- **Authored `Expr::Add` input rounding (`design.py`).** On the 192 authored
  `design.py` JSON programs, `expr_s` reaches `1.70 × 10⁻⁷` (`s = 0.001,
  radii = 10⁸`) and `1.15 × 10⁻⁷` (`s = 1, radii = 10⁸`); this is purely the
  IEEE-754 representation/addition rounding of `Const(10·s + dx) + Param(3)`
  in the input JSON and is reported separately from kernel accuracy.
- **Regressions and cost (`RAYON_NUM_THREADS=1`).** All **79 / 79** A5 timing
  checks passed (`worst ratio to limit = 0.847`) and all **30 / 30** A5 Rust
  heap checks passed with **0-byte delta** (`[0, 0] B`, `residual_bad = 0`,
  `mesh/moment_diff = 0`). Rust passed **1,323** default tests with 5 ignored
  (+2 permanent tests in [inertia_frame.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff/inertia_frame.rs)
  and [slot_history.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)),
  5/5 `architecture-trace` tests and 2/2 void STEP tests (7 round trips).
  Python `pytest` passed **1,253** with 18 skips. OCCT revolved solids passed
  30/30 solids and 42/42 rates; `audit_ops.py` passed 19/19; local IDR
  (`IDR-RBOX-001`, `IDR-SLOT-001`) passed (`sha256: 6214d651...`). All
  `v1.159` layout stability checks (`192 + 192 + 48 + 144`) and all `v1.160`
  construction checks (`156/337`, `154/154` prior, `16/16` guards, `48/48
  seed 160`) held.

## Limitations

`plate_inertia`, `plate_inertia_jacobian` and `plate_inertia_pullback` still
cover only convex line-and-arc prisms and single certified through slots;
certified rectangular and vertically rounded plates with independent through
bores, stepped/blind cylindrical cavities, and rim/exterior blends remain open
(next target `v1.162`). Authored `Expr::Add` input rounding, non-tangent
sketch-order placements at `10⁸` radii, STEP world-frame inertia misses, five
tilted cylinder direct volume misses, GPU checks and independent final
evaluation remain open.
