# A6 · Shared reverse pass for certified drilled-plate inertia

At `074fdf57` (on `neon/solidgrad-goal`, branched from `69e208af`), the opt-in
shared reverse graph (`Capture::plate_inertia_pullback` and Python
`p.plate_inertia(t, shared_reverse=True)`) extends to all six certified drilled
and vertically rounded plate families under arbitrary 3D `Rotate` and
`RotateAxis` poses, coupled smooth parameter expressions (`sqrt`, `sin`, `cos`,
etc.) and `10⁸ mm` distant translations (`InertiaFrame`). Each weighted
backward pass visits every reachable DAG node exactly once, with zero
per-parameter columns, zero local probes, zero rebuilds, and **0 B** A5 Rust
heap delta.

Across **18 / 18** feature-matrix programs, **18 / 18** distant `10⁸ mm` cases,
**48 / 48** `seed 162` multi-feature plates, and **48 / 48** unseen `seed 163`
coupled / `RotateAxis` / shared-shift / shared-rotation / nonlinear-expression
plates, reverse pullbacks match forward analytical Jacobians (`Jᵀ w`) within
**`8.63 × 10⁻¹⁵`** relative error (**`1.59 × 10⁻¹⁵`** on the feature matrix,
**`7.66 × 10⁻¹⁶`** on distant `10⁸ mm` vs origin, **`4.77 × 10⁻¹⁶`** on shared
pre-cut translation cancellation). At **128 active parameters** (single
thread), first pullback runs in **`110.3 µs`** (**17.9×** faster than
`1,977.5 µs` forward columns) and cached repeat pullback runs in **`4.9 µs`**
(**403.6×** faster) with **0** surface comparisons and exactly `2P + 1 = 257`
scalar reverse steps.

## What changed

- Added [drilled.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia/drilled.rs)
  implementing `DrilledGraph::bind` and `DrilledGraph::reverse`:
  - Factors the six closed-form `Dual<f64>` local moment pieces in
    [drilled_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/drilled_inertia.rs)
    (`piece_box`, `piece_corners`, `piece_drilled_chain`,
    `piece_exterior_blend`, `piece_bore`, `piece_bore_rim`) so forward columns
    and reverse bind share one single formula source.
  - Precomputes exact `[f64; 10]` partial vectors w.r.t. the compact local
    variables once in `bind`, then in `reverse(weights)` converts `weights` into
    `(W_Q, W_loc, g_omega, g_acc)`, contracts local partials into output surface
    cotangents `SurfCot { vel, omega, cyl_r, torus_min }`, and propagates
    cotangents backward in one `Traversal::reverse_ops()` sweep through `Cube`,
    `Cylinder`, `Translate`, `Rotate`, `RotateAxis`, `Difference`/`BlindDrill`,
    vertical 4-edge box `EdgeBlend`, bore rim `EdgeBlend` (torus/cone), single
    exterior `EdgeBlend`, and 8-segment `drilled_chain` `EdgeBlend`.
  - Validates all scalar expressions (including trailing `Translate`s and
    centered `RotateAxis` `origin`s) and verifies all weight-independent motion
    admissibility guards (parallel bore/finish/corner axes, stock triad
    orthogonality, equal vertical corner radius rates, coplanar Boolean tie
    safety) symbolically at bind time via `Linearization`, with a zero-overhead
    rigid-body `same_stock_omega` fast path.
  - Reuses `InertiaFrame::Centered` snapshots on post-origin `Translate(10⁸) ->
    Rotate / RotateAxis` placements.
- Extended [linear.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/linear.rs)
  (`Linearization::expr`) with smooth elementary operations (`Tan`, `Asin`,
  `Acos`, `Atan`, `Atan2`, `Exp`, `Log`, `Sqrt`, `Pow`) with strict domain
  guards while preserving rejection of piecewise `Abs`, `Min`, `Max`, `Clamp`.
- Exposed `rodrigues_frame`, `surface_ref_point`, `surfaces_identical` in
  [seed.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed.rs) and `chamfer::{rigid_box,
  stable}` in [chamfer.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/chamfer.rs).
- Wrapped `Graph` cleanly in
  [inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs) (`Trimmed`
  and `Drilled` variants behind existing `OnceLock<Option<Box<Graph>>>` in
  [diff.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs), keeping `Capture` size
  and unchanged A5 heap at **0 B** delta).
- Added permanent regressions in
  [drilled_plate_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/drilled_plate_inertia.rs),
  [trace_plate_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_plate_inertia.rs)
  (including `P = 8, 32, 128` work traces), and
  [test_plate_inertia.py](../../tests/geometry/test_plate_inertia.py), and
  updated the docstring in [cad.py](../../python/solidgrad/cad.py).

## Measurements

All measurements ran on Windows CPU (`rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `numpy 2.5.5`, `cadquery 2.8.0`,
`cadquery-ocp 7.9.3.1.1`) using rebuilt `_solidgrad.pyd` SHA-256
`36ee3254964e7e51262226d13402aad6ee7972423f0e33c3dc336a0aa6672e23`.
Raw local outputs are retained under ignored `target/review/v1.163/`
(publication to `solidgrad-benchmarks` pending).

| Cohort | Count | Worst transpose (`pb` vs `Jᵀw`) | Additional checks |
| --- | ---: | ---: | --- |
| Feature matrix (all 6 families + combos, 3 loads + zero) | 18 | `1.59 × 10⁻¹⁵` | 18/18 PyTorch `gradcheck` (`shared_reverse=True`), 18/18 inference refused |
| Distant `10⁸ mm` (trailing, `10⁸ -> Rotate`, `10⁸ -> RotateAxis`) | 18 | `1.32 × 10⁻¹⁵` | `7.66 × 10⁻¹⁶` vs origin, exact `0.0` on trailing/post-origin shift |
| `seed 162` multi-feature plates (3 loads) | 48 | `1.41 × 10⁻¹⁵` | 0 misses |
| Unseen `seed 163` (coupled `sqrt`/`sin`/`cos`, `RotateAxis`, shared shift & pre-cut rotation) | 48 | `8.63 × 10⁻¹⁵` | `4.77 × 10⁻¹⁶` shared-shift cancellation, `2.94 × 10⁻⁸` directional FD (`h = 10⁻⁴`) |
| Soundness & negative controls (zero load `[0; 6]`) | 5 | Refused as required | Independent drill tilt, `Abs(0)` trailing & `RotateAxis` origin, `NaN` weights, plain `Cube` |

### Parameter-scaling work and wall-clock cost (`RAYON_NUM_THREADS=1`)

Two-bore vertically rounded plate with bore rim fillet and 3D Euler pose
(10 DAG nodes), distributing `P ∈ {8, 32, 128}` active parameters across 8
dimension/pose channels (15 timed fresh trials for first pullback & Jacobian,
25 timed trials after 5 warmups for cached repeat pullback):

| `P` | `graph_reverse` visits | `surface_comparisons` (first / repeat) | `scalar_reverse` | First pullback (µs) | Repeat pullback (µs) | Forward Jacobian (µs) | Speedup (first / repeat) | Transpose err |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: |
| 8 | 10 | 311 / 0 | 17 | `59.2` | `2.5` | `133.7` | `2.3×` / `53.5×` | `3.68 × 10⁻¹⁶` |
| 32 | 10 | 311 / 0 | 65 | `68.9` | `2.9` | `443.4` | `6.4×` / `152.9×` | `1.38 × 10⁻¹⁵` |
| 128 | 10 | 311 / 0 | 257 | `110.3` | `4.9` | `1,977.5` | `17.9×` / `403.6×` | `1.84 × 10⁻¹⁶` |

- **Regressions and cost (`RAYON_NUM_THREADS=1`).** All **79 / 79** A5 timing
  phases passed (`worst ratio to limit = 0.871`) and all **84 / 84** native
  Rust live+peak heap checks passed with **0-byte delta** (`[0, 0] B`,
  `work_diff = 0`). Rust passed **1,325** default tests with 5 ignored (+1
  regression in [drilled_plate_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/drilled_plate_inertia.rs)),
  **6 / 6** `architecture-trace` tests across all 5 trace targets (+1 scaling
  test in [trace_plate_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_plate_inertia.rs)),
  and 2/2 void STEP tests (7 round trips). Python `pytest` passed **1,267**
  with 18 skips (+7 parametrized `shared_reverse=True` tests in
  [test_plate_inertia.py](../../tests/geometry/test_plate_inertia.py)). OCCT
  revolved solids passed 30/30 solids and 42/42 rates; `audit_ops.py` passed
  19/19; local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed (`sha256:
  36ee3254...`; IDR checkpoint reviewed: no pending kernel defect). Prior A6
  `v1.159` layout stability (`192 + 192`) and `v1.161` distant slot inertia
  checks held.

## Limitations

- `DrilledGraph::bind` performs one O(1) bind-time surface provenance scan per
  `Difference` node (`311` comparisons on the 2-bore benchmark, `0` on repeats)
  because `Capture` omits `ThroughCutHistory` when no spinning tool or slot is
  present to preserve the 0 B A5 heap budget.
- `LinearPattern`, `CircularPattern`, `Scale`, `Mirror`, and non-smooth
  piecewise expressions (`Abs`, `Min`, `Max`, `Clamp`) remain declined by
  `DrilledGraph::bind` (explicit refusal, no silent fallback).
- Distant `10⁸ mm` tilted drilled-plate mesh closure (`10⁻⁸ mm` weld radius vs
  `1.49 × 10⁻⁸ mm` ULP in `solidgrad-tessellate`, leaving `273–891` open mesh
  edges despite closed B-rep twin topology) remains open (queued next as
  `v1.164`).
