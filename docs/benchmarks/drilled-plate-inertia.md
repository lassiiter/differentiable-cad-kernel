# A6 · Continuous centroidal inertia for certified drilled plates

At `878a4b4d` (on `neon/solidgrad-goal`, branched from `69e208af`), continuous
centroidal inertia (`plate_inertia` and `plate_inertia_jacobian`) extends from
single through slots and line-and-arc prisms to all six certified drilled and
vertically rounded plate families already covered by `plate_moments`:
rectangular and vertically rounded stocks, arbitrary sets of independent
cylindrical through bores, blind holes and stepped coaxial cavities, bore rim
fillets and 45° chamfers, single straight-edge exterior fillets and bevels, and
full eight-segment rounded-plate perimeter cap chains, under arbitrary 3D poses
and `10⁸ mm` distant translations.

Across **18 / 18** feature-matrix programs covering every family and combined
finish, **18 / 18** distant `10⁸ mm` translations and post-origin rotations,
and **48 / 48** unseen randomized `seed 162` multi-feature plates in 3D poses,
every continuous inertia tensor matches independent Open CASCADE STEP mass
properties within **`8.19 × 10⁻¹²`** relative error (volumes within
`8.84 × 10⁻¹⁶`), shows exact **`0.00`** mesh-resolution invariance across
`n ∈ {24, 48, 128}` segments, exact **`0.00`** inference parity
(`retain_for_grad = False`), **18 / 18** PyTorch `gradcheck` passes, **`5.49 ×
10⁻⁹`** worst central-difference derivative discrepancy across the 48 unseen
plates, zero local probes, zero full fallbacks, and **0 B** A5 Rust heap delta.

## What changed

- Added [drilled_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/drilled_inertia.rs)
  implementing exact closed-form `Dual<f64>` continuous centroidal second-moment
  integration for all six certified drilled-plate families:
  1. Rectangular stock box (`W × D × H`) with exact rotating orthonormal triad
     recovery `ω = ½ (x × dx + y × dy + z × dz)` and strict orthogonality /
     parallelism guards.
  2. Four identical vertical corner fillets (`R`), subtracting exact quarter-round
     corner deficits (`ΔV`, `ΔI_uu`, `ΔI_vv`, `ΔI_ww`).
  3. Arbitrary sets of independent cylindrical through bores, blind holes and
     stepped coaxial cavities (`t.plate_segments` or `t.rounded_bore` +
     `t.additional_rounded_bores`), subtracting exact cylindrical moments
     shifted by `(u₀, v₀, w_mid)`.
  4. Circular bore rim finishes (`t.bore_finishes()`): exact toroidal fillet and
     45° conical chamfer deficits on either cap (`s_z = n · z`).
  5. Single straight-edge exterior blends (`t.exterior_blend`): exact
     cylindrical fillet and 45° planar bevel deficits along any stock cap edge.
  6. Eight-segment rounded-plate perimeter cap chains (`t.drilled_chain`): exact
     cylindrical fillet and 45° planar bevel deficits around straight sides and
     rounded corners (`R ≥ r`).
  - Accumulates `(V, M_loc, Q_loc)` about the stock midpoint, applies the exact
    parallel-axis shift to the plate centroid in the local frame, rotates
    `Q_world = R Q_loc Rᵀ` with dual frame axes, and converts to
    `[Q_yy + Q_zz, Q_xx + Q_zz, Q_xx + Q_yy, −Q_xy, −Q_xz, −Q_yz]`.
- Updated [plate.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate.rs) to export
  `is_certified_drilled` and dispatch `trimmed == None` in `plate::inertia` to
  `drilled_inertia::integrate`.
- Extended [inertia_frame.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff/inertia_frame.rs)
  and [diff.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs) so `InertiaFrame`
  handles certified drilled plates (`kind == None`):
  - Scans rigid chain length before allocating `post_ops`, keeping near-origin
    captures zero-allocation.
  - Strips trailing `Translate` chains and centers post-origin
    `Translate(10⁸) -> Rotate / RotateAxis` placements before integration.
  - Verifies exact zero-allocation B-rep half-edge twin closure
    (`half_edges.values().all(|he| he.twin.is_some())`) for certified drilled
    plates (matching `plate_moments`'s B-rep-first contract) while keeping
    `closed(&self.triangles)` unchanged for trimmed slots and prisms.
  - Explicitly refuses `plate_inertia_pullback` on certified drilled plates
    with an actionable error pointing to `plate_inertia_jacobian` (queued for
    `v1.163`) and refuses uncertified plain `Cube` or non-differentiable
    `Abs(0)` inputs.
- Added permanent Rust integration regressions in
  [drilled_plate_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/drilled_plate_inertia.rs)
  and seven Python tests in
  [test_plate_inertia.py](../../tests/geometry/test_plate_inertia.py), and
  updated the `plate_inertia` docstring in
  [cad.py](../../python/solidgrad/cad.py).

## Measurements

All measurements ran on Windows CPU (`rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `numpy 2.5.5`, `cadquery 2.8.0`,
`cadquery-ocp 7.9.3.1.1`) using rebuilt `_solidgrad.pyd` SHA-256
`9e88db58ec99429ce7f222da057f098359d95fb9d4835901481a7b626f8af981`.
Raw local outputs are retained under ignored `target/review/v1.162/`
(publication to `solidgrad-benchmarks` pending).

| Cohort | Count | Worst OCCT `I` rel err | Worst rate / invariance err | Probes / fallbacks |
| --- | ---: | ---: | ---: | ---: |
| Feature matrix (all 6 families + combos, 3D pose) | 18 | `6.40 × 10⁻¹²` (vol `8.84 × 10⁻¹⁶`) | `0.00` res (`24,48,128`), `0.00` infer, 18/18 `gradcheck` | 0 / 0 |
| Distant `10⁸ mm` (trailing `Translate`, `10⁸ -> Rotate`, `10⁸ -> RotateAxis`) | 18 | — | `8.64 × 10⁻¹⁶` val, `4.55 × 10⁻¹³` Jac, `0.00` infer vs origin | 0 / 0 |
| Unseen `seed 162` multi-feature drilled plates (3D pose) | 48 | `8.19 × 10⁻¹²` | `5.49 × 10⁻⁹` FD (`h = 10⁻⁴`), `0.00` res | 0 / 0 |
| Negative controls (plain `Cube`, `Abs(0)` in distant `Translate`, pullback, infer Jac) | 4 classes | Refused as required | Refused as required | — |

- **FD step-size diagnostic on `seed 162`.** On rotated plates where an exact
  derivative component is `0` while `|I| ≈ 5 × 10⁵ mm⁵`, central differences at
  `h = 10⁻⁵` exhibit exact `1/h` IEEE-754 cancellation (`5.82 × 10⁻⁷`,
  `5.82 × 10⁻⁶`, `5.82 × 10⁻⁵` across `h = 10⁻⁴, 10⁻⁵, 10⁻⁶`). Using `h = 10⁻⁴`
  with scale denominator `max(1, |fd|, 10⁻³ · max|I|)` yields `5.49 × 10⁻⁹`
  worst error across all 48 unseen plates.
- **Regressions and cost (`RAYON_NUM_THREADS=1`).** All **79 / 79** A5 timing
  checks passed (`worst ratio to limit = 0.889`) and all **30 / 30** A5 Rust
  heap checks passed with **0-byte delta** (`[0, 0] B`, `residual_bad = 0`,
  `mesh/moment_diff = 0`). Rust passed **1,324** default tests with 5 ignored
  (+1 integration test in
  [drilled_plate_inertia.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/drilled_plate_inertia.rs)),
  5/5 `architecture-trace` tests and 2/2 void STEP tests (7 round trips).
  Python `pytest` passed **1,260** with 18 skips (+7 tests in
  [test_plate_inertia.py](../../tests/geometry/test_plate_inertia.py)). OCCT
  revolved solids passed 30/30 solids and 42/42 rates; `audit_ops.py` passed
  19/19; local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed (`sha256:
  9e88db58...`; IDR checkpoint reviewed: no pending kernel defect). All prior
  A6 `v1.159` layout stability (`192 + 192 + 48 + 144`) and `v1.161` distant
  slot inertia checks held.

## Limitations

- **Shared reverse pass (`plate_inertia_pullback` / `shared_reverse=True`).**
  Certified drilled plates currently differentiate inertia through forward
  `Dual<f64>` columns (`plate_inertia_jacobian`, O(P) columns, zero probes) and
  explicitly refuse `plate_inertia_pullback`; extending O(1) shared reverse
  differentiation to certified drilled plates is the immediate next target
  (`v1.163`).
- **Distant tilted drilled-plate mesh closure.** On `10⁸ mm` tilted drilled
  plates, `solidgrad-tessellate`'s fixed `10⁻⁸ mm` spatial weld tolerance falls
  below `1 ULP ≈ 1.49 × 10⁻⁸ mm` and leaves `273–891` open mesh edges even
  though the B-rep topology itself is closed (`half_edges` 100% twinned).
  `plate_inertia` uses exact B-rep twin closure on certified drilled plates,
  whereas general distant drilled-plate mesh closure and mesh derivatives
  remain open (queued for `v1.164`).
- Plain undrilled boxes, general non-plate Boolean solids, revolved shells,
  GPU checks and independent external evaluation remain open.
