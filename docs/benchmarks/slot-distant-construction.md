# A6 · Distant operand-first slot construction

At `0c3c1b17` (on `neon/solidgrad-goal`, branched from `69e208af`), all
**20 previously failing operand-first distant cuts** in the 192 translated
slot inertia controls build cleanly with native history, closed meshes and
valid STEP reimports (**192 / 192**, up from 172 / 192). On the 337 distant
construction programs, well-clear `10⁸ mm` cases **52** (`δ = −2 × 10⁻⁶`)
and **64** (`δ = +2 × 10⁻⁶`) now build cleanly (**156 / 337**, up from
154 / 337) while all 154 prior builds stay intact and all 16 unresolved,
zero-gap and non-tangent sketch-order controls remain refused. An unseen
confirmation cohort of 48 distant operand-first cuts (`seed 160`, including
32 3D-tilted placements at `10⁶–10⁸ mm`) passed **48 / 48** for closure,
STEP reimport, plate moments/inertia and angular velocity parity.

## Why distant operand-first cuts failed

Diagnosing all 42 local-only builds from the 337-program study and all 20
`build_failed` entries from the 192 translated slot inertia controls isolated
five distinct fixed-`EPS` world-coordinate checks (plus one tilted split-arc
generator bug exposed by the unseen `seed 160` cohort):

1. **Missing step-count factor in `resolved_step` trigger.** In
   [tangent.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent.rs),
   `resolved_step` was only invoked when `ε · ‖c.center‖ > 10⁻⁹ · r`. On
   split-arc cuts at `x = 10⁶ mm` (`r = 1 mm`, `n = 8`, four arcs), single-chord
   roundoff (`2.22 × 10⁻¹⁰`) stayed below `10⁻⁹` so `resolved_step` skipped,
   and multiplying the unrefined step by `n` accumulated `1.18 × 10⁻⁹ rad`
   total turn error (all four `10⁶ mm` reverse control failures).
2. **Hardcoded `10⁻⁹ mm` world-space subtraction checks.** At `10⁷–10⁸ mm`
   (`1 ULP ≈ 1.86 × 10⁻⁹` to `1.49 × 10⁻⁸ mm`), subtracting two world points
   exceeded fixed `10⁻⁹ mm` bounds on straight wall planes (`2.07 × 10⁻⁹ mm`),
   sampled arc stations (`1.08 × 10⁻⁹` at `10⁷`, `7.18–9.46 × 10⁻⁹` at
   `10⁸`), generator lifts, `roof::block_bounds` (`10⁻⁸ mm` on tilted cubes),
   and notch root-on-plane residuals.
3. **Unrefined arc step in slot trim history verification.** In
   [slot.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/history/slot.rs),
   `SlotDraft::trim_points` computed `x = point(0) - c.center` and an
   unrefined first-chord `step`, amplifying quantization by `n` past the
   `10⁻⁸ mm` endpoint check and refusing mesh motion (`uncertified slot
   trim correspondence`) on recovered `10⁸ mm` cuts.
4. **False exact-incidence risk at `10⁸ mm`.** In
   [notch.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs),
   when `1 ULP` (`1.49 × 10⁻⁸ mm`) exceeds `EPS = 10⁻⁹ mm`, cases `59`
   (`δ = −10⁻¹⁰`), `60` (`δ = 0`) and `61` (`δ = +10⁻¹⁰`) all quantize to
   `gap == 0.0` with `‖p − root‖ = 3.93 × 10⁻¹⁰ <= 10⁻⁹`, which would have
   falsely certified exact support-change incidence without an explicit
   projection-roundoff guard.
5. **Tilted distant section and split-arc generator checks.** On 3D-tilted
   operand-first cuts at `10⁶–10⁸ mm`, fixed `DIST = 10⁻⁸` and `ANG = 10⁻¹⁰`
   in [trimmed.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/trimmed.rs)
   rejected 19 of 32 tilted sections, and `d.cross(axis).norm() < 1e-9` in
   [seam.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/seam.rs) rejected the shared
   vertical generator on three tilted split-arc cuts, dropping the tool's
   spin (`1.97 × 10⁻² mm/deg` angle velocity error).

## What changed

- Added componentwise binary64 quantization helpers `projected_roundoff(a, b, dir)`
  and `coord_excess(err, a, b, extra)` in
  [arc_opening.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening.rs) and
  applied them across
  [tangent.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent.rs),
  [notch.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs),
  [slot.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/history/slot.rs),
  [roof.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/roof.rs) and
  [trimmed.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/trimmed.rs).
  Because bounds scale strictly per coordinate by `|dir_k| · max(|a_k|, |b_k|)`,
  near-origin geometry and untranslated axes retain the exact `10⁻⁹`/`10⁻⁸`
  floors with zero loosening. Stock, tool and solved intersections remain in
  their world frame; no local cut is ever substituted.
- Scaled the `resolved_step` trigger in `tangent.rs` by `16 · n` and reused
  `resolved_step` (with exact `*c.ref_dir * c.radius`) inside `SlotDraft::trim_points`
  in `history/slot.rs`.
- Guarded `notch.rs` `endpoint()` so exact support-change incidence cannot be
  certified when `projected_roundoff(origin, p, normal) > EPS`, preserving
  refusals on `59, 60, 61` while leaving `x ≤ 10⁵ mm` exact junctions unchanged.
- Propagated componentwise endpoint roundoff through `d × axis` in
  `shared_meridian` ([seam.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/seam.rs)),
  restoring split-arc angular velocity on tilted distant cuts (`1.97 × 10⁻²`
  → `3.58 × 10⁻⁸` relative).

## Measurements

All measurements ran on Windows CPU (`rustc 1.97.1`, `cargo 1.97.1`,
Python `3.12.11`, `torch 2.16.0+cpu`, `numpy 2.5.5`, `cadquery 2.8.0`,
`cadquery-ocp 7.9.3.1.1`) using rebuilt `_solidgrad.pyd` SHA-256
`527ceb2ee3bd47dec570ec4b79a2c09fa53d1726110a94233fb7246a1d907c05`.
Raw local outputs are retained under ignored `target/review/v1.160/`
(publication to `solidgrad-benchmarks` pending).

| Check | Before (`726d410c`) | Candidate (`0c3c1b17`) |
| --- | ---: | ---: |
| 192 translated slot inertia controls built | 172 / 192 | 192 / 192 |
| 337 distant construction programs built | 154 / 337 | 156 / 337 |
| 154 prior p337 builds preserved (0 STEP/vol diffs) | 154 / 154 | 154 / 154 |
| 16 p337 guard/zero-gap/non-tangent controls refused | 16 / 16 | 16 / 16 |
| Unseen `seed 160` distant cuts (48, incl. 32 3D-tilted) | — | 48 / 48 |
| `seed 160` `plate_moments` & `plate_inertia` | — | 48 / 48 |

- **Recovered `p337` cases (`52`, `64`).** Both close cleanly at `n = 48`
  and `n = 128` (0 open edges, Euler characteristic 2), pass `check_mesh_motion`
  with 0 local probes and 0 full fallbacks, match direct and captured STEP
  bytes, reimport into OCCT as single valid solids (`1` shell, relative volume
  errors `1.22 × 10⁻¹¹` and `1.92 × 10⁻¹¹`), match local volume within
  `5.41 × 10⁻¹¹` and local analytical velocities within `3.40 × 10⁻⁸`, and
  agree on mesh adjoint within `2.92 × 10⁻¹⁰`.
- **192 translated slot inertia controls.** All **20 / 20** previously failing
  operand-first builds at `s = 1`, `x ∈ {10⁶, 10⁷, 10⁸}` now close at 48 and
  128, pass motion with 0 probes/fallbacks, reimport valid single-solid STEP
  into OCCT (0 bad), and return `plate_inertia`, `plate_inertia_jacobian` and
  `plate_inertia_pullback`. All 96 `order = after` controls match local
  derivatives within `4.40 × 10⁻¹⁴`. On `order = before`, the `10⁸`-radius
  operand-first inertia cancellation persists as expected: peak transpose error
  `7.59 × 10⁻⁸` (`1.25 × 10⁻⁸` at `s = 0.001`), peak Jacobian vs local
  `1.62 × 10⁻⁷`, peak signed pullback vs local `2.56 × 10⁻⁷` (at `10⁷` radii:
  `1.71 × 10⁻⁸`; at `10⁶` radii: `1.03 × 10⁻⁹`).
- **Unseen `seed 160` cohort (48 cases, 32 tilted at `10⁶–10⁸ mm`).** All 48
  build, close at 48 and 128, pass motion with 0 probes/fallbacks, reimport
  into OCCT as single valid solids (`max vol rel err = 9.97 × 10⁻¹⁰`), return
  `plate_moments` and `plate_inertia`, and match tilted-local volume
  (`9.15 × 10⁻¹⁰`), volume Jacobian (`6.06 × 10⁻⁹`), inertia (`1.37 × 10⁻⁸`),
  analytical velocity (`3.58 × 10⁻⁸`, down from `1.97 × 10⁻²`) and mesh
  adjoint (`7.10 × 10⁻¹⁰`).
- **Regressions and cost (`RAYON_NUM_THREADS=1`).** All **79 / 79** A5 timing
  checks passed (`worst ratio to limit = 0.859`) and all **30 / 30** A5 Rust
  heap checks passed with **0-byte delta** (`[0, 0] B`, `residual_bad = 0`,
  `mesh/moment_diff = 0`). Rust passed **1,321** default tests with 5 ignored
  (+3 permanent regressions in [arc_opening.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening.rs),
  [seam.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/seam.rs) and
  [slot_history.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)),
  5/5 `architecture-trace` tests and 2/2 void STEP tests (7 round trips).
  Python `pytest` passed **1,253** with 18 skips. OCCT revolved solids passed
  30/30 solids and 42/42 rates. `audit_ops.py` passed 19/19 operations.
  Local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`) passed. All `v1.159` layout
  stability checks held (192/192 placed, 192/192 local, 192/192 parity,
  48/48 oblique, 144/144 `seed 159`).

## Limitations

Operand-first `10⁷–10⁸`-radius centroidal inertia derivative discrepancies
(`up to 2.56 × 10⁻⁷` vs local/quadrature and `7.59 × 10⁻⁸` transpose error at
`10⁸` radii), non-tangent sketch-order placements at `10⁸` radii (`73..127`,
where authored 2D endpoints lose `~5 × 10⁻⁹ rad` tangency before extrusion),
unresolved sub-`CLEAR` `10⁸ mm` offsets (`53..63`), sub-`2 × 10⁻⁷ mm` short
strips (`159..335`), STEP world-frame inertia misses, five tilted cylinder
direct volume misses, GPU checks and independent final evaluation remain open.
