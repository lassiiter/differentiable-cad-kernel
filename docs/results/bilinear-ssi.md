# Bilinear SSI exact-mode gate (Muse session 1)

Exact-mode Booleans no longer approximate a twisted bilinear face as a
plane. A non-planar bilinear patch now returns
`SsiError::Uncertified` in exact mode and uses the marching sampler in
best-effort mode; planar patches keep the analytic plane path.

## Baseline audit

Session start reconciled three revisions: `main` at `61c2fb0c`,
`codex/kernel-development` at `35b1ed45` (51 commits ahead, rounds 1-12,
no open PR), and this branch `muse/kernel-dev` based on the Codex tip so
verified rounds are not repeated. During the session the owner published
round 13 to both branches at `b152423f`; this work was rebased onto that
checkpoint and re-verified there, so the PR diff is only this session. Parallel read-only audits covered
capability/gaps, lateral-clearance feasibility, and
fallback/robustness inventory. Evidence labels: measured = counted
results in repo reports; published = README/historical claims; inferred =
code/API presence; unavailable = no sourced comparison.

| Area | State | Evidence | Label | Main gap |
| --- | --- | --- | --- | --- |
| Curved Booleans / SSI | Certified narrow domains (axial/coaxial torus, bicubic through-cuts); exact mode refuses generic-sampler pairs | torus/coaxial/roof-cut reports | measured | General SSI tracing/trimming and trimmed-boundary differentiation |
| Fillets/shells/sweeps/lofts | Ops exist; ruled loft certified 36/36 smooth gradients; blend/shell/sketch/sweep seeding probe-based | loft reports, `seed.rs` | measured/inferred | Per-family supported domains unaudited; analytical derivatives |
| Freeform / NURBS | Spline scaling fixed; one bicubic graph block authoring; through-cut motion | spline/bicubic reports | measured | Rational nets, joined patches, general trims |
| Tolerance / identity / topology | Fail-closed refusals inside 1e-5 mm; narrow-gap sweep 3/12 | steep-cuts narrow gaps | measured | Stable tessellation correspondence (next Codex milestone) |
| Derivatives | Analytical seeding for many ops; Python first-order only | README, diff crate | measured/published | Probe-based ops; no Python second order |
| Recovery / exports | Synthetic inverse benchmarks; STEP OCCT reimport in certified cases; USD/MJCF/URDF mesh exports | README, occt_inner, sim tests | published/measured | Held-out real parts; composed export fidelity |
| Competitors | OCCT correctness reference only; Parasolid/ACIS/C3D/CGAL/Manifold unmeasured | kernel-targets | unavailable | No parity claim follows |

Ranked gaps: (1) general curved SSI, (2) topology/tessellation
stability, (3) modeling breadth, (4) native derivative completeness,
(5) held-out real-world validation. The lateral-clearance milestone
(gap 2) was already scoped on the Codex branch and touches
`opening.rs`/`trim_ring.rs`/`frozen.rs`/`seam.rs`; this session avoided
those files to prevent collision and instead closed a silent-approximation
path found by the fallback audit.

## Diagnosis

In `crates/vcad-kernel-booleans/src/ssi.rs`, both bilinear dispatch arms
called `BilinearSurface::to_approximate_plane()` with no planarity check
and recursed with the same SSI mode. Torus, BSpline, and cone pairs
refuse in exact mode when no certified routine applies; bilinear pairs
silently used a plane through the patch centroid, moving the
intersection curve by the patch's twist. Loft/sweep/STEP already classify
patches with `BilinearSurface::is_planar`: planar sides are emitted as
Plane surfaces, so a Bilinear surface reaching SSI is normally twisted
by construction.

Reproducer (Python, exact program path): a 6x4 mm loft to a top profile
`(x - 0.5y, y + 0.5x)` at z=10, minus a 4x2x4 mm box at (2,-1,3).

- Before (extension SHA-256 prefix `3d2dec6e794feb3b`, base `35b1ed45`):
  `CadBuildError: solid degraded out of exact B-rep representation:
  node 3 boolean Difference degraded: ... DifferenceRemovedNothing` —
  fail-closed only downstream, with a misleading reason, after sewing
  around the approximated curve.
- After (extension SHA-256 prefix `f92f12db24b47f33`):
  `CadBuildError: CAD build failed: node 3 boolean Difference: boolean
  operation failed: uncertified surface-surface intersection for
  Bilinear × Plane`.
- Planar control (untwisted loft, same tool): unchanged, mesh volume
  232.0 mm3 before and after.

## Change

`ssi.rs` bilinear arms now require `bl.is_planar()` for the analytic
plane path. Non-planar patches take the existing `fallback(16)`:
`SsiError::Uncertified` in exact mode, marching sampler in best-effort
mode. No tolerance was loosened; the planarity classification is the
kernel's existing one.

Regression tests:

- Rust unit: exact refusal in both operand orders, best-effort sampling
  does not error, planar patch keeps analytic `Line` SSI in both orders
  (`ssi::tests::exact_mode_*`).
- Rust pipeline: `exact_boolean_refuses_twisted_bilinear_face`
  (`crates/vcad-kernel-booleans/tests/ssi_errors.rs`).
- Python: `test_twisted_loft_boolean_refuses_uncertified_bilinear_ssi`
  with planar control volume (`tests/test_loft_sections.py`).

## Verification

CPU-only session (AMD EPYC shared node, `CARGO_BUILD_JOBS=2`,
`RAYON_NUM_THREADS=2`). Extension rebuilt with
`maturin develop --release --locked --uv` before Python tests.

- Python: 142 passed, 5 skipped (CUDA + nvdiffrast required) in 40.1 s.
  Round 13 recorded 141 passed / 5 skipped on the rebased base.
- Rust: `cargo test --locked` exit 0, 1,146 passed, 0 failed,
  4 ignored. Round 13 recorded 1,143 passed / 4 ignored on the rebased base. Targeted SSI tests: 2 unit + 3 pipeline passed.

Outstanding: CUDA/nvdiffrast inverse tests, renderer integration, and
non-OCCT kernel parity remain unverified. General bilinear SSI
(certified intersection curve for twisted patches) remains open; this
change makes its absence explicit instead of approximate. The frozen-replay regression from round 13 remains the next kernel
milestone in the continuation record.
