# Plane-cone SSI exact-mode gate (Muse session 2)

Exact-mode Booleans no longer use the fixed 64-ruling marching sampler
for oblique or axis-parallel plane-cone sections. Those branches return
`SsiError::Uncertified` in exact mode and keep sampling in best-effort
mode. Analytic branches — apex rulings and the perpendicular
circle/point/empty cases — are unchanged, and supported axial
cone-band cuts stay exact through the pipeline's adaptive
`axial_cone_section` rescue, now applied on the refusal path as well.

This is its own branch/PR (`muse/kernel-plane-cone-ssi`), independent of
session 1's bilinear SSI gate in draft PR #1 (`muse/kernel-dev`),
which is not included here.

## Diagnosis

`plane_cone` in `crates/vcad-kernel-booleans/src/ssi.rs` dispatched
with no mode check. Apex and perpendicular cases are analytic, but
oblique and axis-parallel planes fell through to
`marching_ssi_cone_plane(plane, cone, 64)` in exact mode too: fixed
ruling count, no sag bound, an open ellipse seam, and narrow hyperbola
branches that can fall between rulings and return `Empty` for a real
crossing. Plane-torus exact mode already refuses its sampled branches;
plane-cone silently substituted sampled geometry, which `AGENTS.md`
and `KERNEL_GOAL.md` forbid in exact mode.

The pipeline already had a certified path for one sampled sub-case:
`axial_sections` replaces the sampled curve with an adaptive section
for axial planes against constant-height cone bands. It only ran after
SSI returned a sampled curve, so a plain exact-mode refusal would have
regressed those supported cuts.

## Fix

- `plane_cone` takes `SsiMode` and returns `Result<_, SsiError>`.
  Sampled branches (axis-parallel and general oblique) sample in
  best-effort mode and refuse with `SsiError::Uncertified` in exact
  mode, in both operand orders (kinds swapped for Cone x Plane).
- `pipeline.rs`: on a plane-cone `Uncertified` refusal, if
  `axial_sections` applies to either operand pairing, proceed with a
  placeholder sampled curve that the existing expansion replaces with
  the certified axial section; if the rescue does not apply, the
  refusal propagates. No other refusal is rescued.
- No tolerance was loosened and no fixture was special-cased.

## Evidence

Reproducer before the fix: exact-mode SSI for an oblique plane against
a cone returned a 64-point `Sampled` curve instead of refusing.

New regression tests:

- `exact_mode_refuses_sampled_plane_cone_in_both_orders` (SSI unit):
  oblique and axis-parallel planes refuse in exact mode in both
  operand orders; best-effort still returns `Sampled`.
- `exact_mode_keeps_analytic_plane_cone_branches` (SSI unit):
  perpendicular cap circle and through-apex rulings stay exact in both
  orders.
- `exact_boolean_keeps_axial_cone_band_cut` (pipeline): axial box
  plane cutting a constant-height cone band still succeeds in exact
  mode via the axial-section rescue.
- `exact_boolean_refuses_oblique_plane_cone_cut` (pipeline): rotated
  box against a cone refuses with plane-cone `Uncertified`.

Suite results are recorded in the continuation entry for this session
(`kernel-continuation.md`) and in the PR body.

## Limitations

- General certified conic-section SSI (analytic ellipse/parabola/
  hyperbola trimming and differentiation) remains open; its absence is
  now explicit in exact mode rather than approximated.
- The axial-band rescue covers only its existing certified domain
  (axial planes, constant-height cone bands); oblique cone cuts refuse
  in exact mode until a certified routine exists.
- CUDA/nvdiffrast and renderer integration checks outstanding
  (CPU-only session). Competitor comparison beyond OCCT correctness
  checks is unavailable/unmeasured; no parity claim.
