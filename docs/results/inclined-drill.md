# Inclined through-drills in round stock

Round 68 compares the [round 67 baseline](cross-diagonals.md#inclined-drills)
at `527a07a2`, the intermediate build `af304547` and the
ordering change at `998b1edb`. The [fixed protocol](../kernel-targets.md#inclined-through-drills-on-round-stock)
covers a 5 mm stock radius, 16 mm stock length, 1.5 mm tool
radius and 20 mm tool length. Inclinations are 0°, ±5° and
±30° from horizontal. The lateral offset is 0, 0.35 or −2.5 mm.
Both tool directions describe the same physical subtraction.

## A shared construction for both rings

Before this round all 24 inclined cases refused construction.
There was a separate problem very close to zero tilt. The
intersection sampler used a perpendicular formula for axis
dot products up to 1e−6. Its samples could miss the drill
cylinder by more than 1e−6 mm. STEP independently required
orthogonality within 1e−12 before reconstructing the curve.
In the [13-angle sweep](cross-diagonals/tilt.json.gz), both
exports succeeded on only three inputs. Four more produced a
closed mesh with points outside the 1e−8 mm support tolerance.

The [shared frame](../../crates/vcad-kernel-geom/src/transverse.rs)
uses both axes. For stock axis Z and tool axis D, set μ = Z·D,
s = |Z×D|, Y = (Z×D)/s, X = Y×Z, and E = D×Y. Let O be the
point on the stock axis closest to the drill axis, and O + dY
the closest point on the drill axis. A sample at angle φ on
the drill has radial vector r sin φ Y + r cos φ E. With
stock radius R the two branches satisfy

```text
y = d + r sin φ
x = ±sqrt((R − y)(R + y))
z = (r cos φ + μx) / s
p = O + x X + y Y + z Z
```

For both roots the stock radius follows from x² + y² = R².
The tool sees transverse coordinates y − d and sz − μx.
The two signs are distinct under strict lateral clearance.
The [intersection sampler](../../crates/vcad-kernel-booleans/src/ssi.rs)
retains both lateral extrema, both branches and the actual
tool seam. The [STEP writer](../../crates/vcad-kernel-step/src/reconstruct/transverse.rs)
uses the same analytic branch and its first two angular
derivatives for the quintic spans. The existing Bernstein
coefficient test still bounds radial error against both
cylinders across each span. The sign check prevents changing
branches between samples.

### Finite tools

The [Boolean dispatch](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
requires subtraction of simple cylinders with perpendicular
planar caps and no additional loops for the new full-ring path.
For points inside both infinite solids, |x| ≤ R and |w| ≤ r
where w = sz − μx. Relative to the closest axis points, stock
height is bounded by (r + |μ| R)/s and drill height by
(R + |μ| r)/s. Both closed intervals must fit strictly inside
their axial ranges. These conservative bounds can exclude some
valid cuts. Exclusion leaves the operation to the existing
dispatch. A missing intersection is never a separation proof.

The [pipeline](../../crates/vcad-kernel-booleans/src/pipeline.rs)
requires both rings after filtering a certified crossing.
The material tag also requires reciprocal half-edges and
exactly the sampled trim vertex set on the sewn wall. Tests
exercise short and clipped operands, reversed order, grazing,
disjoint, parallel, union and intersection cases. These tests
check admission to the specialized path only.

## Motion of a projected meridian

At regular stations, φ follows the stock axis projected into
the plane perpendicular to the drill axis. Only the additional
seam station on each branch follows drill spin. Reusing the
perpendicular formula here would miss part of the angular
velocity when the drill changes direction in space.

For stock and tool angular velocities Ωs and Ωd, the speed
of meridian E around D is

```text
A = (D − μ Z)/(1 − μ²)
ω = A·Ωs + (D − A)·Ωd
```

This follows by differentiating E and taking its component
along D×E. A common rotation gives D·Ω. At μ = 0 the stock
supplies the whole angular rate. The [forward row](../../crates/vcad-kernel-diff/src/seam.rs)
and [adjoint](../../crates/vcad-kernel-diff/src/adjoint.rs)
use the same two angular coefficients. The [acceleration
row](../../crates/vcad-kernel-diff/src/second_order.rs)
also differentiates A. The [native regression](../../crates/vcad-kernel-diff/tests/transverse_drill.rs)
checks a simultaneous unit yaw and tilt at three inclinations.
In the co-rotating frame a fixed drill angle has
`z′ = x + z tan β` and `z″ = z′ tan β + z sec² β`
for z relative to the drill midpoint. The test checks both
branches, including the centripetal acceleration in X and Y.

[Frozen correspondence](../../crates/vcad-kernel-tessellate/src/frozen.rs)
identifies each branch in the stock cross-section and measures
the material phase in the (E, Y) basis. Projecting out motion
along the drill axis preserves the previous thin-wall replay
behavior. All physical points still use the requested radii,
offsets, inclination and placement.

## Which diagonal moves

A [first trial](inclined-drill/first-motion.json.gz) used
the old next-station ordering on uniform cap strips. It
failed on 20 of the 60 fixed meshes. On a centered cut,
moving the drill laterally moved a trim station across
a cap station. Forty offset and forty mixed comparisons
lost layout, affecting 160 signed edits out of 2,160.
A change of triangle indices can change a loss even when
all differentiable vertex positions remain correct.

At `af304547`, comparing angular interval centers passed
all 1,080 [fixed checks](inclined-drill/mid-inclined.json.gz)
and 576 [first independent checks](inclined-drill/mid-held.json.gz)
with seed 420681. This version passed the Python suite.
Its new Rust finite-span fixture composed the translation
and rotation in reverse order and failed the positive
case. Applying the rightmost factor first puts the tool
midpoint at the requested height.

An [additional alignment test](../../scripts/probe_oblique_diagonal.py)
put the first two regular trim angles at a cap interval
midpoint on average. For the positive offset solve

```text
asin(y / 5) + asin((y + 1.5 sin(2π / 88)) / 5) = 2π / 158
y ≈ 0.045900856799443515 mm
```

Test both offset signs, drill directions, tilts of 0° and
±30°, and radius and lateral edits by ±5e−6 and ±1e−6 mm.
All 32 [previous perpendicular edits](inclined-drill/tie-old.json.gz)
preserved layout. At the intermediate revision all 96
[edits](inclined-drill/tie-mid.json.gz) changed four triangles
each while replay positions matched exactly. This was a
regression on a previously supported input.

On a uniform cap, the outer stations of each strip bracket
the two drill extrema. Take the midpoint of the first and
last cap intervals and project each onto Y in stock-radius
units. Use their mean as the reference offset and half their
separation as the reference radius. [Order](../../crates/vcad-kernel-geom/src/transverse.rs)
each interior drill sample at the same material angle on
this reference cylinder. This keeps the interior comparison
fixed while those anchors, stock frame and material angles
are unchanged.


Using this reference right up to each tip [failed](inclined-drill/failed-anchor.json.gz).
The eight tilted meshes were open on that trial and three
thin-wall regression tests refused capture. The next
[trial](inclined-drill/outer-anchor.json.gz) kept physical
ordering for the outermost cap intervals. All 96 edits
preserved layout but one thin-wall volume regression still
failed. The [strip tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
can also encounter one flat and one non-flat rail on a side
panel. The reference requires endpoints at the two opposite
lateral extrema of a single branch. Graded caps retain their
[earlier reference](cross-diagonals.md).

## Measurement protocol

For a tool tilted β from horizontal, set
`w = (z − z₀) cos β − x sin β`. In coordinates (x, y, w),
the cross-section at fixed y is a rectangle with half-widths
`X = sqrt(R² − y²)` and `W = sqrt(r² − (y − d)²)`.
The volume Jacobian is sec β. The removed volume H is the
integral of 4XW sec β for y from d − r to d + r. For
the remaining volume the drill radius derivative is
`−2r sec β ∫ X(d + r sin φ) dφ` over one turn. The
tilt derivative in mm³ per degree is `−H tan β π/180`.
The [motion driver](../../scripts/validate_oblique_motion.py)
evaluates both integrals by independent quadrature. No finite
difference of Boolean volumes defines the slope target.

The [fixed cut study](../../scripts/probe_oblique_drill.py)
uses direct export and retained handles at 24 and 48 segments
and a separate OCCT cut. Each imported ring check follows
shared B-spline edges at 65 stations per edge, measures both
supports and accumulates absolute angular travel by branch.
The STEP text check verifies loop continuity and two opposite
uses of each edge before OCCT import. Native tests also
check the order of the individual samples.


For the [motion checks](../../scripts/validate_oblique_motion.py)
give each fixed model a 19° seam spin, 13° X rotation and
−2 mm X translation. For each state test the eight unit
directions in stock radius, tool radius, lateral offset, tool
height, spin, X rotation, X translation and inclination. Add
the mixed direction (0.3, −0.7, 0.4, 0.25, 1.1, −0.8, 0.6, 0.9).
Use float64 positions and split normals, one height segment
and both resolutions. The steps are 5e−6 and 1e−6 in mm
and degrees. Require matching B-rep signatures, indexed mesh
layouts and point and normal replay within 1e−7 for both
ends of every stencil. Compare the position velocity and
weighted position and normal pullbacks against both fresh
and frozen centered differences within 1e−6. The weights
are independent Gaussian draws divided by the corresponding
array length with PyTorch seed 289. Check the position adjoint
against the same contraction of forward velocities. Recover
both trim phases in local coordinates and compare with the
differentiated cylinder equations, including seam spin.

For each mesh also import retained STEP at the base point
and after a 1e−4 mixed edit using a fresh capture. The first
independent sample used 16 draws with seed 420681 and an X
rotation. After the alignment fix those inputs are regressions.
The second sample uses seed 965037 with the same dimensions
and an extra 37° turn about Z applied to the whole assembly
after translation. The [protocol](../kernel-targets.md#inclined-through-drills-on-round-stock)
and generators were committed before their respective runs.

The [mesh check](../../scripts/probe_oblique_chords.py)
selects interior points by stock height and branch sign,
sorts them by drill angle and requires exactly two mesh uses
of each consecutive edge including closure. Check the inward
deviation at each chord midpoint projected onto the plane
normal to each cylinder axis. For points on a circle this
is the largest radial departure on the chord. Separately
measure the full 3D distance from the chord midpoint to
the analytic point at the midpoint in angle. These two
measures differ when motion along the axes is nonlinear.

## Results

All 2,232 motion comparisons and 248 imports from moving
models passed the [audit](../../scripts/check_oblique_motion.py).
The [fixed cuts](inclined-drill/oblique.json.gz) passed on all
30 models, including all 24 former refusals. All 90 STEP
imports passed. The three routes gave identical bytes per
input. The [small-angle sweep](inclined-drill/tilt.json.gz)
passed both exports and mesh support on 13/13 inputs.
Its worst radial residual was 1.088e-14 mm.

Values below are median / nearest-rank p95 / maximum.
Mesh and volume slope errors are relative unless specified.

| Fixed check | Count | Errors |
| --- | ---: | ---: |
| OCCT cut volume | 30 | 3.001e-11 / 7.79e-11 / 7.79e-11 |
| dcad STEP volume | 90 | 2.811e-12 / 3.273e-12 / 3.274e-12 |
| OCCT cut support in mm | 30 | 4.505e-08 / 5.961e-08 / 5.961e-08 |
| dcad STEP support in mm | 90 | 8.688e-11 / 2.649e-10 / 2.649e-10 |
| STEP ring support in mm | 90 | 2.079e-10 / 2.784e-10 / 2.784e-10 |
| Mesh volume | 60 | 0.0001979 / 0.0002037 / 0.0002037 |
| Mesh radius slope | 60 | 0.00047 / 0.00109 / 0.00109 |

| Motion check | [Fixed](inclined-drill/inclined.json.gz) | [420681](inclined-drill/held.json.gz) | [965037](inclined-drill/confirm.json.gz) |
| --- | ---: | ---: | ---: |
| Meshes | 60 | 32 | 32 |
| STEP imports | 120 | 64 | 64 |
| Stencils | 1,080 | 576 | 576 |
| Vertices | 494 / 494 / 494 | 478 / 496 / 496 | 488 / 512 / 512 |
| Mesh volume | 0.0001983 / 0.000204 / 0.000204 | 0.0002108 / 0.0002318 / 0.0002318 | 0.0002057 / 0.0002254 / 0.0002254 |
| Nonzero radius slope | 0.0004642 / 0.001084 / 0.001084 | 0.001196 / 0.002747 / 0.002747 | 0.00132 / 0.002499 / 0.002499 |
| Nonzero tilt slope | 0.0009078 / 0.0009405 / 0.0009405 | 0.001005 / 0.001217 / 0.001217 | 0.0009897 / 0.001252 / 0.001252 |
| STEP volume | 2.875e-12 / 3.39e-12 / 3.39e-12 | 2.005e-12 / 3.765e-12 / 3.766e-12 | 2.013e-12 / 3.025e-12 / 3.025e-12 |
| STEP support in mm | 2.103e-10 / 3.038e-10 / 3.038e-10 | 2.627e-10 / 3.258e-10 / 3.261e-10 | 2.459e-10 / 3.111e-10 / 3.111e-10 |
| Trim velocity | 8.882e-16 / 1.765e-14 / 2.609e-14 | 1.61e-15 / 1.332e-14 / 2.498e-14 | 1.596e-15 / 1.621e-14 / 2.753e-14 |
| Worst fresh or frozen velocity | 1.444e-09 / 1.351e-08 / 2.248e-08 | 1.269e-09 / 9.55e-09 / 1.623e-08 | 1.408e-09 / 1.009e-08 / 2.022e-08 |
| Worst fresh or frozen position | 6.606e-12 / 7.827e-11 / 1.268e-10 | 8.47e-12 / 9.514e-11 / 2.967e-10 | 1.004e-11 / 9.849e-11 / 2.425e-10 |
| Worst fresh or frozen normal | 2.664e-12 / 6.236e-11 / 1.128e-10 | 2.831e-12 / 3.284e-11 / 7.678e-11 | 3.098e-12 / 3.28e-11 / 9.094e-11 |
| Adjoint | 8.674e-18 / 5.551e-17 / 9.714e-17 | 6.939e-18 / 6.939e-17 / 1.527e-16 | 6.939e-18 / 5.551e-17 / 9.714e-17 |

All 4,464 signed edits preserved signature and layout.
Largest absolute replay errors in position and split normal
were 0 mm and 0.
The 12 zero-tilt slopes had absolute residuals of
1.027e-15 / 2.9e-15 / 2.9e-15 mm³ per degree. There were no local probe
steps or full fallback parameters in the 124 captures.

Both [mesh rings](inclined-drill/chords.json.gz) passed on all 124 meshes.
Distances below are in mm.

| Check on 248 rims | Median / p95 / max |
| --- | ---: |
| Stock radius | 8.882e-16 / 1.776e-15 / 2.665e-15 |
| Tool radius | 7.438e-15 / 1.799e-14 / 1.954e-14 |
| Stock sag | 0.0002932 / 0.0004015 / 0.0004264 |
| Tool sag | 0.0009558 / 0.000994 / 0.0009958 |
| 3D midpoint | 0.001258 / 0.001775 / 0.001775 |

All 96 [alignment edits](inclined-drill/tie.json.gz) kept the
same indices and preserved the triangulation of each
quadrilateral chosen at capture. The [regression tests](../../tests/test_inclined_drill.py)
cover the interior tie and the centered case. Neither result
implies invariant layout when a cap anchor, a refinement level
or a seam station changes. The outermost uniform intervals
still depend on the actual opening. Continuous volume
derivatives and piecewise mesh slopes are separate checks.

### Perpendicular controls

The audit also runs the [round 67 checks](cross-diagonals.md).
These include the 960 wall edits, 64 scaled edits, previous
96 signed diagonal edits, 32 spin cases, 384 placements and
512 combined motion probes. A fixed interior diagonal can
be longer than the instantaneous shortest one, which changes
the polyhedral volume and its derivative. Compared with
[round 67](cross-diagonals.md), the largest relative mesh
radius slope error on the 60 ordinary states rose from
0.5751% to 0.6175%. On the 48 cap-crossing states it rose
from 0.1675% to 0.3022%. The 120 thin-wall states retained
a maximum of 0.6962%. These remain below the 1% limit.

The earlier caveats remain.
Six neighbor edits cross a sampling change. At the thinnest
walls the raw two-sided velocity difference can miss its
tolerance even with the correct derivative of the square
root. The extrapolated checks are separate. Four coarse
separated-cylinder meshes retain the original volume miss.
Contact, partial cuts, arbitrary feature histories and
general-purpose parity remain open.

### Finite clearance

The [finite tool screen](../../scripts/probe_drill_span.py)
checks eight combinations of ±2.5 mm offset, ±30° tilt and
both tool directions. For each combination compare a long
tool with four cases within 0.05 mm of actual end contact.
At each lateral coordinate the maximum axial reach along
the stock is (|μ|X + W)/s and along the drill is
(X + |μ|W)/s. Both functions are concave. Independently
maximizing them over the drill width gives 4.2904854 mm
and 6.1636581 mm. The separate radius bounds used by the
kernel are 4.6188022 and 6.6395281 mm respectively.

| Boundary | Cases | Valid OCCT cuts | dcad direct | dcad retained |
| --- | ---: | ---: | ---: | ---: |
| Long tool | 8 | 8 | 8 | 8 |
| Positive stock clearance | 8 | 8 | 0 | 0 |
| Positive drill clearance | 8 | 8 | 0 | 0 |
| Stock cap clips | 8 | 8 | 0 | 0 |
| Drill ends clip | 8 | 8 | 0 | 0 |

The [audit](../../scripts/check_drill_span.py) checks the
[40 cuts](inclined-drill/span.json.gz). On the 24 complete
cuts OCCT agrees with the through-volume integral to 2.6e−11
relative. On clipped cuts the remaining volume increases by
at least 0.00073 mm³ and the intersection also includes an
ellipse. The through-volume check is expected to fail there.
All 32 dcad refusals per route reported an uncertified
cylinder intersection. Sixteen are missed complete cuts.
Clipped cases must stay out of the two-ring shortcut.

One way to improve the proof uses a shared lateral coordinate.
Take the offset d nonnegative by reflection. For any k ≥ 0,
Cauchy–Schwarz applied to (X, y) and (W, d − y) gives

```text
a X + b W ≤ R hypot(a, k) + r hypot(b, k) − k d
```

Use (a, b) equal to (|μ|, 1) or (1, |μ|). The existing
bound corresponds to k = 0. A numerical search can try
better values while each evaluated right-hand side is an
upper bound in real arithmetic. An implementation must
guard rounding and near-contact and verify both end planes.


#### Isolated experiments

The [first diagnostic patch](inclined-drill/finite.diff.gz)
searches k in [0, 1] using the derivative of the upper
bound. The [trial](inclined-drill/finite.json.gz) passed
all eight long and eight stock-limited cases on both routes
and refused both clipping sets. The eight tool-limited
cases still failed. For example, at k = 0.375 the drill
reach is bounded by less than 6.17 mm, within the tool
half-length of 6.2136581 mm. The scalar bound alone does
not explain the refusal.


A [second diagnostic patch](inclined-drill/skip.diff.gz)
uses the same bound. Once the overlap fits strictly
inside both cylinders, it restricts surface intersection
to the two walls. A point on either cap would violate
the span proof. This [trial](inclined-drill/skip.json.gz)
recovered all 16 positive clearances and preserved the
eight long controls on both routes. All 16 clipping cases
still refused. This isolates the additional failures to
processing other face pairs. It does not identify the
exact step that introduces the spurious result.

Both trials used isolated builds. Neither patch is part
of the installed kernel. They leave the original zero-k
comparison unguarded and use a heuristic margin in the
search. More work is needed on roundoff, end contact,
motion and the broader regression suite before promotion.

## Reproduction

Use the complete checkpoint for the scripts. The
[manifest](inclined-drill/suites.json) records the native
commits, installed extension, toolchain, suite outcomes
and SHA-256 digests. Raw JSON is gzip-compressed without
file timestamps except for the timing runs. Run the audit
against the committed data or regenerate the complete
cohort in an empty output directory. Keep the same extension
loaded throughout each cohort. The Python drivers record
HEAD and the hash of the extension they actually import.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/check_oblique_motion.py docs/results/inclined-drill
python scripts/check_drill_span.py docs/results/inclined-drill/span.json.gz
python scripts/check_drill_span.py docs/results/inclined-drill/finite.json.gz --stock-only
python scripts/check_drill_span.py docs/results/inclined-drill/skip.json.gz --tight
python scripts/check_cross_diagonals.py docs/results/cross-diagonals
maturin develop --release --locked --uv
out=target/inclined-drill
mkdir -p "$out"
python -m pytest -q tests/test_cross_motion.py tests/test_inclined_drill.py
python scripts/probe_cross_spin.py "$out/spin.json"
python scripts/probe_oblique_drill.py "$out/oblique.json"
python scripts/probe_drill_tilt_limit.py "$out/tilt.json"
python scripts/screen_cross_clearance.py "$out/independent.json" --seed 821056
python scripts/validate_cross_correspondence.py "$out/transitions.json" --transitions
python scripts/validate_cross_correspondence.py "$out/weighted.json"
python scripts/validate_cross_correspondence.py "$out/neighbors.json" --neighbors
python scripts/screen_cross_clearance.py "$out/placement.json"
python scripts/screen_cross_clearance.py "$out/confirmation.json" --reserved
cp docs/results/cross-correspondence/{baseline,initial-placement}.json.gz "$out/"
python scripts/screen_cross_clearance.py "$out/outliers.json" --inspect "$out/initial-placement.json.gz"
python scripts/probe_cross_wall.py "$out/screen.json"
python scripts/validate_cross_wall.py "$out/wall.json"
python scripts/validate_cross_layout.py "$out/aligned.json"
python scripts/probe_cross_layout.py "$out/layout.json"
python scripts/probe_cross_scale.py "$out/scale.json"
python scripts/probe_cross_scale.py "$out/scaled.json" --thin
python scripts/probe_cross_drill_motion.py "$out/slope.json"
python scripts/validate_cross_drill.py "$out/cases.json"
python scripts/validate_cross_motion.py "$out/development.json"
python scripts/validate_cross_motion.py "$out/reserved.json" --reserved
python scripts/validate_blend_contact.py "$out/blend.json" --mode static
python scripts/validate_blend_contact.py "$out/blend-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard.json" --mode static
python scripts/validate_bore_web.py "$out/guard-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard-confirm.json" --mode static --confirm
cp docs/results/inclined-drill/{tie-old,tie-mid,first-motion,mid-inclined,mid-held,failed-anchor,outer-anchor}.json.gz "$out/"
python scripts/probe_oblique_chords.py "$out/chords.json"
python scripts/probe_oblique_diagonal.py "$out/tie.json"
python scripts/validate_oblique_motion.py "$out/inclined.json"
python scripts/validate_oblique_motion.py "$out/held.json" --reserved
python scripts/validate_oblique_motion.py "$out/confirm.json" --confirm
python scripts/probe_drill_span.py "$out/span.json"
python scripts/check_drill_span.py "$out/span.json"
python scripts/check_oblique_motion.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_cross_motion.py "$out/time.json"
python scripts/time_oblique_motion.py "$out/oblique-time.json"
```

To repeat the two isolated trials use a clean checkout of
`998b1edb` for each trial and apply just the selected diff
from the complete report with `gzip -dc FILE | git apply -`.
Build that checkout with maturin and run the same span driver.
Check its result with `--stock-only` for `finite` and `--tight`
for `skip`. The second diff already includes the first.
The trial drivers used the main script checkout with each
separately extracted wheel on `PYTHONPATH`.

The [original inputs](cross-correspondence.md#reproduction)
supply `baseline` and `initial-placement`. To regenerate
`tie-old` use the `527a07a2` extension and the new driver
with `--perpendicular`. For `tie-mid` and `mid-*` load
`af304547`, omit that flag, and use just the first two
cohorts for the older chord study. These records use the
actual extension hash even when the script revision differs.

The initial motion diagnostic predates the first commit.
Its effective geometry on these fixtures is the first
commit with the old `527a07a2` strip ordering. That trial
also used a different near-parallel guard and lacked the
final check for missing rings. Neither guard triggered on
the fixed cohort. The first scratch extraction of the
motion helper failed before scoring because the handle
metadata argument was missing. The archived runs pass it
explicitly. For `outer-anchor` remove the endpoint test in
`TransverseGuide::bracket`. For `failed-anchor` also remove
the outermost interval exception in `advance_first`. These
local diagnostics are separate from the scored builds.

## CPU checks and cost

Default release Rust passed 1,176 tests with four ignored.
The default Python suite reported 398 passed, 18 skipped in 52.39s.
The [suite record](inclined-drill/suites.json) lists the optional
joined-bore and CUDA/nvdiffrast skips. No GPU checks ran.

The [CPU run](inclined-drill/time.json) used the same four seven-input
programs and settings as [round 67](cross-diagonals.md#cpu-checks-and-cost).
The AMD EPYC 9V74 host allowed four CPUs. Rayon used two threads,
with one each for OpenMP and OpenBLAS.
Each program had one warmup followed by ten timed calls at 48
segments and one height segment. Reverse includes the gradient of
the sum of mean squared positions and mean split normals. The
measurements are separate runs on the shared CPU host.

| Operation | Previous median ms | Median ms | p95 ms | Max ms |
| --- | ---: | ---: | ---: | ---: |
| Forward with capture | 17.90 | 16.55 | 19.24 | 19.45 |
| Reverse | 1.99 | 1.75 | 2.27 | 2.48 |
| Retained STEP | 1.80 | 1.71 | 1.95 | 2.20 |

Peak process RSS of 725,100 KiB includes the Python runtime,
PyTorch and CAD libraries. The measurements do not isolate kernel
allocation or establish a speed advantage.

The [inclined timing run](inclined-drill/oblique-time.json) used all 30
eight-input fixed models at 48 segments. The first measurement on each
program includes its initial capture in the same Python process.
Five further passes measured warm performance. Medians and
nearest-rank p95 values are in milliseconds.

| Phase | Calls | Capture median / p95 | Reverse median / p95 | STEP median / p95 |
| --- | ---: | ---: | ---: | ---: |
| First | 30 | 17.25 / 36.77 | 1.88 / 11.27 | 1.58 / 3.42 |
| Warm | 150 | 17.82 / 22.21 | 1.85 / 3.25 | 1.60 / 1.99 |

Peak process RSS was 726,052 KiB. Compare separately
with the seven-input run. The workloads and program counts differ.

The Rust suite retained the existing unreachable pattern warning
in the `seam_conformity` test.
