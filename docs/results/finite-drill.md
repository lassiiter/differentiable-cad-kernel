# End clearance for inclined through-drills

Round 69 starts from the [finite clearance study](inclined-drill.md#finite-clearance)
at `4cc56063`. The [protocol](../kernel-targets.md#finite-clearance-on-offset-through-drills)
covers a single subtraction of a smaller cylinder through
round stock. Both end planes on each solid must strictly
clear the overlap. The perpendicular and inclined studies
from earlier rounds remain regression inputs.

At `26ab305a` the kernel builds all 16 formerly refused
complete cuts and repairs all 24 open meshes found during
the clearance sweep. Across the [56 motion cases](#finite-motion-results)
all 280 STEP imports and 2,464 derivative comparisons pass.
The [blind drill screen](#blind-drill-baseline) exposes a
separate failure on interior floors.

## A joint bound for the two cylinders

In the [drill frame](../../crates/vcad-kernel-geom/src/transverse.rs),
write μ for the axis dot product and s for the length of the
cross product. Reflect the lateral coordinate y so the offset d
is nonnegative. At any y the two cylinder interiors obey

```text
x² + y² ≤ R²
w² + (d − y)² ≤ r²
s z = w + μ x
s t = x + μ w
```

Here z and t are stock and tool axis distances measured
from the closest axis points. It suffices to bound
a|x| + b|w| with (a, b) equal to (|μ|, 1) for the stock
and (1, |μ|) for the drill. Treating |x| and |w| independently
gives aR + br. When d is nonzero the two maxima cannot
occur at the same lateral coordinate.

For any k ≥ 0 take dot products of (|x|, y) with (a, k)
and (|w|, d − y) with (b, k). Cauchy–Schwarz gives

```text
a|x| + b|w| ≤ R hypot(a,k) + r hypot(b,k) − k d
```

This bound applies to every point of the overlap. The
kernel tries k = 0 first. For d > 0 the objective is convex.
For k > 0 the derivative is

```text
R k / hypot(a,k) + r k / hypot(b,k) − d
```

Since both coefficients are at most one, the derivative
is nonnegative by k = d / sqrt((R + r)² − d²). Bisect
from zero to this limit for at most 32 iterations. Each
trial must independently pass the upper-bound inequality.
The derivative selects the next trial. It need never certify
a maximum. A missed minimum can cost an admission. It
cannot authorize one in exact arithmetic.

### Conservative comparisons

The code compares against the nearer end on each axis,
after intersecting the wall span with the two measured
[cap plane positions](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs).
It excludes additional loops, nonperpendicular cap normals
and nonfinite ranges. In sine-scaled length units it reserves

```text
guard = 10⁻⁹ R + 128 ε (|stock center| + |tool center| + R) / s
```

for k = 0 and (1 + k) times that margin otherwise. ε is the
f64 machine epsilon. The relative term separates end contact,
including the small angular tolerance on cap normals. The
second term allows for translation, projection and loss of
precision when normalizing the cross product. The k factor
accounts for growth of the disk support and lateral terms.
This is a numerical safety margin. A formal floating-point
proof for arbitrary magnitudes and conditioning remains open.

When the bound succeeds, no point on a finite cap lies
inside both cylinders. The [Boolean pipeline](../../crates/vcad-kernel-booleans/src/pipeline.rs)
therefore intersects only the walls. Intersections with
the unbounded cap planes caused extra failures in the
[earlier diagnostic](inclined-drill.md#isolated-experiments).
The existing checks for two complete rings, sewn vertex
identity and reciprocal edges remain in effect. Other
operations retain their existing dispatch.

The [native tests](../../crates/vcad-kernel-geom/tests/drill_span.rs)
exercise exact end contact, negative and tiny positive
clearance, both offset and inclination signs, asymmetric
ends, a placed frame and scale factors from 0.001 to 1,000.
Perpendicular cases check the longest stock chord in the
tool's lateral interval and include zero offset. The
[Python regression](../../tests/test_inclined_drill.py)
moves the two ends independently and checks both accepted
edits and invalidated replays.

## What happened at the stock ends

The first candidate `9473ca04` passed the 40-case [end
screen](finite-drill/initial-span.json.gz). It recovered
the 16 complete cuts with 0.05 mm clearance and kept the
16 clipping cases out of the full-ring path. This left a
separate issue in the mesh of a narrow wall between the
opening and the stock end.

The [margin sweep](../../scripts/probe_drill_ends.py)
moves one end at a time. Test ±30° tilt, ±2.5 mm offset,
both directions, 19° spin and a rigid transform. Pair each
tilt sign with the same direction and offset sign. For each
of four ends use contact and both signs of 0.05, 0.01 and
10⁻³ to 10⁻¹⁰ mm by decade. For these 168 captures the
[previous extension](finite-drill/before.json.gz) refused all
of them. The [first candidate](finite-drill/initial-edges.json.gz)
accepted 64 positive cases through 10⁻⁸ mm. All 64 STEP
imports passed. Twenty-four meshes were open, all with
stock end clearance from 10⁻³ through 10⁻⁸ mm. A first
unscored diagnostic disabled gradient capture and so could
not query seeding statistics on successful builds. The
archived candidate sweep uses retained gradients.

The [strip tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
connects two lists of boundary points, the flat cap and
the curved opening, in order of increasing longitude.
When the opening comes close to the cap, a diagonal can
cross the rim. The winding check then rejects the strip.
The general fallback can generate samples that do not
match the neighboring faces. At 0.001 mm from the lower
cap of the positive tilt model this gave 672 vertices and
1,214 triangles. Positive signed volume and outward
triangle normals alone failed to detect the open edges.

The [first independent cohort](finite-drill/initial-end-reserved.json.gz)
with seed 678259 exposed the same issue at larger clearances.
Cases 4, 5, 8, 9 and 12 failed at both resolutions. Of 704
directional comparisons, 484 passed and 220 used invalid
meshes. In case 4, for example, stock clearance was 0.11424 mm.
A threshold chosen from the first sweep would have missed it.
The imported geometry passed, but even the mesh volume slope
in tilt could have the wrong sign. These inputs became
regressions and the next confirmation uses seed 684903.

### Connecting the cap to the drill rim

For a uniform cap strip with confirmed opposite extrema on
one drill branch, keep the existing triangulation when it
passes the winding check. When it folds, work with the same
two ordered lists of boundary vertices. Use only a rim
that lies strictly on one side of the flat cap. A cap vertex
is eligible for a rim segment if the triangle has the
correct signed area in the unrolled cylinder chart and
its 3D area normal has the correct sign against the
cylinder normal at each of its three vertices.

Traverse the rim segments from last to first with a pointer
starting at the last cap vertex. For each segment move the
pointer back until the vertex is eligible. Record that
index as its upper limit. This is the latest vertex that
can support a nondecreasing sequence of choices for all
remaining segments. The suffix already has a feasible
assignment, and every later index either fails the local
test or exceeds the suffix limit. If no index remains the
repair declines.

Traverse forward with a second pointer. Advance on the
cap while preferred by the existing diagonal order or
required for visibility, stopping at the recorded limit.
That limit is eligible and cannot decrease. Each cap step
emits a triangle with two cap vertices and the current
rim vertex. Each rim step emits a triangle with two rim
vertices and its chosen cap vertex. Complete any remaining
cap steps against the last rim vertex. Each pointer only
passes each boundary vertex once in its direction. The
repair uses linear time and one index per rim segment.
It introduces no new vertex, deformation or derivative
rule. Visibility changes can still switch the mesh layout.

### Motion protocol

Use [ten parameters](../../scripts/validate_finite_drill.py)
in the order stock radius, drill radius, lateral offset,
height, spin, X rotation, X translation, tilt, start distance
and finish distance. The cutter is translated by minus its
start distance before rotation. Its length is the sum of
the two distances. Any edit of these distances alone has
zero geometric derivative while the two rings remain
interior. Check both end velocities and both volume rates
in addition to the earlier position, normal, adjoint, replay
and independent trim gates.

Each 24- and 48-segment mesh gets ten unit directions and
one mixed direction (0.3, −0.7, 0.4, 0.25, 1.1, −0.8, 0.6,
0.9, −0.35, 0.65) at two centered steps, 5e−6 and 1e−6
in mm and degrees. Use float64 with a single height segment.
The [inclined study](inclined-drill.md#measurement-protocol)
specifies contractions, tolerances and the volume integral.
For the independent reference, maximize each weighted sum
of chord half-widths in the original lateral section, with
sine substitution and explicit endpoints. The bound search
is independent of that numerical maximization.

At each input compare a separate OCCT cut in the local
frame with the integral. For the posed program inspect
direct STEP, the two retained exports, and both new
captures after a 1e−4 mixed edit. Require shared oriented
STEP edges, one valid solid, two complete trims and
the expected volume. Invert the pose for ring inspection.
Also shorten each tool end separately to clip by 0.01 mm.
Require a build failure on the fresh and two frozen paths.

### Clearance and coverage at `26ab305a`

The [40-case screen](finite-drill/span.json.gz) now
accepts all eight long tools and all 16 formerly refused
cuts with 0.05 mm positive clearance. All 16 clipped
controls are refused. Results agree for the direct and
retained routes. In the [168-case sweep](finite-drill/edges.json.gz)
the repair closes all 24 open meshes and preserves the
other 40. All 64 accepted cuts pass STEP with worst
relative volume error 2.35e−12. The minimum triangle
area is 6.10e−5 mm². The lowest cosine against a corner
normal is 0.4204. The triangles at close clearance can
still make a poor approximation to the tangent plane.

| Sweep subset | Cases | `4cc56063` | `9473ca04` | `26ab305a` |
| --- | ---: | --- | --- | --- |
| Positive down to 10⁻⁸ mm | 64 | 64 refused | 40 pass, 24 open | 64 pass |
| Positive 10⁻⁹ and 10⁻¹⁰ mm | 16 | 16 refused | 16 refused | 16 refused |
| Contact | 8 | 8 refused | 8 refused | 8 refused |
| Clipped | 80 | 80 refused | 80 refused | 80 refused |

The safety margin costs coverage for those 16 strictly
positive gaps. A refused clip does not produce a usable
partial cut. This sweep exercises both stock ends and
both tool ends individually at one scale. Its smallest
accepted gap is not a universal tolerance.

The [motion audit](../../scripts/check_finite_drill.py)
covers 56 inputs. The 24 fixed cases are the accepted
screen inputs with 19° spin, 13° X rotation and −2 mm
X translation. The [two 16-case draws](../kernel-targets.md#finite-clearance-on-offset-through-drills)
put each of the four ends closest to the opening in turn.
The second seed and protocol were committed before the
new evaluation. All cases are now regression data.

## Finite motion results

The distributions are median / nearest-rank p95 / maximum.
Volume and slope errors are relative. Position and normal
derivative errors use weighted contractions, and velocity
errors are maximum component errors. The motion comparisons
take the worse of fresh and frozen differences per stencil.

| Check | [Fixed](finite-drill/finite.json.gz) | [678259](finite-drill/end-reserved.json.gz) | [684903](finite-drill/end-confirm.json.gz) |
| --- | ---: | ---: | ---: |
| Meshes | 48 | 32 | 32 |
| OCCT cuts | 24 | 16 | 16 |
| STEP imports | 120 | 80 | 80 |
| Motion comparisons | 1,056 | 704 | 704 |
| Signed edits | 2,112 | 1,408 | 1,408 |
| Vertices | 494 / 494 / 494 | 482 / 504 / 504 | 478 / 512 / 512 |
| OCCT volume | 1.881e-11 / 2.334e-11 / 2.6e-11 | 1.796e-11 / 3.924e-11 / 3.924e-11 | 1.728e-11 / 3.817e-11 / 3.817e-11 |
| OCCT support in mm | 4.148e-08 / 4.543e-08 / 4.543e-08 | 3.831e-08 / 5.301e-08 / 5.301e-08 | 4.014e-08 / 6.416e-08 / 6.416e-08 |
| STEP volume | 1.788e-12 / 2.347e-12 / 2.348e-12 | 1.753e-12 / 2.316e-12 / 2.316e-12 | 1.598e-12 / 2.059e-12 / 2.059e-12 |
| STEP support in mm | 1.681e-10 / 2.103e-10 / 2.103e-10 | 2.525e-10 / 3.063e-10 / 3.064e-10 | 2.42e-10 / 3.235e-10 / 3.236e-10 |
| STEP rim in mm | 2.951e-10 / 3.189e-10 / 3.189e-10 | 3.013e-10 / 3.277e-10 / 3.278e-10 | 2.921e-10 / 3.235e-10 / 3.236e-10 |
| Mesh volume | 0.0001982 / 0.0001983 / 0.0001983 | 0.0002088 / 0.0002333 / 0.0002333 | 0.0002132 / 0.0002392 / 0.0002392 |
| Radius slope | 0.001064 / 0.001066 / 0.001066 | 0.001025 / 0.002444 / 0.002444 | 0.001346 / 0.00247 / 0.00247 |
| Tilt slope | 0.0009409 / 0.0009413 / 0.0009413 | 0.0009843 / 0.001119 / 0.001119 | 0.001031 / 0.001244 / 0.001244 |
| Trim velocity | 1.332e-15 / 1.488e-14 / 2.598e-14 | 1.305e-15 / 1.499e-14 / 2.531e-14 | 1.36e-15 / 1.554e-14 / 3.286e-14 |
| Velocity | 1.067e-09 / 1.453e-08 / 2.231e-08 | 1.024e-09 / 1.049e-08 / 1.952e-08 | 1.122e-09 / 9.326e-09 / 1.738e-08 |
| Position | 6.399e-12 / 5.9e-11 / 1.697e-10 | 6.422e-12 / 8.796e-11 / 2.308e-10 | 4.965e-12 / 7.85e-11 / 1.418e-10 |
| Normal | 1.963e-12 / 7.395e-11 / 1.304e-10 | 2.716e-12 / 3.178e-11 / 1.106e-10 | 2.784e-12 / 3.505e-11 / 8.317e-11 |
| Adjoint | 6.614e-18 / 4.857e-17 / 6.939e-17 | 5.855e-18 / 6.939e-17 / 9.714e-17 | 5.638e-18 / 5.551e-17 / 1.527e-16 |
| Stock in mm | 8.882e-16 / 8.882e-16 / 1.776e-15 | 1.776e-15 / 2.665e-15 / 3.553e-15 | 1.776e-15 / 2.665e-15 / 2.665e-15 |
| Drill in mm | 6.772e-15 / 1.932e-14 / 1.954e-14 | 6.661e-15 / 1.399e-14 / 1.443e-14 | 6.994e-15 / 1.688e-14 / 2.109e-14 |
| Stock sag in mm | 0.0004015 / 0.0004015 / 0.0004015 | 0.0003745 / 0.0005026 / 0.0005026 | 0.0003916 / 0.0004872 / 0.0004872 |
| Drill sag in mm | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009393 / 0.0009894 / 0.0009894 | 0.0009485 / 0.0009983 / 0.0009983 |
| Midpoint in mm | 0.001775 / 0.001775 / 0.001775 | 0.001672 / 0.002191 / 0.002191 | 0.001589 / 0.002205 / 0.002205 |

All 4,928 signed edits kept signature and layout. Maximum
position and split normal replay errors were 0 mm and 0.
Maximum end velocity was 0 and the maximum absolute
end volume rate was 0 mm².
All 112 base captures used analytical seeding without
local probe steps or full fallback parameters. Each route
rejected all 224 edits that cut back into the stock. An
uncertified intersection error invalidates the requested
build and both replay evaluations. A solver still needs
to handle that error explicitly.

The sag rows measure the maximum inward radial deviation
along the mesh chords for each cylinder. The 3D midpoint
deviation uses the exact point halfway in angle and also
includes axial motion. It can exceed the 0.001 mm radial
limit. Direct and retained STEP bytes agree for each
nominal input. The exported curves are checked at sampled
parameters. These tests cover neither arbitrary placements
nor arbitrary scales and feature histories.

## Earlier controls

The audit also repeats the [inclined study](inclined-drill.md)
including its 338 STEP imports, 2,232 derivative checks
and 96 signed diagonal edits. The [perpendicular checks](inclined-drill.md#perpendicular-controls)
keep the earlier slope maxima of 0.6175% on ordinary
states, 0.3022% at cap crossings and 0.6962% on thin
walls. All 384 placements pass. Six neighboring edits
still change sampling. Four coarse separated meshes
still miss the volume threshold. At thin walls, 96
of 120 raw stencils at 5e−6 and 72 of 120 at 1e−6
still miss the velocity threshold. Both smaller-step
extrapolations pass on all 120 inputs. These checks
only test local motion on the stated constructions.

## Blind drill baseline

The [next screen](../../scripts/probe_blind_drill.py)
changes the topology. Keep one end of a radius 1.5 mm
cutter at station −10 mm and terminate the other at a
signed station L in {−1, 0, 1} mm on its axis. Test both
directions through the 5 mm bar at z = 8 mm, offsets 0
and 0.35 mm and inclinations 0° and ±30°. All terminal
disks fit strictly inside the bar. The farthest z
excursion of the disk from the midplane is at most
|L sin β| + r cos β. The distance to the stock axis
is at most hypot(|L cos β| + r |sin β|, |d| + r).
Both bounds are strict on this set.

For L = 0, reflecting (x, w) to (−x, −w) negates the
drill station and preserves each lateral section.
The blind tool therefore removes exactly half the
through volume H. For these interior floors the added
removal is πr²L. The remaining volume and its rates
follow directly. The L rate is −πr², the radius rate
is half the through-cut rate minus 2πrL, and the tilt
rate is half the through-cut rate.

All 36 independent OCCT cuts pass with worst relative
volume error 4.81e−11. The [previous extension](finite-drill/old-blind.json.gz)
and [current extension](finite-drill/blind.json.gz)
produce identical static records. At zero inclination
the 12 inputs give 36 passing STEP imports and 24
closed, oriented meshes. The largest relative mesh
volume error is 0.02373%. Worst radius and floor
slope errors are 0.07907% and 0.07161% respectively.
The continuous tilt slope there is zero, with maximum
absolute mesh slope 1.54e−5 mm³ per degree. All 24
inclined cuts refuse construction on all three routes.
A fully interior terminal disk requires its own treatment
and must not be admitted as a two-ring through-cut.

### Perpendicular blind motion

The [motion probe](../../scripts/probe_blind_motion.py)
uses 48 segments, one height segment and float64 on all
12 perpendicular cuts. Each has 88 rim and 88 floor
boundary vertices. At fixed tool angle the perpendicular
rim on the stock satisfies x² + b² = 25 for global lateral
coordinate b. A unit radius edit has db = (b − d)/r,
dx = −b db/x and dz = (z − 8)/r. A tilt edit in radians
gives dz = x there. On the floor circle the rotation
also gives dx = −(z − 8), while increasing the floor
station moves that circle at unit axial speed.
Convert tilt speeds to mm per degree.

Both the [old](finite-drill/old-blind-rates.json.gz)
and [current](finite-drill/blind-rates.json.gz) extensions
give identical records. The worst component error on
the floor circle is 1.23e−15 or smaller in all directions.
Rim speed errors reach 0.04486 mm/mm for radius and
0.08493 mm/degree for tilt. The floor station has zero
rim speed as expected. The fixed-angle check measures
a material convention. The full vertex comparison below
also tests the actual indexing of the implementation.

Use centered steps of 5e−6 and 1e−6 mm or degrees.
Each direction has 24 stencils and 48 signed endpoints.
Require both endpoints to keep layout for comparison.

| Direction | Signed changes | Comparable stencils | Failing stencils |
| --- | --- | ---: | ---: |
| Radius | 39 layout switches, unchanged signature | 3 | 3 |
| Floor | None | 24 | 24 |
| Tilt | 16 build failures and 32 changed signatures | 0 | — |

All three comparable radius stencils miss by 0.02728
mm/mm in both fresh and frozen differences, with 84
vertices above 10⁻⁵ per stencil. Every comparable floor
stencil misses by 1 mm/mm in both comparisons. The first
input at step 5e−6 has a stock cap vertex at approximately
(−1, −4.899, 0) mm. The native speed is zero and both
differences give approximately (1, −0.2041, 0) mm/mm.
This motion follows the intersection of the stock rim
with the **extended** floor plane although the actual
disk is strictly interior. Excluding these artificial
splits is a candidate repair. The baseline also needs
an explicit material rule on the single opening and
its terminal disk.

All 16 failed tilt builds have L = 0. The other 32
have closed fresh meshes within 0.024% relative volume
error but change the topology signature. Frozen evaluation
raises `TopologyChangedError` for all 32. Small tilt builds
also emitted sampled split diagnostics. The [tiny-angle
screen](finite-drill/blind-near.json.gz) independently
rebuilds all 48 endpoints. All 48 OCCT cuts pass. All
32 nonzero floor cases pass on each export route for
96 imports with relative volume errors below 3.30e−13.
The other 16 cases refuse all three routes with
`BooleanFallback(VolumeDisagreement)`. The [baseline
audit](../../scripts/check_blind_drill.py) checks the
failure counts separately from static results.

## Reproduction

Use the complete checkpoint for the scripts. The
[manifest](finite-drill/suites.json) records the native
commits, installed extension, toolchain, suite outcomes
and SHA-256 digests. Raw JSON is gzip-compressed without
file timestamps except for the timing runs. Run the audit
against the committed data or regenerate the complete
cohort in an empty output directory. Keep the same extension
loaded throughout each cohort. The Python drivers record
HEAD and the hash of the extension they actually import.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/check_finite_drill.py docs/results/finite-drill
python scripts/check_blind_drill.py docs/results/finite-drill
python scripts/check_oblique_motion.py docs/results/inclined-drill
maturin develop --release --locked --uv
out=target/finite-drill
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
python scripts/check_drill_span.py "$out/span.json" --tight
cp docs/results/finite-drill/{before,initial-span,initial-edges,initial-finite,initial-end-reserved}.json.gz "$out/"
python scripts/probe_drill_ends.py "$out/edges.json"
python scripts/validate_finite_drill.py "$out/finite.json"
python scripts/validate_finite_drill.py "$out/end-reserved.json" --reserved
python scripts/validate_finite_drill.py "$out/end-confirm.json" --confirm
python scripts/check_finite_drill.py "$out"
cp docs/results/finite-drill/{old-blind,old-blind-rates}.json.gz "$out/"
python scripts/probe_blind_drill.py "$out/blind.json"
python scripts/probe_blind_motion.py "$out/blind-rates.json"
python scripts/probe_blind_drill.py "$out/blind-near.json" --near
python scripts/check_blind_drill.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_cross_motion.py "$out/time.json"
python scripts/time_oblique_motion.py "$out/oblique-time.json"
python scripts/time_finite_drill.py "$out/finite-time.json"
```

For `before`, `old-blind` and `old-blind-rates` use the
previous extension from `4cc56063` with the current sweep
and blind drill scripts. The blind comparison checks the
recorded failures and requires matching rows across builds.
After a blind drill repair, audit the baseline separately.
For the first build use `9473ca04` and the current
scripts for `span`, `edges`, `finite` and `end-reserved`.
The first extension and
earlier script checkout can be identified separately
in the raw records. The alignment diagnostics and initial
placement input are inherited from the [round 68
reproduction](inclined-drill.md#reproduction). Keep these
historical controls unchanged when running the full audit.

## CPU checks and cost

The focused Python run passed all 35 tests. On the earlier
build `9473ca04`, one wall-time assertion in the 30-parameter
multi-Boolean test failed at 34.017 ms during concurrent work
(399 passed, 18 skipped). It passed at 0.848 ms in isolation.
The synthesis budget remains 25 ms. The following full suites
ran on the final build, with Python after Rust and the audit.
Rust emitted the existing unreachable-pattern warning in
`seam_conformity.rs`.

Default release Rust passed 1,178 tests with four ignored.
The default Python suite reported 404 passed, 18 skipped in 51.83s.
The [suite record](finite-drill/suites.json) lists the optional
joined-bore and CUDA/nvdiffrast skips. No GPU checks ran.

The [CPU run](finite-drill/time.json) used the same four seven-input
programs and settings as [round 68](inclined-drill.md#cpu-checks-and-cost).
The AMD EPYC 9V74 host allowed four CPUs. Rayon used two threads,
with one each for OpenMP and OpenBLAS.
Each program had one warmup followed by ten timed calls at 48
segments and one height segment. Reverse includes the gradient of
the sum of mean squared positions and mean split normals. The
measurements are separate runs on the shared CPU host.

| Operation | Previous median ms | Median ms | p95 ms | Max ms |
| --- | ---: | ---: | ---: | ---: |
| Forward with capture | 16.55 | 17.42 | 19.78 | 19.81 |
| Reverse | 1.75 | 1.83 | 2.19 | 2.29 |
| Retained STEP | 1.71 | 1.72 | 2.07 | 2.08 |

Peak process RSS of 724,128 KiB includes the Python runtime,
PyTorch and CAD libraries. The measurements do not isolate kernel
allocation or establish a speed advantage.

The [inclined regression timing run](finite-drill/oblique-time.json) used all 30
eight-input fixed models at 48 segments. The first measurement on each
program includes its initial capture in the same Python process.
Five further passes measured warm performance. Medians and
nearest-rank p95 values are in milliseconds.

| Phase | Calls | Capture median / p95 | Reverse median / p95 | STEP median / p95 |
| --- | ---: | ---: | ---: | ---: |
| First | 30 | 17.63 / 20.08 | 1.78 / 1.94 | 1.63 / 1.73 |
| Warm | 150 | 17.63 / 25.84 | 1.84 / 2.33 | 1.63 / 1.95 |

Peak process RSS was 726,224 KiB. Compare separately
with the seven-input run. The workloads and program counts differ.

The [finite-end timing run](finite-drill/finite-time.json) used all 24
ten-input fixed models at 48 segments. The first measurement on each
program includes its initial capture in the same Python process.
Five further passes measured warm performance. Medians and
nearest-rank p95 values are in milliseconds.

| Phase | Calls | Capture median / p95 | Reverse median / p95 | STEP median / p95 |
| --- | ---: | ---: | ---: | ---: |
| First | 24 | 19.74 / 21.04 | 1.81 / 2.09 | 1.64 / 1.92 |
| Warm | 120 | 20.07 / 25.90 | 1.89 / 4.10 | 1.68 / 2.65 |

Peak process RSS was 725,168 KiB. Compare separately
with the inclined run. The workloads and program counts differ.
