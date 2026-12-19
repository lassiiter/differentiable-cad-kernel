# A thin web between parallel bores

Round 46 implements the [web protocol](../kernel-targets.md#web-between-parallel-through-bores)
on plain stock, one rounded edge, four rounded vertical edges
and a fully rounded box. Two through-cuts leave a signed web
g equal to the center distance less the sum of the radii.

The verified scope is two **separate** circular bores through
the same planar caps. Exact capture and STEP now both refuse
tangency and overlapping through-tools on recognized stock.
A regular overlap has a well-defined joined boundary. Constructing
that boundary remains an open modeling task. At exact exterior
tangency the two voids meet along a nonmanifold line.

| Cohort | Clear imports | Native volume gradients | Contact refusals | Crossing refusals |
| --- | ---: | ---: | ---: | ---: |
| [Development](bore-web/static.json) | 24/24 | 48/48 | 4 | 24 |
| [Original reserve](bore-web/static-reserved.json) | 16/16 | 32/32 | 0 | 16 |
| [New confirmation](bore-web/static-confirm.json) | 16/16 | 32/32 | 0 | 16 |

The first two cohorts exposed failures used in development. The
confirmation uses seed 967213 and was drawn after the ordering
repair. Both randomized cohorts vary radii, signed gaps, center
line angle and final rigid placement. Pose is applied after
drilling. The [Rust test](../../crates/vcad-kernel/tests/curved_trim_conformity.rs)
also rotates the stock before a further drill, uses a reversed
cutter axis and tests contact with either prior hole. None of
these data constitute the final independent evaluation.

## How the old cut failed

The [baseline](bore-web/static-before.json) captured all 52
development programs. Every nonpositive gap failed at least one
gate. The table gives the result for each of the four stocks.

| Web in mm | Old exact result per stock |
| --- | --- |
| 0, −0.00001, −0.0001 | STEP returned a solid rejected by OCCT validity checking. Both caps still had two inner loops. |
| −0.001 and −0.1 | Capture succeeded with a bad mesh. STEP failed the closed shell check. |
| −0.01 | STEP passed volume and edge checks. The worst scaled fine volume slope error was 8.76% on a center coordinate. |
| −0.5 | The solid passed OCCT validity checks but volume missed by up to 6.02e−7 relative. An edge missed its support by 0.000977 mm. |

These are 12 invalid imports, eight export errors, four clear
slope failures despite good exchange and four valid imports with
bad mass and trims. The [motion records](bore-web/motion-before.json)
include twelve passing runs on the wrong solid at small overlaps,
two resolutions each on three kinds of rounded stock. Local
derivative agreement cannot validate a Boolean construction.

The [parallel cylinder routine](../../crates/vcad-kernel-booleans/src/ssi.rs)
drops crossings below 0.001 times the smaller radius to avoid
thin faces in the generic pipeline. The cap splitter
`merge_circle_with_crossing_hole` in [split.rs](../../crates/vcad-kernel-booleans/src/split.rs)
classifies existing rim vertices and bisects a chord against
the new circle. The lateral wall uses analytical generators.
The [diagnostic](../../crates/vcad-kernel/examples/inspect_bore_web.rs)
repeats that chord calculation on the original plain stock,
compares with the true roots and examines the paired half-edges
of the unchanged best-effort path. It runs the new exact operation
separately. The [trace](bore-web/trim.json) shows distinct problems.

| g in mm | Chord to true root in mm | Inner loops per cap | Half-edges without reciprocal twins |
| ---: | ---: | ---: | ---: |
| −0.00001 | 0.002937 | 2 | 0 |
| −0.0001 | 0.007796 | 2 | 0 |
| −0.001 | 0.012968 | 2 | 568 |
| −0.01 | 0.001933 | 1 | 0 |
| −0.1 | 0.001617 | 1 | 520 |
| −0.5 | 0.000547 | 1 | 0 |

The chord distances are potential discrepancies at the input to
sewing. They need not survive into the assembled body. For example,
at −0.01 mm the final wall vertex residual is under 1e−15 mm.
At −0.5 mm it reaches 0.000543 mm. None of these best-effort
calls reported a degradation. Reducing one tolerance would leave
several other failure modes.

## Exact-mode protection

[The guard](../../crates/vcad-kernel-booleans/src/rounded_bore.rs)
compares a simple cylinder with each verified prior through-bore,
before splitting a difference. It checks axis parallelism,
projected axis separation relative to the sum and difference of
radii, and the tool interval against the existing finite wall.
It uses a cross-product tolerance of 1e−10 on unit directions
and a distance margin of 1e−9 times max(1 mm, both radii).
The wall extrema come from actual loop vertices, so either axis
direction works. A contact or crossing in this class returns an
uncertified cylinder intersection. The separate rim classification
also checks positive separation before attaching material frames.

This is conservative. It may refuse a small positive web within
the uncertainty margin. It does not handle arbitrary solids,
blind or oblique tools, coincident axes, containment, or the
union and intersection operations. Best-effort construction
still has the limitations seen in the trace. The [next protocol](../kernel-targets.md#a-joined-opening-from-two-overlapping-bores)
requires a common analytic boundary for the two caps and walls.

## Clear bores under edits

The plain box previously lacked the paired rim metadata used on
rounded stock. A nearby cylinder could become an extra constraint.
At gaps 0.0001 and 0.00001 mm the native solve reported inconsistent
constraints at both resolutions. On the other four plain boxes
52 of 352 signed edits changed the layout. On the first candidate
we verify the six planes, edges and corners in the stock frame
and apply the same intact support and paired-half-edge checks
used for rounded stock. All 2,256 development edits then passed.

[The first reserve](bore-web/initial/motion-reserved.json) exposed
28 more layout changes across two programs. Replaying every
affected parameter direction on both programs showed identical
oriented triangles, including multiplicity, after accounting for
cyclic shifts and permutations. IDs 1 and 3 moved 70 and 140
triangle rows respectively. This also changed split-corner
numbering. The [ordering change](../../crates/vcad-kernel-tessellate/src/lib.rs)
applies to planar caps with two verified holes when the convex
strip construction falls back to polygon triangulation. Rotate each
triangle to its smallest local index without changing winding,
then sort triples before assigning corner indices. This preserves
diagonals. A real change of connectivity still fails the layout
check. See the [first comparison](bore-web/initial/order.json)
and [retest](bore-web/order.json) of all 192 signed edits.

The final build passed all **5,264 signed edits** and 2,632
two-sided checks. Each error column is the maximum across
both fresh builds and replay, rounded up. Position and normal
columns measure the errors in the scalar loss derivatives.

| Cohort | Edits | Changed layouts | Velocity | Position loss | Normal loss |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Development](bore-web/motion.json) | 2,256 | 0 | 1.10e−8 | 1.97e−10 | 6.55e−11 |
| [Original reserve](bore-web/motion-reserved.json) | 1,504 | 0 | 3.73e−9 | 8.52e−11 | 5.16e−11 |
| [Confirmation](bore-web/motion-confirm.json) | 1,504 | 0 | 3.96e−9 | 8.34e−11 | 4.98e−11 |

The maximum adjoint discrepancy was below 6.25e−17. For the
same signed edits, positions agreed within 1.07e−14 mm and
split normals within 8.60e−15. No local or full numerical
seeding was needed.

Each clear model has 11 active parameters on plain stock and
12 on rounded stock. They comprise the box dimensions, optional
fillet radius, both tool radii and XY centers and two rotation
angles. The tests differentiate mesh volume, compare indexed
velocities, contract position and split-normal losses, and check
the adjoint identity. Signed edits compare fresh builds and
frozen replay. Use steps 5e−6 and 1e−6 in each parameter's units,
scaled together so the larger is at most one tenth the web.
Require identical signatures and layout, position and normal
differences below 1e−7 and derivative errors below 1e−6.
Check orientation again with positions rounded to f32. At two
disjoint holes the mesh must have 2V+4 triangles for V vertices.
Calls refused before motion are excluded from edit counts.

## Independent reference

The [validator](../../scripts/validate_bore_web.py) calculates
the removed area from the union of two disks. Let d denote the
center separation and 2z the common chord length. For radii
a and b, the hidden half-angles α and β come from the signed
axial projections and z using atan2. The common area is
a²α + b²β − dz. Its derivatives with respect to a, b and d are
2aα, 2bβ and −2z. Multiplying by stock height gives the volume
added back to the disjoint reference. The formulas apply on each
regular branch.

All 116 independently constructed OCCT references passed the
volume gate. At tangency the OCCT result still has a line with
three incident faces. This is why an importer validity flag alone
cannot define admissible contact. Every edge is checked at both
ends and 15 interior fractions against each incident plane,
cylinder or sphere. Maximum recorded support residuals are
1.25e−14 mm or less for both direct OCCT and accepted STEP.
The worst relative volume error on accepted reimports was below
6.67e−16 in the static test. A finite sample cannot certify all
intervening points.

A separate [placement check](bore-web/placement.json) includes the
[original reserve](bore-web/placement-reserved.json) and
[confirmation](bore-web/placement-confirm.json). It measures the
center of mass, stock vertices, local bounds, rim centers, arc
lengths, radii, axis directions and blend tangency. All 56 direct
OCCT builds and 56 STEP imports passed. Across both paths the
largest center of mass error was below 8.00e−15 mm. The separate
volume calculation using OCCT integration tolerance 1e−9 differed
from the analytic reference by less than 1.65e−14 relative.

For the 56 crossing OCCT references, a seam split the exposed
walls into one extra face in 26 cases and two extra faces in 30.
The [junction probe](../../scripts/probe_bore_junctions.py)
finds straight edges whose two ends lie on both cylinders.
Each [development](bore-web/junctions.json),
[reserve](bore-web/junctions-reserved.json) and
[confirmation](bore-web/junctions-confirm.json) solid had
one line per analytic root, with endpoint error below
1.65e−12 mm. Summing exposed arc lengths separately by cap and
center gave errors below 3.29e−12 mm. For the centroid, start
with two disk removals and add the lens back. The two circular
segments have opposite first moments of magnitude 2z³/3
relative to their disk centers along the line of centers.
These cancel, so weight each center by its segment area times
height. The worst centroid error was below 7.38e−15 mm.
This checks the reference only. The native crossing is still
unsupported.

The fine mesh slope gate passes all 56 clear programs with worst
scaled error 0.768%. At 24 segments 42 of 56 pass. The 14 misses
are fully rounded boxes, reaching 3.00%. The scale is max(1,
absolute analytic derivative) per component.

## Sampling a joined opening

This is a numerical design study. It does not add merged bores to
the kernel. The [probe](../../scripts/probe_joined_arcs.py)
uses six unique development overlaps and 16 from the first reserve.
It constructs both exposed arcs in 2D and differentiates the
polygon area times height by complex step through the actual
coordinates. It compares both radii and four center derivatives
to the continuous reference. All six schemes use n segments per
half of each exposed arc.

Uniform angular fractions make the polygon area error depend
strongly on the rapidly moving intersection near tangency.
Instead, consider a half-arc from α to π. Write m = π/n,
h = (π−α)/n and D = 1.03(m−sin m). Use n/2 segments of
angle h−δ followed by n/2 of angle h+δ with

```text
cos δ = (h−D)/sin h
```

Then the sum of chord sines on the half-arc is n sin h cos δ.
The full exposed arc loses nD times radius squared in area,
independent of the separation. Thus the center derivatives
are unaffected and the radius errors have closed forms. The
3% margin is a design choice that keeps the two angle groups
distinct near contact. Require real δ, 0 < δ < h and verify sag
before considering this construction for other domains.

| Rule at n = 48 | Six slope checks passing together | Worst scaled error |
| --- | ---: | ---: |
| Uniform | 3/22 | 5.406 |
| Quadratic | 3/22 | 4.942 |
| Quartic | 2/22 | 0.148 |
| Cubic | 3/22 | 0.220 |
| Cosine | 3/22 | 0.165 |
| Constant area deficit | 22/22 | 0.000955 |

The [full sweep](bore-web/arcs.json) includes six counts between
36 and 128. At n = 48 the constant-deficit rule has a maximum
sag below 0.000862 mm. At n = 36 it reaches 0.00154 mm, above
the existing 0.001 mm target. A smooth volume response alone
does not guarantee good arc spacing or velocities.

The [velocity probe](../../scripts/probe_arc_motion.py)
differentiates the cosine law, direction of the line of centers
and both step angles analytically. It includes the two junctions.
Against complex step, the worst absolute velocity difference was
9.28e−10. The original two-sided steps missed 1e−6 on 114 of
264 comparisons and reached 0.3965. The largest speed was 298.36
or less. Four nested centered differences in extended precision
with Richardson extrapolation agreed within 9.31e−9 on all 264
[comparisons](bore-web/arc-motion.json). This is conditioning
evidence for the next study. It does not replace the original
two-sided checks or test native 3D positions, normals or adjoints.

## Cost and controls

Each program runs six capture and STEP calls in alternation.
Discard the first pair. Take the median of the remaining five
per program and call, then the median across programs. A paired
ratio is the median of the per-program final time divided by the
corresponding baseline time. Capture requests 48 segments.
STEP times include writing a temporary file. Neither measurement
includes reimport, motion checks or Python startup.

For the 24 clear programs the [original](bore-web/cost-before.json)
and [final](bore-web/cost.json) timings gave capture and STEP
ratios of 2.54 and 2.40. The latter ran during validation on a
busy four-CPU machine. Repeating both builds under load gave
1.90 and 1.80 in baseline-first order, then 1.37 and 1.26 in
the opposite order. All three comparisons triggered investigation
against the 10% threshold. We ran both orders again with the
other test and study jobs stopped, using the same two extension
binaries and settings.

| Clear programs | Baseline ms | Final ms | Median paired ratio | Worst ratio |
| --- | ---: | ---: | ---: | ---: |
| [Baseline first](bore-web/idle-before.json), [capture](bore-web/idle.json) | 22.73 | 23.67 | 1.001 | 1.376 |
| Baseline first, STEP | 21.94 | 22.16 | 1.018 | 1.185 |
| [Final first](bore-web/idle-reverse.json), [capture](bore-web/idle-reverse-before.json) | 23.37 | 22.95 | 1.044 | 1.423 |
| Final first, STEP | 22.75 | 22.36 | 1.054 | 1.427 |

The median increases were below 6% in both isolated orders.
Within the six single-fillet cases, the final-first order still
showed 16.5% and 19.4% increases. An [interleaved check](bore-web/interleaved.json)
pinned two processes to the same logical CPU and ran only one
at a time. Each program ran twice in each binary order, with
the program sweep reversed halfway through. Across 24 pairs the
capture and STEP ratios were 1.003 and 1.009. All four sweep
medians for each call were between 0.988 and 1.030. The high
median did not reproduce. Individual pairs still reached 1.220
and 1.261. These shared-machine measurements cannot exclude a
smaller regression.

In the isolated baseline-first run, the 20 nonpositive programs
previously accepted by both calls changed from 31.25 to 7.98 ms
for capture and 30.80 to 8.14 ms for STEP. On the other eight
the old build accepted capture but failed the shell check.
The medians went from 37.33 to 7.60 ms and 38.15 to 7.87 ms.
All 28 now stop at a guard, so those reductions measure the
cost of refusal. For the [original reserve](bore-web/cost-reserved.json)
under load, the final build took 33.85 and 38.54 ms for clear
pairs, 18.36 and 16.55 ms for refusals.

The [manifest](bore-web/controls.json) refers to rows from the
single-bore, double-bore and side-blend studies, including each
reserved set. For the two side-blend static files it stores
capture and STEP milliseconds separately in row order. The
remaining data are identified by source path relative to
`docs/results` and SHA-256 of JSON with sorted keys, after
removing just those timings. No timing value participates in
a geometric comparison.

All 12 control series matched the earlier data aside from elapsed
time. They include 170 static and 268 motion rows. The Rust
suite passed 1,165 tests with four ignored on both candidates.
On the first candidate Python passed 366 tests with five skips
and two failures. One was the new ordering regression. The
other was a sketch synthesis timing assertion, 20.30 ms under
load against the existing 10 ms limit. On the final build, with
other tests stopped and the timing limit unchanged, all 368
CPU tests passed. Five cases requiring CUDA and nvdiffrast
were skipped.

## Reproduction

[Module hashes and tests](bore-web/suites.json) distinguish
the baseline `1e67d9eb`, guard and frame candidate `fcd50719`
and final ordering repair `1b5c82af`. The harness and the first
16 failing tests landed in `5b2a5aea`. The ordering case then
failed on the first candidate. Get the study and audit scripts
from the evidence commit. Build each version of the native
library in a clean checkout and save its Python package before
switching versions. Use the saved package on `PYTHONPATH` to run
the latest scripts with that binary. The JSON records the
working checkout as well as the actual binary digest. Rust
examples added later require copying the example source to the
corresponding kernel checkout. The diagnostic uses `1b5c82af`.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
CARGO_BUILD_JOBS=3 maturin develop --release --locked --uv
sha256sum python/dcad/_dcad*.so
d=$(mktemp -d)
q="$d/controls"
mkdir "$q"
python -m pytest -q tests/test_bore_web.py
cargo run --release --locked -p vcad-kernel --example inspect_bore_web > "$d/trim.json"
for mode in static motion placement; do
  python scripts/validate_bore_web.py "$d/$mode.json" --mode "$mode"
  python scripts/validate_bore_web.py "$d/$mode-reserved.json" --mode "$mode" --reserved
  python scripts/validate_bore_web.py "$d/$mode-confirm.json" --mode "$mode" --confirm
done
python scripts/probe_bore_junctions.py "$d/junctions.json"
python scripts/probe_bore_junctions.py "$d/junctions-reserved.json" --reserved
python scripts/probe_bore_junctions.py "$d/junctions-confirm.json" --confirm
python scripts/probe_bore_order.py "$d/order.json"
python scripts/probe_joined_arcs.py "$d/arcs.json"
python scripts/probe_arc_motion.py "$d/arc-motion.json"
python scripts/validate_bore_web.py "$d/cost.json" --mode cost
python scripts/validate_bore_web.py "$d/cost-reserved.json" --mode cost --reserved
```

For the baseline run just development static, motion and cost
with `-before` appended to each stem. These intentionally exit
one. For the first candidate run static and motion without and
with `--reserved`, plus the order probe. The reserved motion
failure is expected. Use a fresh folder for each build. Timing
pairs use new outputs for each run with the same `--mode cost`
option. For both the concurrent runs (`repeat`, `reverse`) and
the isolated runs (`idle`, `idle-reverse`), run the baseline
first for the first pair and the candidate first for the second.
Name baseline files with a trailing `-before` in the stem.
For the [interleaved run](../../scripts/time_bore_web.py) on Linux,
set `old` to the directory containing the saved baseline `dcad`
package and activate the final package as usual. Collect the
earlier controls and audit the checked-in records as follows.

```bash
python scripts/time_bore_web.py "$old" "$d/interleaved.json"
for mode in static motion; do
  for kind in single double side; do
    flags=()
    script=validate_drilled_rounds
    if [ "$kind" = double ]; then flags=(--double); fi
    if [ "$kind" = side ]; then script=validate_blend_contact; fi
    python "scripts/$script.py" "$q/$kind-$mode.json" --mode "$mode" "${flags[@]}"
    python "scripts/$script.py" "$q/$kind-reserved-$mode.json" --mode "$mode" "${flags[@]}" --reserved
  done
done
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/check_bore_web.py docs/results/bore-web --rerun-controls "$q"
```

Omit `--rerun-controls` to audit the archive alone. Use
`--write-manifest` only for packaging a fresh matching evidence
set. Measurements used Python 3.12.14, Rust 1.100.1, CadQuery
2.8.0 and CPU PyTorch on an AMD EPYC 9V74. GPU and renderer
integration, memory, optimization recovery and comparisons with
proprietary kernels remain unverified in this study.
