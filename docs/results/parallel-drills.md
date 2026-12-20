# Editing two transverse holes in a cylindrical bar

Round 73 starts from [the two-hole baseline](shallow-motion.md#two-separated-drills)
at `a976dafc`. The [target](../kernel-targets.md#two-separated-transverse-drills)
is a sequence of subtractions. The holes can be parallel
and have the same angular extent on the stock, yet be far
apart along its axis. We want to edit either one after
both have been cut.

## What changed

The eight [single cuts](parallel-drills/old-pairs.json.gz)
already worked. All eight parallel pairs refused the second
cut during exact construction. The previous operation had
subdivided the wall into strips around the first rim.
A sampled intersection landing across those faces could
go unapplied. Reversing the order did not restore the
missing split. Treating a missed split as a disjoint tool
would silently omit the second hole.

[Join the bands](../../crates/vcad-kernel-booleans/src/pipeline/bands.rs)
only if the entire affected axial intervals are strictly
on opposite sides of the stock midplane. For radius R,
tool radius r and inclination β from perpendicular, project
onto the plane of the tool section. The component of any
point inside the stock along the projected tool direction
is at most R in magnitude. The axial extent about the
closest station is therefore bounded by

```text
(r + R |sin β|) / cos β.
```

Keep more than 100 weld tolerances of room between each
such interval and the divider. Use the two original cap
planes to locate that divider. Reconstruct the uncut stock
in its original frame for the second drill. Its ordinary
single-cut operation must independently verify the finite
rim or rims and any blind floor. This call cannot descend
further because the new blank contains no prior drill.

Move the remote cap rail of each result to the midplane,
omit both internal caps and sew the common circle. Check
the vertex and face counts, reversed edge uses, support
radii, plane distances and a complete turn at the join.
Mismatched rings cannot enter this path. The two charts
describe one physical cylinder. Each keeps its own guide
and cutter identity. Differentiate the divider at a fixed
fraction between the opposing cap planes using the existing
station constraint. A change in stock height moves it at
half speed. A change in drill radius leaves it fixed.

This construction covers a verified first drill followed
by a simple cylinder subtraction. It excludes shallow
refinement, unverified cuts, tools that reach the divider
and additional holes. Ordinary dispatch remains available
outside that domain. A positive distance between holes
alone does not prove eligibility.

## Geometry and shared edges

At `b185e7ba` the [repeat](parallel-drills/final.json.gz)
passed all 32 histories, including both orders of the
24 pairs at 0°, 37° and 90°. Both direct and retained STEP
passed reimport. The worst sampled support residual on
these pairs was 3.23 × 10⁻¹⁰ mm or less. Mesh volume error
was below 0.024% and both radius rates were within 0.22%
of the independent integrals. Compare the closed oriented
mesh to the continuous solid separately from the STEP
volume test. With the first recovered parallel cut these
criteria already disagreed.

An [exploratory build](parallel-drills/pilot.json.gz) before
the STEP change closed the meshes but only passed 14 of
24 paired direct imports. Where two neighbouring junctions
are a single pitch apart, the edge chain has no intermediate
vertex for circle fitting. Straight chords missed their
supports by up to 0.000989 mm even though OCCT accepted
the solids. The [writer](../../crates/vcad-kernel-step/src/reconstruct.rs)
can use the known circle. A later Boolean may clear the
motion metadata. For isolated spans on a drilled stock,
require two copies of the same cylinder chart, equal
height, both radii and a short nonzero turn before using
the oriented arc. See the [three-hole test](../../crates/vcad-kernel-step/tests/circle_reconstruction.rs).

## Motion and pose

The [driver](../../scripts/validate_separated_motion.py)
uses a separate OCCT Boolean and integrates each removed
volume and circumference independently. For a blind hole
subtract half the through removal plus the signed floor
station times the disk area. Use both cap support planes
and every expected floor. Check each STEP loop's endpoints,
opposite uses of every edge and one seam per tool before
import. Check branch winding, support residuals, surface
types, volume, orientation and placement after import.

The [first implementation](parallel-drills/paired.json.gz)
at `a1bfaa01` passed all 2,016 development directions.
It passed only 1,728 of 2,016 on [seed 731942](parallel-drills/reserved.json.gz).
All 4,032 signed edits there matched layouts and replay.
In 16 of 48 captures some velocities disagreed with fresh
and frozen differences. The peak fresh velocity error
was 1.1235 or less and one tilt slope missed by 10.07%.
Layout equality and adjoint consistency alone could miss
this failure.

The two stock charts lie on the same infinite surface.
After a large rotation their padded boxes can overlap
at a drill rim. Searching for nearby surfaces added
an extraneous chart and disabled the two-surface phase
constraint. The [incidence fix](../../crates/vcad-kernel-diff/src/seam.rs)
uses actual face adjacency on these fully paired solids.
The test at −60° failed in both orders before this fix.
The [regression](../../tests/test_separated_drills.py)
also checks that a change to one feature cannot move
vertices in the opposite band.

Each order uses two mesh resolutions. For every capture
test 20 individual directions and one mixed direction at
5 × 10⁻⁶ and 10⁻⁶ in the model's mm and degree units. Compare
native velocities and reverse-mode contractions for positions
and normals against both frozen and rebuilt central differences.
The analytic check removes the output pose and each independent
azimuth before testing the rim, moving seam, floor and divider.
For each original history reimport one direct file and two
retained files per resolution, before and after a mixed edit.
The OCCT Boolean is a separate reference.

| Set at `b185e7ba` | Captures | Directions | Signed edits | STEP imports | Max fresh velocity error | Max relative radius slope error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Fixed](parallel-drills/motion.json.gz) | 48 | 2,016 | 4,032 | 120 | 1.79 × 10⁻⁸ | 0.219% |
| [Seed 731942 rerun](parallel-drills/draws.json.gz) | 48 | 2,016 | 4,032 | 120 | 1.56 × 10⁻⁸ | 0.187% |
| [Fresh high rotation sample 737425](parallel-drills/confirmation.json.gz) | 16 | 672 | 1,344 | 40 | 1.86 × 10⁻⁸ | 0.178% |

All rows pass. No local seeding probes, full fallbacks,
layout switches or refused edits occurred. All 56 OCCT
references pass. The maximum independent velocity error
was below 2.87 × 10⁻¹⁴. Peak mesh volume error stayed
below 0.025%, floor slope error below 0.132%, nonzero
inclination slope error below 0.166% and absolute slope
at zero inclination below 4.27 × 10⁻⁷ mm³ per degree.
The largest STEP relative volume error was below 4.21 × 10⁻¹².
These samples now belong to the regression set. They do
not establish a general-purpose kernel comparison.

The [support audit](parallel-drills/supports.json.gz)
recreates 112 original and edited files and compares their
hashes with the motion records. Across 1,232 cylindrical
faces the maximum normal discrepancy was below 8.1 × 10⁻¹⁵.
It checks radial orientation against the intended stock
and bore axes after undoing the pose. The additional
[export run](parallel-drills/export.json.gz) uses the
isolated-arc fix after later cuts. The two sets of STEP
bytes and all orientation records agree.

## Clearance and ordinary dispatch

The [boundary screen](parallel-drills/limits.json.gz) uses
centered through tools and differs from the offset fixtures
above. It measures static acceptance at 48 segments.
Keep [the prior build](parallel-drills/prior-sweep.json.gz)
alongside it. At 0.05 and 0.005 mm gap in the lower-first
order, the old meshes were closed but each had two
triangles disagreeing with the split normals.

| Sweep | Old passes | New passes |
| --- | ---: | ---: |
| Fifteen relative azimuths, both orders | 20/30 | 30/30 |
| Positive centered gaps | 1/16 | 12/16 |
| Small clearance to the upper cap | 1/2 | 2/2 |
| Upper station sweep, including same-half histories | 5/10 | 6/10 |

The smallest passing centered gap was 0.000021 mm.
At 0.000019 and 0.000002 mm both orders refused.
At upper stations 7, 8, 8.5 and 9 mm the upper-first
order refused while lower-first passed on ordinary
dispatch. At 9.0001 mm both orders used the divider.
All eight controls for tool tangency, overlap, cap
contact and cap crossing refused. These controls are
outside the complete-ring domain. Refusal is a limitation
of the operation. It does not prove that the solids
are disjoint.

## What a third and fourth cut revealed

The [longer screen](../../scripts/probe_separated_drills.py)
uses levels 2, 6, 10 and 14 mm, starts with two holes on
the same half of the cylinder and permutes each prefix.
Use radii 1.25, 1, 0.875 and 1.125 mm, parallel axes or
37° azimuth increments, and through holes or alternating
through and blind holes. The test counts static capture,
closed oriented mesh, analytical seeding, volume and radius
rates, direct and retained STEP and a separate OCCT cut.
It does not certify replay after the third cut.

| Length | Orders tested | Prior passes | Before isolated-arc repair | Final passes |
| --- | ---: | ---: | ---: | ---: |
| Two | 8 | 4 | 4 | 4 |
| Three | 24 | 12 | 8 | 12 |
| Four | 96 | 36 | 24 | 36 |

Compare [prior](parallel-drills/long-prior.json.gz),
[intermediate](parallel-drills/long.json.gz) and
[final](parallel-drills/triples.json.gz) by individual
order. All 52 old successes survive. Sixteen would have
regressed without reconstructing short divider arcs after
later operations. All 128 OCCT references pass.

Two gaps remain. All 64 parallel histories here refuse
construction, including the first two cuts on one half.
Twelve four-hole orders with nonparallel tools capture a
closed mesh and import as one valid solid, yet fail both
STEP volume and support checks. In each one the 1.125 mm
tool at 111° was applied last. The same failures occurred
on the baseline. Do not use OCCT validity alone to accept
these files.

The [edge counts](parallel-drills/owners.json.gz) isolate
the changed geometry in orders 80–83 and 104–107. With
the last two cuts in order 2,3 after 0,1 the through
variant has 152 straight segments shared by stock and the
1.125 mm cylinder and eight between stock faces. The blind
variant has 76 and four. Both fail the pre-import loop
and edge-use test. Swapping those final two operations
leaves only the four straight cutter seams and passes that
test. The remaining trim error reaches 0.000983 mm.
Trace the half-edge pairing on this final operation before
extending the two-band construction.

## Reproduction

Run from the checkout containing this report. The
[manifest](parallel-drills/suites.json) records binary
hashes, CPU settings, suite results and exceptions. For
the regression records, restore the unchanged single-drill
rows from [round 72](shallow-motion.md) and verify the
SHA-256 of each entire normalized JSON record including
its measured revision. Changed rows are stored in full.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=docs/results/parallel-drills
work=target/check-bands
python scripts/check_separated_motion.py "$out"
python scripts/check_drill_histories.py "$out"
python scripts/drill_regression_records.py "$out" "$work"
python scripts/check_shallow_motion.py "$work"
python scripts/check_blind_motion.py "$work"
python scripts/check_finite_drill.py "$work"
```

To regenerate, build the packages at each native revision
using `maturin develop --release --locked --uv`. Copy
`python/dcad` including the built extension into a separate
directory per revision, such as `$old/dcad` at `a976dafc`,
`$first/dcad` at `a1bfaa01`, `$posed/dcad` at `b185e7ba`
and `$last/dcad` at `b4f90d3d`. Use these
absolute paths on `PYTHONPATH` and the scripts from this
checkout. Record HEAD and extension hash independently.
Use a fresh output directory. Programs write incremental
JSON. The motion driver also accepts `--ids` for subsets.
Use the complete ordered cohorts for the audit.

```bash
out=target/drill-measurements
mkdir -p "$out"
PYTHONPATH="$old" python scripts/probe_separated_drills.py "$out/old-pairs.json"
PYTHONPATH="$old" python scripts/probe_drill_bands.py "$out/prior-sweep.json"
PYTHONPATH="$old" python scripts/probe_separated_drills.py "$out/long-prior.json" --long
PYTHONPATH="$old" python scripts/time_separated_drills.py "$out/before.json"
PYTHONPATH="$first" python scripts/probe_separated_drills.py "$out/pairs.json"
PYTHONPATH="$first" python scripts/validate_separated_motion.py "$out/paired.json"
PYTHONPATH="$first" python scripts/validate_separated_motion.py "$out/reserved.json" --reserved
PYTHONPATH="$first" python scripts/probe_drill_bands.py "$out/sweep.json"
export PYTHONPATH="$posed"
python scripts/probe_separated_drills.py "$out/final.json"
python scripts/probe_drill_bands.py "$out/limits.json"
python scripts/validate_separated_motion.py "$out/motion.json"
python scripts/validate_separated_motion.py "$out/draws.json" --reserved
python scripts/validate_separated_motion.py "$out/confirmation.json" --confirm
python scripts/inspect_drill_supports.py "$out/supports.json"
python scripts/probe_separated_drills.py "$out/long.json" --long
python scripts/time_separated_drills.py "$out/after.json"
export PYTHONPATH="$last"
python scripts/inspect_drill_supports.py "$out/export.json"
python scripts/probe_separated_drills.py "$out/triples.json" --long
python scripts/probe_drill_order.py "$out/owners.json"
python scripts/time_separated_drills.py "$out/final-time.json"
python scripts/check_separated_motion.py "$out"
python scripts/check_drill_histories.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

Repeat the [shallow](shallow-motion.md#reproduction),
[blind](blind-drill.md#reproduction) and
[finite-end](finite-drill.md#reproduction) control
commands with the posed build and their original
historical fixtures. Use a separate folder from the
paired cases to avoid filename collisions. The historical
parallel-refusal audit is for pre-fix builds only.

## CPU cost and suites

The [timing driver](../../scripts/time_separated_drills.py)
takes each of the 24 fixed orders with one then both
features, retaining the same 20 declared parameters.
Each program has one initial attempt and five timed
repeats at 48 segments. Times are median / nearest-rank
p95 in ms on CPU. Native build and capture are nested
in total forward. Replay evaluates frozen positions at
the same parameters. Reverse uses a vertex and normal
loss. STEP uses the retained handle. Peak RSS includes
the Python process and dependencies. First calls share
a process and are not independent cold starts.

| Build and history | Calls | Build | Capture | Forward | Replay | Reverse | STEP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Prior one first | 24 | 12.75 / 16.61 | 1.45 / 1.58 | 14.67 / 18.52 | 14.17 / 15.35 | 1.90 / 2.06 | 1.39 / 1.65 |
| Prior two angled first | 16 | 33.97 / 45.18 | 1.81 / 2.17 | 36.22 / 47.75 | 34.65 / 44.93 | 2.48 / 2.66 | 2.05 / 2.45 |
| Prior two parallel first | 8 | — | — | refused 77.03 / 112.91 | — | — | — |
| Prior one warm | 120 | 12.95 / 14.57 | 1.45 / 1.61 | 14.78 / 16.30 | 13.75 / 15.12 | 1.84 / 2.11 | 1.44 / 1.61 |
| Prior two angled warm | 80 | 34.18 / 42.75 | 1.79 / 1.90 | 36.29 / 44.90 | 34.78 / 43.64 | 2.46 / 2.68 | 2.09 / 2.50 |
| Prior two parallel warm | 40 | — | — | refused 76.24 / 110.65 | — | — | — |
| Posed one first | 24 | 12.43 / 14.85 | 1.45 / 1.56 | 14.31 / 16.83 | 13.11 / 15.88 | 1.89 / 2.93 | 1.39 / 1.66 |
| Posed two angled first | 16 | 29.57 / 47.84 | 2.41 / 3.23 | 32.35 / 58.67 | 29.82 / 34.21 | 3.11 / 8.81 | 2.37 / 3.77 |
| Posed two parallel first | 8 | 29.17 / 32.95 | 2.33 / 2.47 | 31.88 / 35.66 | 30.45 / 34.86 | 2.92 / 3.23 | 2.39 / 2.82 |
| Posed one warm | 120 | 13.42 / 15.47 | 1.44 / 1.81 | 15.10 / 17.84 | 13.78 / 15.07 | 1.88 / 2.32 | 1.45 / 2.05 |
| Posed two angled warm | 80 | 28.98 / 33.37 | 2.33 / 2.50 | 31.72 / 36.18 | 29.69 / 34.04 | 2.95 / 3.38 | 2.29 / 2.74 |
| Posed two parallel warm | 40 | 28.91 / 31.97 | 2.34 / 2.55 | 31.62 / 34.65 | 30.33 / 37.94 | 3.06 / 3.40 | 2.32 / 2.74 |
| Final one first | 24 | 14.06 / 17.23 | 1.43 / 2.05 | 15.76 / 19.00 | 13.40 / 16.05 | 1.90 / 3.85 | 1.47 / 1.66 |
| Final two angled first | 16 | 29.88 / 33.40 | 2.33 / 2.79 | 32.57 / 36.11 | 31.95 / 74.09 | 2.94 / 5.64 | 2.31 / 5.10 |
| Final two parallel first | 8 | 30.57 / 36.56 | 2.37 / 2.91 | 33.39 / 39.38 | 30.71 / 52.52 | 3.03 / 3.24 | 2.43 / 2.84 |
| Final one warm | 120 | 13.57 / 16.03 | 1.44 / 1.78 | 15.28 / 18.48 | 14.08 / 17.10 | 1.98 / 2.69 | 1.46 / 1.69 |
| Final two angled warm | 80 | 29.67 / 36.45 | 2.36 / 2.86 | 32.47 / 39.35 | 30.40 / 37.84 | 3.05 / 5.13 | 2.31 / 3.23 |
| Final two parallel warm | 40 | 30.09 / 40.62 | 2.35 / 2.98 | 32.81 / 43.39 | 31.19 / 42.33 | 3.13 / 6.36 | 2.33 / 4.08 |

[Baseline](parallel-drills/before.json.gz) peak RSS was 719,804 KiB.
[Posed](parallel-drills/after.json.gz) peak RSS was 718,688 KiB.
[Final](parallel-drills/final-time.json.gz) peak RSS was 718,816 KiB.

The paired path speeds up the warm median forward call on
angled cases from 36.29 to 32.47 ms, while the median
reverse call rises from 2.46 to 3.05 ms. The extra circle
increases median vertex count from 623 to 781. Measured
per vertex, median reverse time changes from 3.96 to
3.90 µs and capture time from 2.87 to 3.03 µs. More
stations explain most of the extra reverse work. The
tails and single-drill timings also vary between runs.
These measurements do not establish a general speedup.

The final editable extension at `b4f90d3d` matches the
release wheel used for the longer-history comparison.
The [static rerun](parallel-drills/check-pairs.json.gz)
and [boundary rerun](parallel-drills/check-sweep.json.gz)
are identical by row to the posed build. Motion and prior
single-cut controls used the posed build. The last patch
only changes STEP and its tests. The exploratory chord
failure is retained with its binary hash. That intermediate
working tree was not committed.

Default release Rust passed 1,183 tests with four ignored.
The existing unreachable-pattern warning remains in
`seam_conformity.rs`. Python passed 436 tests with 18
skips on each build. See the [manifest](parallel-drills/suites.json)
for individual skips. GPU and renderer verification remain
open. All three single-drill audits passed after restoring
the 74 regression records. Their historical unsupported
cases and known sampling switches remain in the protocol.
