# When a circular cutter crosses a stock wall

Round 103 repairs all six shallow openings in the [wall
study](wall-clearance.md#contact-and-crossing). The cap and
side of the block now meet correctly, and direct and retained
STEP export succeed on all six. The crossing points move
correctly. **The mesh volume gradients at the shallowest
openings still fail the 1% limit.** This milestone remains open.

## Finding the extra face

The [original topology](wall-crossings/start.log.gz) contains
three pieces of the side plane at x = 12 mm when the radius
overreaches the edge by 0.00001 mm. The third piece bridges
the opening between the two vertical lines at y = 5 ± 0.005831
mm. With 0.001 mm overlap only the two correct pieces remain.
In the [classification trace](wall-crossings/dbg.log.gz),
all five probes on the narrow strip abstain. Each probe casts
from points 0.0001 mm on either side of the plane. When only
one of the two points is inside, the original rule treats
the probe as contact. If every probe abstains, the classifier
returns outside and the difference keeps the entire strip.

The [classifier](../../crates/vcad-kernel-booleans/src/classify.rs)
now checks an analytical condition before returning outside
on an empty vote. The stock must be polyhedral and the face
must have no holes. The other solid may contain planes and
outward oriented cylinders parallel to the strip. Require
all vertices to be strictly behind every oriented plane
and inside or on every solid cylinder. All vertices must lie
on at least one common cylinder and their mean must be
strictly inside each cylinder. The edges in this configuration
are straight. Convexity of the inward half-spaces and solid
cylinders bounds the whole strip. This uses the oriented
boundary of a valid operand and a 10⁻⁹ mm numerical margin.
Concave cylindrical walls, oblique cuts, mixed freeform faces
and inconclusive cases retain the previous decision rule.

## What the trial missed

The [classifier alone](wall-crossings/trial.patch.gz) fixed
the six shallow crossings but left a cap spanning an opening
on the reversed −0.1 mm case. The [native trace](wall-crossings/inspect.log.gz)
shows an unmatched edge from y = 5.574456 to y = 4.425544.
An additional smaller overlap produced the same defect. Three
reversed variants at 0.000006 mm overlap previously refused
the build, then returned open meshes in the trial.

The [final guard](../../crates/vcad-kernel-booleans/src/api.rs)
checks exact differences with an arc sketch tool when the
mesh reports an opening. On polyhedral stock it looks for
an unpaired segment lying on two transverse stock planes.
It [checks for another segment](../../crates/vcad-kernel-booleans/src/validate.rs)
covering the midpoint on the same line, allowing different
subdivisions. If that test finds no covering segment, exact
construction refuses the open boundary before backward.
The test does not certify closure elsewhere. It can miss
partial gaps or a mismatched edge covered at its midpoint.
It scans the edges for each suspect segment, with quadratic
worst-case cost in that diagnostic. Neither the mesh count
nor the absence of a twin alone triggers this refusal.

## Geometry and coverage

Use the [same openings and circular-segment formula](wall-clearance.md#contact-and-crossing).
Measure closure, orientation and signed volume of the mesh.
For direct and retained STEP, require one valid solid, relative
volume error below 10⁻⁶ and centroid agreement within
10⁻⁵ mm against the independent OCCT construction. The original
probe's raw `target` assumes no overlap. The [validator](../../scripts/validate_wall_crossings.py)
recomputes the target for each crossing.

| Cases | Closed before | Closed after | STEP before | STEP after |
| --- | ---: | ---: | ---: | ---: |
| [Two tangencies and twelve crossings](wall-crossings/after/contact.json.gz) | 5/14 | 11/14 | 10/28 | 22/28 |
| [Additional rotations and translations](wall-crossings/after/nearby.json.gz) | 24/48 | 42/48 | 48/96 | 84/96 |

Both tangencies still refuse differentiation. One yields an
open mesh before that refusal and the other declines the
degraded build. The reversed −0.1 mm crossing now reports an
open boundary. All other original crossings pass geometry.
The [additional sweep](wall-crossings/nearby.py.gz) uses
seed 103081, angles −17°, −39° and −61°, translated centers
and both windings at eight overlaps from 0.000006 to 0.0008
mm. The six smallest cases all report an open boundary. The
other 42 pass geometry. No previously successful case was lost.
The [trial](wall-crossings/trial/nearby.json.gz) and [baseline](wall-crossings/before/nearby.json.gz)
include the failed outputs.

A [separate study](wall-crossings/after/ops.json.gz) on five
placements per winding checks the same operands in three
other operations. Each entry below uses ten programs.
Check the direct STEP file against the analytic volume and
expected number of valid solids. Subtracting the stock from
a tool fully inside its lateral bounds leaves two pieces.
The other results expect one. This study does not check
centroids or retained export.

| Operation | Closed meshes before → after | STEP volume and validity before → after |
| --- | ---: | ---: |
| Union | 6 → 10 | 6 → 10 |
| Intersection | 6 → 10 | 3 → 5 |
| Tool minus block | 6 → 10 | 6 → 10 |

The five intersection misses all use the original winding.
Their relative volume errors reach 1.46 × 10⁻⁴ even though
the solids pass OCCT validity. Inspect export and the geometry
of that operand order independently.

## Derivatives

For each crossing at fixed wall x use d = x − cx, h = √(r² − d²).
The two y coordinates are cy ± h. Their radius derivatives
are ±r/h and their center derivatives are ±d/h. The x and z
velocities vanish. Check both caps and a weighted reverse
product. Across the [eleven supported crossings](wall-crossings/after/strips.json.gz)
the largest absolute forward and reverse errors are under
7.58 × 10⁻⁹ and 3.57 × 10⁻⁹. Indexing, mesh validity and
signatures agree at all 132 signed perturbations.

| Central step in mm | Peak relative station error over fresh and frozen differences |
| ---: | ---: |
| 10⁻⁷ | 1.26 × 10⁻⁵ |
| 5 × 10⁻⁸ | 3.16 × 10⁻⁶ |
| 2.5 × 10⁻⁸ | 8.17 × 10⁻⁷ |

The large-step errors occur at the nearest crossing, where
the rate grows as 1/h. The six newly closed meshes still
miss the 1% radius slope limit. Only five of twelve crossings
and six of 48 additional variants pass both geometry and
radius slope. For 0.00001 mm overlap the slope moves from
+23,260 to −63.67 mm². The solid gives −53.29 mm².
Translation is worse in relative terms. The solid's slope
is +20h or +0.1166 mm² while the mesh gives −10.31 mm².
Do not use those mesh slopes to infer the direction of
change of the solid volume.

### Chord error

For a chord spanning angle δ the missed area is
r² (δ − sin δ)/2. Its differential is

```text
r (δ − sin δ) dr + r² (1 − cos δ) dδ / 2.
```

Use measured tangential velocities relative to the moving
center to differentiate the chord angles. Sum only over
the two retained arcs, skipping the opening, and multiply
by the block height. The [first diagnostic](wall-crossings/after/chord.json.gz)
included points on the unused half of the supporting circle.
Those are cap subdivisions. Restricting the calculation to
[the actual trimmed half](wall-crossings/after/rim.json.gz)
explains the difference between solid and mesh volume and
both slopes within 1.92 × 10⁻¹¹ in their respective units.
The 30 cases cover five overlaps, both windings and three
resolutions. This is an error decomposition using native
velocities. The independent checks are the circle formulas,
fresh differences and OCCT comparisons above.

The [resolution sweep](wall-crossings/after/resolution.json.gz)
covers nine segment counts from 48 to 1,024. Of 90 requests,
81 return closed meshes and 40 meet the radius slope limit.
At 0.00001 mm overlap the original winding returns 247 vertices
throughout and retains a 19.5% error. The reversed winding
reaches 936 vertices at 512 segments and reduces that error
to 0.54%. Increasing the requested count alone is unreliable.
The existing [continuous plate API](wall-crossings/after/moments.json.gz)
declines all 14 requests, including one failed build. Keep
analytical moments and mesh derivatives distinct.

## Regression checks and cost

The original 41 half disks retain all 82 STEP checks and
188/246 motion pairs. All 14 positive gaps, 192 additional
station pairs and 60 stock vertices retain their results.
The original slot records remain unchanged apart from the
independent integration reference excluded from equality
checks. The reserve remains unused.

The [alternating run](wall-crossings/pairedStrip.log.gz) warms
each program once and shuffles 16 rounds, reversing which
build runs first. The table gives medians in ms and p95 in
parentheses. The two-parameter shallow cuts contribute 96
measurements per build and the slot cuts 128. Backward
includes forming the signed mesh volume.

| Case | Call | Before | After |
| --- | --- | ---: | ---: |
| Crossing | Capture | 18.53 (27.63) | 11.13 (17.38) |
| Crossing | Replay | 17.65 (28.29) | 10.21 (15.36) |
| Crossing | Backward | 1.48 (2.65) | 1.46 (2.38) |
| Slot | Capture | 11.00 (17.03) | 11.19 (17.40) |
| Slot | Replay | 10.19 (13.86) | 10.13 (13.66) |
| Slot | Backward | 1.33 (3.41) | 1.38 (2.07) |

The old crossings produced broken solids. The elapsed time
improvement includes eliminating work on those invalid results.
On slots the median paired ratio stays within 1% of parity.
Process peak memory including Python, Torch and CadQuery was
703.9 and 703.5 MiB. The run shared the four-CPU allocation
with Rust tests. These timings cannot establish throughput
on valid models in general.

[Python](wall-crossings/suiteEdge.log.gz) passed 688 with
18 skipped. The [optional build](wall-crossings/joinedEdge.log.gz)
passed 24 joined-bore tests. Five GPU checks remain unverified.
[Rust](wall-crossings/rustEdge.log.gz) passed 1,205 tests with
four ignored and the existing unreachable pattern warning.
The [OCCT void test](wall-crossings/voidEdge.log.gz) passed
separately. The [new tests](../../tests/test_rim_clearance.py)
include six [baseline failures](wall-crossings/baseStrip.log.gz)
and three [trial failures](wall-crossings/trialTests.log.gz).

## Reproduction

Use native source `960f0c158`, that source plus the
[trial patch](wall-crossings/trial.patch.gz), then `e4eb68999`.
Use tests and scripts at `e4eb68999` on all three builds.
The [manifest](wall-crossings/manifest.json) records versions
and extension hashes. Some measurements precede the source
commit. The original build reuses the [previous controls](wall-clearance.md#reproduction)
except timing. Use those commands with `t=target/round103`
and stages `before`, `trial` and `after`. Replace the prior cost
and validation steps with the following. Set `PYTHONPATH` to
include the matching package, `tests` and `scripts`.

```bash
d=docs/results/wall-crossings
u="$t/$stage"
mkdir -p "$u"
for file in contact nearby strips resolution ops all-circle chord moments paired
do
    gzip -cd "$d/$file.py.gz" > "$t/$file.py"
done
for file in contact nearby strips
do
    python "$t/$file.py" "$u/$file.json"
done
if test "$stage" != before
then
    python "$t/resolution.py" "$u/resolution.json"
fi
if test "$stage" != trial
then
    python "$t/ops.py" "$u/ops.json"
fi
if test "$stage" = after
then
    python "$t/all-circle.py" "$u/chord.json"
    python "$t/chord.py" "$u/rim.json"
    python "$t/moments.py" "$u/moments.json"
fi
```

For the native trace unpack `trace.sh` and `trace.rs` into
`"$t"` on the original build after Rust release tests. Run
`VCAD_CLS_DEBUG=1 bash "$t/trace.sh" "$t"`. On the trial
use `inspect.rs` as `trace.rs`. For the alternating benchmark
place each `dcad` package in the corresponding `before` or
`after` directory. Run `python "$t/paired.py" "$t"` and
`python scripts/validate_wall_crossings.py "$t"`. To check
the archive supply `docs/results/wall-crossings` to that
validator.
