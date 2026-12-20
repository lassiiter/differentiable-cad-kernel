# A circular sketch endpoint on the stock wall

Round 133 closes the six open meshes and repairs the ten additional
STEP volume errors in the [28 original contacts](chord-intersections.md#exact-contact-remains-open).
All 28 now produce valid solids. An edit across contact changes
the constraints on an endpoint, so mesh derivatives there return
a diagnostic. Fresh builds on both sides support differentiation
in the [tested range](#one-sided-motion). The [fine sweep](#smaller-edits)
still exposes open boundaries.

## Exact contacts

These are development cases. The original grid intersects a
12 × 10 × 10 mm block with a through prism of radius 1.7 mm.
Two circular edges meet at 73° in the sketch. A diameter closes
the profile. Let `d` be the positive distance from the center to
the stock wall, `r` the radius and `β = acos(d/r)`. Use penetration
`r − d` of 0, 0.00001, 0.001 and 0.1 mm and endpoint angles
`α = ±β`, counting zero once. Mirror each and trace both ways.

The expanded grid includes all originals, both operand orders,
and two more scaled and shifted profiles. Scale factors 0.5, 1
and 3 are paired with chord offsets of +0.25, 0 and −0.43 radii
and lateral shifts of +0.19, 0 and −1.1 mm respectively.
The larger profiles include major circular arcs. Use 48 and
128 requested segments for the mesh. The table counts placements,
with the same mesh outcome at each resolution.

| Test | Before | After |
| --- | ---: | ---: |
| Original closed oriented meshes | 22/28 | 28/28 |
| Original STEP volume within 10⁻⁶ relative | 12/28 | 28/28 |
| Expanded closed oriented meshes | 132/168 | 168/168 |
| Expanded open meshes returning a position gradient | 36/168 | 0/168 |
| Expanded valid single solids on both STEP paths | 132/168 | 168/168 |
| Expanded volume and centroid within limits | 102/168 | 168/168 |
| Expanded volume, centroid and expected endpoints within limits | 101/168 | 168/168 |

The analytical reference uses the circular segment area
`r² (acos(c) − c √(1−c²))`, where `c` is the signed chord offset
divided by radius. Its first moment along the inward chord
normal is `2 r³ (1−c²)^(3/2) / 3`. When `α < 0` subtract the
wall segment area `r² (β − sin β cos β)` and its first moment
`2 (r sin β)³ / 3` along the wall normal. Extrude through the
stock thickness. The endpoint, line and arc checks use the
actual sketch junction, reflected when appropriate.

The [new construction](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
uses the original sketch endpoint for contact. The other endpoint
must be inside by more than 10⁻⁶ mm. Contact uses 64 times machine
epsilon scaled by the sum of center norm, radius and plane distance,
capped at 10⁻⁹ mm. At grazing contact it also checks tangential
distance to the wall-facing extremum. This avoids classifying an
entire neighborhood as the event. A sweep without the extremum
can remain wholly inside even if the full disk crosses the plane.

At zero or positive endpoint angle the entire profile survives,
with three planes and two cylindrical patches. At negative angle
an additional stock plane joins the endpoint to the far circular
crossing. All 168 pairs of direct and retained exports are
byte-identical. Each reimport has four circle edges and either
five or eight lines, with three edge ends at each vertex.

We also built each block and prism independently from analytic
arcs in CadQuery 2.8.0 and intersected them with cadquery-ocp
7.9.3.1.1. All 168 independent results were valid single solids
with the expected wall, intervals and incidence. Both paths
use Open CASCADE for the final mass integration. The formulas
above provide an independent reference for those integrals.

| Maximum error | dcad STEP reimport | Independent OCCT build |
| --- | ---: | ---: |
| Relative volume | 2.45 × 10⁻¹⁵ | 8.34 × 10⁻¹³ |
| Centroid distance in mm | 5.70 × 10⁻¹² | 5.93 × 10⁻¹² |
| Endpoint distance in mm | 8.69 × 10⁻¹³ | 8.72 × 10⁻¹² |
| Line or arc length in mm | 8.76 × 10⁻¹³ | 8.72 × 10⁻¹² |

## One-sided motion

At contact the old build refused backward on eight of the 28
originals. The new [derivative check](../../crates/vcad-kernel-diff/src/seam.rs)
preserves those refusals and covers the other 20. The
[frozen signature](../../crates/vcad-kernel-tessellate/src/frozen.rs)
includes the event even if a nearby solid has the same face and
loop counts. All 336 captures reject position and normal pullbacks
and forward motion in either parameter with an explicit
`arc endpoint contact` diagnostic. Replaying the original state
still works. Maximum coordinate drift was below 7.11 × 10⁻¹⁵ mm
and maximum normal component drift below 1.67 × 10⁻¹⁵.

For each original, change either radius or horizontal center
in both directions. Use 1, 0.65 and 0.4 times the smaller of
0.00008 mm and 35% of penetration, using 0.00008 mm as the base
step at tangency. All 336 edits rejected frozen position and
normal replay across the event. The edited captures also
rejected position replay back to contact.

We tracked the wall-side end of the longest straight lower-cap
edge after each STEP reimport. In the unreflected frame a
decrease leaves the original endpoint moving at `(cos α, sin α)`
for radius and `(1, 0)` for center. An increase pins the endpoint
to the wall. Its two rates are now `(0, 0)` and `(0, −tan α)`.
The worst vector discrepancy was below 3.61 × 10⁻⁹. This jump
rules out one two-sided endpoint velocity. The guard currently
refuses the entire mesh derivative, including directions that
might preserve contact.

Solid volume can still have a continuous rate. If `A` is the
retained area, `w` the length of the exposed wall and `h` the
height, the radius and center rates are `h (2A − dw)/r` and
`−hw`. At contact `w` is zero or `2r sin β`. Across all probes,
STEP secants using the exact base volume agreed with analytic
secants within 6.74 × 10⁻⁵ mm². The largest absolute discrepancy
from the limiting derivative decreased from 0.110 to 0.089 to
0.070 mm² as the step shrank. The largest occurs at grazing
contact where the exposed width grows with the square root of
penetration.

All 336 fresh edits closed. All STEP volumes agreed within
4.87 × 10⁻¹¹ relative. At those **edited** parameters the
sampled mesh volume derivatives from backward differed from
the continuous rates by at most 0.152% for radius and
7.72 × 10⁻¹⁰ relative for the 240 nonzero center rates.
The other 96 center rates were within 5.87 × 10⁻¹⁴ mm² of
zero. These measurements do not provide a native continuous
volume derivative at the event.

## Smaller edits

The [fine sweep](arc-contact/after/micro.json.gz) uses the
14 unreflected originals and steps of 0.002, 0.02, 0.2,
0.9 and 2 nanometres (2 × 10⁻⁹ to 2 × 10⁻⁶ mm).
It varies both parameters and signs. All 280 contact plans now
reject replay into this grid. The [baseline](arc-contact/before/micro.json.gz)
accepted 124. Closed meshes rose from 248 to 254. The number
of direct STEP volume passes rose from 180 to 192. These probes
check direct export only.

| Result after editing | Cases | Closed | STEP volume passes | Closed with both mesh slopes passing |
| --- | ---: | ---: | ---: | ---: |
| Wall cuts the chord | 140 | 138 | 124 | 112 |
| Wall removes a full segment | 60 | 38 | 14 | 12 |
| Profile fits | 80 | 78 | 54 | 78 |

Six open meshes still return gradients, down from twelve.
All six occur at the smallest step. Four are on the zero-angle
profile and two are on the negative boundary at 0.00001 mm
penetration. Twenty further open meshes refuse differentiation.
The result still depends on winding. Prioritize the guard on
unpaired edges, then the clear-side and short retained arcs.
Keep the exact event and its neighboring regimes distinct.

## Cost and regression checks

Two separate Python workers alternated order on the 168 profiles
with seed 133356. Discard the first pass and keep nine runs per
placement. The paired group has 1,188 draws from 132 cases with
successful exports on both builds. This includes inaccurate
baseline solids. The remaining 324 draws cover 36 newly exportable
cases. These CPU timings overlap other validation jobs.

| Operation in ms | Paired median before → after | Paired p95 before → after | Recovered median | Recovered p95 |
| --- | ---: | ---: | ---: | ---: |
| Capture | 10.075 → 0.669 | 30.954 → 1.336 | 0.749 | 1.323 |
| Mesh with normals | 10.344 → 0.715 | 28.773 → 2.465 | 0.837 | 2.705 |
| Direct STEP | 10.365 → 0.591 | 31.541 → 1.400 | 0.601 | 1.197 |
| Retained STEP | 0.370 → 0.269 | 0.878 → 0.437 | 0.272 | 0.439 |

Peak worker RSS was 723,872 KiB before and 721,832 KiB after.
Backward on the new build measures a diagnostic, so its cost
cannot establish a derivative speedup.

The 21 earlier profile studies and 56 stock files match the
previous results by row. These cover 654 earlier cuts and 188
moment Jacobians. The Rust suite passed 1,230 tests with four
ignored. Python passed 1,015 with 18 skipped, including five
CUDA and nvdiffrast tests. The optional build passed 25 joined
tests and all 28 new contact tests. GPU performance, general
curved Boolean operations and independent held-out parity
remain unverified.

## Reproduction

Use [the manifest](arc-contact/manifest.json) to identify binaries,
versions and compressed files. Builds preceded the commits.
Some measurements use a saved package on a later checkout.
Use the extension hashes to identify which implementation ran.
The baseline is `8bcc8efa3`, the native implementation and tests
are `c9a124bf8` and the validator is `d2302a988`. The new 28 tests
all fail on the old build. The full [validation log](arc-contact/verified.log.gz)
includes the station and fine-edit checks added after the early
focused runs.

Replay the saved evidence with
`PYTHONPATH=tests python scripts/validate_arc_contact.py docs/results/arc-contact`.
To regenerate, run `CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`
in each activated worktree and copy the complete `python/dcad`
package including the extension into `before/dcad` or `after/dcad`
below. Run the drivers on the checkout with this report.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review133
mkdir -p "$t"/{before,after,prior,removed,retained,controls/after}
for group in thin-stock local-mesh junction-crossings retained-junctions step-notches intersection-volumes chord-intersections arc-contact; do
    case "$group" in
        thin-stock) dest="$t/prior" ;;
        local-mesh|junction-crossings) dest="$t/removed" ;;
        retained-junctions) dest="$t/retained" ;;
        *) dest="$t" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$dest/$(basename "$f" .gz)"
    done
done
# Copy the packages into before/dcad and after/dcad.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    for f in limits contact micro; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
done
for f in sides station133 chord uncoupled sections motion132 boundary132 intervals132; do
    python "$t/$f.py" "$t/after/$f.json"
done
python scripts/validate_arc_contact.py "$t" --focus
for f in double offsets imports audit;do python "$t/$f.py" "$t/after/$f.json";done
for f in frames motion;do python "$t/removed/$f.py" "$t/after/$f.json";done
for f in near randomized;do python "$t/removed/$f.py" "$t/after";done
for f in retained randomized export;do python "$t/retained/$f.py" "$t/after";done
for f in screen refine stations segments; do dest=$f;case "$f" in screen)dest=study;;refine)dest=refined;;esac;python "$t/$f.py" "$t/after/$dest.json";done
for group in crossings layout moments checks; do python "$t/prior/collect.py" "$t/controls/after" "$group"; done
for name in partition many axis_partition tangent near; do python "$t/prior/$name.py" "$t/controls/after"; done
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
sha256sum "$t/optional"/dcad/*.so
PYTHONPATH="$t/optional" python -c 'from dcad import _dcad;print(_dcad.__file__)'
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py tests/test_arc_contact.py
python "$t/timing.py" "$t"
PYTHONPATH=tests python scripts/validate_arc_contact.py "$t"
```
