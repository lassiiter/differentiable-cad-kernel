# Angled crossings and the volume cost of a rotating mesh

The [previous screen](drill-crossings.md#angle-boundary) refused
**16/16** regular overlapping orders away from 90°.
Round 77 recovers all 16 and keeps the eight separated controls.
The smallest change from perpendicularity is 0.001°. Verified
coverage here is for two through holes transverse to a round bar
with the common region strictly inside the outer wall.

The [v1.77 targets](../kernel-targets.md#nonperpendicular-intersecting-drills)
and independent sample were fixed in `74b58bd2`. Native code and
the draw were frozen at `de838990` before executing seed 772091.
The public fixtures and seed are now regression data. No commercial
kernel or end-to-end reconstruction comparison was made.

## Why a small rotation used to fail

Even with two regular rings, the [generic dispatcher](../../crates/vcad-kernel-booleans/src/ssi.rs)
required the axes' absolute dot product to be at most 10⁻⁶.
The infinite-surface solution was already available for skew axes.
The [verified cut](../../crates/vcad-kernel-booleans/src/pipeline/crossing.rs)
now uses that solution locally. It checks both through spans and
the entire overlap in a bar section. If the two absolute offsets
plus tool radii are bounded by A and B, the farthest possible
corner is bounded by

`hypot(A, (B + A |cos θ|) / |sin θ|)`.

Require strict clearance from the stock cylinder. This prevents an
untrimmed infinite intersection from being used through an outside
wall. Reject an oblique cut if the expected mutual or exterior
edges cannot be verified after sewing. The global dispatcher keeps
its existing restrictions.

For one loop the two signed half-chords are distances from the
axes in a plane normal to their common normal. The [inverse map](../../crates/vcad-kernel-geom/src/crossing.rs)
uses the two axis directions divided by |sin θ|. The forward map
uses the unit projections perpendicular to the opposite axis.
The previous regular height parameter and turning-point generators
still apply. [Differentiation](../../crates/vcad-kernel-diff/src/crossing.rs)
now uses the unit common normal and the reciprocal basis to recover
its rate from the two axis constraints. This matters for rotation
of the part out of the original plane.

## Solids

The [baseline](drill-angles/baseline.json.gz) reproduces all 24
earlier outcomes. The [development run](drill-angles/static.json.gz)
adds six right-angle controls. Angles are 60°, 89.999°, 90°,
90.001° and 120°. Test both orders for d = 0.24, 1 and 2.26 mm
with radii 1.25 and 1 mm on a bar of radius 5 and length 16 mm.
The [independent draw](drill-angles/draw.json.gz) adds eight new
pairs in both orders, varying both tool sizes, the axial separation,
both spins and the angle.

| Cohort | OCCT rebuilds | STEP imports | Worst relative STEP volume error | Worst sampled edge residual |
| --- | ---: | ---: | ---: | ---: |
| Development | 30/30 | 90/90 | 4.16e−12 | 3.06e−10 mm |
| Independent | 16/16 | 48/48 | 3.94e−12 | 3.23e−10 mm |

Per order, compare direct STEP and retained STEP at 24 and 48
circle segments with two height rows. Require closed edge uses,
one valid solid and 17 samples per edge against the supporting
surfaces. Compare mass against independent section integration,
using the reciprocal sine as the area scale of the common region.
The largest relative mesh volume error was 0.0173%.

## Angle bias

If V is the overlap volume, its derivative per degree is
−V cot θ × π/180. The smooth answer vanishes for a separated
pair and at perpendicularity. The radius reference integrates
the remaining cutter generators with the same reciprocal sine
correction for the removed part.

The [first working crossing build](drill-angles/pilot-motion.json.gz)
passed all 480 directional checks with one height row at 48
segments. Twelve of the 30 angle slopes still missed the continuous
target. Tangential motion of a trim changes the volumes of the
long triangles connecting it to the end rings. In a separated
control at 60° the mesh rate was 0.002672 mm³/degree instead
of zero.

Refining just the patch interiors left the end edges coarse.
An initial attempt also selected side panels that lacked the
required cap and opening anchors. The [accepted refinement](../../crates/vcad-kernel-tessellate/src/frozen/drill_rows.rs)
works after welding in the differentiable capture. Each undirected
edge between an opening and a stock rim gets a single sequence
of equal angular and axial steps. Neighboring patches share
positions and retain their own normal corners. Prefer the
diagonal with smaller angular span. Use the original mesh if
an edge lacks a paired use or any candidate triangle would fold.
Locally graded caps already carrying helical samples are excluded.
The same helical recipes drive replay and differentiation.

The [development sweep](drill-angles/sweep.json.gz) tests integer
angles from 60° to 120° inclusive at all three distances in the
first order with 48 circle segments. All 549 meshes pass orientation,
closure and native seeding checks. The limit is absolute error
below 0.001 mm³/degree.

| Height rows | Passes | Median error | p95 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| 1 | 69/183 | 0.001511 | 0.005334 | 0.006625 |
| 2 (API default) | 171/183 | 0.000225 | 0.001152 | 0.001267 |
| 4 | 183/183 | 0.000326 | 0.000683 | 0.000979 |

The two-row misses occur in both overlap regimes at 64°, 67°,
72°, 108°, 113° and 116°. Four rows lower the maximum error
but increase the median. These are development results. The
independent evaluation uses the default two rows. A separate
four-row rerun follows the failure analysis below.
The one-row setting preserves the coarse mesh and its limitations.

## Motion and a remaining layout change

Use both tool radii, heights and spins, the second azimuth in
degrees and one mixed direction. Test two central steps per
direction at both circle settings. In the second tool frame,
subtract the angular velocity of that frame before evaluating
the external seams and the mutual wall speeds. Also check the
height fraction and turning generators on a single loop. The
independent comparator checks both support rates at the inner
vertices, four moving external seams and native seeding.
Gradient tests compare per-vertex velocities, position and normal
contractions and forward versus reverse for positions.

| Two height rows | Development | Independent |
| --- | ---: | ---: |
| Direct and mixed direction passes | 960/960 | 504/512 |
| Maximum angle slope error, mm³/degree | 0.000666 | 0.000549 |
| Maximum relative radius slope error | 0.174% | 0.221% |
| Maximum material residual | 2.82e−14 | 4.82e−14 |
| Maximum comparable velocity error | 2.48e−7 | 2.69e−8 |
| Maximum position contraction error | 8.63e−10 | 1.89e−10 |
| Maximum normal contraction error | 2.19e−10 | 7.80e−11 |
| Maximum position adjoint error | 4.86e−17 | 6.25e−17 |

See [development 24](drill-angles/motion24.json.gz),
[development 48](drill-angles/motion48.json.gz),
[independent 24](drill-angles/sample24.json.gz) and
[independent 48](drill-angles/sample48.json.gz). The error maxima
for central differences exclude the eight incompatible layouts.
All comparable signed edits matched frozen positions and normals.

**The default independent motion gate remains open.** At
83.3142187537888°, d = 0.4612887734507704 mm, the negative
5e−6 radius and mixed edits change four diagonals adjacent to
the bar ends. This occurs in both orders at both settings.
The smaller step passes. The [48-edit trace](drill-angles/trace.json.gz)
shows eight changed triangles per switch, equal vertex counts,
the same B-rep signature and matching vertex positions after
replay. Fresh triangle indices still differ. The 1- and 4-row
variants preserved connectivity on these edits. The switch is
in the new two-row refinement. A stable construction still needs
to retain angle accuracy across small edits.

A separate rigid rotation test exercises both trim types at
68° with four rows. It checks every vertex velocity and reverse
contractions on positions and split normals against rotation
about the world X axis. It does not test relative inclination of
the cutters toward a stock cap or second derivatives.

The same native build passed **512/512** motion checks
when rerunning all 16 sampled orders with four rows at
[24](drill-angles/fine24.json.gz) and
[48](drill-angles/fine48.json.gz). Peak angle error was
0.000299 mm³/degree. This was a follow-up on disclosed data.
It does not replace the two-row result or establish that
adding rows will prevent a switch at another placement.

## Additional coverage and regressions

- A [clearance screen](drill-angles/limit.json.gz) exercised 27°,
  30°, 45°, 135°, 150° and 153° with the same three separations
  in both orders. All 36 OCCT rebuilds and 108 STEP imports pass.
  At 27° the conservative bound is 4.821 mm for a 5 mm stock
  radius. These are static tests. Partial overlaps extending to
  the bar exterior remain outside the certificate.
- At two rows and 48 circle segments, [128 separated
  histories](drill-angles/orders.json.gz) still pass both direct
  and retained STEP and all 472 radius slopes. The maximum
  relative slope error was 0.143%. [Four-hole motion](drill-angles/four.json.gz)
  passes 336/336 directions across 24 and 48 segments.
- At one row, [112 paired fingerprints](drill-angles/paired.json.gz)
  and [66 boundary cases](drill-angles/limits.json.gz) match the
  previous records, including earlier refusals. All 114 regular
  STEP checks pass on the perpendicular [original](drill-angles/right.json.gz)
  and [sampled](drill-angles/right-sample.json.gz) histories.
  The four perpendicular tangencies still refuse.

The [Python suite](drill-angles/python.log.gz) passed 483 tests
with 18 skipped. Thirteen require the optional joined-bore
build and five require CUDA and nvdiffrast. The [two additional
pose tests](drill-angles/pose.log.gz) ran separately after
collection. No renderer or GPU run was made.
The [release Rust suite](drill-angles/rust.log.gz) passed
1,186 tests with four ignored. See also the [focused Rust](drill-angles/unit77.log.gz)
and [Python](drill-angles/focused.log.gz) runs. The preliminary
[anchor failure](drill-angles/rows.log.gz) and [intermediate
slope measurements](drill-angles/rowsB.log.gz) are diagnostic logs.

## CPU cost

Medians in milliseconds at 48 circle segments after one warmup
per program and five measured repetitions. Each run covers ten
separated orders, four perpendicular overlaps and 16 oblique
overlaps. Forward includes construction and capture. Reverse
differentiates the sum of mean squared coordinates and mean
normal components. Time retained STEP serialization and replay
at unchanged parameters separately.

| Geometry | Rows | Vertices | Forward | Build | Capture | Reverse | Replay | STEP |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Separated | Prior 2 | 782 | 35.50 | 32.62 | 2.39 | 3.01 | 33.27 | 2.60 |
| | 1 | 782 | 35.30 | 32.49 | 2.36 | 2.91 | 33.08 | 2.58 |
| | 2 | 1,198 | 35.42 | 32.29 | 2.68 | 3.84 | 33.69 | 2.58 |
| | 4 | 2,030 | 36.39 | 32.78 | 3.06 | 5.86 | 34.42 | 2.61 |
| Perpendicular | Prior 2 | 777 | 43.51 | 40.59 | 2.41 | 2.69 | 41.31 | 3.41 |
| | 1 | 777 | 42.82 | 40.11 | 2.34 | 2.59 | 40.86 | 3.48 |
| | 2 | 1,193 | 43.59 | 40.51 | 2.65 | 3.55 | 41.31 | 3.33 |
| | 4 | 2,025 | 43.89 | 40.29 | 3.04 | 5.59 | 42.53 | 3.42 |
| Oblique | 1 | 777 | 44.03 | 41.09 | 2.36 | 2.61 | 42.11 | 3.49 |
| | 2 | 1,193 | 44.74 | 41.68 | 2.66 | 3.60 | 42.71 | 3.47 |
| | 4 | 2,025 | 45.40 | 41.85 | 3.04 | 5.57 | 43.67 | 3.49 |

The [prior build](drill-angles/old-time.json.gz) refused 80/80
oblique attempts in a median 17.90 ms. On previously supported
orders the default forward medians change by less than 1%.
**Reverse is 28% slower for separated pairs and 32% slower for
perpendicular overlaps.** Separated capture costs 12% more.
These exceed the 10% investigation threshold. The [one-row
control](drill-angles/time1.json.gz) returns to the prior
vertex counts and comparable reverse times. At [two](drill-angles/time2.json.gz)
and [four](drill-angles/time4.json.gz) rows the extra 416 and
1,248 helical samples add positions, corner normals and their
pullbacks without changing the STEP surfaces. Profiling the
individual pullbacks remains open. Process peak RSS including
the Python runtime and imports ranged from 718,244 to 721,264 KiB.

## Reproduction

See [suites, versions and hashes](drill-angles/suites.json)
and [distributions](drill-angles/audit.log.gz). Use the drivers
from this report. Set `old` to the absolute `python` directory of a
second checkout built at `bb41a3ef` with the same release command.
Build `de838990` last. Each run records the loaded extension digest
separately from the working checkout revision. Preliminary
working-tree captures are included for diagnosis. The baseline and
candidate are the reproducible comparison.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/recheck77
mkdir -p "$t"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so "$old"/dcad/*.so
cargo test --release --locked -p vcad-kernel-geom signed_chords
cargo test --release --locked -p vcad-kernel-booleans --test crossing_drills
python -m pytest -q tests/test_crossing_drills.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests

PYTHONPATH="$old" python scripts/probe_drill_crossings.py "$t/baseline.json" --angles
python scripts/probe_drill_crossings.py "$t/static.json" --study angles --height-rows 2
python scripts/probe_drill_crossings.py "$t/draw.json" --study sample --height-rows 2
python scripts/probe_drill_crossings.py "$t/limit.json" --limit --height-rows 2
python scripts/probe_angular_bias.py "$t/sweep.json"
for n in 24 48; do
  python scripts/probe_crossing_motion.py "$t/motion$n.json" --segments "$n" --angles --height-rows 2
  python scripts/probe_crossing_motion.py "$t/sample$n.json" --segments "$n" --angles --sample --height-rows 2
  python scripts/probe_crossing_motion.py "$t/fine$n.json" --segments "$n" --angles --sample --height-rows 4
done
python scripts/trace_drill_diagonals.py "$t/trace.json"
python scripts/probe_drill_crossings.py "$t/right.json"
python scripts/probe_drill_crossings.py "$t/right-sample.json" --sample
python scripts/compare_drill_captures.py "$t/paired.json"
python scripts/probe_drill_bands.py "$t/limits.json"
python scripts/validate_drill_order.py "$t/orders.json" --height-rows 2
python scripts/probe_four_drill_motion.py "$t/four.json" --height-rows 2
PYTHONPATH="$old" python scripts/probe_crossing_motion.py "$t/old-time.json" --angles --height-rows 2 --time
for n in 1 2 4; do
  python scripts/probe_crossing_motion.py "$t/time$n.json" --angles --height-rows "$n" --time
done
python scripts/check_drill_angles.py "$t"
python scripts/check_drill_angles.py docs/results/drill-angles
```
