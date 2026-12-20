# Following the chord through the stock wall

Round 116 recovers all [22 remaining smooth cuts](arc-partitions.md#remaining-layout-changes)
in this development sweep. **488/488** endpoint comparisons and
**288/288** whole-mesh comparisons now pass. They overlap and
use different probes. The result applies to a through cut with
a straight chord and circular arc chain in rectangular stock.

## Where the extra edge came from

In [chord case 11](chord-wall/before/wall.json.gz), the chord tip
is 0.000005 mm outside the block. Near the bottom of the opening
the wall intersects the chord. Extending the circle beyond the
chord gives a second point only 0.00001494 mm away. The general
Boolean can split the stock plane at both points.

The [B-rep trace](chord-wall/trace.log.gz) compares the same
cutter with and without the original sketch markers. The general
path has two vertices on this part of the bottom cap, belonging
to different triples of faces. The marked path has one, at the
analytical intersection. The distinction is easy to miss when
looking only at the output mesh. Before the change, all 22
original meshes and their 264 edits already omitted the extra
point in the display samples. All retained their respective
vertex, triangle and normal counts. Yet 42 edits changed the
topology signature, 16 more refused frozen evaluation and another
30 changed indexing. Matching the counts or just checking the
two physical endpoints would miss these failures.

The [construction](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
uses the endpoint distances from the wall. If they have opposite
signs, interpolate the crossing on the line segment. For distances
`a` and `b` the fraction from the first endpoint is `a / (a − b)`.
Walk only the retained circular chain, preserving its original
surfaces. Both caps share the same edge stations with their walls.
The straight side can cross at either end. The previous
[two-arc construction](arc-partitions.md) still applies when both
endpoints lie inside.

The new path keeps the through-cut, common cylinder and box checks.
It requires a sweep straddling the outward section direction,
a strictly interior circle center along that direction, one crossed
side and at most π/16 between the discarded tip and the corresponding
circle intersection. The wall must clear the circle extremum, center,
chord ends and sketch junctions by more than 10⁻⁶ mm. Other cases
go through the existing dispatch. There is no new numerical probe,
matching tolerance or replay exception. The [replay test](../../crates/vcad-kernel-diff/tests/cap_replay.rs)
still corrupts a real subdivision on the unmarked path. The
[STEP test](../../crates/vcad-kernel/tests/short_rim.rs) keeps
the original two and three intervals per cap on that path.
Both windings now give two intervals per cap on the marked path.

## Geometry and differentiation

For radius `r`, center-to-wall distance `d`, clockwise angle `α`,
`β = acos(d/r)` and `s = √(r²−d²)`, the retained arc runs from
β to π−α. The wall crossings relative to the center have heights
`−d tan α` and `s` in the sketch plane. Their rates with respect
to radius and horizontal center are `(0, tan α)` and `(r/s, d/s)`.
For extrusion height `h`, remaining volume has derivatives
`−hr(π−α−β)` and `h(s+d tan α)`. The inward cylindrical normal
at the upper crossing is `(−d/r, −s/r, 0)`. The cap, stock and
chord normals are constant for these two parameters.

The [study](chord-wall/wall.py.gz) repeats all 22 failures and
adds 24 draws in both windings with seed 116313. Scale is uniform
from 0.35 to 3.8, rotation from 12° to 78°, transverse shift
within ±0.95 times scale and normalized excess beyond the wall
log-uniform from 10⁻⁵ to 10⁻² mm. Use float64, 48 circle segments,
both cap heights and all three split normals at each crossing.
Compare with fresh and frozen differences at steps of 10⁻⁶,
5 × 10⁻⁷ and 2.5 × 10⁻⁷ mm times scale. Divide component errors
by the greater of one and the absolute reference.

| Check across the 70 inputs | Median | 95th percentile | Maximum |
| --- | ---: | ---: | ---: |
| Forward endpoint rate | 2.88e−16 | 1.07e−15 | 1.92e−15 |
| Weighted position pullback | 3.33e−16 | 1.10e−15 | 2.45e−15 |
| Weighted normal pullback | 3.19e−16 | 7.38e−15 | 1.63e−14 |
| Fresh or frozen endpoint slope | 7.77e−10 | 4.31e−9 | 7.54e−9 |
| Fresh or frozen normal slope | 1.50e−10 | 1.11e−9 | 5.14e−9 |
| Fresh volume slope | 4.34e−9 | 2.04e−8 | 7.19e−8 |

All 840 smooth edits in this separate study retain layout. Both
STEP paths reimport as one valid solid and have the expected
circular intervals at each height. On the prior build one random
input, row 36, refused continuous moments at the base and on all
12 edits. It now passes. The maximum absolute relative mesh volume
error over the 70 bases changed from 7.38e−5 to 4.92e−5.

The [eight-parameter study](chord-wall/axis_wall.py.gz) includes
stock dimensions, tool placement and final pose. Previously 424
of 560 columns kept layout, 102 changed indexing and 34 refused
replay. All 560 now pass. At steps of 5 × 10⁻⁶ degrees or
5 × 10⁻⁷ mm times scale, the worst full-mesh position derivative
error was 6.45e−9 in Euclidean norm. The maximum absolute weighted
normal error was 8.45e−10. No fallback parameter or local probe
was recorded. [Additional tests](../../tests/test_chord_endpoint.py)
cover a chord away from the diameter and reject edits restoring a
second arc. [Display checks](../../crates/vcad-kernel/tests/split_arc.rs)
cover left and right stock walls, upper and lower chord crossings,
both windings, opposite edge pairs, surviving supports and f32
endpoint positions.

## Regression checks

- All 654 development cuts build closed oriented meshes and
  replay unedited positions and normals within 10⁻⁸ mm. Both
  STEP paths pass on all 654. Against the analytical volume and
  separately constructed OCCT centroid the maxima were 1.34e−15
  relative and 4.23e−13 mm respectively. Both paths also pass
  86 detailed circular trim and 12 straight control checks each.
- Smooth endpoint motion rose from 466 to 488 of 488 over
  three step sizes. All 576 whole-mesh columns on 288 inputs
  pass, with maximum position error 4.31e−9. All 190 detected
  cylindrical fans in 216 probes pass, including the original
  158. The eight placed cases now keep layout on all 128 edits.
- All 70 exact chord contacts still refuse inconsistent mesh
  derivatives. All 840 one-sided edits rebuild successfully and
  require a new layout. Continuous volume has a derivative here.
  A fixed mesh correspondence across the transition remains invalid.
- The previous [split arcs](lower-arcs.md) and
  [arc partitions](arc-partitions.md) studies reproduce the same
  rows, including the six exact sketch junctions. All 182 available
  moment Jacobians pass against high-precision derivatives.
  See the [audit](chord-wall/audit.log.gz) and
  [earlier archive checks](chord-wall/prior.log.gz).

## Cost

The [paired driver](chord-wall/paired.py.gz) alternated two
isolated processes on the original 22 failures. After one warm-up
per input there were 16 timed repetitions per build, in shuffled
order with seed 116314. All 352 pairs succeeded. CPU was an AMD
EPYC 9V74 with a four-core quota, two Rayon threads and one
OpenMP and OpenBLAS thread. Units are milliseconds.

| Operation | Before median | After median | Before p95 | After p95 |
| --- | ---: | ---: | ---: | ---: |
| Capture | 12.492 | 0.571 | 19.255 | 0.853 |
| Retained STEP | 0.550 | 0.282 | 0.801 | 0.462 |
| Radius velocity | 0.364 | 0.121 | 0.616 | 0.219 |
| Unedited replay | 11.564 | 0.136 | 18.129 | 0.244 |

[Peak RSS](chord-wall/paired.log.gz) including imports was 721032
and 719180 KiB. Median STEP size fell from 42250.5 to 22239 bytes.
The new construction avoids general intersection and sewing.
Mesh density changes too. On the wider 70 cases the median triangle
count fell from 456 to 108. These timings measure the complete
path on this specific workload at fixed settings. Equal triangle
budgets, cold process startup, backward runtime and comparative
production-kernel performance remain unmeasured here.

## Test changes and limits

The [previous binary](chord-wall/beforeFinal.log.gz) failed three
new replay comparisons. Two exercise the existing 0.00015 mm radius
edit. The earlier test required rejection there because a subdivision
changed. The updated test checks that the edit retains the entire
mesh layout, positions and normals, and that moving the tip inside
still forces recapture. [The initial Rust test](chord-wall/display.log.gz)
expected two surviving supports for a mirrored 58° cut. Its junction
is at −49°, outside the block, so only one survives. A separate
[off-center test](chord-wall/extraTests.log.gz) initially gave a
false 8.43e−8 mm distance with the matrix-product form of
`torch.cdist`. Direct point differences pass the same 10⁻⁸ mm
limit. The [first Rust suite](chord-wall/rust.log.gz) exposed the
missing subdivision in the replay fixture. The [corrected fixture](chord-wall/cap.log.gz)
checks both paths.

The [Python suite](chord-wall/suiteFinal.log.gz) passed 793 with 18
skips. A separate [joined build](chord-wall/joined.log.gz) passed 24.
The [void reference](chord-wall/void.log.gz) and [revolution
checks](chord-wall/revolved.log.gz) passed. GPU checks need CUDA
and nvdiffrast. The [final Rust run](chord-wall/rustFinal.log.gz)
passed 1,218 tests with four ignored.

## Near-tangent failures

Of 200 moment inputs, 12 are intentional refusals. Six genuine
overlaps in [the extended study](chord-wall/after/extended.json.gz)
still fail at 5 × 10⁻⁷ mm penetration. The
[clearance sweep](chord-wall/after/tangent.json.gz) keeps the six
placements fixed and varies only penetration. All six tangencies
refuse. Of 48 positive penetrations, 27 build closed meshes with
both endpoints on both caps within 9.58e−12 mm and continuous volume
gradient error under 5.76e−10. All 18 probes below 10⁻⁶ mm refuse
and all 24 above it pass. At exactly 10⁻⁶ mm, both windings pass
at scale 0.5, only forward passes at scale 1, and neither passes
at scale 3. At half this penetration, the two circle intersections
are still 0.00184 to 0.00452 mm apart. For penetration ε their
separation is `2√(ε(2r−ε))`. Distinguishing that separation from
radial clearance is the next robustness target. This preliminary
sweep covers mesh positions and continuous volume derivatives,
with full Jacobians and STEP checks still to run.

General curved Booleans, topology changes, arbitrary feature
histories and external parity remain open. No held-out cases were
used.

## Reproduction

The [manifest](chord-wall/manifest.json) identifies source revisions,
loaded extensions, package versions and file hashes. The native
change is `8e2ea1816`, validation is `1aab68dc5` and the final Rust
fixture is `7436c0f3a`. Some headers reflect the commit before
local changes. Use the binary hashes to distinguish builds.
Run `PYTHONPATH=tests python scripts/validate_chord_wall.py docs/results/chord-wall`
for the archived checks. Keep `docs/results/arc-partitions/stable`
available for the previous measurements.

For new measurements, build `5fbd55b96` and `7436c0f3a` in separate
worktrees using
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each `python/dcad` folder including its native module into the
respective `before` and `after` directories below. Use the report
revision for the drivers. The native trace uses the latest release
libraries in a clean target directory.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review116
mkdir -p "$t"/{before,after}
for f in docs/results/chord-wall/*.{py,rs,sh}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
cp docs/results/arc-partitions/stable/motion1{08,09,10,11}.json.gz "$t/before/"
# Populate both dcad/ directories as described above.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python -c 'from dcad import _dcad; print(_dcad.__file__)'
    python "$t/wall.py" "$t/$k"
    python "$t/axis_wall.py" "$t/$k"
done
for group in crossings layout moments checks; do
    python "$t/collect.py" "$t/after" "$group"
done
for f in partition many axis_partition; do python "$t/$f.py" "$t/after"; done
python "$t/tangent.py" "$t/after"
python "$t/tangent_check.py" "$t/after"
python scripts/validate_chord_wall.py "$t"
python scripts/validate_revolved_solids.py "$t/revolved.json"
python -m pytest -q -rs tests
unset PYTHONPATH
python "$t/paired.py" "$t"
cargo test --release --locked --no-fail-fast -j 2
bash "$t/trace.sh" "$t"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
