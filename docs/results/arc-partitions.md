# When the stock wall crosses different sketch arcs

Round 115 closes the [three remaining capture failures](lower-arcs.md#broader-checks-and-open-issues)
in the stock-opening sweep. **654/654 cuts** build a closed mesh,
replay their unedited positions and normals and pass both STEP paths
against Open CASCADE. This is a development result for planar stock
with circular cuts. It does not establish general Boolean reliability.

## Which wall survives

In [extra rows 21, 27 and 87](lower-arcs/after/extra.json.gz), a
through cutter has a diameter and two arcs of one circle. Its sketch
junction starts 73° from the end of the diameter. After rotating
clockwise by α = 58° or 69°, the stock wall intersects the circle at
±β, with β = acos(d/R) for radius R and wall distance d.
The junction lies strictly between −β and β, outside the block.
The [previous construction](lower-arcs.md#construction-and-limits)
required both crossings on one sketch arc. These cases fell through
to general splitting and sewing. The forward sketches built but
the reverse sketches gave two watertightness fallbacks and one
open boundary. The [baseline regression](arc-partitions/beforeTest.log.gz)
reproduces those failures at scales 0.4 and 1.3.

[The first change](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
finds the source arc containing each intersection. It walks back from
−β to the beginning of the profile, crosses the chord, then walks
back from the other end to β. Neither the discarded stations nor the
surfaces of completely removed arcs are copied. Both surviving
intervals keep their original support and ordered samples. If the
two crossings lie on a single arc, the same surface still serves
both pieces. No numerical derivative or mesh fallback was added.

The through-cut, box, common circular support and narrow-interval
requirements are unchanged. Both ends of the chord must be inside
the stock. An internal sketch junction can be on either side. Within
10⁻⁶ mm of a junction the general path remains in use. A capture
cannot follow the disappearance of a junction across the wall.
[Regression tests](../../tests/test_arc_partition.py) check that an
edit across that boundary requests recapture in both directions and
windings. The [ordinary display test](../../crates/vcad-kernel/tests/split_arc.rs)
also checks left and right stock walls, opposite half-edges, directed
mesh edges, station positions and surviving supports.

## Development cases

The [partition sweep](arc-partitions/partition.py.gz) includes 24 existing
wide-angle cuts, 16 new placements in both windings and 30 probes
around a junction. Seed 115313 draws scale from [0.35, 3.8], clockwise
rotation from [39°, 79°], transverse displacement from ±0.95 times
scale and normalized tip clearance log-uniformly from 10⁻⁵ to 10⁻².
For the junction sweep α is 37°, placing the junction at 36°. Vary
the side by 0, ±0.00005 and ±0.0005 mm times scale, at scales 0.4, 1
and 3. A [multi-arc sweep](arc-partitions/many.py.gz) adds 24 cuts
with original junctions at 25°, 50°, 75°, 100° or 45°, 90°, 135°.
These tests do not use the held-out seed.

| Smooth family | Programs | Previous captures | Previous endpoint motion available | Final motion passes |
| --- | ---: | ---: | ---: | ---: |
| Wide-angle cases | 24 | 21 | 21 | 24 |
| Randomized cuts | 32 | 14 | 6 | 32 |
| Junction on either side | 24 | 24 | 24 | 24 |
| Four or five arcs | 24 | 18 | 18 | 24 |

[Baseline](arc-partitions/before/partition.json.gz) and
[final](arc-partitions/stable/partition.json.gz) cases share the same
inputs. All 110 base cases including the six exact junctions passed
both direct and retained STEP checks. The tests require one valid
solid, relative volume error under 10⁻⁶ and centroid distance below
10⁻⁵ mm from an independent OCCT build. On both caps they also
measure angular coverage, circle supports, lengths and endpoints of
both intervals. The worst error was 1.12 × 10⁻¹³ mm.

### An unstable integer count

The [intermediate build](arc-partitions/after/many.json.gz) preserved
geometry for all 24 multi-arc inputs, but eight changed their sample
counts on small edits. An intact 45° arc spans eight steps at the
64-segment minimum. Summing the original turns can land just above
eight, so rounding up adds a ninth step. Of 288 edits, 16 changed
the topology signature and six exchanged counts while keeping the
signature. Ordered replay refused the latter as designed.

The final change rounds counts within 64 machine epsilons times
the count to the nearest integer before applying the existing
minimum. All other counts still round up. No geometric tolerance
changed. The [four regressions](arc-partitions/trialCount.log.gz)
pass on the [final build](arc-partitions/stableTests.log.gz).
All 288 edits now preserve layout. This guard addresses roundoff.
Actual sampling transitions can still require recapture.

### Derivative checks

The [validator](../../scripts/validate_arc_partitions.py) uses the
[endpoint and moment formulas](lower-arcs.md#independent-checks)
and the same three central-difference steps. Across 104 smooth
programs, all 1,248 radius and center edits preserved topology
and indexing. The seed counters report no full fallback or local
probe steps. Scaled error divides each absolute component error
by the larger of one and the absolute reference value. Each trial
reports its largest component.

| Quantity | Trials | Median | p95 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| Analytic endpoint velocity | 104 | 2.22e−16 | 4.44e−16 | 5.56e−16 |
| Weighted endpoint pullback | 104 | 1.94e−16 | 3.89e−16 | 4.45e−16 |
| Weighted normal pullback | 104 | 2.64e−16 | 2.69e−15 | 3.00e−15 |
| Fresh and frozen endpoint differences, each | 624 | 8.63e−10 | 2.81e−9 | 3.62e−9 |
| Fresh and frozen normal differences, each | 624 | 3.57e−10 | 2.49e−9 | 3.34e−9 |
| Fresh volume differences | 624 | 3.44e−9 | 2.17e−8 | 5.78e−8 |

A separate [whole-mesh sweep](arc-partitions/axis_partition.py.gz)
varies radius, center x and y, sketch rotation, width, height,
part tilt and translation. The 80 smooth two-arc cuts previously
had 29 failed programs and 74 layout changes among the 408
remaining parameter pairs. Every one of 640 final pairs passed
both fresh and frozen comparisons. Maximum vertex-speed error
was 5.93 × 10⁻⁹ and maximum weighted normal error was 8.94 × 10⁻¹⁰.

### Exact junctions

The six exact junctions are reported separately. Both physical
endpoints remain smooth and the fresh endpoint and volume
differences pass. Of 72 individual edits, 42 kept their layout,
four changed indexing with successful replay and 26 changed
signature and refused replay, up from 21. The new path on the
far side of the junction can give a different boundary partition.
In the eight-parameter study, 33 of 48 pairs kept layout,
nine permitted frozen comparison only and six refused replay.
These are partition changes on one circular support. The original
70 exact chord contacts still refuse incompatible mesh motion.

## Remaining layout changes

All 654 inputs now build, up from 651. The largest STEP relative
volume error was 3.45 × 10⁻¹⁵ and the largest centroid distance was
4.23 × 10⁻¹³ mm over these cases on both paths. Unedited mesh replay
passed on all 654. The 840 one-sided edits starting from 70 chord
contacts all returned valid meshes and continuous volumes, up
from 783. The independent whole-mesh suite remains at 277/288.
The 182 full moment Jacobians and the 56 eight-parameter lower-arc
checks are unchanged. The [original split-arc validator](../../scripts/validate_lower_arcs.py)
still checks the round 114 archive with its original expectations.

Smooth endpoint comparisons now pass **466/488**. All 22 remaining
failures have a positive offset. The end of the diameter lies
between 0.000005 and 0.000082 mm beyond the stock wall.
The chord intersects the wall directly, so the second retained
arc from the current construction does not exist.

| Study | Rows with any changed layout |
| --- | --- |
| chord | 11, 29, 46, 47 |
| threshold | 3, 13, 17 |
| more | 3, 40, 41, 72, 73, 78, 79, 84, 85, 90, 91 |
| adjacent | 31, 37, 55, 67 |

Among the 88 affected edits, 42 changed signature, 16 refused
replay despite matching signatures and 30 preserved replay but
changed layout. Endpoint velocities agree when measured by
geometric matching. This leaves correspondence and whole-mesh
validity under edits open. The [next gate](../kernel-targets.md#when-the-chord-crosses-the-stock-wall)
tracks these separately.

## Verification

* `cd65b3834` is the baseline. The previous broad controls are
  in [lower-arcs/after](lower-arcs/manifest.json). The
  `before` folder here holds the new baseline probes.
* `86070b4ee` adds the separate crossing owners. The `after`
  folder holds intermediate probes, including the 22 failed
  edits. [Rust](arc-partitions/rustPart.log.gz) passed 1,217
  with four ignored. [Python](arc-partitions/suitePart.log.gz)
  passed 783 with 18 skipped.
* `0831626a2` stabilizes sample counts. The `stable` folder
  contains the final results. [Python](arc-partitions/suiteStable.log.gz)
  passed 787 with 18 skips, including GPU and optional tests.
  [Joined](arc-partitions/joinedPart.log.gz) passed 24 and
  [focused Rust tests](arc-partitions/rustStable.log.gz) passed
  16. The [separate void test](arc-partitions/voidPart.log.gz)
  passed. The [revolution check](arc-partitions/revolved.json.gz)
  passed on 30 solids and 42 gradient comparisons. The whole
  Rust suite ran on the first change. The display, STEP and
  arc regressions ran again after stabilization.

The [wheel build log](arc-partitions/stableBuild.log.gz) ends with
a failed attempt to copy an input before its producer finished.
The wheel was complete. The [new sweeps](arc-partitions/studies.log.gz)
ran with that wheel and the [installed extension](arc-partitions/installStable.log.gz)
has the same SHA-256. The final checks use freshly generated lower-arc
inputs. Headers can precede commits. Use the binary hashes in the
[manifest](arc-partitions/manifest.json) to identify the measurements.

## Cost

[Isolated workers](arc-partitions/timed.py.gz) alternate order using
seed 115314, a warm-up and 16 timed repetitions. Each cell gives
median and p95 in ms. The paired comparison uses the 21 wide-angle
cases that passed on both versions. The last column includes all
24 wide-angle cases on the final build. Replay uses the captured
parameters and the velocity is one radius column.

| Operation | Baseline, 336 | Final, 336 | Final, 384 |
| --- | ---: | ---: | ---: |
| Capture | 11.712 / 23.238 | 0.522 / 1.244 | 0.517 / 1.098 |
| Retained STEP | 0.523 / 0.891 | 0.258 / 0.485 | 0.256 / 0.466 |
| Velocity | 0.351 / 0.769 | 0.100 / 0.189 | 0.099 / 0.187 |
| Replay | 11.224 / 22.007 | 0.130 / 0.218 | 0.130 / 0.214 |

Peak RSS including imports was 720028 KiB before and 721816 KiB
after. Median STEP size on shared successes fell from 38723 to
20243 bytes. The paired path avoids general splitting and sewing
and changes mesh density. This is a local CPU comparison. General
performance against external kernels remains unverified.

## Reproduction

Replay the archive with
`PYTHONPATH=tests:scripts python scripts/validate_arc_partitions.py docs/results/arc-partitions`.
Keep the previous `docs/results/lower-arcs` archive in place.
For new measurements, use separate worktrees for the three native
revisions in the manifest. In each worktree run
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`
and copy `python/dcad`, including the extension, into the corresponding
`before`, `after` or `stable` subdirectory of the review folder.
Then use the drivers at the report revision in a fresh process per
group. The original study collected the broad controls only on
the two new builds, with the previous archive serving as baseline.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review115
mkdir -p "$t"/{before,after,stable}
for f in docs/results/arc-partitions/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
# Populate the three dcad/ directories as described above.
for k in before after stable; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python -c 'from dcad import _dcad; print(_dcad.__file__)'
    python "$t/extra.py" "$t/$k/extra.json"
    for f in many partition axis_partition; do python "$t/$f.py" "$t/$k"; done
done
export PYTHONPATH="$t/stable:tests:scripts"
for group in crossings layout moments checks; do
    python "$t/collect.py" "$t/stable" "$group"
done
python scripts/validate_arc_partitions.py "$t"
python scripts/validate_revolved_solids.py "$t/revolved.json"
python -m pytest -q -rs tests
unset PYTHONPATH
python "$t/timed.py" "$t"
cargo test --release --locked --no-fail-fast -j 2
cargo test --release --locked -p vcad-kernel --test split_arc --test short_rim --test display_chord_mesh --test exported_mesh_is_edge_paired --test step_boolean_roundtrip -j 2
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
