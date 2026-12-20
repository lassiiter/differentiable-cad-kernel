# Volume and motion of clipped circular profiles

Round 131 repairs all five intersection volume failures from
[Round 130](step-notches.md). It also corrects the direction of
32 mesh gradients that would have moved an optimizer away from
the desired volume. The supported case is a circular sketch prism
spanning both caps of a rectangular block. Its straight closing
edge stays inside the side walls. A separate [60-case study](#when-the-wall-meets-the-chord)
measures what happens when that edge crosses the wall.

| Semicircular profile check | Original | Geometry alone | Final |
| --- | ---: | ---: | ---: |
| Original intersections within volume tolerance | 5/10 | 10/10 | 10/10 |
| With additional placements and operand orders | 61/86 | 86/86 | 86/86 |
| Mesh radius derivative within 1% | 50/86 | 28/86 | 86/86 |
| Nonzero translation derivative within 1% | 4/60 | 0/60 | 60/60 |
| Wrong translation signs | 32 | 54 | 0 |

Counts are by part at 48 requested segments. Direct and retained
STEP bytes matched within each build and were imported separately.
All results are development evidence. The two intermediate builds
and preexisting failures are included in the [archive](intersection-volumes/manifest.json).

## Locating the volume loss

The [first case](intersection-volumes/part0.step.gz) is a semicircle
of radius 1.7 mm extruded through a 10 mm block. Its outermost
point clears the stock wall by 0.00005 mm. The expected straight
wall area is 34 mm². The reader reports 33.9815876 mm², with
101 edges on the solid. The [opposite winding](intersection-volumes/part1.step.gz)
has nine edges and the full wall area. Both solids pass the
reader's validity check. In the first file, short lines and a
fragmented circular rim already appear in the STEP entities.

On each of ten imported solids, the default OCCT mass calculation,
four explicit precision requests from 10⁻⁶ to 10⁻¹² and
Gauss–Kronrod integration agree about which five fail. See
[face areas, edge lengths and integration results](intersection-volumes/diagnosis.json.gz).
The problem is the boundary reconstructed at the end of the arc.
Changing integration tolerance cannot recover the missing material.

The [Boolean builder](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
now reuses the verified through-cut profile. It checks the stock,
paired tool boundary, caps, cylinder supports, axial extent and
ordered circular rails. For intersection it walks the retained
arcs counterclockwise, keeping their sketch stations. One straight
stock segment connects the two transverse circle intersections
when the tool crosses the wall. The original closing chord completes
the loop. Both caps and the lateral surfaces share the same vertices.
All faces keep their outward sense. Either operand order works.

The [first trial](intersection-volumes/trial.patch.gz) repaired
four volume failures. At 0.01 mm penetration the width guard for
the outer stock contour still sent the cut through the general
Boolean path. The retained circular segment is convex, so it
does not need that exterior guard. The subtraction rule is
unchanged. A narrow standalone segment also needs samples
between the endpoints to separate the curved rim and closing
line. Unresolved contours with fewer than three stations decline
the specialized construction.

## Why the mesh gradient needed another change

At 0.00001 mm penetration the correct translation derivative
is about −0.116619 mm². The original mesh gave +10.3067.
[Geometry alone](intersection-volumes/after/study.json.gz)
gave +20.2081. Fresh differences agreed with the mesh pullback
on this example. Chord area loss changed too quickly near
tangency. This bias survived even though STEP volume was correct.

For radius `r` and center distance `d` from the stock plane,
write `b = √((r − d)(r + d))` and `β = atan2(b, d)` when clipped.
For an enclosed semicircle both are zero. The area removed from
the semicircle is `r²β − db`. Its first moment about the center
along the wall normal is `2b³/3`. The unclipped semicircle has
first moment `2r³/3` perpendicular to its diameter. These give
an independent [volume and centroid calculation](../../tests/test_arc_intersection.py).
For stock height `h` the volume derivatives are `hr(π − 2β)`
for radius and `−2hb` for translation toward the wall.

The two planar sides of the intersection both face outwards.
The previous [paired chord rule](mesh-slopes.md#paired-chords)
used opposite orientations to identify the moving end of an
arc on a subtraction. The builder now records the clipping face
in the [topology](../../crates/vcad-kernel-topo/src/lib.rs).
The [tessellator](../../crates/vcad-kernel-tessellate/src/paired_chords.rs)
uses this face to select the moving end and the direction for the
outward rim. This keeps chord area loss constant as the angle
changes within a sampling interval. Capture, replay and backward
use the same rule. The solid formula is only a validation reference.

## Validation

The [original grid](intersection-volumes/checks/after/ops.json.gz)
uses gaps of +0.00005, −0.00001, −0.0001, −0.001 and −0.01 mm
and both windings. All 30 union, intersection and reverse
subtraction meshes are closed and oriented. Both export paths
meet 10⁻⁶ relative volume and 10⁻⁵ mm centroid limits. Subtracting
the stock from a laterally enclosed tool correctly leaves two
separate ends. The union and reverse subtraction rows are unchanged.
Union has the largest residuals at 2.94 × 10⁻⁷ relative volume
and 1.13 × 10⁻⁶ mm centroid distance.

Seed 131027 adds 18 combinations of scale, gap, rotation and
lateral offset in both windings and both operand orders. Four
more put the split between the sketch arcs inside the discarded
interval. Across all 86 intersections the worst relative volume
error fell from 2.32 × 10⁻⁴ to 3.11 × 10⁻¹⁵. The maximum centroid
distance fell from 0.000418 to 2.23 × 10⁻¹² mm. A separate edit
adds 10% of the absolute gap to the radius and moves the tool
back by 20%. All 86 edited solids pass both import paths.

[Station checks](intersection-volumes/final/stations.json.gz)
compare both ends of the diameter and any stock crossings on
both caps. Across 258 captures at 48, 128 and 512 requested
segments, positions and split normals agree within 2 × 10⁻¹⁴.
The largest scaled error in forward velocity and both weighted
pullbacks is below 3.34 × 10⁻¹². All use analytical seeds.
The worst relative mesh radius slope errors were 0.152%, 0.038%
and 0.0024% respectively. Translation errors are below 1.05 × 10⁻¹⁰
relative for the 60 clipped profiles and 1.71 × 10⁻¹² absolute
for the 26 enclosed profiles at each resolution.

The [original difference steps](intersection-volumes/final/study.json.gz)
use 2%, 0.5% and 0.125% of the absolute gap. The largest step
exceeds the correspondence tolerance on ten profiles across
all three builds. The same ten refusals remain. A second
[bounded run](intersection-volumes/final/refined.json.gz)
limits the largest step to `0.00035 b/r` mm when clipped,
based on the intersection speed. All 1,032 signed perturbations
keep the layout. At all three steps the largest difference
between autograd and fresh or frozen volume slopes was below
1.40 × 10⁻⁵ scaled by the larger of one and the absolute
autograd slope. The kernel's reuse tolerance is unchanged.

[Offset chords](intersection-volumes/final/segments.json.gz)
exercise 118 additional circular segments at chord offsets
−0.7, −0.2, 0.2 and 0.7 times the radius. Rotations range from
−110° to −60° and penetration reaches 0.12 mm. Two combinations
where the wall cuts the closing edge are outside this analytic
reference and excluded by construction. All 236 imports and
236 mesh gradient pairs pass. Maximum radius errors were
0.704% at 48 segments and 0.178% at 128. The largest relative
translation error was below 1.09 × 10⁻¹⁰.

## When the wall meets the chord

In a separate [60-case grid](intersection-volumes/final/chord.json.gz)
the diameter itself crosses the stock wall. This requires a
shortened chord and a different derivative. Results match
the baseline exactly. Twenty-four direct exports fail with
four unpaired edges. The [independent rerun](intersection-volumes/final/uncoupled.json.gz)
attempted each path even on failure. Retained STEP also refuses
all 24, but capture returns open meshes and autograd still
produces values. Exclude their slopes from accuracy counts.
The
remaining 36 produce valid imports through both paths, but
six exceed both measurement tolerances. All 36 radius slopes
and only eight translation slopes meet the 1% target.

The [reference](intersection-volumes/chord.py.gz) integrates
the exterior wedge in polar coordinates from the diameter
angle `α` to `β` and from radius `d/cos θ` to `r`. The retained
volume rates are `hr(π − β + α)` and `−h(b − d tan α)`.
These results remain separate from the 86 semicircles above.

## Regressions and cost

The 654 earlier cases passed both STEP paths, and the 188
moment Jacobians passed their analytic checks. The other
55 control files and 11 junction and STEP studies match the
[Round 130 archive](step-notches/manifest.json) by row on both
new builds. These include the seven recoveries from
[Round 105](stock-trim.md), 232 single openings and 88 paired
openings. The comparison uses shared development inputs.

The final release run passed 1,230 Rust tests with four ignored.
Python passed 949 with 18 skipped. The optional joined build
passed 25. Five GPU checks require CUDA and nvdiffrast.

Two separate CPU workers alternate order on 86 intersections
with seed 131314 and 48 requested segments. Discard one warmup
and measure nine repetitions per part. Times are milliseconds
except for the byte counts. The mesh stage includes building
a fresh differentiable mesh with normals. Backward includes
the signed triangle volume loss. Peak worker RSS was
721,392 and 718,248 KiB respectively.

| Profile | Stage | Median before → after | p95 before → after |
| --- | --- | ---: | ---: |
| 26 enclosed | Capture | 7.663 → 0.613 | 11.743 → 1.026 |
|  | Mesh and normals | 7.624 → 0.614 | 13.212 → 1.543 |
|  | Volume loss and backward | 1.187 → 0.806 | 2.443 → 2.153 |
|  | Direct STEP | 7.640 → 0.556 | 11.842 → 0.930 |
|  | Retained STEP | 0.358 → 0.245 | 0.932 → 0.382 |
|  | STEP bytes | 23118 → 17411 | 89925 → 17415 |
| 60 clipped | Capture | 11.907 → 0.815 | 17.677 → 1.233 |
|  | Mesh and normals | 11.999 → 0.847 | 18.148 → 1.893 |
|  | Volume loss and backward | 1.198 → 0.906 | 2.281 → 1.638 |
|  | Direct STEP | 11.993 → 0.607 | 18.637 → 1.651 |
|  | Retained STEP | 0.378 → 0.278 | 0.863 → 0.462 |
|  | STEP bytes | 24728 → 20510 | 71749 → 21004 |

These differences include the cost of rebuilding the original
fragmented boundary. They apply to these small CPU workloads.
The table uses linear interpolation for the 95th percentile,
as in the validator. The timing driver also prints the element
at the integer index equal to 95% of the sample count rounded
down, which can differ near a long tail.

## Reproduction

From this checkout run
`PYTHONPATH=tests python scripts/validate_arc_intersections.py docs/results/intersection-volumes`.
The [manifest](intersection-volumes/manifest.json) lists file
checksums, versions and loaded extension hashes. Commits followed
the corresponding builds, so use the hashes to identify binaries.
`before` is `80a300157`. Apply the archived `trial.patch` to a
separate copy of that revision for `trial`. `after` is `5e9c770ab`
with geometry alone. `final` is `0ff0a66bb` with paired sampling.
The validator is at `9a845793a`. Build each native revision in
an activated worktree with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory including its extension
to the corresponding folder below. Run the drivers from this
checkout. The previous rail and control studies supply unchanged
drivers. Keep `cuts.py` from the current archive for the diagnosis.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review131
mkdir -p "$t"/{before,trial,after,final,prior,removed,retained,controls/after,checks/after}
for group in thin-stock local-mesh junction-crossings retained-junctions step-notches intersection-volumes; do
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
# Populate before/dcad, trial/dcad, after/dcad and final/dcad.
PYTHONPATH="$t/before:tests:scripts" python "$t/diagnosis.py"
PYTHONPATH="$t/trial:tests:scripts" python "$t/prior/ops.py" "$t/trial/ops.json"
for k in before after final; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python "$t/screen.py" "$t/$k/study.json"
    if [ "$k" != after ]; then python "$t/chord.py" "$t/$k/chord.json"; fi
    if [ "$k" = before ]; then continue; fi
    controls="$t/controls/after"
    if [ "$k" = final ]; then controls="$t/checks/after"; fi
    for f in double offsets imports audit; do python "$t/$f.py" "$t/$k/$f.json"; done
    for f in frames motion; do python "$t/removed/$f.py" "$t/$k/$f.json"; done
    for f in near randomized; do python "$t/removed/$f.py" "$t/$k"; done
    for f in retained randomized export; do python "$t/retained/$f.py" "$t/$k"; done
    for group in crossings layout moments checks; do
        python "$t/prior/collect.py" "$controls" "$group"
    done
    for name in partition many axis_partition tangent near; do
        python "$t/prior/$name.py" "$controls"
    done
done
python "$t/uncoupled.py" "$t/final/uncoupled.json"
python "$t/refine.py" "$t/final/refined.json"
for f in stations segments; do python "$t/$f.py" "$t/final/$f.json"; done
python -m pytest -q tests/test_arc_intersection.py tests/test_short_step_rims.py tests/test_trimmed_moments.py
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
PYTHONPATH=tests python scripts/validate_arc_intersections.py "$t"
```

To reproduce the two negative unit runs separately, use
`PYTHONPATH="$t/before" python -m pytest -q tests/test_arc_intersection.py -k 'not gradient'`
and `PYTHONPATH="$t/after" python -m pytest -q tests/test_arc_intersection.py`.
Three geometry checks and eight gradient checks fail respectively.
The initial Rust run overlapped further edits. Use the
[final Rust log](intersection-volumes/finalRust.log.gz) for the
verified revision.
