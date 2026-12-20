# Keeping both ends of a split sketch arc

Round 114 compares `10904c2dd` with `207fd3d10` on CPU.
All **24 original cuts** retain both ends of the short arc on both caps,
up from 12. Another 32 randomized cuts pass the same checks, up from 12.
[Both STEP paths](lower-arcs/after/lower_motion.json.gz) preserve the two
disjoint circular intervals in all 56 cases. Every one of 672 small edits
keeps the mesh layout. At exact contact the area derivative is continuous
but the two endpoint velocities are incompatible. The kernel continues to
refuse that mesh derivative in all 70 prior and 32 new controls.

## Why a wall vanished

In [the original case](short-rims.md#where-the-arc-is-already-missing)
a semicircular cut passes through a block. The lower tip of the diameter
sits just inside the block. The adjacent circular edge hits the block wall
before turning back through it. Most of the arc can be removed while a
short piece survives between the tip and the first crossing.

The [instrumented Boolean](lower-arcs/chart.txt.gz) at half scale shows
the small face after splitting for a 0.000005 mm horizontal clearance.
The two stations are about 0.00001395 mm apart. The midpoint of the wall
is only 0.0000025 mm inside the block. The normal probes at ±0.0001 mm
straddle the side. All five votes abstain and the short cylinder drops
out before sewing. Fine repair later merges the endpoints. The opposite
winding also produces an extra split on the continuation of the chord.
[Keeping just the missing face](lower-arcs/trial1.txt.gz) still left a
defective shell and led to mesh fallback. A restored vote would leave
both the inaccurate cap split and the subsequent weld in place.

## Construction and limits

The [new construction](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
takes a difference of a verified rectangular block and a through
extrusion. The profile must have two caps, one chord and an intact
chain of positively swept circular arcs with common center, axis and
radius. The input rails must have at least two steps, matching opposite
stations and paired boundaries. The wall must cut a single sketch arc
twice. Both crossings must be internal, with at least one surviving
piece at most π/16 radians, the narrow cylindrical fan range.
Clearance checks use 10⁻⁶ mm at the axis, tangency, other walls,
sketch junctions and axial limits. The general Boolean remains in use
outside this domain, including exact contact.

In the stock frame take radius R, center-to-wall distance d and
β = acos(d/R). Walk the stock boundary, following the cutter in reverse
on the two intervals outside (−β, β). Build each wall and its cap
boundary from the same stations on the original surfaces. A short
interval needs only one circular edge per cap. The construction pairs
all half-edges before marking the result. Adding a half-edge or
splitting the marked topology clears the marker. Rust callers using
a `Topology` struct literal must account for the new `split_arc_opening`
field. `Topology::new()` defaults it to false.

[Ordinary welding](../../crates/vcad-kernel-tessellate/src/lib.rs)
and [frozen capture](../../crates/vcad-kernel-tessellate/src/frozen.rs)
use their existing precise shared-boundary paths for these solids.
[Incidence](../../crates/vcad-kernel-diff/src/seam.rs) comes directly
from twins. Proximity to another wall cannot introduce a fourth
constraint. In the [first build](lower-arcs/firstBuild.log.gz) STEP
was correct while mesh endpoints could still coincide. After fixing
the weld, [replay still failed](lower-arcs/testArc.log.gz) because
two distinct vertices were within the 0.001 mm matching radius.
Replay now checks the ordered support indices and sample counts
alongside the topology signature before following canonical vertex
slots. The displacement limit stays in force. The [regression](../../tests/test_chord_endpoint.py)
checks edits on both sides and rejection of an edit across contact.
The previous test at a 0.00001 mm gap expected a refusal there.
The two endpoints now have separate derivatives. The refusal is
tested at the actual coincidence for all six scale and winding pairs.

## Independent checks

The [driver](lower-arcs/lower_motion.py.gz) uses the original 24
negative offsets and seed 114313 for 16 additional placements,
each in both windings with a gap and at contact. Scale is uniform in
[0.35, 3.5], clockwise angle in [11°, 33°], transverse shift in
[−0.95, 0.95] times scale and normalized horizontal clearance
log-uniform from 10⁻⁵ to 10⁻². These are development cases.
The held-out seed 973417 remains sealed.

For clockwise angle α and s = √(R² − d²), the two retained
intervals are [−α, −β] and [β, π − α]. The [validator](../../scripts/validate_lower_arcs.py)
checks contiguous angular coverage, lengths, edge types, centers,
radii and both heights after Open CASCADE import. The maximum edge
error was 3.17 × 10⁻¹³ mm. A separate OCCT build checks solid count,
validity, volume and centroid. At depth H the continuous volume
derivatives for radius and center x are −HR(π − 2β) and 2Hs.
The tip velocities are (cos α, −sin α) and (1, 0).
The crossing stays on the wall and has y velocities −R/s and −d/s.
The inward cylinder normal there is (−d/R, s/R, 0).

Scaled error divides each absolute difference by the larger of one
and the magnitude of the reference. Each row below summarizes the
largest component per trial. Central differences use steps of 10⁻⁶,
5 × 10⁻⁷ and 2.5 × 10⁻⁷ times scale in both parameters.

| Quantity | Trials | Median | p95 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| Continuous volume gradient including contacts | 88 | 1.34e−15 | 6.69e−15 | 9.54e−15 |
| Endpoint velocities | 56 | 4.00e−16 | 2.75e−15 | 7.62e−15 |
| Weighted position pullback | 56 | 3.38e−16 | 2.26e−15 | 6.38e−15 |
| Weighted split-normal pullback | 56 | 2.16e−15 | 8.22e−15 | 1.13e−14 |
| Endpoint differences, each path | 336 | 7.77e−10 | 2.87e−9 | 6.95e−9 |
| Normal differences, each path | 336 | 3.89e−10 | 2.65e−9 | 3.55e−9 |
| Fresh volume differences | 336 | 4.20e−9 | 2.65e−8 | 9.27e−8 |

The [whole-mesh check](lower-arcs/axes.py.gz) varies radius, x,
y, sketch angle, width, height, part tilt and translation. It uses
5 × 10⁻⁶ degrees for angles and 5 × 10⁻⁷ times scale for lengths.
All 448 columns passed on fresh and frozen meshes. The largest
vertex velocity discrepancy was 1.18 × 10⁻⁸ and the largest
weighted normal discrepancy was 7.10 × 10⁻¹⁰. Previously 32
programs failed to build or differentiate. The other 24 passed
192 frozen checks but only 106 fresh edits preserved indexing.
Seven height and five tilt probes with stable indexing still gave
incorrect vertex motion. The maximum error was 0.5 on a height
edit where a midpoint had zero predicted velocity. No prior
program passed every fresh and frozen column.

## Display repair

The [ordinary mesh test](../../crates/vcad-kernel/tests/split_arc.rs)
first [failed](lower-arcs/displayArc.log.gz) on `207fd3d10`.
The [trace](lower-arcs/diagArc.log.gz) shows a closed mesh of 67
vertices and 130 triangles before export repair. Its defect scan
uses a 0.0001 mm grid. Subsequent welding left 65 vertices, 126
triangles and duplicate directed edges. The display-only follow-up
`913b89329` preserves a marked opening mesh when every directed
edge has a unique reverse use. Otherwise normal repair still runs.
At 48 segments both windings and both left and right openings
keep the correct endpoints to within 5 × 10⁻⁷ mm in f32. This test
does not establish that arbitrary translated models remain
representable at display precision.

## Broader checks and open issues

* Of 654 development cuts, **651 build and replay** their unedited
  positions and normals, up from 640. Both STEP paths pass volume
  and centroid for all 651. Maximum relative volume error is
  3.45 × 10⁻¹⁵ and centroid error is 4.23 × 10⁻¹³ mm.
  The 86 [circular trim checks](short-rims.md#arc-coverage)
  and 12 straight controls are unchanged on both paths.
* The 488 smooth endpoint programs now have 463 passes, up
  from 449. Eleven refuse replay, eleven change layout or
  miss the geometry gate and three refuse capture. All 485
  successful captures pass the fresh endpoint comparison
  with geometric matching. The separate 288 whole-mesh
  cases still have 277 passes and 11 layout changes.
  The 70 exact contacts give 783 successful fresh one-sided
  edits out of 840, up from 745. The other 57 lack a valid
  continuous volume result, including three with invalid meshes.
* [Full moment Jacobians](lower-arcs/after/precise.json.gz)
  pass for 182 of 200 programs across the three studies, up
  from 175. The 18 without Jacobians include deliberate rejection
  cases. The independent 48- and 72-digit complex steps agree
  after conversion to doubles. Maximum scaled native error is
  1.73 × 10⁻⁹. The older reference in the extended sweep misses
  16 of 78 at the 10⁻⁶ threshold. Both STEP paths pass on all
  182. Mesh-volume slopes change with sampling and remain a
  [separate problem](wall-crossings.md#chord-error).
* [Extra rows](lower-arcs/after/extra.json.gz) 21, 27 and 87
  still refuse capture. With rotations of 58° or 69° the 73°
  sketch partition lies outside the stock. The two crossings
  belong to different sketch arcs. Blind cuts, curved stock,
  tangencies and arbitrary multi-cut histories are outside the
  construction. This is not a general Boolean comparison.

## Cost

[Isolated CPU workers](lower-arcs/paired.py.gz) alternate order on
identical two-parameter cuts, using seed 114314, one warm-up and
16 timed rounds. Each cell gives median and p95. Times are in ms.
Only the 12 common successes contribute to the paired comparison.
The final column includes all 24, including the original refusals.
Replay uses the capture parameters. Velocity uses the radius column.

| Operation | Before, 192 | After, 192 | After, 384 |
| --- | ---: | ---: | ---: |
| Capture | 10.703 / 18.199 | 0.521 / 0.697 | 0.520 / 0.693 |
| Retained STEP | 0.562 / 0.788 | 0.295 / 0.383 | 0.296 / 0.383 |
| Velocity | 0.373 / 0.637 | 0.127 / 0.176 | 0.126 / 0.181 |
| Replay | 9.961 / 17.493 | 0.136 / 0.223 | 0.136 / 0.214 |
| STEP bytes | 44822.5 / 60997 | 25256 / 25267 | 25256 / 25267 |

Peak process RSS including Python and imported libraries was
715512 KiB before and 712944 KiB after. The construction bypasses
general splitting and sewing and uses fewer mesh samples. These
timings do not compare equal mesh density or external kernels.

## Verification

On `207fd3d10` the [Rust suite](lower-arcs/rustReplay.log.gz)
passed 1,215 with four ignored. Two earlier builds were
interrupted after source changes. The [Python suite](lower-arcs/suiteArc.log.gz)
passed 773 with 18 skips, including GPU and optional checks.
The [joined build](lower-arcs/joinedArc.log.gz) passed 24.
The [separate void check](lower-arcs/voidArc.log.gz) passed.
The [display follow-up](lower-arcs/meshArc.log.gz) passed 15
Rust checks including the new edge test. On that final build
[96 focused Python checks](lower-arcs/newBuild.log.gz) passed
and the lower motion and eight-parameter rows matched exactly.
Full suites and timings refer to the first revision.

## Reproduction

The [manifest](lower-arcs/manifest.json) gives revisions, hashes,
packages and CPU limits. Replay the archived results with
`PYTHONPATH=tests:scripts python scripts/validate_lower_arcs.py docs/results/lower-arcs`.
For a fresh comparison build `10904c2dd` with the release command
below in a separate worktree and copy `python/dcad` including its
extension into `$t/before/dcad`. The archive reuses unchanged
baseline measurements from [round 113](short-rims.md).
Run the comparison at `207fd3d10` using the archived drivers.
For the optional trace, decompress `trace.sh`, `trace.rs` and
`probe.py` into the same scratch directory. Run `bash "$t/trace.sh" "$t"`
after the workspace release build in a clean worktree at either
revision. To reproduce the classification-only experiment use
`trial1.py` in place of `probe.py` on the baseline.


```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review114
mkdir -p "$t"/{before,after}
for f in docs/results/lower-arcs/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra stations threshold more adjacent cutoff repairs finer new; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python "$t/contact8.py" "$t/$k/endpoint.json"
    python "$t/precision107.py" "$t/$k"
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
    python "$t/motion108.py" "$t/$k" chord extra stations
    python "$t/motion109.py" "$t/$k" threshold
    python "$t/motion110.py" "$t/$k" more
    python "$t/motion111.py" "$t/$k" adjacent
    python "$t/full.py" "$t/$k" more
    python "$t/adjfull.py" "$t/$k" adjacent
    python "$t/cutfull.py" "$t/$k" cutoff
    for f in normals step108 planes singular planar110 planar111 self adjself cutself tips centers cutcenters posed step112 rims112 spans lower lower_motion axes; do python "$t/$f.py" "$t/$k"; done
    python "$t/lower_full.py" "$t/$k" lower_motion
done
python scripts/validate_lower_arcs.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```

On `913b89329` repeat the release build, `lower_motion.py`
and `axes.py` on a copy of the inputs and run the following.

```bash
cargo test --release --locked -p vcad-kernel --test split_arc --test short_rim --test exported_mesh_is_edge_paired --test display_chord_mesh --test step_boolean_roundtrip -j 2
python -m pytest -q -rs tests/test_chord_endpoint.py tests/test_short_step_rims.py tests/test_trimmed_moments.py tests/test_rim_clearance.py
```
