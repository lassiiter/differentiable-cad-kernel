# Drilling near a circular plate boundary

Round 94 follows the [arc clearance protocol](../kernel-targets.md#a-drill-inside-the-arc-and-across-its-chord)
at `c548da77`. In the [previous study](corner-trims.md#physical-corner-clearance),
three STEP files imported as valid solids with the expected face types
yet lost about 8.56 mm³. All [27 placements](arc-clearance/chord6.json.gz)
now have the expected volume, centroid, complete cylindrical wall,
continuous moments and a closed mesh. For a 12 × 12 × 10 mm plate with
3 mm rounds and a 1 mm bore, the correct volume is 1,331.327412 mm³.

## Which boundary matters

A quarter circle on the cap has just two topological endpoints.
Joining them by a straight segment discards part of the cap. For a
circular tool the polygon test could choose a partial arc split even
with over 0.8 mm of material between the hole and the real edge.

The [cap splitter](../../crates/vcad-kernel-booleans/src/split.rs)
now checks a disk against the four planes and four rounded corners of
an intact plate. For a corner of radius R with perpendicular outward
endpoint directions u and v, project the offset of the bore center
onto u and v to obtain x and y. The greatest projection along a
normal on this quarter is hypot(x,y) if both are positive, otherwise
max(x,y). Add the bore radius and require strict clearance from R,
including a numerical margin. Existing hole and crossing checks still
apply. This is specific to certified stock and short convex quarters.

The first implementation still failed all 36 development cases.
A [trace](arc-clearance/debug941.log.gz) showed the first inner
loop invalidated the rounded stock tag. The second cap went back
to using the chord. The [pipeline](../../crates/vcad-kernel-booleans/src/pipeline.rs)
now remembers the starting stock type for the original faces while
checking each actual trim independently. The result must still
qualify for an independent bore history.

## Mesh and derivative failures

| Revision | Development finding |
| --- | --- |
| `c548da77` | All 36 clear holes refused. |
| `f3a32d93` | The solid imports correctly. At 0.00001 mm the 12 open meshes invalidate 168 of 504 directional checks even though their numerical motion residuals are small. |
| `68c6cd9d` | Shared subdivision closes the meshes. Four cases still give incorrect mesh slopes. All 48 yaw and mixed checks at the smallest gap fail. |
| `04d5405f` | Precise point matching and actual angular fractions restore the 36 planned programs and 18 extra placements. A larger edit can still replay a mesh through the wall. |
| `d737583c` | Replaying a different subdivision requests recapture. The planned and extra motion checks still pass. |

The [edge sampler](../../crates/vcad-kernel-tessellate/src/edge_samples.rs)
bisects individual angular intervals until the inscribed chord leaves
at least half the clearance to the bore disk, subject to a depth limit
of 16. The cap and wall use the same stations. The former 0.001 mm
weld could identify distinct points across the gap. Shared analytic
rails permit tighter matching. For the nonuniform subdivision the
fraction of angular travel is no longer the fraction of the point
count. Capture the actual angle for the [frozen plan](../../crates/vcad-kernel-tessellate/src/frozen.rs)
and its derivative.

In a [48-edit probe](arc-clearance/replay4.json.gz) a change in radius
left the solid's face counts unchanged. Previously, 15 replays had
incorrect orientation or connectivity and 14 more had a different
layout from a fresh capture. The [guard](arc-clearance/replay6.json.gz)
requires recapture in those 29 cases. All 19 matching layouts
replay. It compares individual angular stations, so equal point
counts alone cannot hide a moved split.

## Independent checks

At 30°, 45° and 60° cross all four corners and three clearances
0.1, 0.001 and 0.00001 mm. The second screen uses six additional
angles, a 22° rotation and a translation. Seed 943103 was opened
after the [development check](arc-clearance/dev94.log.gz) on
`d737583c`. It is now regression data. In the [contact study](arc-clearance/contact6.json.gz)
all six positive gaps build, three straight side crossings give the
expected solid and nine tangencies or unsupported crossings are
refused. The crossings have no independent-hole moments.

The [driver](../../scripts/validate_arc_clearance.py) compares both
STEP paths with independent OCCT construction, checks each arc and
circle on both caps, and checks mesh closure and normals at 24 and
48 segments. For volume and the three first moments, subtract the
cylindrical void at its actual location from the symmetric stock,
then transform the first moments through the rigid pose. Differentiate
these formulas independently and check every Jacobian entry. At 48
segments compare motion and normals on fresh and frozen builds, direct
vertex velocities and adjoint contractions. Probe bore radius, stock
round radius at fixed bore center, x, y, yaw, X shift and a mixed
direction. Use h = min(10⁻⁵, gap/10) and h/2. Each pair includes
both signs. Rebuild both the native and independent models at each end.

| Programs | Count | STEP imports | Directional pairs |
| --- | ---: | ---: | ---: |
| Planned | 36 | 72 | 504 |
| Extra angles | 18 | 36 | 252 |
| Reserved | 16 | 32 | 224 |

The reserved set passed all checks with maximum relative STEP
volume error below 6.67 × 10⁻¹⁶ and centroid error below
4.36 × 10⁻¹⁵ mm. Its largest mesh slope error was under 0.383%.
The biggest scaled continuous volume slope error was below
5 × 10⁻¹⁵. These results apply to the tested programs. No comparison
with commercial kernels follows from the sample.

## Expanding the opening

A separate [probe](../../scripts/probe_arc_finish.py) gives a clear
hole 0.4 mm from the arc a chamfer or fillet. The [first screen](arc-clearance/finish.json.gz)
returned ten open meshes and two rejected builds among 18 clear
requests. The larger lip determines the clearance on the treated cap.
Both corner rails now use its radius. Tight point matching exposed
a second issue on chamfers, where one surface had rounded the
common coordinates to single precision. Keeping the two conical
rails in double precision restored all [18 builds](arc-clearance/finish8.json.gz).
All 12 requests that touch or cross the perimeter are rejected.


For the 18 clear openings test bore radius, corner radius, distance
along the ray, finish size, yaw, X shift and the mixed direction in
the [driver](../../scripts/probe_arc_finish.py). Use h = min(10⁻⁵,
gap/10) and h/2. Of [252 directional pairs](arc-clearance/fmotion8.json.gz),
208 pass. All 504 signed endpoints rebuild. The 44 failed pairs
each require recapturing one endpoint at a 0.00001 mm lip gap.
These include 12 radius pairs, 12 center distance pairs, 12 treatment
size pairs, two corner radius pairs and six mixed pairs. A changed
subdivision is a real correspondence change even though the B-rep
still has the same faces.

The [follow-up sweep](arc-clearance/sweep.json.gz) repeats all seven
directions for these six tightest programs. It does not replace the
original measurements. A moment miss means the mesh checks pass but
at least one contracted moment rate misses the 10⁻⁶ tolerance.

| Step | Pass | Recapture | Moment miss |
| ---: | ---: | ---: | ---: |
| 2 × 10⁻⁶ | 12 | 30 | 0 |
| 10⁻⁶ | 16 | 26 | 0 |
| 5 × 10⁻⁷ | 24 | 18 | 0 |
| 2.5 × 10⁻⁷ | 42 | 0 | 0 |
| 1.25 × 10⁻⁷ | 40 | 0 | 2 |
| 6.25 × 10⁻⁸ | 40 | 0 | 2 |
| 3.125 × 10⁻⁸ | 37 | 0 | 5 |

Only one of these seven steps passes every probe. This result does
not justify a single default step near tangency. Keep the guard and
measure both discretization changes and sensitivity to numerical
cancellation.

## Regressions and cost

The [final audit](arc-clearance/verify94.log.gz) repeats the planned,
extra and reserved cases on the build that includes finished openings.
It checks the previous 648 finished corner edits, 1,296 STEP imports,
1,008 directional pairs and 47 original corner placements. In the
48 [mounting plate requests](arc-clearance/final/reg/mount.json.gz)
the first two finishes work. All 24 requests for three or more
finishes still fail.

The [trial data](arc-clearance/manifest.json) include two regressions
caught during development. In the first replay guard a face index
from the original edge pair was used with a reordered pair of
surfaces. Only 12/36 shapes passed. The [corrected lookup](arc-clearance/primary/geometry.json.gz)
uses the same order for both. The first wider-opening patch preserved
the cap positions but lost precision on the cone, causing all eight
chamfer histories in a [previous reserved screen](arc-clearance/reg/single/reserved.json.gz)
to fail. The [38 focused tests](arc-clearance/finish948.log.gz)
include rotated chamfers, replay rejection and the former incorrect
volume cases.


The [next study](../kernel-targets.md#multiple-independent-finished-openings)
isolates the treatment count from the number of holes. The
[pilot](arc-clearance/mountpilot.json.gz) applies a separate finish
to each of three existing bores. OCCT builds all 24 configurations
with maximum profile discrepancy below 3.56 × 10⁻¹⁵ mm. Both dcad
capture and direct export refuse every case at the last selection.
The current topology records only the latest and previous finish.
Selection stops at that limit. Extending this history would address
a wider range of parts than changing the probe step at one gap.

The [Rust suite](arc-clearance/rust948.log.gz) passed 1,201 tests with
4 ignored. The [Python suite](arc-clearance/suite94.log.gz) passed
630 tests with 13 optional joined-bore and five GPU tests skipped.

The [CPU timing run](arc-clearance/time.json.gz) followed the suites
and used two Rayon threads and one thread each for OpenMP and
OpenBLAS. After a first call on each of the 36 programs, run eight
shuffled repetitions. Times in milliseconds cover capture with
normals, mesh volume and backward, and serialization from the retained
handle. They exclude compilation, continuous moments and reimport.

| Gap in mm | Runs | Capture median | Loss and gradient median | STEP median | Total median | Total p95 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.10000 | 96 | 10.62 | 1.30 | 0.45 | 12.46 | 13.95 |
| 0.00100 | 96 | 10.77 | 1.28 | 0.45 | 12.55 | 14.49 |
| 0.00001 | 96 | 13.36 | 1.31 | 0.46 | 15.18 | 17.22 |

Peak process RSS was 698 MiB including Python and imports.
The broader geometry and motion sweeps overlapped other work. Their
timings are unsuitable for performance comparisons.

## Reproduction

See the [manifest](arc-clearance/manifest.json) for source hashes,
extension hashes and versions. To reproduce historical results, build
the source listed for each stage with the recorded trial patch where
applicable. Keep each built `dcad` directory under a separate parent
directory. Invoke the drivers at the recorded driver revision with
`PYTHONPATH` set to that parent. The reported Git revision can precede
the source commit when a local build was tested before committing.
The binary hash identifies the actual loaded module.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
maturin develop --release --locked --uv
t=target/arc-check
mkdir -p "$t"/{primary,offset,reg/single,reg/reflected}
python scripts/probe_corner_contact.py "$t/chord.json" --chords
python scripts/probe_corner_contact.py "$t/contact.json"
python scripts/probe_arc_replay.py "$t/replay.json"
for mode in geometry motion; do
    python scripts/validate_arc_clearance.py "$t/primary/$mode.json" "$mode"
    python scripts/validate_arc_clearance.py "$t/offset/$mode.json" "$mode" --offset
    python scripts/validate_corner_trims.py "$t/reg/single/$mode.json" "$mode"
    python scripts/validate_corner_trims.py "$t/reg/reflected/$mode.json" "$mode" --four
done
python scripts/validate_arc_clearance.py "$t/primary/reserved.json" geometry --reserved
python scripts/validate_arc_clearance.py "$t/primary/rmotion.json" motion --reserved
python scripts/probe_arc_finish.py "$t/finish8.json"
python scripts/probe_arc_finish.py "$t/fmotion8.json" --motion
python scripts/probe_arc_finish.py "$t/sweep.json" --sweep
python scripts/validate_corner_trims.py "$t/reg/single/reserved.json" geometry --reserved
python scripts/validate_corner_trims.py "$t/reg/single/rmotion.json" motion --reserved
python scripts/probe_pattern_certification.py "$t/reg/cert.json"
python scripts/probe_pattern_certification.py "$t/reg/threshold.json" --threshold
python scripts/probe_mounting_plates.py "$t/reg/mount.json"
python scripts/validate_mounting_rims.py "$t/mountpilot.json" nominal
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
python scripts/time_plate_finishes.py "$t/time.json" --arc
python scripts/check_arc_clearance.py "$t" --current
python scripts/check_arc_clearance.py docs/results/arc-clearance
```
