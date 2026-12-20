# Keeping earlier holes differentiable after another cut

[Round 74](drill-order.md) could export 64 of 128 drilling
histories and passed 64 of 336 motion checks. Round 75
passes **128/128 histories at each resolution and 336/336
motion checks**. A new sample of four histories also passes
336/336 directions. The supported construction requires
independent cuts with a clear axial gap. Intersecting holes
remain a separate problem.

## Where the gradient disappeared

The [prefix probe](../../scripts/probe_drill_prefix.py)
measures a material quantity. At each cutter's stock entrance,
the inward tool normal in local coordinates is
(0, −sin θ, cos θ). Its derivative along the positive angular
tangent is π/180 per degree. Test both 5e-6 and 1e-6 degree
steps after **every** operation, using each cutter present
at that point. [Before](drill-frames/old-prefix.json.gz), a
single cut passed. For order 0123 both derivatives went to
zero after the second cut. For 0213 both survived until the
third. In the latter case the stock midpoint separated the
first two cutters. The former went through general splitting
and lost the verified drill frames at the second cut. Once
the frame was lost, axial tool spin was projected away by
[seed handling](../../crates/solidgrad-core/src/seed.rs). A correct
radius derivative of volume could hide that error.

Across six angled and two parallel histories the old code
accepted 26 of 32 prefixes, with 24 native passes and 100
misses. Of those 124 requested differences, 48 changed
layout. Six refused prefixes prevented 36 other comparisons.
[Now](drill-frames/prefix.json.gz) all 32 prefixes and all 160
derivatives pass. Maximum native error was 1.05e-17 and
fresh error 2.49e-9 or less. The original [32 fixed-point
probes](drill-frames/normals.json.gz) went from zero native
passes to 32, all with compatible fresh differences.

## Construction and safety

In [the new join](../../crates/solidgrad-booleans/src/pipeline/bands.rs),
let z be the unit stock axis, a the cutter axis, R the
stock radius and r the tool radius. The in-stock projection
along the transverse component of a has magnitude at most R.
Projecting onto the tool meridian bounds the axial half-span
about the closest point on the stock axis by
(r + R |a·z|) / ‖a×z‖. This also covers a blind end. Sort
these intervals only to find neighbors. Keep the model,
support mapping and derivative frames in operation order.

For each gap, bisect the full stock height until finding
the coarsest dyadic fraction with more than 10⁻⁵ mm
clearance on either side. The original midpoint remains
the first choice. A fixed fraction follows the stock ends
and stays still under small changes to a tool. A continuous
midpoint between **tools** would add new motion constraints.
The fixed choice has a cost too. When the fraction changes,
[replay](../../crates/solidgrad-tessellate/src/frozen.rs)
rejects the old plan even if the topology signature agrees.
The [test](../../tests/test_separated_drills.py) exercises
position and normal replay across an axial
change of 2e-6 mm in both directions.

A new through or blind cut must pass the existing single-hole
verification on an intact copy of the stock. To insert it
between previous cuts, separate the two sides of their
shared boundary on a temporary copy, give each side its own
ring and move them to the two new divider locations. Remove
the matching end caps from the incoming band. After sewing,
require reciprocal twins with matching edge IDs and endpoints,
the expected weld count and one complete circle between
each pair of adjacent stock charts. Reattach the trim
fractions to the surviving stock end planes. Preserve the
cutter associated with each chart. Mutating the contours
invalidates the frames. Overlapping intervals, very small
gaps, shallow refinement, incompatible grids and failed
checks leave the existing general dispatch in control.

## Evidence

Native code is `867bc6ca`. Protocol `b5444cc2` precedes
the [new sample](../../scripts/validate_drill_frames.py).
Seed 752164 is now public development data. Both capture
settings request 24 or 48 segments on primitives created
at 48. The 128 capture records agree across settings.
Direct export is repeated. Counts below combine both
settings and both direct and retained export routes.

| Histories | STEP passes | Worst support mm | Worst relative STEP volume | Worst relative mesh volume | Worst radius slope |
| --- | ---: | ---: | ---: | ---: | ---: |
| 128 permutations | 512/512 | 3.23e-10 | 7.87e-12 | 2.09e-4 | 0.164% |
| 34 signed seam offsets | 136/136 | 3.23e-10 | 7.87e-12 | 1.62e-4 | 0.134% |
| 24 prior randomized orders | 96/96 | 3.25e-10 | 8.41e-12 | 1.65e-4 | 0.173% |
| Four new histories | 16/16 | 3.23e-10 | 7.53e-12 | 1.62e-4 | 0.174% |

All 1,440 radius slopes are within 1% of independent
circle integrals. Compare against separately constructed
CadQuery/Open CASCADE solids. Static checks include closed
oriented meshes, native seeding, shared STEP uses before
import, validity, plane and line counts, support residuals
and volume. This covers sampled geometry and the tested
orderings only.

The [original motion exercise](drill-frames/four.json.gz)
now passes all 672 signed edits. All 292 earlier layout
changes disappeared. Fresh velocity errors had median
8.38e-10, p95 7.71e-9 and maximum 1.07e-8. Worst adjoint
discrepancy was below 1.65e-17. The new [24](drill-frames/sample24.json.gz)
and [48](drill-frames/sample48.json.gz) cases test parallel
and angled tools, two through histories and two with blind
floors. All 672 signed edits pass. Maximum fresh velocity
error was below 1.67e-8. The checks include separate
position and normal contractions, frozen differences, fresh
differences, and independent rim and disk velocities for
each feature. They test 20 scalar directions plus a mixed
one at two step sizes per state. They do not cover arbitrary
tilt, stock pose or length changes in these new histories.

A [separate inspection](drill-frames/supports.json.gz)
covers eight original and four new histories at baseline
and after moving all twenty parameters by 1e-4 times
the mixed direction. All 24 retained STEP files passed.
All 600 cylindrical faces agreed in radius, axis line
and oriented normal within 3.67e-15. All 72 end planes
and blind disks agreed in center, orientation and relative
area within 3.69e-15 and had circular edges. Each of
96 openings had the expected branch count and one turn
per branch. The largest sampled residual on the intended
cylinders was below 3.26e-10 mm.

[Before](drill-frames/old-paired.json.gz) and
[after](drill-frames/paired.json.gz) all 112 established
two-hole states match exactly. These fingerprints cover
the five output arrays, STEP bytes, all 20 velocity fields,
three reverse contractions, seeding and one mixed position
and normal replay. The 32 paired static controls also match.
This comparison does not rerun the earlier 9,408 signed
edits.

## Limits and intersecting holes

The [66 boundary controls](drill-frames/limits.json.gz)
improved from 50 to 54 passes, preserving all earlier
successes. The twelve refusals include four clear gaps
of 1.9e-5 and 2e-6 mm in both orders, four touching or
overlapping cuts, and four contacts with or clips of the
stock end. Changing divider fraction is a discrete
sampling event. A fresh mesh can jump even when the
underlying machined part moves smoothly.

A [perpendicular crossing screen](../../scripts/probe_drill_crossings.py)
checks another boundary. Take two through drills of radii
1.25 and 1 mm along X and Y. Center their axes at heights
8±d/2 on the same 5 mm radius bar. The common section at
each height is a rectangle inside the bar. Integrate its
area over the shared height interval and add it back to
the volume obtained by subtracting both holes. OCCT
agrees with this independent volume to within 4.54e-11
relative on all 18 constructions.

| Axis separation d in mm | Orders | Exact dcad outcome on both builds |
| --- | ---: | --- |
| 0, 0.24 | 4 | Closed meshes and accurate STEP |
| 0.25, 2.25 | 4 | Uncertified intersection at tangency |
| 0.26, 1, 2.24 | 6 | Uncertified intersection at regular overlap |
| 2.26, 4 | 4 | Closed meshes, shared edges and accurate STEP |

[Old](drill-frames/old-crossings.json.gz) and
[new](drill-frames/crossings.json.gz) records match through
the outer tangency. At 2.26 mm, the 0.01 mm clear gap
lies above the stock midpoint. A new interface adds 158
vertices in order 01, from 624 to 782. Relative mesh
volume error increases from 0.0164% to 0.0179% while
STEP stays within tolerance. For intersecting cuts this
screen checks import, trim support, mesh and volume. It
does not certify shared STEP references or derivatives.
The six regular refusals are the next modeling gap.

## CPU cost

Compare the [previous isolated sample](drill-order/isolated.json.gz)
with [the new run](drill-frames/time.json.gz) on the same
eight successful histories, IDs 80–83 and 104–107. Each
prefix length has 40 repeat measurements per build.
The [driver](../../scripts/time_drill_order.py) records
first calls and the parallel fixture 32 separately in
the same file. Fixture 32 previously refused beyond one
cut and now succeeds at every length. Exclude it on
both sides for this comparison. Times are median/p95 ms.
Forward includes build and capture. Reverse uses mean
squared positions plus mean normals. Replay requests
positions and STEP measures writing retained bytes.

| Build, cuts | Forward | Build | Capture | Reverse | Replay | STEP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Old 1 | 18.55/19.17 | 16.73/17.26 | 1.45/1.67 | 1.90/2.23 | 16.79/17.84 | 1.55/1.67 |
| New 1 | 18.43/34.63 | 16.57/25.34 | 1.43/2.40 | 1.96/12.44 | 17.12/32.96 | 1.56/2.45 |
| Old 2 | 41.49/48.44 | 38.09/44.41 | 3.11/3.82 | 2.77/3.01 | 38.91/45.20 | 2.47/2.86 |
| New 2 | 37.07/39.72 | 34.25/36.17 | 2.34/2.50 | 2.90/4.62 | 34.88/37.31 | 2.55/3.17 |
| Old 3 | 87.19/102.89 | 78.64/91.36 | 8.39/12.17 | 4.63/5.10 | 80.21/94.52 | 3.21/3.57 |
| New 3 | 58.40/68.14 | 54.63/58.28 | 3.31/3.63 | 4.21/6.53 | 55.54/82.12 | 3.65/4.47 |
| Old 4 | 150.76/184.43 | 139.65/170.73 | 9.46/14.78 | 5.52/6.27 | 145.39/172.46 | 4.00/4.49 |
| New 4 | 83.73/91.47 | 79.10/85.05 | 4.16/4.41 | 5.20/8.18 | 80.45/142.10 | 4.77/6.44 |

Process peak RSS was 722,600 KiB before and 721,284
KiB after. Median four-cut construction and replay are
faster in this run. Writing the new files takes longer.
The initial timings overlapped a result audit and show
high tail variability.
An [isolated repeat](drill-frames/repeat.json.gz)
on the same eight four-cut histories gave 84.89/95.59 ms
forward, 5.32/5.88 ms reverse, 81.13/91.05 ms replay
and 4.65/5.52 ms STEP. The timing advantage on these
histories does not establish general scalability.

## Reproduction

See [versions, skip reasons and file digests](drill-frames/suites.json).
Use the drivers from this report commit. Build an old
checkout of `b8a6979c` with the same release command
and set `old` to its absolute `python` directory. Build
the candidate last. The checkout revision in each raw
record is separate from the extension digest. Early
runs used the native working tree before commit.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/recheck75
mkdir -p "$t"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so "$old"/dcad/*.so
cargo test --release --locked -p vcad-kernel-booleans --lib pipeline::bands
cargo test --release --locked -p vcad-kernel-booleans --test drill_order
python -m pytest -q tests/test_separated_drills.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests

for name in prefix paired crossings; do
  case $name in
    prefix) script=probe_drill_prefix ;;
    paired) script=compare_drill_captures ;;
    crossings) script=probe_drill_crossings ;;
  esac
  PYTHONPATH="$old" python "scripts/$script.py" "$t/old-$name.json"
  python "scripts/$script.py" "$t/$name.json"
done
for n in 24 48; do
  for mode in orders sweep draw; do
    python scripts/validate_drill_order.py "$t/$mode$n.json" --mode "$mode" --segments "$n"
  done
  python scripts/validate_drill_frames.py "$t/sample$n.json" --segments "$n"
done
python scripts/probe_four_drill_motion.py "$t/four.json"
python scripts/probe_drill_spin_normals.py "$t/normals.json"
python scripts/probe_drill_order.py "$t/owners.json"
python scripts/probe_separated_drills.py "$t/pairs.json"
python scripts/probe_drill_bands.py "$t/limits.json"
python scripts/inspect_drill_frames.py "$t/supports.json"
python scripts/time_drill_order.py "$t/time.json"
python scripts/time_drill_order.py "$t/repeat.json"
python scripts/check_drill_order.py docs/results/drill-order
python scripts/check_drill_frames.py "$t"
python scripts/check_drill_frames.py docs/results/drill-frames
```

An initial local compile required an explicit lifetime
on the iterator over additional drill pairs. The first
replay test expected a build error. The replay API
raises `DiffError` and the corrected test checks the
specific reason in both directions. All 11 focused
Python tests pass. The [Rust run](drill-frames/rust.log.gz)
passed 1,184 with four ignored and the existing
unreachable pattern warning in `seam_conformity.rs`.
The [Python run](drill-frames/python.log.gz) passed
441 with 13 optional joined-study and five GPU skips.
CUDA, renderer integration, proprietary kernel comparisons
and a general held-out evaluation remain unverified.
