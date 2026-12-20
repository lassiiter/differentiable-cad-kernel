# Stable stock strips for angular drilling edits

[Round 77](drill-angles.md) exposed a connectivity switch on
the last sampled pair of intersecting through holes. Two almost
equal diagonals in the cylindrical stock mesh traded places after
a 5 nm radius reduction. The same switch appeared in both orders
and at both tested circle settings. Replaying the original capture
at the new radius reproduced every position. A fresh capture
still changed eight triangles. That can invalidate any loss
indexed by triangles or normal corners.

The [v1.78 protocol](../kernel-targets.md#stock-strip-connectivity-during-angular-edits)
is `b77f8623`. It reserves the new seed 781307 before tuning.
Native candidate `feb4994c` was committed before running that
sample. The tests use the CPU build of dcad. The geometry is a
round bar with two through holes whose axes are perpendicular
to the bar. The tests include one and two mutual trim loops and
separated controls. All results below concern this domain.

## Remove the length comparison

The [strip tessellator](../../crates/vcad-kernel-tessellate/src/frozen/drill_rows.rs)
splits each triangle joining an opening to a stock rim into a
stack of quadrilaterals ending in a triangle. Sampling on each
shared edge follows a helix on the stock cylinder. Previously
we compared diagonal spans after every rebuild. A fixed bias
displaced the decision boundary. Any position close to that
boundary could still switch.

The new split alternates the direction each time we move
one station toward the apex. Its starting orientation depends
only on whether the base is on the opening or on the cap. We
pair the quadrilaterals so the two directions occur equally
often. Round the requested number of intervals up to odd.
Thus settings 2 and 3 both use three intervals, and 4 and 5
use five. The one-row path is unchanged. The guard against
folded triangles and unpaired edges remains active. A change
of parent triangles or loss of a valid strip can still change
the mesh.

In the [original 48 edits](drill-stations/trace.json.gz) all
48 retain their layout, up from 40. The [old](drill-stations/before.json.gz)
and [new](drill-stations/after.json.gz) sweeps use both orders at
48 segments and the default two height rows. There are 21
steps from zero through 10 nm per direction and order. For
mixed directions the step scales all seven coefficients in
their original units.

| Edit | First old change | Stable before | Stable after |
| --- | ---: | ---: | ---: |
| First radius | 1.5 nm | 6/42 | 42/42 |
| Mixed | 4 × 10⁻⁶ | 16/42 | 42/42 |

Both builds preserved the B-rep signature and exactly reproduced
all positions on those steps. The [regression test](../../tests/test_crossing_drills.py)
checks both layouts and triangle indices on fresh captures.

## Angular volume derivatives

The [sweep](drill-stations/sweep.json.gz) measures the gradient
of signed mesh volume at 48 circle segments. For 61 integer
angles from 60° through 120° and three axial separations,
compare against the independent continuous slope
−V_overlap cot θ × π/180. The gate is absolute error below
0.001 mm³/degree. Reported errors are in the same units.

| Setting | Passes before | Passes after | Median after | p95 after | Maximum after |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 69/183 | 69/183 | 0.001511 | 0.005334 | 0.006625 |
| 2 | 171/183 | 183/183 | 0.000197 | 0.000732 | 0.000986 |
| 4 | 183/183 | 183/183 | 0.000076 | 0.000271 | 0.000362 |

The default worst case is close to the threshold. The 183
cases are development evidence. One row retains 114 misses.

## Differentiating a helical station

For a fraction f between two points a and b on the same
cylinder, the station q has the transverse radius of a.
Its short-arc azimuth and its axial coordinate interpolate
with weights 1−f and f. The [pullback](../../crates/vcad-kernel-diff/src/rim.rs)
uses those weights on the angular and axial components and
sends the radius component to a. Translating or rotating
the axis together with both endpoints moves q rigidly.
Subtracting both endpoint contributions from this rigid
motion yields the wall cotangent. Rotations fix the wall
center.

This replaces twelve local forward evaluations per helical
station. A [unit test](drill-stations/unit.log.gz) checks
each direction on a displaced and tilted cylinder at six
relative angles and three interpolation fractions. The
[intermediate build](drill-stations/pilot.json.gz) has the
new mesh and the previous dual-number transpose. All 549
mesh summaries agree with the final candidate. The largest
absolute change in angular rate is 4.97 × 10⁻¹⁶ mm³/degree.

## Testing independent placements

For every order the geometry check compares a separate OCCT
construction to the independent section integral, then imports
the direct STEP file and both retained STEP files. Each import
must have one valid solid, the expected surface types, the right
number of seams, an accurate volume and edge samples on their
supporting surfaces. Each capture must also have an oriented,
closed mesh and native derivative seeding.

| Geometry | Orders | STEP imports | Largest relative STEP volume error | Largest edge residual |
| --- | ---: | ---: | ---: | ---: |
| [Development](drill-stations/static.json.gz) | 30 | 90 | 4.16e−12 | 3.06e−10 mm |
| [Previous draw](drill-stations/draw.json.gz) | 16 | 48 | 3.94e−12 | 3.23e−10 mm |
| [New draw](drill-stations/reserved.json.gz) | 16 | 48 | 3.33e−12 | 3.24e−10 mm |
| [Clearance screen](drill-stations/limit.json.gz) | 36 | 108 | 4.16e−12 | 3.06e−10 mm |

The clearance screen from 27° through 153° tests static
geometry only. The two independent draws vary both radii,
both cutter spins, axial separation and the second azimuth.
Each has four two-ring and four single-loop placements in
both orders. Each direction is tested using fresh and frozen
differences at two step sizes with both signs. The position
and normal loss contractions, per-vertex velocities, material
constraints on moving intersections and forward versus reverse
agreement are checked separately.

| Two rows | Previous draw | New draw |
| --- | ---: | ---: |
| Motion passes | 512/512 | 512/512 |
| Maximum angle error in mm³/degree | 0.000312 | 0.000225 |
| Maximum relative radius slope error | 0.211% | 0.225% |
| Largest material residual | 4.82e−14 | 4.52e−14 |
| Largest fresh velocity error | 2.69e−8 | 1.43e−8 |
| Largest fresh normal contraction error | 6.46e−11 | 5.71e−11 |
| Largest position adjoint error | 3.47e−17 | 3.13e−17 |

See the previous draw at [24](drill-stations/sample24.json.gz)
and [48](drill-stations/sample48.json.gz) segments and the new
draw at [24](drill-stations/reserved24.json.gz) and
[48](drill-stations/reserved48.json.gz). Seed 781307 is now
regression data. This study leaves stock wall clipping, contacts,
second derivatives and more general Boolean histories open.

## Protected programs

- Development motion passed 960/960 directions at
  [24](drill-stations/motion24.json.gz) and
  [48](drill-stations/motion48.json.gz) segments. The
  largest angle error was 0.000548 mm³/degree.
- Four rows passed 512/512 checks on the previous draw
  at [24](drill-stations/fine24.json.gz) and
  [48](drill-stations/fine48.json.gz) segments. Peak angle
  error fell from 0.000299 to 0.000111 mm³/degree.
- At one row [112 paired histories](drill-stations/paired.json.gz)
  and [66 boundary cases](drill-stations/limits.json.gz) still
  match the archived results. Twelve boundary refusals remain.
- At two rows [128 separated histories](drill-stations/orders.json.gz)
  passed all 256 direct and retained STEP imports and all 472
  radius slopes. The worst relative slope error was 0.142%.

The [Rust suite](drill-stations/rust.log.gz) passed 1,187
tests with four ignored. The [Python suite](drill-stations/python.log.gz)
passed 487 with 18 skips. Thirteen require the optional
joined-bore build and five require CUDA and nvdiffrast.
All 46 [focused tests](drill-stations/focused.log.gz) passed.
No GPU, renderer or commercial comparison was run.

The [four-hole run](drill-stations/four.json.gz) passed all
336 directions and 672 signed edits. The maximum velocity
error against a fresh build was 1.07 × 10⁻⁸.

## Cost on CPU

Compare the [previous release](drill-stations/old-time.json.gz),
[paired mesh with the old transpose](drill-stations/inter-time.json.gz)
and final code with [one](drill-stations/time1.json.gz),
[two](drill-stations/time2.json.gz) and [four](drill-stations/time4.json.gz)
requested height rows. Use 48 circle segments, ten separated
orders, four perpendicular overlaps and sixteen oblique overlaps.
Each program warms up once before five measured repetitions.
Times are medians in milliseconds. Forward includes construction
and capture. Reverse differentiates the sum of the mean squared
vertex coordinates and mean normal components. Replay evaluates
the retained capture without an edit. STEP measures serialization
from the retained solid. The first process overlapped briefly with
the geometry audit during startup. The remaining timing jobs ran
one at a time.

| Placement | Build | Vertices | Forward | Capture | Reverse | Replay | STEP |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Separated | Previous 2 | 1,198 | 36.31 | 2.65 | 4.04 | 34.15 | 2.63 |
| Separated | Paired 2 with dual bases | 1,614 | 36.63 | 2.88 | 4.96 | 34.31 | 2.64 |
| Separated | New 1 | 782 | 35.63 | 2.39 | 2.87 | 33.60 | 2.62 |
| Separated | New 2 | 1,614 | 36.70 | 2.88 | 3.81 | 34.44 | 2.61 |
| Separated | New 4 | 2,446 | 35.76 | 3.16 | 4.66 | 34.19 | 2.56 |
| Perpendicular | Previous 2 | 1,193 | 44.43 | 2.71 | 3.73 | 42.43 | 3.53 |
| Perpendicular | Paired 2 with dual bases | 1,609 | 44.59 | 2.87 | 4.60 | 43.44 | 3.48 |
| Perpendicular | New 1 | 777 | 44.26 | 2.42 | 2.61 | 42.13 | 3.54 |
| Perpendicular | New 2 | 1,609 | 44.74 | 2.83 | 3.57 | 42.55 | 3.45 |
| Perpendicular | New 4 | 2,441 | 43.92 | 3.18 | 4.40 | 41.86 | 3.40 |
| Oblique | Previous 2 | 1,193 | 46.10 | 2.71 | 3.82 | 44.06 | 3.52 |
| Oblique | Paired 2 with dual bases | 1,609 | 45.10 | 2.85 | 4.64 | 43.66 | 3.45 |
| Oblique | New 1 | 777 | 44.88 | 2.36 | 2.58 | 43.24 | 3.44 |
| Oblique | New 2 | 1,609 | 46.44 | 2.84 | 3.61 | 43.77 | 3.45 |
| Oblique | New 4 | 2,441 | 44.70 | 3.17 | 4.38 | 43.24 | 3.44 |

The new default adds 416 vertices to each of these meshes,
a 35% increase over the previous default. Comparing the two
implementations on the same paired mesh, the direct pullback
reduces median reverse time by 22–23%. Relative to the prior
release with fewer vertices, reverse time falls 4–6% and
forward changes by at most 1.1%. Capture increases by up to
9%. These are local medians on one CPU instance. They do not
establish a portable speedup. At one row the mesh still costs
less to differentiate and misses most of the angular targets.
Process peak RSS including Python and imports was 718,724–721,720 KiB.

## Helical sweeps can intersect themselves

A separate [screen](drill-stations/clearance.json.gz) checked the
[global self-intersection gap](occt_inner/helix/README.md) on the
same build. This concerns `sweep_helix`, independently of the
helical interpolation of vertices in the drilling study.

A swept disk must clear its neighbors as well as the local
center of curvature. The [probe](../../scripts/probe_helix_clearance.py)
intersects two normal planes on the helix. Project their chord
midpoint onto the line of intersection and compare both distances
to the disk radius. For these low-pitch examples we search
separations from half a turn to the lesser of one turn and the
total sweep. A negative margin gives a witness shared by the
two disks. The largest plane residual was below 10⁻¹⁵ mm.
The search alone cannot certify a general helix.

**All 12 built and exported. Eight intersect themselves.** Each
STEP file imported as one solid passing OCCT `isValid()`. The
separate `BOPAlgo_ArgumentAnalyzer` self-intersection test
reported `BOPAlgo_SelfIntersect` for exactly the eight negative
margins and completed without errors. Use this second test on
accepted solids in follow-up evaluations.

| Height, mm | Turns | Disk clearance, mm | OCCT self-intersection |
| ---: | ---: | ---: | --- |
| 3 | 2 | −0.250334 | Yes |
| 4 | 2 | −0.000791 | Yes |
| 4.002 | 2 | −0.000292 | Yes |
| 4.004 | 2 | +0.000207 | No |
| 12 | 2 | +1.978840 | No |
| 1.5 | 0.999 | +0.147921 | No |
| 1.5 | 0.99905 | −0.101762 | Yes |
| 1.5 | 0.9995 | −0.249959 | Yes |
| 1.5 | 1 | −0.250334 | Yes |

All examples use a path radius of 8 mm and a 1 mm disk.
Reversing height or winding separately in the 3 mm case
still intersects. Reversing both for 12 mm stays clear.
The compatibility pitch parameter is fixed at 6 mm. Height
and turns set the actual path. With 4.002 mm rise over two
turns, the axial spacing exceeds the diameter but the nearest
normal disks still overlap. Almost-complete turns also require
a finite endpoint check.

### Proposed geometric test

For a circular helix normalize lengths by the path radius R
and rotate the two section centers to angles ±u around the
z axis. Write k = (height / (2π turns R))². With nonzero
pitch, the two normal planes meet the x axis at −k u/sin u.
Symmetry makes this point equidistant from both centers. Along
the intersection line the maximum of the two squared distances
is a convex even function, so its minimum occurs there. The
squared common disk radius needed for contact is

`F(u) = (1 + k u cot u)² + k (1 + k) u²`.

The zero limit is the squared local radius of curvature.
For u above π, either u cot u exceeds 1 or the same value of
u cot u occurs on (0, π) with a smaller second term. The
normal planes are parallel and distinct at positive multiples
of π. Thus it suffices to minimize through the smaller of π
and half the total angular span. On (0, π) the derivative
has the sign of `sin u cos u + k u`. Check the finite end
and the larger stationary root if it exists inside the sweep.
When stationary, the chord is normal to both tangents and
the required radius is half its length. Treat zero height,
the straight limit, roundoff and the spline approximation
separately. This is a candidate test for the smooth family.
The baseline above still emits the eight invalid solids.

## Reproduction

Use the scripts from this report with three release builds.
`old` is the absolute path of the `python` directory of a
checkout at `f87959c3`. For `inter` use a second copy of
`f87959c3` with only
`crates/vcad-kernel-tessellate/src/frozen/drill_rows.rs`
from `feb4994c`. Build both first. Use the current checkout
last, with native code from `feb4994c`. Each build uses the
same maturin command. Run timings serially without other
compute jobs. The [manifest](drill-stations/suites.json)
records the extension digests separately from checkout HEAD,
toolchain and suite counts. The [audit](drill-stations/audit.log.gz)
recomputes the gates from the compressed results.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/recheck78
mkdir -p "$t"
maturin develop --release --locked --uv
sha256sum "$old"/dcad/*.so "$inter"/dcad/*.so python/dcad/*.so
cargo test --release --locked -p vcad-kernel-diff --lib helical_transpose
python -m pytest -q tests/test_crossing_drills.py
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests

PYTHONPATH="$old" python scripts/trace_drill_diagonals.py "$t/before.json" --sweep
PYTHONPATH="$inter" python scripts/probe_angular_bias.py "$t/pilot.json"
python scripts/trace_drill_diagonals.py "$t/trace.json"
python scripts/trace_drill_diagonals.py "$t/after.json" --sweep
python scripts/probe_angular_bias.py "$t/sweep.json"
python scripts/probe_drill_crossings.py "$t/static.json" --study angles --height-rows 2
python scripts/probe_drill_crossings.py "$t/draw.json" --study sample --height-rows 2
python scripts/probe_drill_crossings.py "$t/reserved.json" --study sample --angle-seed 781307 --height-rows 2
python scripts/probe_drill_crossings.py "$t/limit.json" --limit --height-rows 2
for n in 24 48; do
  python scripts/probe_crossing_motion.py "$t/motion$n.json" --angles --segments "$n" --height-rows 2
  python scripts/probe_crossing_motion.py "$t/sample$n.json" --angles --sample --segments "$n" --height-rows 2
  python scripts/probe_crossing_motion.py "$t/reserved$n.json" --angles --sample --angle-seed 781307 --segments "$n" --height-rows 2
  python scripts/probe_crossing_motion.py "$t/fine$n.json" --angles --sample --segments "$n" --height-rows 4
done
python scripts/compare_drill_captures.py "$t/paired.json"
python scripts/probe_drill_bands.py "$t/limits.json"
python scripts/validate_drill_order.py "$t/orders.json" --height-rows 2
python scripts/probe_four_drill_motion.py "$t/four.json" --height-rows 2
python scripts/probe_helix_clearance.py "$t/clearance.json"

PYTHONPATH="$old" python scripts/probe_crossing_motion.py "$t/old-time.json" --angles --height-rows 2 --time
PYTHONPATH="$inter" python scripts/probe_crossing_motion.py "$t/inter-time.json" --angles --height-rows 2 --time
for n in 1 2 4; do
  python scripts/probe_crossing_motion.py "$t/time$n.json" --angles --height-rows "$n" --time
done
python scripts/check_drill_stations.py "$t"
python scripts/check_drill_stations.py docs/results/drill-stations
python scripts/check_drill_angles.py docs/results/drill-angles
```
