# Stable triangles through a drill-radius edit

Round 67 tests `57c93780` and the intermediate version `85de2358`
against [round 66](cross-correspondence.md), checkpoint `b43f8974`.
The [acceptance criteria](../kernel-targets.md#diagonal-transitions-in-a-refined-strip)
distinguish a layout change inside a fixed sampling level from
a change in the number of samples.

## Where the old rule switched

Let p be the smallest angular interval on the locally refined
cylinder cap. The angle from the thinnest part of the wall to
the nearest tip of the opening normally ranges from 4p to 8p
within one level. The last version ordered triangles using a
reference tip at 5p in the lower half and 7p in the upper half.
At 6p this changed the diagonal without changing any underlying
B-rep connectivity. Of [96 signed edits](cross-correspondence/transitions.json.gz)
centered at that threshold, 48 changed the fresh layout.

A single 6p reference fixes the ordering across that level.
By itself it also makes some long triangles span more cap
intervals. On a smooth stock cylinder, sliding a vertex
tangentially contributes nothing to the normal volume rate.
On a triangle, that same velocity can have a component along
the triangle normal. Two [earlier placements](cross-diagonals/initial-placement.json.gz)
exceeded the 1% derivative error limit at 1.1324% and 1.0202%.
These are errors of the discrete volume derivative against an
independent continuous integral.

## Keep the boundary and refine the interior

The [guide](../../crates/vcad-kernel-geom/src/transverse.rs)
now uses 6p for the whole level, retaining the old fallback
if that reference drill would have nonpositive radius. The
partition still uses the opening envelope from round 66.
Only ordering uses the guide. The requested radii determine
every physical point, surface, trim and derivative.

The [tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
walks the ordered edges of the two rails. Each advance joins
a cap station and a trim station across the wall. Adjacent
triangles can share one new midpoint on this edge. The first
and last cross edges belong to neighboring faces and stay
intact, as do both rails. Splitting zero, one or two edges
of an original triangle produces one, two or three triangles.
An unsplit neighbor cannot leave a hanging vertex.

For endpoints A and B, take the midpoint of their axial heights
and the midpoint of their shorter angular interval. On the
stock cylinder this is equivalent to projecting the chord
midpoint back onto the cylinder along its radial direction.
It is also the midpoint of a straight segment in unrolled
cylinder coordinates, so it preserves the winding test there.

The [frozen plan](../../crates/vcad-kernel-tessellate/src/frozen.rs)
records both endpoints and the stock face. The midpoint must
belong to that face and have one verified drill station and
one cap vertex. The same topology, station and face checks
run on replay. After the primary nodes move, the signed angle
between radial vectors comes from the axis-oriented cross
product and dot product. Interpolate half that angle and half
the axial displacement. The position is uniquely determined
even if it travels farther than the usual nearest-point search
distance. Nonfinite results still fail. Ordinary circular
edge samples retain their original distance check and height.

The [native derivatives](../../crates/vcad-kernel-diff/src/rim.rs)
use this same expression with dual numbers for forward and
second-order motion. The adjoint sends the midpoint load to
the endpoints and cylinder axis before the primary nodes are
processed. The [Rust regression](../../crates/vcad-kernel-diff/tests/transverse_drill.rs)
checks both orders against angular and axial interpolation,
including the radial acceleration required on a cylinder.

## How much subdivision is needed

The intermediate version split every interior cross edge
on each graded stock strip. It passed both 128-placement
screens, with worst relative slope errors of 0.560% and
0.627%. But the [complete spin check](cross-diagonals/full-spin.json.gz)
found extra moving points in 2/32 meshes. In the 3.49 mm
offset case, spinning the drill moved its two seam vertices
and two new points attached to those seams. All 512 combined
gradient checks passed because the derivatives correctly
followed that extra motion.

The final version splits an edge only if its cap station
touches a locally bisected interval. A bisected interval is
at most half the width of the widest cap interval in the
strip. The existing 0.75 ratio test separates these two
sizes. This decision uses only the cap grid, so there is no
additional threshold in the moving tip angle at a fixed grid.
The quarter-scale regression independently counts the 476
original cap and trim vertices. Full subdivision added 362
interior vertices there. Local subdivision adds 220.

This is a rule for the tagged perpendicular through-drill on
a graded cylindrical stock. It does not guarantee a fixed
layout for arbitrary edits of the drill axis, reference seam,
stock discretization or intersecting features.

## Placement and slope checks

Each [placement screen](../../scripts/screen_cross_clearance.py)
uses a radius 5 mm stock, a radius 1.5 mm perpendicular tool,
two lateral signs and two drilling directions, azimuths from
−180° to 180° and log-uniform clearances from 0.0001 to
0.01 mm. The limits are 1% relative error on the signed
mesh volume derivative against the circumference integral
and 2% on centerline thickness. The following summaries
use the median, nearest-rank p95 and maximum. All meshes
must also be closed and oriented with analytical motion.

| Seed | Pass | Slope error %, median / p95 / max | Thickness error %, median / p95 / max | Median vertices |
| --- | ---: | ---: | ---: | ---: |
| [930416](cross-diagonals/placement.json.gz) | 128/128 | 0.252 / 0.479 / 0.690 | 0.517 / 1.239 / 1.424 | 706 |
| [714283](cross-diagonals/confirmation.json.gz) | 128/128 | 0.241 / 0.493 / 0.829 | 0.451 / 1.182 / 1.388 | 707 |
| [821056](cross-diagonals/independent.json.gz) | 128/128 | 0.270 / 0.473 / 0.626 | 0.466 / 1.214 / 1.482 | 768 |

The first two are regression sets. The third seed was specified
before running the fixed local candidate. It is an independent
development check of clearance and placement only. It does
not test STEP and edited motion on all 384 cases or establish
generalization to new stock and drill dimensions.

On the first two screens the previous rule had a median of
588 vertices per mesh. The full split used 964. Limiting the
new points to the refined cap intervals saves over a quarter
of those vertices, with some loss of slope accuracy compared
with full subdivision. At the 3.49 mm offset in the [spin
cohort](cross-diagonals/spin.json.gz), the mesh went from
556 to 898 to 636 vertices. Only the two seam points move
during spin on all 32 final meshes.

### Two previously failing placements

The [rechecks](cross-diagonals/outliers.json.gz) measure
the surface contribution by summing oriented triangle area
vectors dotted with mean vertex velocity. Units are mm²
for a radius in mm. Both resolutions yield the same rates.

| Case | Stock | Drill | Caps | Total | Integral | Relative error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 61 | −0.37262 | −58.86448 | 0 | −59.23710 | −58.92009 | 0.538% |
| 96 | −0.29685 | −58.86148 | 0 | −59.15833 | −58.91710 | 0.409% |

Stock flux is still nonzero. Its magnitude increased slightly
from the two-guide result in round 66. All triangles enter the
derivative. Both fresh and replayed volume stencils reproduce
the discrete rate within 1e−6. Direct STEP and both retained
exports for each case have valid shared boundaries.

## Editing through the former switch

At [four cap pitches and three azimuths](cross-diagonals/transitions.json.gz),
all 96 signed edits preserve the B-rep signature and the full
layout. The steps are ±5e−6, ±1e−6, ±5e−7 and ±2.5e−7 mm.
The largest difference between frozen and fresh positions
was 1.78e−15 mm and between split normals 4.45e−16.
The minimum measured orientation cosine was 0.99927 or
better. Maximum mesh slope error was 0.472%.

All 12 final two-step extrapolations passed against both
fresh builds and frozen replay. Across the 24 comparisons,
the maximum absolute residual was 2.89e−7 for vertex velocity,
2.35e−9 for weighted positions and 1.42e−10 for weighted
normals. Only 9 of 24 raw centered stencils at the original
two larger steps passed. As in the [secant analysis](cross-correspondence.md),
the stock chord varies as the square root of clearance near
tangency. The extrapolation uses both 5e−7 and 2.5e−7 mm
and leaves the two larger raw errors in the results.

## Regression results

- [Wall sweep](cross-diagonals/wall.json.gz) across 60 positive
  clearances and placements at two resolutions. All 180 STEP
  imports passed the shared edge, winding, support and volume
  checks. The independent OCCT cuts returned 60 valid solids,
  36 meeting the full comparison. All 36 exact-contact routes
  in dcad refused construction. The positive walls retained
  960/960 signed layouts with orientation and positions and
  normals within 1e−7. Maximum mesh slope error was 0.697%.
  All 120 extrapolations passed. Raw differences passed 72/240
  at the two largest steps. The measured maximum velocity
  error differed from predicted tip secant error by at most
  2.37e−7. The analytical trim velocity differed from the
  fixed-angle formula by at most 3.43e−11.
- [Scaled walls](cross-diagonals/scaled.json.gz) at quarter,
  half, double and quadruple scale. All 16 STEP imports and
  64 signed edits passed. All 128 edits in the [extended
  sweep](cross-diagonals/weighted.json.gz) retained layout,
  with 16/16 extrapolations and 0/32 original raw differences
  passing. Maximum relative mesh slope error was 0.317%.
- [Nearby clearances](cross-diagonals/neighbors.json.gz).
  Of 192 signed edits, 186 retained layout. Six changed the
  sample count. Replay rejected those plans and all six fresh
  meshes passed orientation and closure.
- [Original controls](cross-diagonals/cases.json.gz) and
  [cap alignment](cross-diagonals/aligned.json.gz) retained
  102/102 and 360/360 STEP passes respectively. Four coarse
  meshes for separated cutters remain outside the 1% volume
  criterion. The 24-sided inscribed cylinder alone has relative
  error `1 − sin(2π/24)/(2π/24)`, about 1.1384%. All 172
  blend and parallel-drill controls passed.
- [Combined motions](cross-diagonals/development.json.gz)
  and the [previously reserved cohort](cross-diagonals/reserved.json.gz)
  passed 512/512 gradient probes and 64/64 STEP imports.
  The largest of the seven gradient errors was below 4.94e−7.
  These are overlapping regression families. Their counts
  should not be summed into a total of distinct solids.

## Inclined drills

The next [development screen](cross-diagonals/oblique.json.gz)
covers full-span drills at 0°, ±5° and ±30° inclination β, lateral
offsets 0, 0.35 and −2.5 mm and both axis directions. All six
perpendicular controls built and passed direct STEP import and both
mesh resolutions. All 24 inclined drills returned an uncertified
cylinder intersection on all three routes. Independent Open CASCADE
cuts returned valid solids for 30/30.

The [driver](../../scripts/probe_oblique_drill.py) computes a
continuous reference without triangulation. For stock axis Z and
drill direction (cos β, 0, sin β), set
`w = (z − 8) cos β − x sin β`. The drill cross section in
(y, w) is a circle. The stock constrains (x, y) to its disk.
Neither finite cap clips the region in these tests. Changing
variables from z to w therefore scales the removed volume and
its radius derivative by 1/cos β compared with a perpendicular
drill at the same offset. The largest relative OCCT volume
difference was below 8e−11. This test measures one family of
fully spanning cuts. It leaves blind cuts and grazing angles open.

### Approaching perpendicular

A separate [tilt probe](cross-diagonals/tilt.json.gz) uses the
0.35 mm offset and a 48-segment request. At zero and ±1e−13
radians, direct and retained STEP both returned data. For
±1e−11, ±1e−9, ±1e−7 and ±5e−7 radians, both STEP paths
refused the trim, although mesh capture returned an oriented
result with 88 trim stations per branch. At ±5e−7 the maximum
residual to the intended drill reached 1.375e−6 mm. At ±2e−6,
the Boolean itself refused construction. This measures STEP
availability only at these angles. The [probe](../../scripts/probe_drill_tilt_limit.py)
checks mesh support separately from file generation.

The [intersection code](../../crates/vcad-kernel-booleans/src/ssi.rs)
accepts axis dot products up to 1e−6 for the perpendicular
formula. The [STEP reconstruction](../../crates/vcad-kernel-step/src/reconstruct/transverse.rs)
requires orthogonality within 1e−12 and checks both supports.
Keep the support tests in place. The [next milestone](../kernel-targets.md#inclined-through-drills-on-round-stock)
needs one construction valid through zero tilt.

### Proposed frame for both supports

For unit axes Z (stock) and D (drill), let μ = Z·D,
s = |Z×D|, X = (D − μZ)/s and Y = Z×X. Let O be the point
on the stock axis closest to the drill axis. The corresponding
tool-axis point is O + dY. For stock and drill radii R and r,
a full intersection branch at drill angle φ has coordinates

```text
y = d + r sin φ
x = ±sqrt((R − y)(R + y))
z = (r cos φ + μx) / s
p = O + x X + y Y + z Z
```

The stock constraint follows from x² + y² = R². Relative to
the tool, the orthogonal coordinates are y − d and sz − μx.
The formula assumes nonparallel axes, strict positive lateral
clearance and verified axial spans. Test both tool and stock
cap ranges before using this shortcut. Derive STEP tangents
and curvatures from the same branches. For material motion,
the drill angle uses the normalized projection of Z into the
plane perpendicular to D. Differentiate that moving frame as
well as both surfaces. The two special seam vertices still
follow the tool frame. This is a proposed construction awaiting
kernel and independent validation.

## Reproduction

Use the complete checkpoint for the scripts. The
[manifest](cross-diagonals/suites.json) records the native
commits, installed extension, toolchain, suite outcomes
and SHA-256 digests. Raw JSON is gzip-compressed without
file timestamps except for the timing runs. Run the audit
against the committed data or regenerate the complete
cohort in an empty output directory. Keep the same extension
loaded throughout each cohort. The Python drivers record
HEAD and the hash of the extension they actually import.

```sh
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/check_cross_diagonals.py docs/results/cross-diagonals
python scripts/check_cross_correspondence.py docs/results/cross-correspondence --placements
maturin develop --release --locked --uv
out=target/cross-diagonals
mkdir -p "$out"
python -m pytest -q tests/test_cross_motion.py
python scripts/probe_cross_spin.py "$out/spin.json"
python scripts/probe_oblique_drill.py "$out/oblique.json"
python scripts/probe_drill_tilt_limit.py "$out/tilt.json"
python scripts/screen_cross_clearance.py "$out/independent.json" --seed 821056
python scripts/validate_cross_correspondence.py "$out/transitions.json" --transitions
python scripts/validate_cross_correspondence.py "$out/weighted.json"
python scripts/validate_cross_correspondence.py "$out/neighbors.json" --neighbors
python scripts/screen_cross_clearance.py "$out/placement.json"
python scripts/screen_cross_clearance.py "$out/confirmation.json" --reserved
cp docs/results/cross-correspondence/{baseline,initial-placement}.json.gz "$out/"
python scripts/screen_cross_clearance.py "$out/outliers.json" --inspect "$out/initial-placement.json.gz"
python scripts/probe_cross_wall.py "$out/screen.json"
python scripts/validate_cross_wall.py "$out/wall.json"
python scripts/validate_cross_layout.py "$out/aligned.json"
python scripts/probe_cross_layout.py "$out/layout.json"
python scripts/probe_cross_scale.py "$out/scale.json"
python scripts/probe_cross_scale.py "$out/scaled.json" --thin
python scripts/probe_cross_drill_motion.py "$out/slope.json"
python scripts/validate_cross_drill.py "$out/cases.json"
python scripts/validate_cross_motion.py "$out/development.json"
python scripts/validate_cross_motion.py "$out/reserved.json" --reserved
python scripts/validate_blend_contact.py "$out/blend.json" --mode static
python scripts/validate_blend_contact.py "$out/blend-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard.json" --mode static
python scripts/validate_bore_web.py "$out/guard-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard-confirm.json" --mode static --confirm
python scripts/check_cross_diagonals.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_cross_motion.py "$out/time.json"
```

To reproduce the `full-*` files use the same drivers with
the extension built at `85de2358`. The `baseline` and
`initial-placement` inputs come from [round 66](cross-correspondence.md#reproduction).
For `spin-old` and `time-old` use the extension built at
`9c095a2d`. The comparison timings used the final working
tree for the scripts and loaded the respective archived
packages via `PYTHONPATH`. The extension hash identifies
the native code in those runs.

## CPU checks and cost

Default release Rust passed 1,173 tests with four ignored.
The default Python suite reported 391 passed, 18 skipped in 49.67s.
The [suite record](cross-diagonals/suites.json) lists the optional
joined-bore and CUDA/nvdiffrast skips. No GPU checks ran.

The [CPU run](cross-diagonals/time.json) used the same four seven-input
programs and settings as [round 66](cross-correspondence.md#cpu-checks-and-cost).
The AMD EPYC 9V74 host allowed four CPUs. Rayon used two threads,
with one each for OpenMP and OpenBLAS.
Each program had one warmup followed by ten timed calls at 48
segments and one height segment. Reverse includes the gradient of
the sum of mean squared positions and mean split normals. The
measurements are separate runs on the shared CPU host.

| Operation | Previous median ms | Median ms | p95 ms | Max ms |
| --- | ---: | ---: | ---: | ---: |
| Forward with capture | 17.96 | 17.90 | 23.43 | 34.83 |
| Reverse | 2.03 | 1.99 | 2.71 | 3.14 |
| Retained STEP | 1.81 | 1.80 | 2.26 | 2.58 |

Peak process RSS of 725,224 KiB includes the Python runtime,
PyTorch and CAD libraries. The measurements do not isolate kernel
allocation or establish a speed advantage.

Only the third program uses this refinement. Median time over ten calls
on that program isolates the affected case within this workload.

| Version | Vertices | Capture ms | Reverse ms | STEP ms | Process peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 556 | 19.56 | 2.19 | 1.98 | 724,948 |
| Full subdivision | 898 | 20.02 | 2.73 | 1.86 | 725,420 |
| Local subdivision | 636 | 20.20 | 2.23 | 1.94 | 725,224 |

Process peaks cover all four programs. See the [previous run](cross-diagonals/time-old.json)
and the [full subdivision run](cross-diagonals/time-full.json). The Rust suite also
emitted the existing unreachable-pattern warning in `seam_conformity`.
