# Box edge treatment screen

A 12 × 10 × 8 mm rectangular stock exposes two distinct risks.
The initial selective chamfer exporter divided each planar bevel into
1,536 faces. Two nominally valid solids failed during
gradient evaluation. The [selective repair](#selective-chamfers-with-native-derivatives) resolves both. The [all-edge repair](#all-edge-box-chamfers-with-native-motion)
recovers a large valid cut and checks the local stock limits.

## Independent references

At `56b7eb2b`, select the vertical edge nearest (0, 0, 4),
all four vertical edges or all twelve edges. For both fillets
and chamfers try 0.25, 1.25 and 3.9 mm. Match CadQuery's edge
counts before blending. Each OpenCASCADE reference must be one
valid solid. Check volume changes with central differences at
1e-4 and 1e-5 mm. The [screen](../../scripts/probe_box_blends.py)
also checks an independent formula for all but the all-edge
chamfer, where the corner convention matters.

For k vertical edges remove k × height × size² times 1/2 for
a chamfer or (1 − π/4) for a fillet. The fully rounded box
is the sum of the inset core, six face slabs, twelve quarter
cylinders and eight spherical octants. Complex-step evaluation
gives the slopes. On these 15 cases the two OCCT slopes
agree with the analytic slopes to 1e-6 relative. The remaining
three compare the OCCT slopes with one another.

The [raw results](box-blends/before.json) separate STEP, mesh,
seeding and continuous volume derivative error. STEP requires a
valid single solid within 1e-6 relative volume and 1e-5 mm
centroid distance. The screen requires positive closed meshes
before and after rounding positions and relative volume and
slope errors below 1% at 48 segments. Passing that screen
does not certify the feature topology or its derivatives.

| Operation | STEP | Faces per successful STEP vs OCCT | 24-segment mesh and slope | 48-segment mesh and slope |
| --- | ---: | ---: | ---: | ---: |
| One fillet | 3/3 | 7 vs 7 | 3/3 | 3/3 |
| Four fillets | 3/3 | 10 vs 10 | 3/3 | 3/3 |
| All fillets | 3/3 | 26 vs 26 | 0/3 | 2/3 |
| One chamfer | 3/3 | 1,542 vs 7 | 3/3 | 3/3 |
| Four chamfers | 3/3 | 6,150 vs 10 | 1/3 | 1/3 |
| All chamfers | 2/3 | 26 vs 26 | 2/3 | 2/3 |

All 30 successful differentiation calls used a local numerical
probe. At 0.25 mm on all edges the fillet derivative error fell
from 4.11% to 1.03% with refinement. At 3.9 mm the coarse mesh volume also missed by 1.64%.
The STEP mass for the 0.25 mm fillet agrees to
better than 1e-12 relative for that shape. Separate discretization
error from the seeding mechanism in further testing.

## Failure isolation

- The [general blend loft](../../crates/vcad-kernel-fillet/src/blend_loft.rs)
  samples 32 profile intervals and 24 axial intervals. Two
  triangles per cell explain the observed face count exactly.
  A straight constant chamfer between planes needs one plane.
- The [unseeded captures](box-blends/steps-before.json)
  on four vertical edges pass at all three nominal sizes. The
  +1e-6 mm sample fails at 1.25 mm. Both ±1e-6 mm samples fail
  at 3.9 mm. All four of the corresponding ±5e-6 mm samples
  pass. The failing dimensions match the default local probes
  in the two gradient failures. The generic error does not
  identify the failing validation predicate.
- For all twelve edges at 3.9 mm even the nominal build fails.
  OCCT retains 363.768 of 960 mm³. The current
  [blend validator](../../crates/vcad-kernel/src/lib.rs)
  requires at least half the input volume. Even a geometrically
  correct result would fail that condition. This observation
  alone cannot certify dcad's rejected result. Check the
  geometry and topology directly before changing any guard.

For the next selective chamfer study require one planar face per
bevel, native derivatives, unchanged incidence over small edits,
valid edited STEP and agreement with the moving analytic planes.
Include unequal box sides, rigid transformations, all three axes,
selected end edges, near limits and explicit over-cut refusals.
Keep all-edge size checks and curved fillet work distinct.

## Reproduction

Use the [CPU setup](../../README.md#cpu-quick-start) and the
checkpoint scripts on `56b7eb2b`. Both screening commands return
status 1 on that kernel. Preserve the failures.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
mkdir -p target/review-blends
python scripts/probe_box_blends.py target/review-blends/before.json || test $? = 1
python scripts/probe_chamfer_steps.py target/review-blends/steps-before.json || test $? = 1
```

Audit the archive with
`python scripts/check_box_blends.py docs/results/box-blends`.

## Three-axis selective chamfer baseline

The [expanded protocol](../kernel-targets.md#selective-planar-chamfers)
at kernel `471177a2` selects each edge individually and all four
parallel edges in turn along X, Y and Z. Repeat each selection
at all three sizes. The model now exposes all three lengths,
setback, two rotations and three translations as nine independent
parameters. The two rotations and translation precede the chamfer.
The selected point or direction stays fixed in world coordinates
during local edits. The separate one-parameter screen above has a
different graph and fewer ways for a nearby probe to fail.

[All 45 reference shapes and their 45 edits](box-blends/selection-before.json)
agreed with the predicted vertices, mass properties, edges and
face counts. OCCT applied the bevel in the original box frame
before placing the part. The dcad exports all reimported as one
valid solid with matching volume and centroid. None used the
minimal planar representation.

| Selection | Exports | Expected faces | Observed faces | Median STEP bytes |
| --- | ---: | ---: | ---: | ---: |
| One edge | 72 | 7 | 1,542 | 1,880,536 |
| Parallel set | 18 | 10 | 6,150 | 7,617,294 |

The vertex check compares both sets of vertices in both directions.
Extra vertices on planar faces can fail that test even if they lie
on the intended surface. This is a check on the construction.
It is not a Hausdorff distance between the two solid boundaries.

Only 10/45 programs returned volume derivatives at both settings.
Those 20 calls met the accuracy thresholds with nine local probes
each. The other 70 calls returned a blend geometry error.
Across all 90 calls, none provided the requested native coverage.
The [generator](../../scripts/validate_selective_chamfers.py)
keeps seed 593821 for an independent trial after implementation.

### Limit behavior

The [25 controls](box-blends/limits-before.json) exercise sizes
outside the regular domain and a direction that selects no edges.
Both capture and STEP refused 18/25. In five cases the requested
setback consumes an entire adjacent edge. The exported solids
failed OCCT validity. The other two acceptances were single
bevels of 8.001 mm along X or Y on the 8 mm high stock.
Both showed a **0.001 mm extension beyond the stock**
in the capture and imported STEP vertices. Both imported solids
passed OCCT validity, so checking validity alone misses the
material outside the stock.

An ordinary subtractive bevel should stay inside the stock. At
edge collapse the support set changes. Decline those queries
explicitly until a dedicated transition rule is available.
Preserve the strict refusal of unsupported inputs and avoid
silently applying a subset. Separate this from the independent
all-edge size guard described earlier.

```bash
d=target/review-blends
mkdir -p "$d"
python scripts/validate_selective_chamfers.py "$d/selection-before.json" || test $? = 1
python scripts/probe_chamfer_limits.py "$d/limits-before.json" || test $? = 1
python scripts/check_selective_chamfers.py "$d" --baseline
```

Audit the saved baseline with
`python scripts/check_selective_chamfers.py docs/results/box-blends --baseline`.

## Selective chamfers with native derivatives

Round 39 covers constant, equal-distance chamfers on one straight
box edge or four parallel edges. The [protocol](../kernel-targets.md#selective-planar-chamfers)
was committed at `0ebd1e8c`. The development cases span all three
axes and three setbacks. We committed the final candidate `4f62dfe5`
before drawing the 30 additional programs with seed 593821. Both
sets are now regression data.

| Measure | Original 45 | Repaired 45 | Additional 30 |
| --- | ---: | ---: | ---: |
| Valid STEP with correct volume and centroid | 90/90 | 90/90 | 60/60 |
| STEP with expected faces, edges and vertices | 0/90 | 90/90 | 60/60 |
| Accurate nine-parameter volume gradients | 20/90 | 90/90 | 60/60 |
| Gradients using only analytic seeds | 0/90 | 90/90 | 60/60 |
| Median STEP bytes for one bevel | 1,880,536 | 11,616 | 11,749.5 |
| Median STEP bytes for four bevels | 7,617,294 | 17,344 | 17,546.5 |

The [regular](box-blends/selection.json) and [additional](box-blends/selection-reserved.json)
reports include the nominal and edited STEP files' measurements,
independent OCCT rebuilds via CadQuery 2.8.0 and analytic predictions.
Worst reimport vertex error was 1.30e-14 mm, centroid error below
1.10e-14 mm and relative volume error below 4.45e-16. All
[25 invalid inputs](box-blends/limits.json) now fail both capture
and export, up from 18. The [new constructor](../../crates/vcad-kernel-fillet/src/box_chamfer.rs)
checks a rectangular solid and the full selected set before constructing
any faces. It deducts the setback once per cut endpoint from each
transverse edge. Both sides of a cut share stations identified by
original corner and surviving wall. Each bevel gets a single plane.
A selection sharing corners is outside this construction. Whole-box
chamfers are a separate operation.

### Motion and correspondence

With the geometric repair alone (`99f23480`), all 90 development
gradients were accurate but required 810 local probes. The
[plane derivative](../../crates/dcad-core/src/seed/chamfer.rs)
uses both supporting walls of each bevel. For outward normals a
and b and wall origins A and B, the plane satisfies
`a·(P−A) + b·(P−B) + d = 0`. Its normal speed is the sum of the
two support normal speeds at P minus the setback rate, divided
by √2. Its normal rate follows by differentiating (a+b)/√2.
We check the six copied planes, support adjacency, orientation
of their normals and plane offset. Only rigidly placed boxes
with fixed hints and stable selections use this path. Moving
hints, ties and angular boundaries retain the existing probe
path. No smoothness guarantee applies across selection changes.

The [first analytical run](box-blends/motion-fan.json) used
the source committed as `b84fce6a`. Its header records the parent
`99f23480` because the run preceded the commit. Of 3,240 signed
edits, 130 changed layout and 52 changed positions by index,
by as much as 12.000005 mm. All 130 preserved the topology
signature. Ranking equivalent corners by adjacent edge lengths
could move the first triangle on either octagonal cap. Now convex
equiangular octagons use loop order with the same winding, area
and sliver checks. The two [cap tests](../../tests/test_selective_chamfers.py)
failed on both square and rectangular stock before that change.

All 5,400 signed edits in the [development](box-blends/motion.json)
and [reserved](box-blends/motion-reserved.json) runs preserved
layout, exact fresh versus replay buffers for positions and normals,
directed incidence and positive orientation after rounding positions
to f32. These tests cover both 24 and 48 segments and ±1e-6 and
±5e-6 changes of every dimension, setback, two angles in degrees
and translation. Worst absolute velocity discrepancy across the
2,700 central differences was 4.87e-9. Position and normal reverse
discrepancies were below 1.08e-9 and 3.64e-11, respectively. The
largest scaled volume gradient error was 1.57e-13 or less.

The [original screen repeated](box-blends/after.json) passes all
six selective chamfers at both resolutions, including [all 30
unseeded samples](box-blends/steps-after.json). The all-edge
3.9 mm chamfer and 0.25 mm fillet still fail their respective
checks. Exact JSON equality first failed for three four-fillet
controls. Repeating the [baseline binary](box-blends/baseline-repeat.json)
and [candidate](box-blends/candidate-repeat.json) found variation
also within one build. The maximum observed difference in the
control comparison and candidate rerun was 2.28e-13 or less.
The checker allows less than 1e-12 absolute on floating-point
fields and still requires exact discrete outcomes. The selective
chamfer gates are unchanged.

### Cost and suites

These are warm medians in milliseconds for a single CPU process
on the six one-parameter vertical controls at 48 segments. For
each size discard the first of four trials. Ranges span the
three medians where available. Replay uses a −1e-6 mm edit.
Reverse uses a separate capture with random position and normal
weights. The timings include the Python binding call. There is
no optimizer or renderer in this measurement.

| Stage | One before | One after | Four before | Four after |
| --- | ---: | ---: | ---: | ---: |
| STEP bytes generation | 17.54–18.45 | 0.166–0.175 | 91.00–98.65 | 0.225–0.267 |
| Capture | 9.20–10.24 | 0.110–0.167 | 53.16–56.95 | 0.137–0.140 |
| Reverse | 73.73–77.14 | 0.039–0.040 | 1,013.18 at 0.25 mm | 0.051–0.055 |
| Position replay | 4.46–5.18 | 0.054–0.056 | 25.87–27.72 | 0.074–0.075 |
| Normal replay | 4.90–5.19 | 0.055–0.057 | 27.97–28.81 | 0.076–0.078 |

On four edges the old reverse failed at 1.25 and 3.9 mm.
The old replay failed at 3.9 mm. No failure is counted as a
successful timing. Mesh vertices fell from 831 to 10 for one
edge and 3,300 to 16 for four at 0.25 mm. Process peak RSS
including Python and imported libraries went from 787,176 to
672,384 KiB for the STEP, capture and reverse run. These short
separate runs establish a change in cost on the tested cases.
They do not measure scaling on arbitrary solids. See [before](box-blends/selection-cost-before.json),
[after](box-blends/selection-cost.json), [replay before](box-blends/replay-cost-before.json)
and [replay after](box-blends/replay-cost.json).

The release suite passed 1,157 Rust tests with four ignored
and 288 Python tests with five CUDA and nvdiffrast skips. Of
the initial ten focused tests nine failed on the baseline.
All twelve final tests passed.

## All-edge chamfer baseline

On `4f62dfe5`, the [all-edge screen](box-blends/all-before.json)
tests a triangular bevel at every corner. Split the stock into an
inset core with sides a, b, c, six face slabs of thickness d,
twelve right triangular prisms and eight corner tetrahedra.
The retained volume is
`abc + 2d(ab+bc+ca) + 2d²(a+b+c) + 8d³/6`. With original
lengths x, y, z this simplifies to
`xyz − 2d²(x+y+z) + 16d³/3`. This explains the 363.768 mm³
reference at 3.9 mm. It also predicts all 36 independently
constructed nominal and edited OCCT solids within the selective
study tolerances, including all 24 expected vertices per solid.

- Of 18 valid programs, four were refused on both the nominal
  and edited dimensions. They use 48.75% of the shortest edge
  on a 12 × 10 × 8 mm box and a 10 mm cube in two poses.
  The generic lower volume bound rules out their expected
  volumes. This does not prove the raw output is safe.
- The other 14 programs passed the 28 STEP checks and 28
  volume gradients at two resolutions. Every gradient used
  nine local probes. None passed the native gate.
- Ten of 12 collapse and overcut controls were rejected.
  Cases 28 and 29 use 20 × 8 × 6 mm stock rotated 23° about X
  then −31° about Z and translated by (2, −7, 4) mm.
  At d = 3 mm the captured mesh is closed and has the predicted
  limiting volume of 492 mm³, but OCCT rejects the imported
  solid as invalid. At d = 3.00075 mm the STEP solid passes
  OCCT validity but the mesh fails directed edge incidence.
  The corresponding unrotated cuts were rejected. A world-axis
  bounding box overestimates the thickness after rotation.
  The [next protocol](../kernel-targets.md#all-edge-box-chamfers)
  requires local edge constraints and a geometry check before
  relaxing the volume guard.

## Round 39 reproduction

Use the latest checkpoint scripts in a fresh results directory.
The [suite metadata](box-blends/suites.json) records binary
identities. The [geometry-only run](box-blends/planes.json)
and the first analytical run record their working tree parents.
The script revision field is the checkout at invocation. For
the baseline repeat and replay timing, the earlier binary
loaded from PYTHONPATH is identified by its hash. Python
authoring code did not change. Rebuild at `471177a2` or
`0ebd1e8c` to recover the baseline, `99f23480` for the planar
geometry and `b84fce6a` for the first analytical run.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=target/review-bevel
mkdir -p "$d"
# On the baseline build, with the checkpoint scripts available
python scripts/validate_selective_chamfers.py "$d/selection-before.json" || test $? = 1
python scripts/probe_chamfer_limits.py "$d/limits-before.json" || test $? = 1
python scripts/profile_selective_chamfers.py "$d/selection-cost-before.json"
python scripts/profile_selective_chamfers.py "$d/replay-cost-before.json" --replay-only
python scripts/probe_box_blends.py "$d/baseline-repeat.json" || test $? = 1
# On 99f23480
python scripts/validate_selective_chamfers.py "$d/planes.json" || test $? = 1
# On b84fce6a
python scripts/validate_selective_chamfers.py "$d/motion-fan.json" --mode motion || test $? = 1
# On 4f62dfe5
maturin develop --release --locked --uv
python -m pytest -q tests/test_selective_chamfers.py
python scripts/probe_chamfer_limits.py "$d/limits.json"
python scripts/validate_selective_chamfers.py "$d/selection.json"
python scripts/validate_selective_chamfers.py "$d/selection-reserved.json" --reserved
python scripts/validate_selective_chamfers.py "$d/motion.json" --mode motion
python scripts/validate_selective_chamfers.py "$d/motion-reserved.json" --mode motion --reserved
python scripts/profile_selective_chamfers.py "$d/selection-cost.json"
python scripts/profile_selective_chamfers.py "$d/replay-cost.json" --replay-only
python scripts/probe_chamfer_steps.py "$d/steps-after.json" || test $? = 1
python scripts/probe_box_blends.py "$d/after.json" || test $? = 1
python scripts/probe_box_blends.py "$d/candidate-repeat.json" || test $? = 1
python scripts/probe_all_chamfers.py "$d/all-before.json" || test $? = 1
cp docs/results/box-blends/{before,steps-before}.json "$d/"
python scripts/check_selective_chamfers.py "$d" --baseline
python scripts/check_selective_chamfers.py "$d"
python scripts/check_all_chamfers.py "$d/all-before.json"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

To audit the published measurements directly, set `d=docs/results/box-blends`
and run the three checker commands. The 30 reserved programs have
now been seen. They do not constitute a final independent assessment
of general modeling, manufacturing suitability or parity with a
commercial kernel.

## All-edge box chamfers with native motion

Round 40 implements the [triangular corner protocol](../kernel-targets.md#all-edge-box-chamfers).
We froze the test definitions at `209c2a26`, the guard at `88f23378`
and the native candidate at `6cf6ef4e` before evaluating the 32
additional stocks with seed 429743. This is development evidence
for a regular box under rigid motion. It does not establish general
polyhedral chamfer coverage.

### Why the two guards failed

The [Rust inspection](../../crates/vcad-kernel/examples/inspect_box_chamfers.rs)
calls the planar constructor directly to observe its result before
the high-level volume guard. In the [original run](box-blends/all-raw-before.json)
the four large valid cuts passed every raw shape check. Each had
24 vertices, 48 edges and 26 outward planes supporting the entire
convex solid. A single connected, consistently oriented shell
matched the predicted volume within 1.21e-7 relative after f32
tessellation. The remaining fractions were 37.89% and 19.20%,
both below the previous 50% floor.

A collapse can still have a plausible mesh volume. Case 28 had
16 vertices and invalid face loops. Case 29 had only 32 paired
edges and 16 inconsistent mesh edges. Their predicted fractions
were both above 51%, and the world-axis size bound missed both
after rotation. The [revised construction](../../crates/vcad-kernel-fillet/src/box_chamfer.rs)
checks all twelve local lengths against twice the setback, with
a roundoff margin based on endpoint scale. It retains the existing
trimming code. It checks the B-rep counts, twins, turns, plane
incidence and convex support. For these verified boxes only,
[Solid::chamfer](../../crates/vcad-kernel/src/lib.rs) requires one
manifold shell, no duplicate triangles and positive signed mesh
volume within 1e-5 relative of the analytic value. This internal f32
defect check is separate from the stricter STEP and f64 tests.
The general volume guard remains in use for other solids.
In the [new raw inspection](box-blends/all-raw.json), all 18 valid
outputs matched the original raw measurements and all 12 illegal
queries failed before returning a raw solid.

### Derivatives and exchange

A stock wall, bevel or corner plane is supported by m = 1, 2 or 3
mutually perpendicular original walls. If nᵢ and Oᵢ are their
outward normals and origins, the equation at position P is
`Σ nᵢ·(P−Oᵢ) + (m−1)d = 0`. Differentiate this equation to obtain
the normal speed. The normal rate is the sum of the supporting
normal rates divided by √m. The [native path](../../crates/dcad-core/src/seed/chamfer.rs)
requires a rigidly placed cube primitive. It recovers the wall
sets from the output normals and checks their offsets, uniqueness
and counts. Unrecognized histories retain the local probe path.
Both `chamfer` and `chamfer_edges` without a selector are tested.

| Measurement | Development | Additional |
| --- | ---: | ---: |
| Legal boxes before counting entry points | 18 | 32 |
| Nominal and edited STEP reimports | 72/72 | 128/128 |
| Independent OCCT solids | 72/72 | 128/128 |
| Nine-parameter native volume gradients | 72/72 | 128/128 |
| Signed edits | 2,592/2,592 | 4,608/4,608 |
| Illegal queries refused by capture and export | 24/24 | 128/128 |

See [development](box-blends/all-static.json) and [additional](box-blends/all-static-reserved.json)
static checks. Maximum errors after STEP were below 1.13e-14 mm
for vertices, 2.02e-14 mm for centroids and 3.11e-15 relative for
volume. The largest scaled gradient error was below 3.84e-13.
Each legal box has 24 mesh vertices and 44 triangles at both
24 and 48 segments. These grids exercise two settings of the same
planar tessellation.

In the [original motion run](box-blends/all-motion-before.json)
16 of 72 settings failed at build. The other 56 retained layout
on 2,016 signed edits but used nine numerical probes each.
Across the final [development](box-blends/all-motion.json) and
[additional](box-blends/all-motion-reserved.json) runs, all
7,200 signed edits kept the layout and reproduced positions and
normals exactly. All retained positive orientation after f32
rounding. The largest forward velocity, reverse position and
reverse normal discrepancies against fresh and frozen central
differences were below 5.23e-9, 1.35e-9 and 1e-9. These are local
comparisons at steps 1e-6 and 5e-6 in mm or degrees. They do not
cover changes of support at a collapsed edge.

The [regression run](box-blends/all-controls/) repeated all 5,400
selective edits, 150 STEP imports and 25 refusal controls. All
passed. The nine fillet cases and six selective bevel controls
kept discrete outcomes and numeric differences below 1e-12.
All 45 unseeded chamfer trials now build. The one remaining
failure in the 18-case box screen is the fine slope for the
smallest all-edge fillet.

### Box chamfer cost

The [baseline](box-blends/all-cost-before.json) and [candidate](box-blends/all-cost.json)
time six calls per entry point and program. Drop the first trial,
take the median of the next five and compare only the 28 common successes.
The other eight entry point and stock combinations failed on the
baseline. All 36 now complete. Times include Python bindings on
CPU with two Rayon threads. Replay includes both f64 position and
normal calls at a −1e-6 mm edit. Reverse uses fixed random weights
on both buffers. These short separate runs give an initial cost
estimate, with no end-to-end optimizer or renderer measurement.

| Stage | Baseline median, ms | Candidate median, ms | Median paired change | Slower cases |
| --- | ---: | ---: | ---: | ---: |
| Capture | 0.273 | 0.256 | −6.5% | 5/28 |
| Replay | 0.307 | 0.293 | −3.8% | 8/28 |
| Reverse | 1.603 | 0.260 | −83.7% | 0/28 |

The worst replay increase was 38.3% on case 20 via
`chamfer_edges`, from 0.299 to 0.414 ms. The largest capture
increase was 19.9% on case 0 via the same entry point. These
samples do not establish an overall capture or replay speedup.

## Whole-box fillet refinement

The [radius benchmark](box-blends/fillet-before.json) separates
two questions about differentiating a fillet. How closely does
the gradient follow the chosen mesh, and how closely does the
mesh follow the intended curved shape? At `6cf6ef4e` all 12
settings used a local probe. With ±1e-6 and ±5e-6 mm edits,
the largest relative difference in volume slope against fresh
and frozen central differences was 2.46e-8 or less. All 48
signed edits passed layout, orientation, position and normal
checks. This covers the radius parameter alone.

The independent reference sums an inset core, slabs, quarter
cylinders and spherical octants. The table shows relative error
in the continuous volume slope, in percent.

| Radius, mm | 24 segments | 48 | 64 | 96 |
| --- | ---: | ---: | ---: | ---: |
| 0.25 | 4.106 | 1.029 | 0.579 | 0.258 |
| 1.25 | 3.839 | 0.964 | 0.542 | 0.241 |
| 3.90 | 2.842 | 0.718 | 0.405 | 0.180 |

At 0.25 mm, volume error at 48 segments is only 0.0017%.
The slope misses the 1% target there. At 96 segments there
are 10,164 triangles, up from 2,772 at 48. Refinement improves
accuracy with a cost. Analytic seeding alone is unlikely to
repair this discretization error. The [next study](../kernel-targets.md#whole-box-fillets)
retains the 48-segment target.

## Round 40 reproduction

All ten new tests failed on the baseline. All 22 focused chamfer
tests passed on the candidate. The release suites passed 1,157
Rust tests with four ignored and 298 Python tests with five
CUDA and nvdiffrast skips.

Use the CPU setup and scripts from the checkpoint, including the
[raw Rust inspector](../../crates/vcad-kernel/examples/inspect_box_chamfers.rs).
For the earlier build use the source at `209c2a26`. Its native
code is identical to `3d7244bb`. The [suite metadata](box-blends/all-suites.json)
records the binaries used here. Load a fresh interpreter after
each rebuild. The old motions and costs and the fillet screen
are expected to return status 1. Keep results in a new folder.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=target/review-all
q="$d/all-controls"
mkdir -p "$q"
cp docs/results/box-blends/{all-before,after}.json "$d/"
# Baseline
maturin develop --release --locked --uv
cargo run --release --locked -p vcad-kernel --example inspect_box_chamfers > "$d/all-raw-before.json"
python scripts/validate_all_chamfers.py "$d/all-cost-before.json" --mode cost || test $? = 1
python scripts/validate_all_chamfers.py "$d/all-motion-before.json" --mode motion || test $? = 1
# Candidate 6cf6ef4e with the checkpoint scripts
maturin develop --release --locked --uv
cargo run --release --locked -p vcad-kernel --example inspect_box_chamfers > "$d/all-raw.json"
python -m pytest -q tests/test_{all,selective}_chamfers.py
for mode in static motion; do
  python scripts/validate_all_chamfers.py "$d/all-$mode.json" --mode "$mode"
  python scripts/validate_all_chamfers.py "$d/all-$mode-reserved.json" --mode "$mode" --reserved
  python scripts/validate_selective_chamfers.py "$q/$mode.json" --mode "$mode"
  python scripts/validate_selective_chamfers.py "$q/$mode-reserved.json" --mode "$mode" --reserved
done
python scripts/probe_box_blends.py "$q/after.json" || test $? = 1
python scripts/probe_chamfer_steps.py "$q/steps-after.json"
python scripts/probe_chamfer_limits.py "$q/limits.json"
python scripts/validate_all_chamfers.py "$d/all-cost.json" --mode cost
python scripts/probe_fillet_refinement.py "$d/fillet-before.json" || test $? = 1
python scripts/check_all_motion.py "$d"
python scripts/check_fillet_refinement.py "$d/fillet-before.json"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

Set `d=docs/results/box-blends` to audit the saved data with
the two checker commands. The 32 additional boxes are now
regression cases. This evaluation does not cover nonorthogonal
stock, arbitrary edge chains, large world offsets, GPU workflows
or a final comparison with commercial CAD kernels.

## Whole-box fillets with native motion

Both `fillet` and `fillet_edges` with no selectors now
differentiate all nine parameters of a rigidly placed box
without rebuilding the blend. At `038d327a` all 72 development
STEP imports already passed, but every gradient call used
nine local probes. All 288 Rx and Rz central differences
failed. For 96 pairs the fresh and replayed samples diverged
enough to prevent comparison. For the remaining 192 the
derivatives disagreed. Layout alone missed these failures.
Lengths, radius and translation passed the discrete checks.
See the [old geometry](box-blends/round-static-before.json)
and [old motion](box-blends/round-motion-before.json).

### Material frames and derivatives

The same sphere can rotate about its center without changing
its surface. A cylindrical surface also admits a free axial
shift. Both motions matter for the positions and normals of
indexed samples. At `307e7935` the rounded stock uses the
first incident wall as the polar direction for each corner
and centers each cylinder along the stock edge. Both fresh
and frozen samples follow these frames. The tag is set by
the checked box construction and cleared on topology edits
such as inserting an inner loop. The geometry change alone
fixed the small-radius slope test. Four pose tests still failed.

At `e6f96101`, project the velocity of each wall onto its
outward normal n at the desired center P. Given origin O,
origin velocity v and angular rate ω, this gives
n·(v + ω × (P−O)). Subtract the radius rate on every
tangent wall. The three orthogonal projections define a
corner center velocity. For a cylinder use the two transverse
projections and average the axial velocities of the end walls.
The common angular velocity also rotates the sample frames.
Require a unique support set for each face and verify the
surface roles and offsets. The direct path covers a box,
rigid placements and a common radius. A separate local probe
path for other histories recovers rotation from the six
wall normals and their rates via Σ(n × dn)/4. A scaled
stock control exercises that path.

### Geometry and motion results

The [development set](box-blends/round-static.json) includes
18 ordinary and 12 invalid inputs. After the candidate commit,
[seed 256901](box-blends/round-static-reserved.json) added 20
ordinary inputs and 40 invalid ones. The counts below include
both entry points. STEP tests use the specified radius and
a reduction of 0.01 mm. Each reimport and independent OCCT
construction was checked against the analytic offset of the
inset box. Complex steps on the volume formula supply the
continuous gradient reference.

| Check | Original development | Candidate development | Additional |
| --- | ---: | ---: | ---: |
| Valid reimports with expected geometry | 72/72 | 72/72 | 80/80 |
| Refused by both capture and export | 24/24 | 24/24 | 80/80 |
| Native gradient calls at 24 and 48 | 0/72 | 72/72 | 80/80 |
| Volume and slopes within 1% at 48 | 24/36 | 36/36 | 40/40 |
| Discrete motion pairs | 1,008/1,296 | 1,296/1,296 | 1,440/1,440 |

Each import had six planes, twelve cylinders, eight spheres,
48 edges and 24 vertices. Across both reference paths the
largest vertex and centroid differences were under 1.03e-14
and 1.29e-14 mm. Relative volume error was below 1.96e-14.
At 48 segments the mesh volume error reached 0.658%, scaled
dimension error 0.196%, radius error 0.798% and absolute
pose error 6.31e-13 or less. At this resolution the median
scaled radius error on development inputs fell from 0.873%
to 0.775%, with a 90th percentile of 0.793% after the change.
On the additional inputs the median was 0.774% and the 90th
percentile 0.783%. At 24 segments all 76 radius errors exceeded
1%, ranging from 2.96% to 3.22%.

All [2,592 development](box-blends/round-motion.json) and
[2,880 additional](box-blends/round-motion-reserved.json)
signed edits preserved layout, oriented closure and positive
orientation after rounding coordinates to f32. Both signs of
1e-6 and 5e-6 mm or degrees were tested for three sides, radius,
Rx, Rz and three translations at 24 and 48 segments. Replay
departure from fresh samples stayed below 1.07e-14 mm for
positions and 3.54e-14 for normals. Forward velocity error
was under 6.36e-9. Reverse position and normal discrepancies
against fresh and frozen central differences stayed below
2.38e-10 and 1.53e-10 respectively.

### Discretization and cost

With two height intervals the cylinder's middle row now
samples halfway between successive angular stations. The
original rims and straight generators stay fixed. The
extra point per cylinder adds 12 vertices and 24 triangles
per box, raising the 48-segment mesh from 1,388 vertices and
2,772 triangles to 1,400 and 2,796. Here are the
[relative radius slope errors](box-blends/fillet.json)
in percent on the [original stock](#whole-box-fillet-refinement).

| Radius, mm | 24 | 48 before | 48 now | 64 | 96 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.25 | 2.961 | 1.029 | 0.763 | 0.432 | 0.193 |
| 1.25 | 2.998 | 0.964 | 0.768 | 0.434 | 0.194 |
| 3.90 | 3.139 | 0.718 | 0.788 | 0.443 | 0.197 |

The largest radius got less accurate at 48. All three
still miss the continuous target at 24. All 48 discrete
signed edits passed across the four resolutions. The
[regression runs](box-blends/round-controls/) also passed
all 18 original blend cases at the fine setting, 162 chamfer
STEP imports and 5,832 signed chamfer edits.

The [previous](box-blends/round-cost-before.json) and
[current](box-blends/round-cost.json) runs use the same
36 development programs at 48 segments on an AMD EPYC 9V74
CPU with four available cores, two Rayon threads and one
OpenMP and OpenBLAS thread. For each program discard one
warm-up and take the median of five. Replay includes positions
and normals at r−1e-6 mm. Reverse uses fixed random weights
on both outputs. The ratios below pair programs before taking
quartiles.

| Operation | Previous median, ms | Current median, ms | Ratio Q1 / median / Q3 | Slower |
| --- | ---: | ---: | --- | ---: |
| Capture | 3.552 | 3.561 | 0.952 / 1.003 / 1.059 | 19/36 |
| Replay | 4.016 | 3.459 | 0.811 / 0.859 / 0.904 | 4/36 |
| Reverse | 15.158 | 1.867 | 0.113 / 0.123 / 0.127 | 0/36 |

Eliminating nine local probes cut paired median reverse time
by 87.7%. Capture still constructs and tessellates the solid
and includes the extra samples. Case 12 via `fillet` had
the largest capture increase (3.530 to 4.202 ms). Case 5 via
`fillet` had the largest replay increase (3.672 to 4.014 ms).
On [repeating the baseline](box-blends/round-repeat-before.json)
and [the candidate](box-blends/round-repeat.json) in four
blocks of one warm-up and five retained calls, neither
increase reproduced. Pooling 20 retained observations per
build, median capture on case 12 fell from 3.903 to 3.319 ms
and replay on case 5 fell from 4.101 to 3.171 ms. These
separate runs show timing variability. There is no
demonstrated overall capture speedup.

## Selective fillet baseline

The [next screen](box-blends/selection-fillet-before.json)
uses a 12 × 10 × 8 mm stock. Select one edge by midpoint
or all four parallel edges by direction on each axis.
At r = 1.25 mm all six exports were valid with the expected
volume and face count. All six gradient setups failed with
a topology change during a local probe. For example, the
first X edge went from 269 to 139 edges under an angular
probe. Nominal samples alone miss the issue.

The stock also accepted all twelve unsafe radii on both
capture and export. At exact transverse collapse all six
STEP files reimported as invalid. At 0.001 mm beyond
the limit the three single-edge exports extended beyond
the stock. For the three parallel sets the exported shapes
passed OCCT validity, but each ordinary mesh failed directed
closure and had four triangles with inconsistent normals.
Resolving those geometry errors and eliminating the unstable
probe path are the [next priority](../kernel-targets.md#selective-box-fillets).

## Round 41 reproduction

Use the [suite record](box-blends/round-suites.json) for
binary hashes, skips and test counts. Five initial regression
tests failed on the old extension. All 11 focused tests
passed on the final extension. The first Rust run passed
all six numerical gradient comparisons on the drilled
filleted box and failed its legacy assertion of four local
probes. The test now requires zero local probes, zero full
fallbacks and six Boolean provenance steps. It retains
the original derivative tolerances. The rerun passed 1,157
Rust tests with four ignored. Python passed 309 with five
skipped for CUDA and nvdiffrast.

Use these checkpoint scripts with the specified extensions
and empty destinations for the new measurements. Keep
the archived `fillet-before.json` and `all-controls/after.json`
for the historical checks. The old static and motion runs,
the 24-segment refinement and selective pilot have expected
failures. The checker audits these failures as well as the
passing criteria.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=docs/results/box-blends
q="$d/round-controls"
mkdir -p "$q"
# Baseline at 038d327a
maturin develop --release --locked --uv
for mode in static motion cost; do
  python scripts/validate_box_fillets.py "$d/round-$mode-before.json" --mode "$mode" || test $? = 1
done
python scripts/recheck_box_fillet_cost.py "$d/round-repeat-before.json"
# Candidate at e6f96101, with the updated Rust test for the suite
maturin develop --release --locked --uv
python -m pytest -q tests/test_box_fillets.py
for mode in static motion; do
  python scripts/validate_box_fillets.py "$d/round-$mode.json" --mode "$mode"
  python scripts/validate_box_fillets.py "$d/round-$mode-reserved.json" --mode "$mode" --reserved
  python scripts/validate_all_chamfers.py "$q/all-$mode.json" --mode "$mode"
  python scripts/validate_selective_chamfers.py "$q/selective-$mode.json" --mode "$mode"
done
python scripts/probe_box_blends.py "$q/blends.json"
python scripts/probe_fillet_refinement.py "$d/fillet.json" || test $? = 1
python scripts/probe_selective_fillets.py "$d/selection-fillet-before.json" || test $? = 1
python scripts/validate_box_fillets.py "$d/round-cost.json" --mode cost
python scripts/recheck_box_fillet_cost.py "$d/round-repeat.json"
python scripts/check_box_fillets.py "$d"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

Run just the checker on the archive for a data audit. These
examples provide regression coverage. Arbitrary edge chains,
near-singular radii, general blends on curved surfaces, higher
derivatives of pose, GPU paths and broad external parity
remain unverified.

## Selective box fillets with native motion

One edge or all four parallel edges of a box now use a
cylinder per selected edge. At `e73af58c` the previous
[45 programs](box-blends/select-static-before.json) exported
90 correct STEP files but failed 70 of 90 gradient calls.
Each successful call used nine local probes. The old chain
builder sampled each quarter arc in 128 intervals. Matching
those samples to adjacent faces by quantized coordinates
could lose edge pairs even on a rigid motion. The [limit
run](box-blends/select-limits-before.json) accepted 12 of 25
invalid inputs. The [pilot](#selective-fillet-baseline)
includes invalid STEP and overcuts outside the stock.

### Shared stations and exact contact

The implementation at `07c7cdb9` uses the checked rectangular
stock construction for both bevels and rounds. At a selected
corner retreat r along each of the two adjacent transverse
edges. Count the setbacks consuming each unselected edge.
Reject an edge with no positive remaining length within a
roundoff allowance of 64 machine epsilons times the maximum
of the length and the norms of the endpoints. Six additional
tests accept cases 0.001 mm inside the limit, including radii
larger than half the transverse width on single edges.

Use vertex identities to share tangency stations between
walls, caps and cylinders. Each cap arc lies on the circle
centered r inward from both tangent walls. Its endpoints
are the same as those of the equivalent bevel. The cylinder
axis joins the centers. Its frame follows the axial midpoint
and the first wall normal. The [whole-box derivative](#material-frames-and-derivatives)
therefore applies directly to this subset. The analytical
route requires a rigid box history with a fixed selector,
stable edge membership and distinct verified supports.
Non-box chains and miter joints keep their separate path.

Starting the cylinder loop on a generator instead of an arc
split the first rail across the loop seam. In the first
prototype all six axial controls measured 1.044% radius
slope error at 48 segments. Starting on an arc restores
both complete rails and the staggered middle row. Convex
caps now use loop order for the fan anchor. Ranking nearly
tied chord lengths had changed layout on 32 of 108 signed
edits for the three parallel sets in the pilot.

### Geometry and motion evaluation

The [development inputs](box-blends/select-static.json)
cover all 12 individual edges and three parallel sets at
r = 0.25, 1.25 and 3.9 mm. After the candidate commit,
[seed 731965](box-blends/select-static-reserved.json) added
two transformed stocks per selection. This seed is now
regression data. The final STEP repair at `42116adc` reproduced
every row of the initial candidate on both sets.

| Gate | Development | Additional |
| --- | ---: | ---: |
| Nominal and edited STEP imports | 90/90 | 60/60 |
| Separate OCCT builds | 90/90 | 60/60 |
| Native gradients at 24 and 48 segments | 90/90 | 60/60 |
| Volume and scaled slopes within 1% at 48 | 45/45 | 30/30 |
| Signed edits with layout and motion checks | 3,240/3,240 | 2,160/2,160 |
| Refused by both capture and STEP | 25/25 | 60/60 |

The [first refusal group](box-blends/select-limits.json)
includes negative and zero radii, collapse, overcut and an
empty query. The [second](box-blends/select-limits-reserved.json)
checks collapse and a 0.001 mm overcut on each transformed
stock. For each legal case compare the nominal solid and an
edit of −0.01 mm against a fresh OCCT fillet and closed-form
mass properties. Removing a corner subtracts Lr²(1−π/4)
from the volume and Lr³(5/6−π/4) from the first moment about
each incident wall. Vertex sets, tangent normals, axis
directions, arc centers, lengths and radii are checked
individually. Errors across both paths stayed below 1.1e-14 mm
in distances, 1e-14 for normal and axis discrepancies and
9.89e-15 in relative volume.

For all [development](box-blends/select-motion.json) and
[additional edits](box-blends/select-motion-reserved.json)
the discrete comparison uses both signs of 1e-6 and 5e-6 mm
or degrees. All three side lengths, radius, Rx, Rz and three
translations retained oriented closure, positive orientation
after f32 rounding and compatible layout at both resolutions.
The worst replay discrepancies were below 1.07e-14 mm and
1.42e-14 for position and normal. Forward discrepancies
against central differences stayed below 6.08e-9. Position
and normal pullbacks agreed with both fresh and frozen
differences within 7.45e-10 and 3.16e-10 respectively.

The mesh trades precision for much lower sampling cost.
On the ten previously evaluable programs, the old path
used the same dense arc samples for both resolutions. Its
worst scaled radius error was 0.0092%. The new 48-segment
worst across all 75 cases was 0.762%. Mesh volume and side
errors stayed below 0.149%, with pose error below 3.52e-13.
At 24 segments every program missed the continuous 1% gate,
with scaled radius errors from 2.53% to 2.96%. The analytic
B-rep and STEP mass remain independent of mesh resolution.

The [controls](box-blends/select-controls/) passed all 18
blend cases at 48 segments and all 18 selective pilot cases.
Both chamfer families and whole-box fillets passed another
234 STEP imports and 8,424 signed edits.

### Size and cost

| Quantity | One edge before | One edge now | Four before | Four now |
| --- | ---: | ---: | ---: | ---: |
| B-rep vertices | 264 | 10 | 1,032 | 16 |
| B-rep edges | 269 | 15 | 1,040 | 24 |
| Mesh vertices at 48 | 391 | 44 | 1,540 | 152 |
| Median nominal STEP bytes, development | 43,611 | 11,861 | 146,953 | 18,319 |

For the six r = 1.25 mm controls, use the same CPU and
thread settings as the whole-box measurements. For each
program discard one warm-up and take the median of five
at 48 segments. Replay evaluates positions and normals at
r−1e-6 mm. Reverse uses the same random seed for weights
on both outputs, with lengths determined by the new mesh.
All 36 [old reverse calls](box-blends/select-cost-before.json)
failed on topology changes. No reverse speed ratio is
available. [Candidate trials](box-blends/select-cost.json)
include all six programs. These times include the effect
of reducing the number of samples.

| Operation | Old median, ms | New median, ms | New range of case medians, ms |
| --- | ---: | ---: | ---: |
| Capture | 3.064 | 0.620 | 0.273–0.944 |
| Replay | 2.084 | 0.630 | 0.298–0.975 |
| Reverse | Unavailable | 0.368 | 0.206–0.657 |

The median of the six paired time ratios was 0.212 for
capture and 0.321 for replay. Both improved on all six
controls. The measurements are specific to these workloads.

## Drilling after rounding

A second feature exposed an export regression that the
single-operation tests could not see. On a 12 × 10 × 8 mm
stock, round a single vertical edge, all four verticals
or the entire box at 0.25, 1.25 or 2.5 mm. Cut a through-hole
of radius 1.5 mm at (6.2, 5) mm. All nine [previous exports](box-blends/drilled-fillet-before.json)
passed. On the [first candidate](box-blends/drilled-fillet-intermediate.json)
all nine solids were still valid in OCCT, yet six failed
the mass comparison. Only the two bore circles survived on
the selective cases. At 2.5 mm with four edges, reimported
volume was 841.504 mm³ against 860.531 mm³ expected.

The Boolean rebuild discarded the original box marker.
The writer had relied on that marker to recognize a quarter
circle with perpendicular radius vectors. At `42116adc`
a transverse plane and a cylinder establish the circle
directly. Require both endpoints on the supports and a
nondegenerate turn. Accept the quarter-turn boundary within
1e-10 in the radial dot product divided by radius squared.
All nine [final exports](box-blends/drilled-fillet.json)
passed the volume comparison. All six selective cases also
passed their gradient screen. The all-edge 0.25 mm case
still misses the 1% slope gate with 1.029% error. The
intact stock's material frame and sampling rule no longer
apply to the rebuilt topology.

A separate [motion test](box-blends/drilled-motion-before.json)
checks 1.25 mm rounds at 48 segments with the tool height
following the stock. After cutting, pitch and yaw start
at zero. The other parameters are the three sides, both
radii and two hole coordinates. The table uses 18 pairs
per program and includes [the old binary](box-blends/drilled-motion-original.json).

| Scope | Passing pairs before | Passing pairs now | Remaining issue |
| --- | ---: | ---: | --- |
| One edge | 16/18 | 18/18 | None on this input |
| Four vertical edges | 0/18 | 14/18 | Eight changes in layout on edits to Y width and bore Y |
| All edges | 14/18 | 14/18 | Four pose edits exceed replay tolerance and two smaller-step derivative checks fail |

All three programs now seed without probes. With four
rounds the earlier layout changed for 35 of 36 endpoints.
The eight surviving layout changes retained coordinates
within 3.56e-15 mm. For all edges, maximum replay error is
1.082e-7 mm and the smaller-step derivative discrepancy
reaches 0.02163. The [next protocol](../kernel-targets.md#drilling-rounded-boxes)
keeps these failures and tests more placements.

## Round 42 reproduction

See [builds and suites](box-blends/select-suites.json) for
the loaded extension hashes, test results and exclusions.
All 18 focused tests passed. The release runs passed
1,157 Rust tests with four ignored and 327 Python tests
with five CUDA and nvdiffrast skips.
Use the checkpoint scripts with a clean output directory
and the historical `round-controls/blends.json` retained.
The baseline failures, intermediate drilling regression and
remaining drilled motion and slope failures yield exit code
one. When pairing a saved extension with the current scripts,
check the extension hash for the kernel revision. The JSON
revision field records the current checkout.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=docs/results/box-blends
q="$d/select-controls"
mkdir -p "$q"
# Baseline kernel e73af58c
maturin develop --release --locked --uv
for mode in static limits cost; do
  python scripts/validate_selective_fillets.py "$d/select-$mode-before.json" --mode "$mode" || test $? = 1
done
python scripts/probe_drilled_fillets.py "$d/drilled-fillet-before.json" || test $? = 1
python scripts/probe_drilled_motion.py "$d/drilled-motion-original.json" || test $? = 1
# Intermediate kernel 07c7cdb9
maturin develop --release --locked --uv
python scripts/probe_drilled_fillets.py "$d/drilled-fillet-intermediate.json" || test $? = 1
# Final kernel 42116adc
maturin develop --release --locked --uv
python scripts/probe_drilled_fillets.py "$d/drilled-fillet.json" || test $? = 1
python scripts/probe_drilled_motion.py "$d/drilled-motion-before.json" || test $? = 1
python scripts/probe_selective_fillets.py "$q/pilot.json"
python scripts/probe_box_blends.py "$q/blends.json"
for mode in static motion limits; do
  python scripts/validate_selective_fillets.py "$d/select-$mode.json" --mode "$mode"
  python scripts/validate_selective_fillets.py "$d/select-$mode-reserved.json" --mode "$mode" --reserved
done
for mode in static motion; do
  python scripts/validate_box_fillets.py "$q/round-$mode.json" --mode "$mode"
  python scripts/validate_selective_chamfers.py "$q/selective-$mode.json" --mode "$mode"
  python scripts/validate_all_chamfers.py "$q/all-$mode.json" --mode "$mode"
done
python scripts/validate_selective_fillets.py "$d/select-cost.json" --mode cost
python scripts/check_selective_fillets.py "$d"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The checker can run directly against the archive. This
scope excludes arbitrary edge networks, variable radii,
nonplanar support faces, general selector changes and GPU
paths. Performance and robustness outside these cases remain
unverified.
