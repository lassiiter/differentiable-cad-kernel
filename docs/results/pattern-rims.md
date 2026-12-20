# Finishing one rim on a three-hole plate

Round 92 follows the [three-hole protocol](../kernel-targets.md#selecting-a-rim-in-a-three-hole-pattern)
at `5efd34c1`. After drilling, a near point can select a chamfer or
fillet on either end of any of three separate holes. The untouched
openings keep their radii, material motion and STEP profiles. This
applies to certified independent through holes in flat plates.
A [larger screen](#regular-hole-patterns) found limitations on some
rounded stock and histories with more than two treatments.

## Example

Dimensions are in mm. The point (11,10,10) lies on the top rim of
the third opening. Pick it locally before placing the part.

```python
import dcad as dc
import torch

m = dc.Model()
r = m.param("radius", 1.)
bevel = m.param("setback", .35)
plate = m.cube(20., 15., 10.)
for x, y, radius in [(5., 5., 1.5), (15., 5., 1.25), (10., 10., r)]:
    plate = plate - m.cylinder(radius, 12.).translate(x, y, -1.)
p = m.compile(plate.chamfer_edges(bevel, near=(11., 10., 10.)))
t = p.initial_theta(dtype=torch.float64)
mass = p.plate_moments(t, circle_segments=48)
centroid = mass[1:] / mass[0]
gradient, = torch.autograd.grad(mass[0], t)
```

The continuous volume gradient is −π(20 + 0.35²) for the last radius
and −π(0.7 + 0.35²) for the setback. The center of mass also changes
when a treatment moves to a different opening.

## Three separate failures

1. **Construction.** dcad rejected all [12 original requests](pattern-rims/base.json.gz)
   while OCCT produced one valid solid in each case. The rim builder
   assumed caps with at most two openings. The Boolean already verifies
   parallel, disjoint walls with paired rings. The selector can use
   that entire set, matching walls by surface identity even when sewing
   changes the order of the loops. The [first change](pattern-rims/pilot.json.gz)
   restored all 12 builds and both export paths.
2. **Integration.** The mass evaluator separately rejected more than
   two walls. Its integral already adds the independent voids and their
   axial moments. Removing the count check retains the stock, surface,
   parallelism, positive-volume and analytic-seeding checks. The
   [second build](pattern-rims/geometry2.json.gz) passed all 432 shape
   checks, yet [192 of 672 derivative pairs failed](pattern-rims/motion2.json.gz).
3. **Motion.** Each yaw or mixed perturbation exposed an error. Untreated
   cylinders lost rotation about their own axes after the final edge
   treatment. For a radius of 1.25 mm this drops 0.0218 mm per degree
   from the rim speed. The current path retains the Boolean sampling
   phase on untouched walls and distinguishes a rotating cutter seam
   from an output rotation. The [rigid probe](pattern-rims/rigid922.log.gz)
   also found that triangle indices could change even when the set of
   triangles stayed fixed. For a finished pattern, the existing
   two-hole ordering convention now applies to larger caps as well.
   Cyclically rotate each triangle to start at its smallest index and
   sort the triangles. This leaves the winding and diagonals alone.
   A true connectivity change still requires checking the mesh layout.

All [336 signed edits](pattern-rims/layout.json.gz) on a subset of 12
histories retained their layout. Maximum rigid velocity error was below
1.17 × 10⁻¹⁶ mm per degree. The [Python tests](../../tests/test_pattern_rims.py)
also rotate a single untouched tool independently. The
[Rust test](../../crates/vcad-kernel/tests/bore_rims.rs) checks wall
identity, cap loop counts, twins and edge ownership in both cut orders.

## Measurements

Start with 20 × 15 × 10 stock. Cross both drilling orders, both caps,
all three picks and both treatments, with or without 1.5 mm vertical
rounds. Use the example dimensions. Edit each radius and the finish
by ±2% independently while keeping the pick fixed. The shape check
compares an independent OCCT rebuild with both direct and captured
STEP. Require one valid solid, matching face kinds and areas, the
selected wall and transition profile and full circles on both caps
of both untouched bores. Require closed oriented 48-segment meshes,
consistent normals, face provenance and analytic seeding.

Use the [mixed finish checks](plate-finishes.md#shape-and-derivative-checks)
with all three radii, finish, yaw, X shift and a mixed direction at
10⁻⁵ and 5 × 10⁻⁶. Compare fresh and frozen positions and split
normals, vertex speeds and separate reverse-mode contractions. Check
continuous volume and its slopes analytically, and first moments and
their contracted rates against native and OCCT endpoints. Reversing
the cut order passed all 216 matched development edits. Opening the
12 randomized programs with seed 923021 followed the
[development check](pattern-rims/dev92.log.gz). That seed is now
regression data.

| Measure | Development | Reserved |
| --- | ---: | ---: |
| Histories | 48/48 | 12/12 |
| Geometry builds | 432/432 | 108/108 |
| STEP reimports | 864/864 | 216/216 |
| Directional pairs | 672/672 | 168/168 |
| Maximum STEP relative volume error | 4.45 × 10⁻¹⁶ | 6.67 × 10⁻¹⁶ |
| Maximum centroid error in mm | 9.32 × 10⁻¹⁵ | 9.73 × 10⁻¹⁵ |
| Maximum mesh slope error | 0.528% | 0.532% |
| Maximum scaled continuous volume slope error | 3.38 × 10⁻¹⁵ | 1.12 × 10⁻¹⁴ |
| Maximum motion error | 8.32 × 10⁻¹⁰ | 1.03 × 10⁻⁹ |
| Maximum scaled moment contraction error | 7.58 × 10⁻⁸ | 6.51 × 10⁻⁸ |

The maxima are rounded upward. Both orders had the same build count
per group and zero failures. See [geometry](pattern-rims/geometry.json.gz),
[motion](pattern-rims/motion.json.gz), [reserved geometry](pattern-rims/reserved.json.gz)
and [reserved motion](pattern-rims/rmotion.json.gz).

The [clearance sweep](pattern-rims/web.json.gz) passed 528 decisions.
For each of 48 histories, approach a straight perimeter edge and a
neighboring opening. All 288 positive webs at 0.1, 0.001 and 10⁻⁵ mm
passed. Both capture and direct STEP refused 192 cases at zero and
−0.01 mm and 48 equidistant picks. These results describe the
specified placements and tolerances.

## Regular hole patterns

Drill two rows of two, three or four holes of radius 1.25 mm on a
6 mm pitch with a 3 mm margin. Treat the first one, two, three or all
upper openings with a 0.35 mm finish. Of 48 [mounting plate programs](pattern-rims/mount.json.gz),
all 48 pass in OCCT. dcad builds 12, covering the first two counts on
sharp stock across all sizes and both treatments. Mesh slopes, native
volume derivatives and STEP checks pass for these. Another 12 sharp
programs explicitly refuse the third treatment. The topology records
at most two independent finishes. All 24 programs with 1.5 mm vertical
rounds refuse even the first. This exploratory screen is separate from
the three-hole gates.

### Isolating the rounded corner

A 12 mm square plate with a single hole reproduces the failure.
Before finishing, the STEP is valid, closed and has the intended volume.
With the bore centered at (3,3), the import has seven cylindrical
faces. The expected count is five, four vertical rounds and one bore.
The continuous moment evaluator cannot certify this split stock.
Moving the center to (3.5,3.5) or reducing the corner radius to 1 mm
allows the same operation. Across 36 cases varying margin, corner radius
and number of holes from one to four, the [prior binary](pattern-rims/certbase.json.gz)
supports both unmodified and finished measurements for 16. The
[current binary](pattern-rims/cert.json.gz) supports 32. All four
remaining cases have 1.5 mm rounds and a 3 mm margin.

The two complete supporting cylinders can intersect even when the
bounded corner and the drill are far apart. For a diagonal center at
(d,d), measure δ = √2(d−1.5)−2.75 mm. The [eleven-position probe](pattern-rims/threshold.json.gz)
shows extra faces at −0.1 and −0.01 mm. The other nine cases, including
−0.001 and zero, pass. This is consistent with splitting on an
extension of the corner surface. Verify the actual intersection and
trim path before choosing a fix. See the
[next protocol](../kernel-targets.md#a-clear-bore-near-a-rounded-corner).

## Regression coverage and cost

The [three-bore regressions](pattern-rims/legacy92.log.gz) cover
66 full unmodified histories, 36 flat transitions, seven controls
and 66 native mesh and seeding checks. The [other regressions](pattern-rims/verify92.log.gz)
repeat 336 mixed plate builds, 576 mixed directional pairs, 232
clearance and selection decisions and the 48 replay checks. They also
repeat 576 paired rim builds, 896 paired directional checks, 224
moving-pick checks and 168 web decisions. Older seeds remain regression
data. Rust passed 1,198 tests with four ignored. Python passed 607 tests
with 13 optional joined-bore and five GPU checks skipped.

[CPU timing](pattern-rims/time.json.gz) used an initial evaluation
of each nominal program followed by eight shuffled passes. Each group
has 96 warm runs. Capture includes normals. Gradient is differentiation
of mesh volume. STEP is serialization from a retained handle. Total
includes these operations and excludes compilation, reimport, continuous
moments and OCCT reference construction. All times are milliseconds.

| Stock | Drilling order | Capture median | Gradient median | STEP median | Total median | Total p95 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Sharp | Forward | 43.39 | 3.54 | 1.14 | 48.27 | 74.64 |
| Sharp | Reverse | 42.18 | 3.50 | 1.15 | 47.31 | 58.36 |
| Rounded | Forward | 52.10 | 4.25 | 1.22 | 57.73 | 110.30 |
| Rounded | Reverse | 50.25 | 3.99 | 1.20 | 55.85 | 81.28 |

Peak process RSS was 704 MiB including Python, Torch and OCCT.
The accuracy sweeps overlapped other jobs and are unsuitable for
latency comparisons. These small CPU measurements leave large model
performance, GPU checks and comparative speed unverified.

## Reproduction

Use CPython 3.12 and the [recorded versions and hashes](pattern-rims/manifest.json).
Prepare the historical packages at `5efd34c1`, `78ce14d0` and `4976d2a3`
separately with `maturin develop --release --locked --uv`. Save each
`dcad` directory, including its extension. Set B0, B1 and B2 to the
respective parent directories. Use the drivers at `185e7e00` and
final native code at `1e20c874`. The headers report HEAD at launch.
Use the extension hash to identify a build made before its commit.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/pattern-check
mkdir -p "$t/three" "$t/paired" "$t/mixed"
PYTHONPATH="$B0" python scripts/probe_pattern_rims.py "$t/base.json"
PYTHONPATH="$B0" python scripts/probe_pattern_certification.py "$t/certbase.json"
PYTHONPATH="$B1" python scripts/probe_pattern_rims.py "$t/pilot.json"
PYTHONPATH="$B2" python scripts/probe_pattern_rims.py "$t/trial.json"
PYTHONPATH="$B2" python scripts/validate_pattern_rims.py "$t/geometry2.json" geometry
PYTHONPATH="$B2" python scripts/validate_pattern_rims.py "$t/motion2.json" motion
gzip -dc docs/results/pattern-rims/rigid.py.gz > "$t/rigid.py"
PYTHONPATH="$B2:scripts" python "$t/rigid.py"

maturin develop --release --locked --uv
sha256sum python/dcad/*.so
python -m pytest -q tests/test_pattern_rims.py
python scripts/validate_pattern_rims.py "$t/geometry.json" geometry
python scripts/validate_pattern_rims.py "$t/motion.json" motion
python scripts/probe_pattern_layout.py "$t/layout.json" --stride 4
python scripts/probe_pattern_web.py "$t/web.json"
python scripts/check_pattern_rims.py "$t" --development
# Only after development passes
python scripts/validate_pattern_rims.py "$t/reserved.json" geometry --reserved
python scripts/validate_pattern_rims.py "$t/rmotion.json" motion --reserved
python scripts/probe_mounting_plates.py "$t/mount.json"
python scripts/probe_pattern_certification.py "$t/cert.json"
python scripts/probe_pattern_certification.py "$t/threshold.json" --threshold

u="$t/mixed"
cp docs/results/plate-finishes/replay4.json.gz "$u/"
python scripts/validate_plate_finishes.py "$u/geometry.json" geometry
python scripts/validate_plate_finishes.py "$u/motion.json" motion
python scripts/validate_plate_finishes.py "$u/reserved.json" geometry --reserved
python scripts/validate_plate_finishes.py "$u/rmotion.json" motion --reserved
python scripts/probe_plate_web.py "$u/web.json"
python scripts/probe_plate_corners.py "$u/corner.json"
python scripts/probe_corner_replay.py "$u/replay.json"
u="$t/paired"
python scripts/probe_paired_finishes.py "$u/geometry.json" --edits
python scripts/probe_paired_finishes.py "$u/reserved.json" --edits --reserved
python scripts/probe_paired_web.py "$u/web.json"
python scripts/probe_paired_motion.py "$u/moving.json" --reserved --moving
python scripts/probe_paired_motion.py "$u/motion.json"
python scripts/probe_paired_motion.py "$u/rmotion.json" --reserved
u="$t/three"
for mode in dev reserved controls flat; do
    python scripts/validate_three_bores.py "$u/$mode.json" --mode "$mode"
done
cargo test --release --locked --no-fail-fast -j 2
cargo build --release --locked -p dcad-core --example inspect_square_pair
python scripts/inspect_three_bores.py "$u/native-dev.json"
python scripts/inspect_three_bores.py "$u/native-reserved.json" --reserved
python scripts/check_three_bores.py "$u"
python -m pytest -q -rs tests
python scripts/time_plate_finishes.py "$t/time.json" --pattern
python scripts/check_pattern_rims.py "$t"
# Recompute gates from the published data
python scripts/check_three_bores.py docs/results/pattern-rims/three
python scripts/check_pattern_rims.py docs/results/pattern-rims
```
