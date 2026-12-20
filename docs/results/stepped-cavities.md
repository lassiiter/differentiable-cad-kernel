# Continuous properties of stepped and blind holes

Round 96 follows the [stepped cavity protocol](../kernel-targets.md#stepped-cylindrical-cavities)
at `baa1ea68`. The previous [16 counterbores](mounting-rims/counter.json.gz)
had the right STEP volumes and mesh slopes. All 16 calls to
`plate_moments` failed. The [new results](stepped-cavities/confirm/counter.json.gz)
return continuous volume, first moments and their derivatives for
all 16. The [original mesh checks](stepped-cavities/confirm/cmotion.json.gz)
still pass all 128 derivative pairs.

## Example

This counterbore accepts an editable depth in mm. Both cuts are
ordinary differences. The larger cylinder penetrates from the top.

```python
import dcad as dc
import torch

m = dc.Model()
d = m.param("depth", 3.)
part = m.cube(20., 15., 10.)
part = part - m.cylinder(1.5, 12.).translate(5., 6., -1.)
part = part - m.cylinder(2.75, d+1.).translate(5., 6., 10.-d)
p = m.compile(part)
q = p.initial_theta(dtype=torch.float64)
mass = p.plate_moments(q)
rate, = torch.autograd.grad(mass[0], q)
print(mass[0].item(), rate.item())
```

The [example](stepped-cavities/example966.log.gz) yields
2,879.245032 mm³. The volume changes by −16.689711 mm² per unit
depth, the negative area of the annular floor. Omit the first
subtraction for a blind hole. Divide the last three entries of
`mass` by the first to recover the centroid in world coordinates.

## Geometry and differentiation

In the [original pilot](stepped-cavities/pilot.json.gz) a through
wall could be integrated from one cap to the other. After a second
cut an [inspection of the loops](stepped-cavities/inspect96.log.gz)
showed that both cylinders met the same reversed plane. One
cylinder bordered the outer loop of the shoulder and the other
bordered its inner loop. Treating both cylinders as full thickness
would count the same volume twice.

After a difference, the [cavity checks](../../crates/vcad-kernel-booleans/src/rounded_bore/segments.rs)
verify unchanged exterior supports and wires on previously verified
stock, one shell, reciprocal edge uses and parallel walls. Each
circular wire must trace a single turn in the expected direction.
Both end wires must match the same wall and the two remaining
coedges must form a straight axial seam. The inner disk of a
shoulder must fit inside its outer disk. Check each cylinder against
the stock perimeter including the true corner arcs. Where axial
intervals overlap require separate projected disks. Only a wall
with both verified ends receives an integration interval.

The [new list](../../crates/vcad-kernel-topo/src/lib.rs) stores
surface indices of the wall, low plane and high plane along a common
axis. Editing the wires invalidates these entries. Through-rim
selection remains separate. Code that uses exhaustive Rust
`Topology` literals needs to initialize `plate_segments`. The
constructor supplies an empty list.

The [integrator](../../crates/dcad-core/src/seed/plate.rs) measures
the endpoints a and b relative to the moving intersection P of
the wall axis and the stock midplane. For axis z, the removed
volume is πr²(b − a) and its center is P + z(a + b)/2.
At either endpoint, its rate along z is the normal component of
the support plane velocity at P minus the velocity of P. The
derivative of the center includes the axis rotation. Each segment
contributes its own signed volume and first moment. The calculation
uses the existing dual numbers and analytical surface rates.

The tested domain includes rectangular stock with sharp or four
equal vertically rounded corners, one or two independent circular
cuts, blind floors and concentric shoulders, either end plane and
both drill orders. [Tests](../../tests/test_stepped_cavities.py)
also exercise stock height and reject a partial wall, merged holes
and a clipped floor. This study does not establish general integration
of arbitrary solids, crossing tools, inclined walls or combinations
of these floors with other edge features.

## Why the first motion tests failed

The first [full trial](stepped-cavities/m2.json.gz) passed all 152
geometry checks. Even the weighted property derivative passed on
each of 320 probe pairs. A fresh build still changed layout at 112
of the 640 signed edits. Equally good fan vertices on a disk could
trade places under roundoff. A forced change of layout would have
hidden the error from a loss that depends on individual samples.

| Native revision | Development pairs passed | Changed signed layouts |
| --- | ---: | ---: |
| [Initial intervals](stepped-cavities/m2.json.gz) `c7f66efda` | 258/320 | 112/640 |
| [Stricter winding and seam](stepped-cavities/motion.json.gz) `3e2e92a20` | 258/320 | 112/640 |
| [Anchor only the floor](stepped-cavities/final/motion.json.gz) `8826c07de` | 306/320 | 20/640 |
| [Include the opposite cap](stepped-cavities/current/motion.json.gz) `d27165d2d` | 320/320 | 0/640 |

For the intermediate candidate the remaining 14 failures occurred
on tilt and mixed probes of rounded plates. The opposite intact
cap could switch its own fan. On these certified plates a planar
face without holes is convex, so the [tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
uses the first material station. Faces with holes still go through
the existing trim triangulator. The [failed gate](stepped-cavities/dev964.log.gz)
kept the reserve closed.

## Evaluation

The [development check](stepped-cavities/dev965.log.gz) passed
before opening seed 963481. Four programs in this [first draw](stepped-cavities/current/rmotion.json.gz)
failed 33 of 224 pairs. All 57 affected edits had identical
[multisets of oriented triangles](stepped-cavities/current/order.json.gz)
before and after the edit, with up to 544 triangles in different
positions or cyclic orders. Some changes occurred away from
the shoulder. The [regression test](stepped-cavities/before966.log.gz)
also failed with the earlier binary. The revised triangulator
applies the existing cyclic rotation and lexicographic sort to
faces with holes on these plates. This preserves the diagonals,
winding and positions. A diagonal flip would still fail the test.

The [second draw](../kernel-targets.md#shoulder-ordering-confirmation)
was specified in `02a92b6b1` before testing `fb03f1185`. Its
seed 963527 stayed closed until the [earlier sets](stepped-cavities/dev966.log.gz)
passed together. The [confirmation](stepped-cavities/confirm966.log.gz)
passed all 224 pairs. All three sets are now regression data.

The [driver](../../scripts/validate_stepped_cavities.py) checks one
valid solid and one shell, complete circular trims, cylinder areas,
floor areas and wire counts on independent Open CASCADE construction,
direct STEP and retained STEP. It compares the continuous values and
every Jacobian entry to a separate closed form built from signed
cylinders and transformed centers at 24 and 48 segments. Mesh and
motion use 48 segments. Independent ±2% edits cover radii and depth.
Local probes at 10⁻⁵ and 5 × 10⁻⁶ include translation of the centers,
tilt, world shift and the specified mixture. Compare fresh and frozen
positions and split normals, forward velocity and reverse projections,
and a weighted combination of all four property rates against
native and OCCT central differences.

| Programs | Builds | STEP reimports | Derivative pairs | Signed layout changes |
| --- | ---: | ---: | ---: | ---: |
| [24 development](stepped-cavities/confirm/geometry.json.gz) | 152 | 304 | [320/320](stepped-cavities/confirm/motion.json.gz) | 0/640 |
| [16 first draw](stepped-cavities/confirm/reserved.json.gz) | 112 | 224 | [224/224](stepped-cavities/confirm/rmotion.json.gz) | 0/448 |
| [16 confirmation](stepped-cavities/confirm/confirmation.json.gz) | 112 | 224 | [224/224](stepped-cavities/confirm/xmotion.json.gz) | 0/448 |

All 376 builds passed without numerical seed steps. Here are the
[errors](stepped-cavities/check966.log.gz) for the confirmation
alone. Each property entry is scaled by max(1, |reference|), then
we take the largest error per matrix. Mesh slope errors exclude
zero targets, which have a separate absolute check. The motion
statistic takes the worst of seven checks per pair.

| Error | Median | p95 | Worst |
| --- | ---: | ---: | ---: |
| STEP relative volume | 2.22e−16 | 8.88e−16 | 1.11e−15 |
| STEP centroid, mm | 3.97e−15 | 7.57e−15 | 1.04e−14 |
| Mesh volume slope, relative | 9.90e−4 | 1.23e−3 | 1.23e−3 |
| Continuous values | 3.53e−16 | 1.75e−15 | 3.63e−15 |
| Continuous Jacobian | 1.09e−13 | 3.17e−13 | 3.18e−13 |
| Motion | 2.95e−10 | 6.40e−10 | 1.02e−9 |
| Weighted property derivative | 1.11e−9 | 1.08e−8 | 5.95e−8 |

## Recovering size, depth and position

The [application test](../kernel-targets.md#application-check-for-stepped-cavities)
uses eight models and two starts per model. The known stem and
stock leave three unknowns. In the plate frame, the volume removed
beyond the stem is A d, with A = π(R² − r²). Its first moment
about the entry plane is A d²/2. These two quantities separate
depth from radius. The lateral moment constrains the center.
The [solver](../../scripts/recover_stepped_cavities.py) uses
OCCT volume and centroid measurements, transforms moments back to
the stock frame and solves for radius, depth and offset using
the native Jacobian. It limits each update to 0.2 mm per coordinate.

All [16 fits](stepped-cavities/confirm/recovery.json.gz) took
six evaluations each. The largest dimension error was 7.65e−12 mm. The unscaled Jacobian condition number ranged from
40.8 to 59.9 in mm units. All 32 STEP imports after fitting and
after adding 0.1 mm of depth passed, with relative volume error
below 1.77e−13 and centroid distance below 1.09e−12 mm.
These are numerical checks on synthetic, noiseless observations
with known pose. As the extra volume vanishes, the moment ratio
becomes ill-conditioned. Unknown stem radius, noise and recovery
from an image remain untested here.

## Cost and regressions

The [60 focused tests](stepped-cavities/focus966.log.gz)
passed. The [Rust suite](stepped-cavities/rust966.log.gz)
passed 1,203 with four ignored. The [Python suite](stepped-cavities/suite965.log.gz)
passed 644 with 13 optional tests and five GPU tests skipped.
It ran on the [final binary](stepped-cavities/suitehash966.log.gz).
The [optional wheel](stepped-cavities/joined966.log.gz) passed
24 joined-bore tests. The ignored [OCCT reader test](stepped-cavities/void966.log.gz)
passed on [six void fixtures](stepped-cavities/confirm/voids.json.gz).
The other Rust ignores were two diagnostics and a performance test.
The Rust run still warns about an unreachable match arm in the
existing `seam_conformity.rs` test.

The [mounting plate rerun](stepped-cavities/reg966.log.gz)
checks the preceding round with the same binary. All 48 regular
patterns, 468 detailed builds and 648 derivative pairs pass.
The [earlier](mounting-rims/time.json.gz) and
[current](stepped-cavities/confirm/reg/time.json.gz) timing
samples use the same 24 detailed development programs and eight
shuffled warm repeats per program. Times in milliseconds include
a mesh volume gradient and STEP serialization.

| Call | Earlier median | Current median | Change | Current p95 |
| --- | ---: | ---: | ---: | ---: |
| Capture | 65.32 | 62.39 | -4.5% | 78.65 |
| Gradient | 4.74 | 4.56 | -3.7% | 9.49 |
| STEP | 1.44 | 1.43 | -0.7% | 1.76 |
| Total | 72.02 | 68.49 | -4.9% | 89.06 |

The runs were separate. Differences can include machine variation.
Neither run measures an external competitor.

For the [cavity sample](stepped-cavities/confirm/time.json.gz),
each of 24 programs had one first call and eight shuffled
repetitions. Each entry below is the median / p95 in milliseconds
of the warm runs. Values and their full Jacobian use the retained
48-segment capture. The calls exclude Python autograd and export.
Only the first column of timings includes tessellation.

| Hole | Count | Samples | Capture | Four values | Jacobian |
| --- | ---: | ---: | ---: | ---: | ---: |
| Counterbore | 1 | 64 | 30.1523 / 37.5160 | 0.0065 / 0.0085 | 0.1673 / 0.3914 |
| Counterbore | 2 | 64 | 78.9809 / 96.0495 | 0.0084 / 0.0235 | 0.2463 / 0.8226 |
| Blind | 1 | 32 | 10.3535 / 14.5731 | 0.0037 / 0.0097 | 0.1041 / 0.3066 |
| Blind | 2 | 32 | 24.8838 / 31.7012 | 0.0055 / 0.0406 | 0.1531 / 0.2899 |

Peak process RSS including Python was 692 MiB.

## Lines and arcs

The [obround pilot](stepped-cavities/confirm/slot.json.gz) uses
two straight runs and either semicircles or pairs of quarter circles
to extrude a tool, then tests the equivalent through cut. The
16 solids pass direct and retained STEP volume and centroid
checks, with the expected analytic walls. All 16 need two local
numerical steps for radius and span.

The [motion pilot](stepped-cavities/confirm/smotion.json.gz)
separates numerical seeding from motion agreement. On the standalone
tools 77 of 96 signed edits change triangle indices even though
fresh and replayed positions agree. Only four of 48 pairs pass
the layout and derivative tests. On through cuts, all indices
match but eight of 48 pairs fail the speed test. Both arc
representations of a 1 mm radius cut at 27° miss the radius and
mixed directions at both probe sizes. The largest absolute velocity
error is 0.002967. The [next protocol](../kernel-targets.md#native-motion-of-line-and-arc-extrusions)
targets both failures and the numerical seeding path.

The [radius diagnostic](stepped-cavities/confirm/local.json.gz)
finds three samples at the same cross section of the right arc,
at z = 0, 5 and 10 mm. In sketch coordinates, relative to the
arc center, their position is (0.00663712, 0.99997797) mm.
Increasing the radius at fixed angle gives the same two numbers
as a velocity. Central differences of the replay agree to within
3 × 10⁻¹⁰. Forward motion gives (0.00331868, 1.00000000).
This agrees to within 9 × 10⁻⁸ with imposing both radial motion
and the constraint that y moves at unit speed. The latter would
be correct on the straight wall. The wall ends 0.00664 mm before
this point, but its infinite plane is only 0.000022 mm away.

The [angle sweep](stepped-cavities/confirm/sweep.json.gz) rotates
the same through slot with semicircular ends from 26° to 28°
in 0.05° steps. At 29 of 41 angles, 79 samples in total miss
the radius test at a 10⁻⁵ step. All 79 are closer than 0.0001 mm
to the extended wall plane. The extra constraint predicts the
observed forward velocity to within 1.1 × 10⁻⁶. The worst error
against replay is 0.00609. Inspect
[geometric incidence](../../crates/vcad-kernel-diff/src/seam.rs),
where a plane's bounding box can include its curved neighbors.
A [trace of the 27° case](stepped-cavities/traceB966.log.gz)
confirms the extra plane. At each cap, the arc vertex touches
two faces. The incidence query adds a third, surface 8, whose
normal in sketch coordinates is (0, 1, 0). The measured distance
of 0.000022 mm falls inside the 0.0001 mm incidence tolerance.
The next change should check the actual trim while retaining
geometric incidence for Boolean edges with incomplete adjacency.

## Reproduction

The [manifest](stepped-cavities/manifest.json) records versions,
binaries and source revisions. Several measurements predate their
source commits. Match them by extension hash. The first rebuild
[reused](stepped-cavities/build961.log.gz) an earlier comparison
binary from `9a881bf9` in the shared Cargo output directory. The
[stale result](stepped-cavities/new.json.gz) is excluded from
candidate counts. Subsequent builds used a separate target directory.
Run with the driver revision in the manifest and the prepared CPU
environment. Use a new output folder and a separate build directory
for each revision.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/stepped-study
mkdir -p "$t/confirm"
CARGO_TARGET_DIR="$PWD/target/stepped-native" maturin develop --release --locked --uv
sha256sum python/dcad/*.so
python scripts/validate_stepped_cavities.py "$t/confirm/geometry.json" geometry
python scripts/validate_stepped_cavities.py "$t/confirm/motion.json" motion
python scripts/check_stepped_cavities.py "$t/confirm" --development
python scripts/validate_stepped_cavities.py "$t/confirm/reserved.json" geometry --reserved
python scripts/validate_stepped_cavities.py "$t/confirm/rmotion.json" motion --reserved
python scripts/check_stepped_cavities.py "$t/confirm" --reserved
python scripts/validate_stepped_cavities.py "$t/confirm/confirmation.json" geometry --confirmation
python scripts/validate_stepped_cavities.py "$t/confirm/xmotion.json" motion --confirmation
python scripts/check_stepped_cavities.py "$t/confirm" --confirmation
python scripts/recover_stepped_cavities.py "$t/confirm"
python scripts/recover_stepped_cavities.py "$t/confirm" --check
python scripts/probe_counterbores.py "$t/confirm/counter.json"
python scripts/probe_counterbores.py "$t/confirm/cmotion.json" --motion
python scripts/probe_obround_slots.py "$t/confirm/slot.json"
python scripts/probe_obround_slots.py "$t/confirm/smotion.json" --motion
python scripts/localize_slot_velocity.py "$t/confirm/local.json"
python scripts/localize_slot_velocity.py "$t/confirm/sweep.json" --sweep
u=$t/confirm/reg
mkdir -p "$u"
python scripts/probe_mounting_plates.py "$u/mount.json"
python scripts/validate_mounting_rims.py "$u/geometry.json" geometry
python scripts/validate_mounting_rims.py "$u/motion.json" motion
python scripts/check_mounting_rims.py "$u" --development
python scripts/validate_mounting_rims.py "$u/reserved.json" geometry --reserved
python scripts/validate_mounting_rims.py "$u/rmotion.json" motion --reserved
python scripts/check_mounting_rims.py "$u" --reserved
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
CARGO_TARGET_DIR="$PWD/target/stepped-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
sha256sum "$t"/optional/dcad/*.so
PYTHONPATH="$t/optional" python -c 'from dcad import _dcad; print(_dcad.__file__); assert hasattr(_dcad, "capture_joined")'
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/confirm/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
python scripts/time_stepped_cavities.py "$t/confirm/time.json"
python scripts/time_plate_finishes.py "$t/confirm/reg/time.json" --mounting
python scripts/check_stepped_cavities.py "$t/confirm"
python scripts/check_stepped_cavities.py docs/results/stepped-cavities --early
python scripts/check_stepped_cavities.py docs/results/stepped-cavities/confirm
python scripts/recover_stepped_cavities.py docs/results/stepped-cavities/confirm --check
```

To reproduce the trial table, use the indicated native builds
and save the same development geometry and motion modes in
`g2.json` and `m2.json` for the first, `geometry.json` and
`motion.json` for the second and `final/geometry.json` and
`final/motion.json` for the third. Save the original and initial
`scripts/probe_counterbores.py` results as `pilot.json` and
`new2.json` respectively. With `d27165d2d` and the latest
driver, run both development and first reserved modes in
`$t/current` and run
`python scripts/probe_shoulder_order.py "$t/current" "$t/current/order.json"`.
Recheck with `--early` at the root of the trial data. For the wire
inspection, copy [the example](stepped-cavities/inspect_steps.rs.gz)
after decompression to `crates/vcad-kernel/examples/inspect_steps.rs`
in a scratch checkout and run
`cargo run --release -p vcad-kernel --example inspect_steps`.


For the incidence trace on Linux, first run the Rust suite
above in a clean checkout with the default target directory.
Decompress [trace.rs](stepped-cavities/trace.rs.gz) and
[trace.sh](stepped-cavities/trace.sh.gz) into `$t` and run
`bash "$t/trace.sh" "$t"`. The helper adds a diagnostic main to
a copy of the differentiation crate and uses the latest release
dependencies. Use a clean build so selection is unambiguous.
