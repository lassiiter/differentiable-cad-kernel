# Finishing an entire mounting pattern

Round 95 follows the [multiple opening protocol](../kernel-targets.md#multiple-independent-finished-openings)
at `9a881bf9`. Drill the holes first. A sharp or vertically rounded
rectangular plate can now carry one independent chamfer or fillet
per through hole. All [48 mounting plates](mounting-rims/mount.json.gz)
passed, up from [24](arc-clearance/final/reg/mount.json.gz). The
largest tested pattern has eight holes with a treatment on every hole.

## Example

This 20 × 15 × 10 mm plate has two chamfers on top and a fillet
on the underside. The near points lie on the initial bore circles.
Here the editable dimension is the fillet radius.

```python
import dcad as dc
import torch

m = dc.Model()
size = m.param("middle", 0.35)
plate = m.cube(20., 15., 10.)
for x, y, r in [(5., 5., 1.5), (15., 5., 1.25), (10., 10., 1.)]:
    plate = plate - m.cylinder(r, 12.).translate(x, y, -1.)
plate = plate.chamfer_edges(0.3, near=(6.5, 5., 10.))
plate = plate.fillet_edges(size, near=(16.25, 5., 0.))
plate = plate.chamfer_edges(0.4, near=(11., 10., 10.))
program = m.compile(plate)
theta = program.initial_theta(dtype=torch.float64)
volume = program.plate_moments(theta)[0]
rate, = torch.autograd.grad(volume, theta)
print(volume.item(), rate.item())
```

The [example](mounting-rims/example951.log.gz) gives 2,847.569404 mm³
and a volume derivative of −1.290521 mm². Rebuild after changing a
selection, even when the number of faces stays the same.

## How the history survives

The [pilot](arc-clearance/mountpilot.json.gz) failed on all 24 third
treatments through direct export and capture. The B-rep held only
the latest and preceding (cap, cylindrical wall, transition) triples.
Adding half-edges while splicing a new band clears topology-specific
information. Keeping the third triple alone would lose an older
surface and make both selection and derivatives unreliable.

[Topology](../../crates/vcad-kernel-topo/src/lib.rs) now keeps the
older triples too, in construction order. All are cleared on ordinary
topology edits. The [rim builder](../../crates/vcad-kernel-fillet/src/bore.rs)
restores the previous triples only after replacing the selected
loop with the new analytic band. Rust users constructing `Topology`
with exhaustive struct literals need to initialize the new
`earlier_bore_finishes` field. `Topology::new()` initializes
it to an empty vector. The list of other cylinders
still includes earlier finished walls. Their two ends compete for
nearest distance but neither end can be selected for another finish.
The clearance test checks every prior setback, including projected
overlap when opposite lips extend into the same axial interval.
That last condition is conservative.

The [derivative rule](../../crates/dcad-core/src/seed/bore.rs)
requires the entire previous sequence followed by exactly one
new triple on an untreated wall. The existing rail sampler, moment
integrator, frozen signature and motion synthesis already consume
the ordered iterator. The [Rust test](../../crates/vcad-kernel/tests/bore_rims.rs)
checks out-of-order splices, paired edges and invalidation.
[Python tests](../../tests/test_mounting_rims.py) switch the first
of three picks between equal holes with the final two unchanged.
Replay rejects the change. Other tests cover ties, clearance to
the first lip, both cap directions and the first radius derivative.

## Evidence

The 48 regular patterns use four, six or eight through holes on
a 6 mm pitch. The checks cover both STEP paths against Open CASCADE,
positive oriented meshes, shared radius and treatment size gradients
and continuous volume and centroid. This screen shares dimensions
across holes. The deeper test below edits each hole independently.

The [three-hole driver](../../scripts/validate_mounting_rims.py)
varies the plate corners, treatment types, end planes and construction
order. At each nominal shape and each independent ±2% dimension
edit, compare both STEP exports with a separate CadQuery construction.
Check one valid solid, the wall and transition surfaces, full trim
circumferences, heights, sorted face areas, volume and centroid.
For paired construction orders compare the moments, volume gradients,
surface counts, volumes and centers. This does not require identical
triangle order between different programs.

| Cohort | Programs | Builds | STEP reimports | Derivative pairs |
| --- | ---: | ---: | ---: | ---: |
| [Development](mounting-rims/geometry.json.gz) | 24 | 312 | 624 | [432](mounting-rims/motion.json.gz) |
| [Reserved](mounting-rims/reserved.json.gz) | 12 | 156 | 312 | [216](mounting-rims/rmotion.json.gz) |

The [development check](mounting-rims/dev951.log.gz) passed before
opening seed 953241. The [reserve](mounting-rims/res951.log.gz)
uses new radii, sizes, yaw and translation with the same centers.
It is now regression data. All builds pass with the same native
binary. At each nominal program test the eight coordinate
directions and one mixture at 10⁻⁵ and 5 × 10⁻⁶. Each sign requires
fresh and frozen positions, normals, matching layout and valid
oriented meshes. Compare velocity and adjoint projections, the
continuous volume gradient, and a weighted sum of the four property
derivatives against native and OCCT central differences.

Errors below pool both cohorts. Each STEP file contributes one
value. For mesh slopes take the maximum relative error over the
six nonzero volume rates per build. Motion includes fresh and
frozen differences and the adjoint test. Property differences
use both the original and rescaled weights. See the
[checker](../../scripts/check_mounting_rims.py) for normalization.

| Error | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| Relative STEP volume | 1.11e-16 | 4.44e-16 | 8.88e-16 |
| STEP center in mm | 3.66e-15 | 7.59e-15 | 1.4e-14 |
| Mesh volume slope | 0.00513 | 0.00535 | 0.00537 |
| Continuous volume slope, scaled | 2.71e-15 | 8.33e-15 | 9.71e-15 |
| Motion per pair | 2.74e-10 | 7.34e-10 | 1.45e-09 |
| Weighted properties per pair | 9.58e-10 | 2.61e-08 | 1.06e-07 |

To check for cancellation in the weighted sum, the
[section integral](../../scripts/probe_mounting_moments.py)
independently subtracts each cylindrical stem and integrates
the remaining annulus across the chamfer depth or fillet angle.
It uses 16- and 32-point Gauss–Legendre quadrature, transforms
the result into world coordinates and uses complex steps of
10⁻²⁰ for each of the eight variables. Comparing the four values
and 32 individual partials per program with the
[native results](mounting-rims/moments.json.gz), the maximum
absolute difference divided by max(1, |reference|) was 3.31 × 10⁻¹³.
This additional check was introduced after the development results.
It applies to all 36 nominal shapes.

## Cost and regression checks

The [Rust suite](mounting-rims/rust951.log.gz) passed 1,202 tests
with four ignored. The [Python suite](mounting-rims/suite951.log.gz)
passed 634 with 13 optional joined-bore tests and five GPU tests
skipped. Separately, the [optional wheel](mounting-rims/joined951.log.gz)
passed the 24 tests in the four joined-bore files. Its binary
is distinct from the default extension. The ignored
[reader test](mounting-rims/void951.log.gz) passed on six
[CadQuery void fixtures](mounting-rims/voids.json.gz). The
remaining ignored Rust cases are two diagnostics and an
optimization performance test.

The [CPU sample](mounting-rims/time.json.gz) followed the sweeps
and test suites. Each program had one initial run followed by eight
shuffled repetitions. With two Rayon threads, one OpenMP thread,
one OpenBLAS thread and 48 segments, times in milliseconds cover
capture with normals, mesh volume loss with backward and STEP
serialization from the retained handle. They exclude compilation,
continuous properties and reimport.

| Stock | Order | Runs | Capture median | Gradient median | STEP median | Total median | Total p95 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sharp | Forward | 48 | 58.87 | 4.34 | 1.39 | 64.33 | 93.71 |
| Sharp | Reverse | 48 | 58.00 | 4.38 | 1.41 | 63.95 | 89.81 |
| Rounded | Forward | 48 | 67.53 | 4.95 | 1.53 | 73.56 | 103.62 |
| Rounded | Reverse | 48 | 68.27 | 4.83 | 1.46 | 74.28 | 96.92 |

Peak process RSS including Python was 703 MiB.
For an unchanged workload compare the [previous](arc-clearance/time.json.gz)
and [current](mounting-rims/arc/time.json.gz) arc-clearance programs.
Each group has 96 warm measurements. Medians are in milliseconds.

| Gap in mm | Earlier total | Current total | Change |
| ---: | ---: | ---: | ---: |
| 0.10000 | 12.46 | 13.05 | +4.8% |
| 0.00100 | 12.55 | 13.21 | +5.2% |
| 0.00001 | 15.18 | 15.80 | +4.1% |

The gradient alone was 10.5–14.9% slower across these separate
measurements. To check machine variation, [rebuild the earlier revision](mounting-rims/earlier951.log.gz)
on the same instance. Run the 36 programs in four batches in this order,
[earlier](mounting-rims/repeat/old1/time.json.gz),
[current](mounting-rims/repeat/new1/time.json.gz),
[current](mounting-rims/repeat/new2/time.json.gz),
[earlier](mounting-rims/repeat/old2/time.json.gz).
[All four runs](mounting-rims/repeat951.log.gz) pass the slope and seeding
checks. Pool the three gaps and both repeats for 576 warm measurements
per revision.

| Median in ms | Earlier | Current | Change |
| --- | ---: | ---: | ---: |
| capture | 10.979 | 11.092 | +1.0% |
| gradient | 1.284 | 1.313 | +2.2% |
| step | 0.458 | 0.459 | +0.1% |
| total | 12.823 | 12.959 | +1.1% |

The two earlier batches had gradient medians of 1.204 and
1.373 ms. The two current batches fell between them at 1.291
and 1.344 ms. The larger initial difference did not recur.
These short CPU runs cannot isolate a small code effect from
variation between batches.

The previous [single selections](mounting-rims/pattern/geometry.json.gz),
[paired finishes](mounting-rims/paired/geometry.json.gz) and
[rounded corners](mounting-rims/corners/geometry.json.gz) remain
regression cases. The [check log](mounting-rims/check951.log.gz)
includes web and corner thresholds. On the [tight arc test](mounting-rims/arc/fmotion8.json.gz),
208 pairs pass and 44 still require a fresh capture.

These results cover separated openings. They do not establish
support for repeated finishes on one wall, intersecting lips,
arbitrary mixtures with exterior blends, drilling after multiple
treatments or general CAD performance parity.

## Counterbores

The [next pilot](mounting-rims/counter.json.gz) combines a through
drill of radius 1.5 mm with a concentric blind cut of radius 2.75 mm
and depth 3 mm. Across two cut orders, both end planes, one or two
holes and both plate shapes, all 16 solids match the reference
counts, volume and centroid on both STEP paths. All
[128 motion pairs](mounting-rims/cmotion.json.gz) pass. The worst
relative mesh volume derivative error is 0.087%. All 16 calls to
`plate_moments` reject the stepped walls. The
[next protocol](../kernel-targets.md#stepped-cylindrical-cavities)
separates continuous integration from mesh agreement.

## Reproduction

The [manifest](mounting-rims/manifest.json) identifies native source
`ef864f97`, the validation revision, loaded binary and dependencies.
Some measurements were run before the source commit. Use the binary
hash to associate each run with the tested source. Run from a
prepared CPU environment. For the old refusals see the previous
[reproduction instructions](arc-clearance.md#reproduction).

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/mounting-rims
mkdir -p "$t"/{pattern,paired,arc,corners}
maturin develop --release --locked --uv
python scripts/probe_mounting_plates.py "$t/mount.json"
python scripts/validate_mounting_rims.py "$t/geometry.json" geometry
python scripts/validate_mounting_rims.py "$t/motion.json" motion
python scripts/check_mounting_rims.py "$t" --development
python scripts/validate_mounting_rims.py "$t/reserved.json" geometry --reserved
python scripts/validate_mounting_rims.py "$t/rmotion.json" motion --reserved
python scripts/check_mounting_rims.py "$t" --reserved
python scripts/probe_mounting_moments.py "$t"
python scripts/probe_counterbores.py "$t/counter.json"
python scripts/probe_counterbores.py "$t/cmotion.json" --motion
u=$t/pattern
python scripts/validate_pattern_rims.py "$u/geometry.json" geometry
python scripts/validate_pattern_rims.py "$u/reserved.json" geometry --reserved
python scripts/probe_pattern_layout.py "$u/layout.json" --stride 4
python scripts/validate_pattern_rims.py "$u/motion.json" motion
python scripts/validate_pattern_rims.py "$u/rmotion.json" motion --reserved
u=$t/paired
python scripts/probe_paired_finishes.py "$u/geometry.json" --edits
python scripts/probe_paired_finishes.py "$u/reserved.json" --edits --reserved
python scripts/probe_paired_web.py "$u/web.json"
python scripts/probe_paired_motion.py "$u/moving.json" --reserved --moving
python scripts/probe_paired_motion.py "$u/motion.json"
python scripts/probe_paired_motion.py "$u/rmotion.json" --reserved
python scripts/probe_pattern_certification.py "$t/cert.json"
python scripts/probe_pattern_certification.py "$t/threshold.json" --threshold
python scripts/probe_arc_finish.py "$t/arc/finish8.json"
python scripts/probe_arc_finish.py "$t/arc/fmotion8.json" --motion
python scripts/probe_arc_replay.py "$t/arc/replay.json"
python scripts/validate_corner_trims.py "$t/corners/geometry.json" geometry
python scripts/validate_corner_trims.py "$t/corners/motion.json" motion
python scripts/validate_corner_trims.py "$t/corners/reserved.json" geometry --reserved
python scripts/validate_corner_trims.py "$t/corners/rmotion.json" motion --reserved
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
maturin build --release --locked --features extension-module,joined-bore-study -j 2 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
sha256sum "$t"/optional/dcad/*.so
PYTHONPATH="$t/optional" python -c 'from dcad import _dcad; print(_dcad.__file__); assert hasattr(_dcad, "capture_joined")'
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
python scripts/time_plate_finishes.py "$t/time.json" --mounting
python scripts/check_mounting_rims.py "$t"
python scripts/time_plate_finishes.py "$t/arc/time.json" --arc
mkdir -p "$t/prior" "$t/earlier"
git archive 9a881bf9 Cargo.lock Cargo.toml crates python pyproject.toml LICENSE NOTICE README.md | tar -x -C "$t/prior"
CARGO_TARGET_DIR="$PWD/target" maturin build --release --locked -j 2 --manifest-path "$t/prior/crates/dcad-py/Cargo.toml" --out "$t/earlier"
python -m zipfile -e "$t"/earlier/*.whl "$t/old"
sha256sum "$t"/old/dcad/*.so python/dcad/*.so
for run in old1 new1 new2 old2; do
    mkdir -p "$t/repeat/$run"
    src=python
    if [[ $run == old* ]]; then src="$t/old"; fi
    PYTHONPATH="$src" python scripts/time_plate_finishes.py "$t/repeat/$run/time.json" --arc
done
REPEAT_DIR="$t/repeat" PYTHONPATH=scripts python -c 'import os; from check_arc_clearance import mixed, specs, target, Path; [mixed.timing(d,specs=specs,target=target) for d in Path(os.environ["REPEAT_DIR"]).iterdir()]'
python scripts/check_mounting_rims.py docs/results/mounting-rims
```
