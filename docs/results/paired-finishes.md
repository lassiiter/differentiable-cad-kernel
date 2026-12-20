# Independent rim treatments on two holes

[Protocol](../kernel-targets.md#two-independently-finished-openings)
and [geometry driver](../../scripts/probe_paired_finishes.py)
frozen at `25b0d099`. All 48 original programs stopped while
selecting the second rim at that revision. OCCT built all 48
references. At `ed9f934c` all 48 passed and the 16 reserved
programs passed on their first run. Seed 851963 is now regression
data. See the [manifest and checksums](paired-finishes/manifest.json).

## Example

```python
import dcad as dc
import torch

m = dc.Model()
r = m.param("hole", 2.)
c = m.param("chamfer", .5)
f = m.param("fillet", .35)
plate = m.cube(20., 15., 10.)
plate = plate - m.cylinder(r, 12.).translate(8., 7., -1.)
plate = plate.chamfer_edges(c, near=(8.+r, 7., 10.))
plate = plate - m.cylinder(1.5, 12.).translate(15., 7., -1.)
program = m.compile(plate.fillet_edges(f, near=(16.5, 7., 0.)))
theta = program.initial_theta()
moments = program.plate_moments(theta, circle_segments=48)
gradient, = torch.autograd.grad(moments[0], theta)
```

This supports one end per independent wall. Pick a point on
the intended bore opening. Each finish must leave a positive
cylindrical stem and clear the outside and the other opening.
Offsets are in mm. On opposing caps, projected expansions can
overlap if the two setbacks are separated along the drill axis
and each clears the other stem. If axial ranges overlap, the
builder conservatively requires separated expanded radii.

## Why the second operation failed

The first finish replaces the original pair of cylinder and
cap edges with two circular rails joined by a conical or
toroidal band. It also clears the unfinished bore certificate.
The single-finish builder required that certificate, while the
general proximity solver could not measure the new rails.

The [builder](../../crates/vcad-kernel-fillet/src/bore.rs)
now considers the other wall only when a certified pair remains.
It keeps the old rails in the proximity competition. The distance
from a point to a complete rail of radius R is the hypotenuse of
the axial offset and the radial difference from R. The kernel
uses this formula only on certified rails and excludes the
periodic seam. The general path still refuses unclassified
curved boundaries.

Store each cap, wall and band together. Topology mutation clears
both records. Carry them through material-frame selection,
angular sampling, frozen signatures, analytic seeding and
[continuous moments](plate-moments.md). The second blend
preserves the first surface rates and adds its own band velocity.
Changing either selected cap invalidates frozen replay.

## Validation

A and B drill the holes. F treats A and G treats B. The 48
original histories cross ABFG, ABGF and AFBG with two stocks,
four treatment pairs and two cap choices. The reserved cases
also vary centers, radii, sizes, X rotation and Y translation.
The reference always drills both holes before treating A then B.
OCCT independently constructs and integrates every reference.

Each history includes the starting shape and eight individual
±2% edits of the two radii and two finishes. Export through the
program and through the retained capture. Check solid count,
validity, surface kinds, the cylinder and band trims at each
opening, volume and centroid. Undo placement for local profile
checks. The mesh gate requires positive signed volume, paired
directed edges without duplicates and positive agreement of
all split normals with their triangle orientation.

| Cohort | Builds | STEP imports | Directional pairs | Worst relative STEP volume error | Largest centroid error (mm) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 432 | 864 | 672 | 4.45 × 10⁻¹⁶ | 8.57 × 10⁻¹⁵ |
| Reserved | 144 | 288 | 224 | 8.89 × 10⁻¹⁶ | 9.73 × 10⁻¹⁵ |

All passed. Maximum profile discrepancy was 1.25 × 10⁻¹⁴.
Maximum relative mesh volume error was 5.30 × 10⁻⁵. The lowest
normal cosine was 0.9978 or better. Native continuous volume and
centroid agreed with STEP to within 6.67 × 10⁻¹⁶ relative and
7.95 × 10⁻¹⁵ mm respectively. Median / p95 capture with normals
took 54.0 / 104.7 ms in the original study and 47.6 / 136.5 ms
in the reserved set. Process peak RSS including PyTorch and OCCT
was 771768 and 756368 KiB. Other tests ran concurrently.
Treat these as observed costs on this CPU host.

The motion driver checks six coordinates and a mixed direction
at 10⁻⁵ and 5 × 10⁻⁶. At both endpoints require the same
signature, indexed layout, orientation and agreement between
fresh and replayed positions and normals. Compare position
velocities, position and normal contractions and the adjoint.
For the solid, compare the volume and first moment contraction
with weights (1, 0.04, −0.03, 0.05) to independent OCCT
differences and fresh native differences. Repeat with weights
divided by 1000. Scale differences by max(1, absolute slopes).

All directional gates passed with analytic seeding. Peak mesh
derivative error across the checked quantities was 8.31 × 10⁻¹⁰.
The worst unscaled-weight mass contraction errors were 2.53 × 10⁻⁸
against fresh dcad and 6.99 × 10⁻⁸ against OCCT. See the
[original](paired-finishes/motion.json.gz) and
[reserved](paired-finishes/rmotion.json.gz) probes.

The first [moving selector tests](paired-finishes/foc.log.gz)
found four refusals of continuous mass derivatives. A query
depending on the bore center still took the numerical probe path.
At `4927ad75` an unambiguous certified rim selection with fixed
section type contributes zero direct velocity. Motion of the
underlying wall and cap is still differentiated. A tie refuses,
and a cap switch on the first operation invalidates replay even
when both finishes are fillets. The [moving run](paired-finishes/moving.json.gz)
uses the current radii in both pick expressions. All 224 repeated
reserved probes match the fixed-pick records exactly, including
all seed counts, physical rates and endpoint values.

The [web sweep](paired-finishes/web.json.gz) changes only B's
center so the projected gap between expanded rims is prescribed.
With both on top, capture and direct STEP refused 96/96 conflicts
or sub-tolerance webs (−0.1, −10⁻⁶, 0 and 5 × 10⁻⁹ mm).
All 48 cases at 10⁻⁷ and 10⁻⁵ mm passed. All 24 controls with
opposite caps and projected gap −0.1 mm also passed. Axial
separation leaves both stems clear.

## Limits and next priority

The study covers one finish per bore on two parallel through
holes. It does not establish support for treating both ends of
one hole, arbitrary blends, tilted tools, tight axial interlocks,
general trimmed mass integration or reliable reconstruction from
photographs. The next priority is exterior edges after drilling.
The [existing controls](paired-finishes/reg/single/outer.json.gz)
report 1542 planar faces and one cylinder for both treatments on
sharp stock. The rounded stock returns two refusals. In the
sharp-stock fillet, the extra curved patch is absent even though
the reimported solid is valid and volume is within tolerance.

## Reproduce

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/round85
mkdir -p "$t/reg/single"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so
# At 25b0d099, before changing the kernel
python scripts/probe_paired_finishes.py "$t/base.json"
# Rebuild at ed9f934c for the original paired tests
python scripts/probe_paired_finishes.py "$t/geometry.json" --edits
python scripts/probe_paired_finishes.py "$t/reserved.json" --edits --reserved
python scripts/probe_paired_motion.py "$t/motion.json"
python scripts/probe_paired_motion.py "$t/rmotion.json" --reserved
# Rebuild at the final checkpoint for the moving-selector checks
python scripts/probe_paired_web.py "$t/web.json"
python scripts/probe_paired_motion.py "$t/moving.json" --reserved --moving
python scripts/check_paired_finishes.py "$t"
python -m pytest -q tests/test_paired_finishes.py tests/test_plate_moments.py tests/test_bore_orders.py
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
python scripts/check_paired_finishes.py docs/results/paired-finishes
python scripts/check_bore_orders.py docs/results/paired-finishes/reg
python scripts/check_plate_moments.py docs/results/paired-finishes/reg
```

For the regression inputs use the [round 83](bore-orders.md#reproduction)
and [round 84](plate-moments.md#reproduction) commands with
`t=target/round85/reg`. Keep every output directory separate
from previous evidence. Rebuilding changes the loaded binary.
Use a fresh Python process after each build.

The full Rust run started on the first candidate and passed 1195
with four ignored. All 30 dcad-core tests passed again after the
selector change. The rebuilt `python/dcad/_dcad.abi3.so` passed
557 Python tests. The 18 skips cover 13 optional joined-study
checks and five CUDA checks. Neither GPU execution nor performance
on independent CAD workloads has been verified.

The previous single-hole and two-hole suites retained 288 passing
builds, 336 derivative pairs and 108 web decisions. All 32 continuous
recovery runs and 256 plate derivative checks passed. The previous
mesh fitting bias and four exterior limitations remain reproducible.
