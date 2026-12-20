# Two circular through cuts in a bicubic block

For current clearance rules see [diagonal bores](diagonal-bores.md).
This report describes the earlier, axis-separated case.

Kernel `d20eb550` supports two circular openings in a polynomial roof
when a stock axis separates their footprints. The second difference
retains the first periodic wall, and both radii and centers can move
independently. In the [18-case probe](two-bores/paired.json), the
two previously refused disk pairs now pass on flat and raised graphs.
All 16 other cases match the [previous study](mixed-openings/paired.json).
The larger relative volume gradient error on the two new cases was
below 0.099% at 48 segments.

## Using the feature

```python
import dcad as dc
import torch

m = dc.Model()
r1 = m.param("left_radius", 1.5)
r2 = m.param("right_radius", 1.25)
spacing = m.param("spacing", 6.)
part = m.bicubic_block(12, 10, 8, [2., 2., 2., 2.])
for x, radius in ((3., r1), (3.+spacing, r2)):
    drill = m.cylinder(radius, 30).translate(x, 5., -5.)
    part = part.difference(drill)

program = m.compile(part)
theta = program.initial_theta(dtype=torch.float64, requires_grad=True)
v, f, _ = program(theta, circle_segments=48, mesh_dtype=theta.dtype)
a, b, c = v[f.long()].unbind(1)
volume = (a*torch.cross(b-a, c-a, dim=1)).sum()/6
volume.backward()
print(float(volume.detach()), theta.grad)
```

Use positive radii and through tools aligned with the block. Each
must extend below the bottom and above the entire control hull.
Keep clearance from every stock side. The second tool must have
a projected gap exceeding 1e-5 mm along X or Y. This certification
margin alone does not guarantee a usable mesh. Apply the final pose
after the cuts. Rebuild after structural edits and check replay for
lost orientation or correspondence.

## What changed

The [development baseline](two-bores/before.json) refused 6/6 cases.
After one bore the stock has seven faces and no linear trim stations.
The [previous Boolean recognizer](mixed-openings.md#construction-and-failed-trials)
already checked the cylinder and both rims before accepting a square
as the second cut. It explicitly declined another circular tool.

The [Boolean path](../../crates/solidgrad-booleans/src/roof.rs)
now applies the same separation proof to the bounding intervals of
both cylinders. The [bore construction](../../crates/solidgrad-booleans/src/roof/bore.rs)
verifies the original support radius, axis and cap incidence. The
new cylinder is parallel to that axis. Strict separation of their
projected intervals proves that adding its wall cannot cross the old
trim. Each bore retains four rational spline traces on the roof and
384 stations on each rim. These sampled vertices guide the mesh. The
STEP intersection curves come from composing the original polynomial
patch with rational quarter circles.

The [seeding code](../../crates/solidgrad-core/src/seed/roof.rs) follows the
twin of a trim edge to identify each cylinder. It verifies that the
first six stock surfaces and the first wall survive, then adds the
new cylinder's motion. Both walls retain the angular motion of the
stock frame. Axial spin of an individual drill leaves its stations
unchanged. The [Rust tests](../../crates/solidgrad-core/src/program/bicubic.rs)
check first-rim identities, a single twin pair for each periodic seam,
native derivatives and mesh agreement. The [Python tests](../../tests/test_bicubic_cuts.py)
cover both orders, horizontal and vertical pairs, motion on rotated
stock, contact and overlap.

A single circular cut uses the radial grid. The
[mesh dispatcher](../../crates/solidgrad-tessellate/src/lib.rs)
now distinguishes a second bore using the loop count. The pair uses
the [shared grid](../../crates/solidgrad-tessellate/src/opening.rs)
with one window for each opening. Each angular quadrant connects to
its window corner and retains every shared station. The bottom face
uses the separating axis with the largest projected gap. Opposite
quarter arcs connect across the gap in a strip. Two half-turns of
this construction meet along the edge between the facing extrema.
Corner fans complete the outside of the cap. The mesher tries fixed
split stations and checks every signed area before accepting the
layout. Connectivity can change when the separating axis, the split
station or the window assignment changes.

## Controlled edits

The [flat-roof study](two-bores/flat.json) changed one lift by ±1e-5 mm
on the two-bore stock. Both construction orders passed with one, two
and four height segments. All 12 cases retained the same indices and
topology signature. Position and normal replay in both directions
matched fresh evaluation within 2.67e-15 in their respective units.
At 24 segments the meshes had 2,177, 2,945 and 4,481 vertices
respectively. The older [single-bore issue](mixed-openings.md#edits-on-a-flat-roof)
remains open with two and four height segments.

The first report used the same key for the cut order and the result
of reverse replay. The [probe](../../scripts/probe_flat_bore.py) now
stores the order in `reverse_order` and reserves `reverse` for replay.
The rerun reproduced all 12 measurements with the extra label.

The [spacing study](two-bores/spacing.json) exercised 11 configurations
in both orders. All eight blind, touching, overlapping and submargin
cases were refused by export and capture. Fourteen separated pairs
exported valid STEP solids. Twelve passed the mesh checks at 24 and
48 segments. The 0.00002 mm gap produced an explicit orientation
error at capture in both orders. Both controls allowed the local edit
and refused moving one bore into the other during position and normal
replay.

## Diagonal clearance

The [angle sweep](two-bores/angles.json) keeps the midpoint at (6, 5)
mm and the radii at 1.5 and 1.25 mm. Vary the center line from 0° to
90° in 15° increments. All 42 pairs have strictly positive physical
clearance. Compare this distance with the larger of the two projected
gaps, computed by subtracting the sum of the radii from the absolute
center separation along each axis.

| Physical gap | Valid STEP and meshes | Explicit refusals | Refused angles |
| --- | ---: | ---: | --- |
| 0.1 mm | 8/14 | 6 | 30°, 45°, 60° |
| 0.5 mm | 12/14 | 2 | 45° |
| 1.25 mm | 14/14 | 0 | None |

All eight refusals had overlapping bounding rectangles. For example,
at 45° with a 0.5 mm gap, the center distance is 3.25 mm but each
axis separation is only about 2.30 mm, below 2.75 mm. The 34 accepted
pairs passed the volume, centroid, validity, directed edge and
orientation checks. This sweep measures geometry and meshing only.
The next study needs gradients and edited exports across these
diagonal layouts.

## Ordered evaluation

The [matrix](../kernel-targets.md#two-circular-openings) and
[executable protocol](../../scripts/validate_mixed_openings.py) at
`6af2e4c0` define the test before implementation. The six
[development evaluations](two-bores/dev.json) cover both orders on
flat, raised and rotated stock. The [independent evaluation](two-bores/reserved.json)
first used seed 391627 after committing the candidate. All 32 orders
on 16 stocks passed. The published cases are now regression inputs.

Use the [mixed study's checks](mixed-openings.md#ordered-evaluation)
with a disk at each position. Subtract both removed solids using
polar quadrature. The resulting volume and first moments provide the
reference for STEP, and complex-step derivatives of the integrals
provide shape gradients independently of the mesh. Increase the
second radius by 0.2 mm for the edited STEP. All 76 original and
edited exports reimported in OCCT as one valid solid with two inner
wires on each cap. Maximum relative volume error was below 3.01e-14.
Maximum centroid error was below 1.77e-11 mm.

The entries are median, 95th percentile and maximum over orders.
The first three rows use 48 segments. Motion error takes the worst
position and split-normal comparison at 24 segments over all 13
directions and two step sizes (1e-5 and 5e-6), including fresh
rebuilds, frozen replay, velocities and reverse projections. See the
[through-cut protocol](../kernel-targets.md#through-cut-motion-protocol)
for normalization.

| Metric | Development | Independent |
| --- | ---: | ---: |
| Relative mesh volume error | 1.88e-5 / 8.86e-5 / 8.86e-5 | 3.39e-5 / 8.72e-5 / 1.24e-4 |
| Scaled volume gradient error | 1.51e-3 / 1.51e-3 / 1.51e-3 | 1.48e-3 / 1.70e-3 / 1.77e-3 |
| Maximum absolute pose derivative | 1.39e-14 / 2.91e-14 / 3.01e-14 | 1.82e-14 / 3.57e-14 / 4.48e-14 |
| Motion error | 9.17e-10 / 9.17e-10 / 9.17e-10 | 7.26e-10 / 8.73e-10 / 9.33e-10 |

Reversing the order changed the 48-segment relative volume error
by at most 4.45e-16. The largest absolute difference in any volume
gradient component was below 3.67e-14.

## Native mesh and derivative checks

The [native diagnostic](two-bores/native.json) passed all 38 ordered
cases at both resolutions. Each solid had two cap faces with two
holes per face. The two ordinary f32 mesh assemblers agreed on
vertices and indices. All directed edges had a unique reverse,
all roof triangles faced the analytic corner normals, and the
smallest projected roof area was about 4.99e-4 mm². The roof shared
864 vertices at 24 segments and 960 at 48. These comprise the two
384-station rims and four outer edges. Each of 76 differentiable
captures recorded 38 analytical steps and 19 Boolean provenance
steps. There were zero local numerical probes and zero parameters
requiring a full numerical fallback.

Of the 14 additional spacing cases with valid solids, 12 passed.
On the 0.00002 mm gap, both ordinary meshes were closed but six
triangles at 24 segments and twelve at 48 disagreed with roof
normals. Both orders showed the same counts. Differentiable capture
refused all four affected meshes. Avoid relying on closure alone
when tessellating such thin webs.

## Regression checks

All [49 historical reports](two-bores/regressions.json), the
[rotated mesh study](two-bores/rotated.json) covering 120 cases,
the [two-square study](two-bores/squares.json) and the
[mixed opening study](two-bores/mixed.json) matched after accounting
for build metadata, timing and peak memory. The last two include
all 38 square and 76 mixed ordered evaluations, native audits
and the earlier spacing limitations. Rust passed 1,147 tests
with four ignored. The existing unreachable-pattern warning in
`crates/vcad-kernel-booleans/tests/seam_conformity.rs:73` remains.
Python passed 156 tests with five CUDA and nvdiffrast checks skipped.

## Cost

The [CPU profiler](../../scripts/profile_paired_squares.py) measures
both orders on the rotated development stock. Each process records
the first call and five warm calls per operation. Times below are
medians of warm medians in milliseconds across [run 1](two-bores/cost-1.json),
[run 2](two-bores/cost-2.json) and [run 3](two-bores/cost-3.json).
Build includes STEP serialization. Replay uses a 1e-5 mm change
to one roof lift. Velocity measures one lift direction, and reverse
combines position and split-normal pullbacks. Both derivative timings
exclude capture.

| First bore | Segments | Vertices | Split normals | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Left | 24 | 2,957 | 4,601 | 5.84 | 19.32 | 3.64 | 11.42 | 11.79 | 40.78 |
| Right | 24 | 2,957 | 4,601 | 5.74 | 18.60 | 3.58 | 10.63 | 11.55 | 41.43 |
| Left | 48 | 4,637 | 6,377 | 5.98 | 27.14 | 5.47 | 14.09 | 11.96 | 43.97 |
| Right | 48 | 4,637 | 6,377 | 6.01 | 28.36 | 5.93 | 14.96 | 11.97 | 44.56 |

At 48 segments the process medians across both orders ranged from
26.62 to 32.16 ms for capture and from 43.35 to 48.40 ms for
reverse. Peak process RSS was 690,424 KiB including Python and
libraries. The baseline did not produce a solid for this workload.
Performance against other kernels and GPU behavior remain unverified.

## Reproduce

Use Linux x86-64, Rust 1.100.1, Python 3.12.14, CPU PyTorch 2.16.0,
CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1. The host has four
AMD EPYC 9V74 vCPUs. The loaded `python/dcad/_dcad.abi3.so` had
SHA-256 prefix `b1366feb5a45` before and `43b46eb013b8` after.
Use the scripts at this checkpoint with kernel `d20eb550`.
The [study script](../../scripts/recheck_bores.sh) writes the inputs
and results under a new directory. Set `BEFORE` to the absolute path
of the older native diagnostic from `47222ad2`, following the
[rotated mesh instructions](rotated-mesh.md#reproduce).

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
d=target/review-bores
bash scripts/recheck_bores.sh "$d"
bash scripts/recheck_paired.sh "$d/mixed"
python scripts/verify_kernel_rechecks.py docs/results/two-bores/mixed.json --compare "$d/mixed"
python scripts/verify_kernel_rechecks.py docs/results/two-bores/squares.json --compare "$d/mixed/squares"
mkdir "$d/rotated"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --previous "$BEFORE" --reserved
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
python scripts/verify_kernel_rechecks.py docs/results/two-bores/rotated.json --compare "$d/rotated"
bash scripts/recheck_openings.sh "$d/verified"
python scripts/verify_kernel_rechecks.py docs/results/two-bores/regressions.json --compare "$d/verified"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for i in 1 2 3
do
    python scripts/profile_paired_squares.py --bores "$d/cost-$i.json"
done
```

For the baseline use a separate checkout at `6af2e4c0`. Build the
extension there and run `python scripts/validate_mixed_openings.py --bores target/before.json`.
That command exits nonzero after writing all six failures.
