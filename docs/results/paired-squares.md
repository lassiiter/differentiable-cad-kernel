# Two square through cuts in a bicubic block

At `8eedd1ef`, two aligned square cutters can pass through one
bicubic block in separate Boolean operations. Both cut orders passed
on all three development stocks and all 16 independent stocks. All
76 original and edited STEP exports imported as single valid solids
with two holes on the roof and base. The earlier kernel refused the
second cut.

## Using the feature

```python
import dcad as dc
import torch

model = dc.Model()
left = model.param("left_half_width", 1.5)
right = model.param("right_half_width", 1.25)
part = model.bicubic_block(12, 10, 8, [2., 2., 2., 2.])
for cx, r in ((3., left), (9., right)):
    tool = model.cube(2*r, 2*r, 30).translate(cx-r, 5-r, -5)
    part = part.difference(tool)

program = model.compile(part)
theta = program.initial_theta(dtype=torch.float64, requires_grad=True)
v, f, _ = program(theta, circle_segments=48, mesh_dtype=torch.float64)
a, b, c = v[f.long()].unbind(1)
volume = (a*torch.cross(b-a, c-a, dim=1)).sum()/6
volume.backward()
print(float(volume.detach()), theta.grad)
```

Keep both tools aligned with the block and fully through its control
hull. Leave clearance between the openings and from the outer edges.
The tests cover square footprints on 12 × 10 mm stock. The construction
also accepts aligned rectangles. General rectangle dimensions, arbitrary
sequences and near-contact gradients remain outside the validated range.
Apply the final pose to the cut solid. Capture again after structural
edits and reject steps that lose orientation or correspondence.

## What changed

The [Boolean recognizer](../../crates/solidgrad-booleans/src/roof.rs)
formerly required six stock faces. After one square cut there are ten.
The new path recognizes a marked graph roof, one rectangular cut,
the original six exterior supports, four planar hole walls and the
complete station table. It checks the old footprint against its walls
and requires separation along a stock axis by more than the existing
1e-5 mm certification margin. Only then can the second cut append
a loop to each cap without crossing an existing trim. The first
wall references and station identities survive the operation.
The same [constant-parameter curve construction](roof-cuts.md)
supplies the four new roof edges.

The [geometry-only trial](paired-squares/geometry.json) passed all
12 STEP imports. Its generic mesh had unpaired edges and changed
split-normal indices during local edits in all six cases. At 48
segments the maximum scaled volume gradient error reached 71.4%.

The [structured mesher](../../crates/solidgrad-tessellate/src/opening.rs)
now removes two sets of cells from a common grid and connects each
opening to its own rows. On the base it orders the two rectangular
loops along a separating axis and connects them with a central strip.
[This trial](paired-squares/grids.json) passed all six motion checks
but still used numerical derivative probes. The [surface derivative
code](../../crates/solidgrad-core/src/seed/roof.rs) now copies the previous
tool's rates with the stock and assigns the new wall rates from the
second tool. The [Rust test](../../crates/solidgrad-core/src/program/bicubic.rs)
checks that local probe and full fallback counts are zero.

### Spacing limits

Two separated footprints can occupy the same coarse grid cell.
The [first spacing sweep](paired-squares/separation.json) exposed
open meshes at gaps of 0.6, 0.1 and 0.00002 mm. In the overlapping
grid regions, place one shared row inside the gap. Quantize its
material coordinate to a power-of-two spacing at most one quarter
of the gap. This keeps the coordinate fixed within a smooth regime
while allowing regridding at a sampling transition. Adjacent strips
traverse their shared intervals in opposite directions.

The [shared-row trial](paired-squares/rail.json) restored closure.
On the 0.00002 mm curved web, however, triangles with positive
projected areas still pointed away from the surface normal at one
or more corners. This affected 48 triangles at 24 segments and
45 at 48. The [differentiable mesher](../../crates/solidgrad-tessellate/src/frozen.rs)
now checks both projected orientation and agreement with analytic
corner normals on multi-opening graph roofs during capture and replay.

The [final sweep](paired-squares/spacing.json) returned closed, oriented
meshes at 0.1, 0.6, 1.2 and 3.25 mm, and on the vertical and diagonal
pairs. At 0.00002 mm the differentiable capture explicitly rejected
the unresolved mesh. The exact STEP solid remained valid. The
submargin, touching, overlapping and shallow tools were refused.
Both replay entry points accepted the local edit and rejected a move
into the other opening. The [Python regressions](../../tests/test_bicubic_cuts.py)
also cover exact contact and both radius derivatives on a flat roof.

## Ordered evaluation

The [frozen protocol](../kernel-targets.md#two-separated-square-through-cuts)
and [driver](../../scripts/validate_paired_squares.py) at `7829c2b3`
use 13 parameters. These are height, four lifts, two centers, two
half-widths and two pose angles. The original [development baseline](paired-squares/before.json)
scored 0/6. The [development run](paired-squares/dev.json) scored
6/6. Seed 205831 was first run on the committed candidate.
The [independent evaluation](paired-squares/reserved.json) scored
32/32 across 16 stocks in both orders. Reversing the operation order
changed the largest absolute component of the 48-segment volume
gradient by at most 2.85e-14.

For each order the edit increases the second half-width by 0.2 mm.
Compute the expected volume and first moments by adding the two
single-cut integrals and subtracting one uncut block. Complex-step
differentiation of these integrals gives the shape reference.
OCCT checked the two interior wires on each cap, center, volume,
solid count and validity before and after editing. Across 76 imports
the largest relative volume error was 1.12e-15 or less and the
largest centroid error was below 1.03e-14 mm.

The table gives medians, 95th percentiles and maxima across orders.
The first three metrics use 48 segments. The last takes the worst
error at 24 segments across all 13 directions, two step sizes and
the forward, reverse, fresh-build and frozen checks for positions
and split normals. See [normalization](../kernel-targets.md#through-cut-motion-protocol).

| Metric | Development | Independent |
| --- | ---: | ---: |
| Relative mesh volume error | 8.67e-6 / 4.86e-5 / 4.86e-5 | 1.16e-5 / 2.60e-5 / 2.98e-5 |
| Scaled shape gradient error | 7.45e-4 / 7.90e-4 / 7.90e-4 | 7.43e-4 / 7.90e-4 / 7.98e-4 |
| Maximum absolute pose derivative | 1.15e-14 / 1.40e-14 / 1.40e-14 | 9.66e-15 / 1.98e-14 / 2.70e-14 |
| Motion error | 9.17e-10 / 9.17e-10 / 9.17e-10 | 8.25e-10 / 9.19e-10 / 9.47e-10 |

The [18-case probe](paired-squares/paired.json) changed only the
square pairs on flat and raised graph blocks. Six single cuts and
all four plain-stock pairs retained their previous results. The
six graph pairs containing disks still report unsupported intersections.
All published inputs now count as regression cases.


## Native meshes and derivative sources

The [Rust diagnostic](../../crates/solidgrad-core/examples/inspect_square_pair.rs)
compares the two ordinary f32 mesh entry points and inspects each
differentiable capture. [All 38 orders](paired-squares/native.json)
passed at 24 and 48 segments. Each solid had 376 trim stations and
two faces with two inner loops each. The ordinary entry points agreed
on vertices and triangle indices. Every directed edge occurred once
with one reverse. The roof shared 480 and 576 vertices respectively
with the rest of the mesh. The smallest projected roof triangle area
was about 4.99e-4 mm². Every triangle agreed with the roof normal at
all three corners. Each of the 76 captures reported 38 analytical
steps, 19 Boolean provenance steps, zero local probes and zero
parameters using full numerical fallback.

Six of seven additional spacing cases passed the same checks. At a
0.00002 mm gap both ordinary meshes still return the closed triangles
with the corner disagreements described above. Check normals before
using ordinary meshes near contact. The [12-gap sweep](paired-squares/web.json)
found successful differentiable captures for 6/12, 8/12 and 10/12 gaps
at 24, 48 and 96 segments respectively. The smallest accepted gaps
were 0.002, 0.0005 and 0.0001 mm on this particular roof. Other
curvatures and grid alignments may require different resolutions.

## Regression checks

All [49 historical reports](paired-squares/regressions.json) and
[three rotated mesh reports](paired-squares/rotated.json) matched
after accounting for build metadata, memory and timings. These
include 120 rotated single-cut cases. Rust passed 1,145 tests with
four ignored and an existing unreachable-pattern warning in
`crates/vcad-kernel-booleans/tests/seam_conformity.rs:73`. Python
passed 148 with five CUDA and nvdiffrast checks skipped.

The [initial concurrent run](paired-squares/loaded.json) passed 147
and failed one timing assertion. Pattern synthesis took 26.60 ms
against a 10 ms limit while builds and rechecks ran. In 50 repetitions
[under load](paired-squares/pattern-loaded.json), the median was
6.65 ms, the maximum 30.91 ms and 16 calls exceeded the threshold.
On the [idle host](paired-squares/pattern-idle.json) the median was
0.115 ms and the maximum 0.552 ms or less. The full idle rerun passed
with the original test and threshold. The timing assertion remains
sensitive to concurrent jobs.

## Cost

On the rotated development stock, the [profiler](../../scripts/profile_paired_squares.py)
measures the first opening alone and both openings together. Times
are milliseconds. In each process, record the first call separately
and take the median of five warm calls. The table reports the median
of those medians across [run 1](paired-squares/cost-1.json),
[run 2](paired-squares/cost-2.json) and [run 3](paired-squares/cost-3.json). Build
includes STEP serialization. Replay columns separate positions and
split normals. Velocity uses one lift direction. Reverse combines
position and normal pullbacks. Both derivative timings exclude capture.

| Cuts | Segments | Vertices | Split normals | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 24 | 891 | 1,203 | 0.59 | 4.74 | 0.49 | 2.78 | 2.72 | 10.58 |
| 2 | 24 | 1,045 | 1,561 | 1.03 | 7.73 | 1.62 | 5.38 | 5.55 | 19.48 |
| 1 | 48 | 2,683 | 3,091 | 0.57 | 9.92 | 1.06 | 4.66 | 3.07 | 14.36 |
| 2 | 48 | 2,725 | 3,337 | 1.04 | 14.83 | 3.51 | 8.74 | 5.72 | 22.78 |

With both cuts at 48 segments, capture medians ranged from 14.34 to
14.90 ms and reverse medians from 22.72 to 23.97 ms. Process peak
RSS reached 684,988 KiB including Python and its libraries. Adding
the second cut increases the parameter count from ten to thirteen
and adds trim samples and orientation checks. Position replay took
over three times as long at both resolutions. Profiling that cost
could help with longer edit histories. These are different workloads.
Performance against other kernels and GPU behavior remain unverified.
## Reproduce

Use Linux x86-64, Rust 1.100.1, Python 3.12.14, CPU PyTorch 2.16.0,
CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1. Measurements ran on four
AMD EPYC 9V74 vCPUs. The baseline loaded
`python/dcad/_dcad.abi3.so` with SHA-256 prefix `0899b03fa387` and
the candidate loaded `fa3c9de5c83c`. Use the scripts and Rust
diagnostic from this checkpoint with kernel `8eedd1ef`.
For the [rotated mesh comparison](rotated-mesh.md#reproduce), set
`BEFORE` to the absolute path of the example built at `47222ad2`.
Write results to a new directory.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
d=target/pair-review
mkdir -p "$d"
python scripts/probe_paired_openings.py "$d/paired.json"
python scripts/validate_paired_squares.py "$d/dev.json"
python scripts/validate_paired_squares.py "$d/reserved.json" --reserved
python scripts/probe_square_separation.py "$d/spacing.json"
python scripts/probe_square_separation.py "$d/web.json" --sweep
cargo build --release --locked -p dcad-core --example inspect_square_pair
python scripts/probe_paired_native.py "$d/native.json"
cargo build --release --locked -p dcad-core --example inspect_opening_mesh
mkdir "$d/rotated"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --previous "$BEFORE" --reserved
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
python scripts/verify_kernel_rechecks.py docs/results/paired-squares/rotated.json --compare "$d/rotated"
bash scripts/recheck_openings.sh "$d/verified"
python scripts/verify_kernel_rechecks.py docs/results/paired-squares/regressions.json --compare "$d/verified"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for i in 1 2 3
do
    python scripts/profile_paired_squares.py "$d/cost-$i.json"
done
```

For the development baseline run `validate_paired_squares.py` at
`7829c2b3` with the previous kernel. The baseline and geometry-only
attempt exit nonzero after saving their failures. The [trial archive](paired-squares/trials.json)
contains patches against that revision and hashes of the loaded
extension. Use a scratch checkout, apply one patch and rebuild.
Run the development validator for the geometry and grid trials.
Run the spacing probe for the grid and shared-row trials. In those
reports the revision denotes the unmodified base of the patch.

To reproduce the pattern timing probe, use the test's own objective
and setup at this checkpoint. The timed field comes from the backward
pass. Run on an otherwise idle host and repeat during the concurrent
Rust build and rechecks to investigate scheduler sensitivity.

```bash
{
    echo 'import torch, dcad as dc'
    echo 'from test_gradcheck import mesh_objective'
    echo 'for _ in range(50):'
    sed -n '810,827p' tests/test_gradcheck.py
    echo '    print(meta4.backward_timing_ms["synthesis_ms"])'
} | PYTHONPATH=tests python
```
