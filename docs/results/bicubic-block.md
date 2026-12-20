# Editable bicubic blocks

## Authoring

`Model.bicubic_block(sx, sy, sz, offsets)` builds a rectangular base
at z = 0, four vertical walls and one bicubic Bézier roof. The rim
height is sz. The four interior controls have heights sz + offset
in order (1,1), (2,1), (1,2), (2,2), with x varying first. Their
heights influence the surface smoothly. The surface generally does
not pass through them. All dimensions and control heights must be
finite and positive. This sufficient condition for positive thickness
conservatively rejects some graphs that would still remain above zero.

```python
import dcad as dc
import torch

m = dc.Model()
lift = m.param("lift", 2.)
p = m.compile(m.bicubic_block(12., 10., 8., [lift, -1., 4., -3.]))
theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
v, f, meta = p.forward(theta, circle_segments=48, mesh_dtype=theta.dtype)
a, b, c = v[f.long()].unbind(1)
volume = (a * torch.cross(b, c, dim=1)).sum() / 6
sensitivity, = torch.autograd.grad(volume, theta)
p.export_step([3.], "edited.step")
```

The continuous volume here is 975 mm³ with sensitivity 7.5 mm³ per
millimeter of lift. The example computes the signed mesh volume and its
gradient. Rebuild after substantial edits. The local frozen evaluator
checks correspondence within 0.001 mm, even when topology is unchanged.
An initial timing attempt that changed one control by 0.25 mm moved a
sample by 0.04938 mm and correctly raised a correspondence error.
The timing script uses a 1e-5 mm edit for local replay. The public tests
cover both local reuse and a larger edit via fresh capture.

## Representation and reference

The [Rust implementation](../../crates/solidgrad-core/src/program/bicubic.rs)
uses the box topology and its five planar supports. It replaces the sixth
support with a degree (3,3) B-spline clamped at 0 and 1. The regular XY
control lattice gives x = Xu and y = Yv. Each boundary segment agrees
with its straight topological edge. The surface remains a spline when
all offsets vanish, so raising a flat roof needs no support change.

The [seed path](../../crates/solidgrad-core/src/seed.rs) differentiates the
scalar expressions, applies the same linear map to the rates of all 16
poles and moves the positive side planes with X and Y. The native test
checks all seven parameter velocities against Bernstein basis functions,
including zero lift, and requires zero local or full probes. The Python
tests check expression ownership and the failure behavior at nonsmooth
dimensions and offsets.

For height H and offsets dᵢ, each cubic Bernstein basis integrates to
1/4 over [0,1]. Thus V = XY(H + Σdᵢ/16) and each dV/ddᵢ = XY/16.
The [validator](../../scripts/validate_bicubic_block.py) integrates
the first moments with four Gauss points per axis. The highest degree
is six per axis for the squared height, within the degree-seven rule.
It rotates the expected centroid, compares the imported STEP solid
with the exact volume and centroid and repeats with width increased by
5%, d₂ raised by 0.25H and d₃ lowered by 0.10H. Every mesh edge must
have one oppositely oriented mate and every triangle must have positive
dot product with each of its three split normals.

## First evaluation

The [baseline](bicubic-block/before.json) at `e03aa7c6` has no public
constructor. The [earlier exchange study](spline-scales.md#step-exchange)
used a standalone Rust example. The first implementation at `8f99f766`
passed [6/6 development cases](bicubic-block/dev.json) and
[11/16 reserved cases](bicubic-block/reserved.json). All 32 reserved
STEP transfers passed. Mesh closure, positive volume, pointwise surface
and normal accuracy and the derivative checks passed too. Cases 8, 9,
11, 12 and 14 failed the triangle and split normal agreement criterion.

The [boundary diagnostic](../../scripts/probe_bicubic_boundary.py)
rotates the triangles and normals back into block coordinates. Every
roof triangle still had a positive vertical normal component. The
[disagreements](bicubic-block/boundary-before.json) all touched the rim.
The original grid refined the interior while leaving one long edge per
side. At 24 segments, a triangle on case 9 connected the corner (0, 0)
to points near (0.0105, 7.96) and (0.0105, 8.68) mm. Refining the inset
left the span along the edge almost unchanged. The worst cosine stayed
near −0.78 even at 96 segments.

## Boundary repair and verification

At `7a495497` the complete untrimmed roof uses the existing Bézier
grid with at least eight steps per direction. The walls share the
roof samples on each edge. This removed the normal disagreements,
but [all six development cases](bicubic-block/grid-intermediate.json)
then hit the validator's topology or triangle correspondence check.
On the second case, a 1e-5 mm change in width switched all 25 triangle
indices on side face 3 while the B-rep signature stayed the same.
A score based on the angles and lengths of the neighboring edges could
choose either of two equally good corners due to floating-point noise.

At `9dc19818` the [planar triangulator](../../crates/solidgrad-tessellate/src/lib.rs)
chooses the first opposite corner in loop order on a quad with one
subdivided straight edge. The existing winding, sliver and total area
checks still apply. This choice also applies to other planar quads
with the same sampling pattern. The [public tests](../../tests/test_bicubic_block.py)
cover face indices, split attribute indices, face identities and motion
at small pose increments.

| Segments | [Disagreements before](bicubic-block/boundary-before.json) | [After](bicubic-block/boundary-after.json) | Worst cosine after |
| ---: | ---: | ---: | ---: |
| 24 | 19 / 20,192 | 0 / 20,064 | 0.651 |
| 48 | 33 / 77,024 | 0 / 76,896 | 0.837 |
| 96 | 60 / 301,280 | 0 / 301,152 | 0.945 |

The final build passed [6/6 development shapes](bicubic-block/grid-dev.json)
and [16/16 regression cases](bicubic-block/grid-regression.json). The
original seed 317293 informed the repair. A separate seed 940271 was
committed at `5be5c3fd` before the repair and first evaluated after
the candidate was committed. The [confirmation set](bicubic-block/confirmation.json)
passed **16/16** with all 32 STEP transfers valid. The [criteria](../kernel-targets.md#bicubic-block-evaluation-protocol)
were unchanged. These tests concern one nonrational patch on a rectangular
solid with known boundaries. They do not cover arbitrary control nets,
periodic patches, joining multiple faces or arbitrary trims.

| Confirmation error | Median | Maximum |
| --- | ---: | ---: |
| Volume, relative at 24 | 1.69e-4 | 5.50e-4 |
| Volume, relative at 48 | 4.22e-5 | 1.37e-4 |
| Largest relative offset gradient error at 24 | 3.47e-3 | 3.47e-3 |
| Largest relative offset gradient error at 48 | 8.68e-4 | 8.68e-4 |
| Roof height at 48, mm | 1.60e-14 | 2.84e-14 |
| Roof normal component at 48 | 2.22e-15 | 3.49e-14 |
| Absolute volume derivative per degree at 48 | 6.48e-14 | 7.82e-13 |
| Velocity vs fresh difference | 1.67e-9 | 3.09e-9 |
| Position pullback vs fresh difference | 3.28e-11 | 5.19e-11 |
| Normal pullback vs fresh difference | 1.50e-12 | 4.03e-12 |
| STEP volume, relative across original and edited | 2.22e-16 | 4.44e-16 |
| STEP centroid, mm across original and edited | 3.66e-15 | 8.14e-15 |

Rows summarize per-shape maxima across components and both difference
steps where applicable. For 16 cases the nearest-rank p95 equals the
maximum. For 32 transfers the STEP p95 values were 4.44e-16 and
8.14e-15 mm. The largest dimension derivative errors matched volume
errors to three significant figures on both grids, with case 7 worst.
Case 15 had the largest velocity error. Fresh and frozen position and
normal differences matched exactly at both steps for all eight
directions. The pullbacks use separate fixed random projections.
The identical relative offset errors reflect the common parameter
grid on this family of graphs. Refinement reduces the discretization
error even when control velocities are analytical.

## Follow-up on curved through cuts

An [exploratory probe](../../scripts/probe_bicubic_cuts.py) subtracts
either a 4 × 4 mm square tool or a 2 mm radius cylinder centered in
a 12 × 10 × 8 mm block. With all offsets equal to d, excess height in
centered coordinates is 9d(1/4 − x²/144)(1/4 − y²/100). Integrating
the moments of the square or disk gives volume and sensitivities to
height, common lift and half-width or radius.

For d = 0, 2 and −4 mm, [six through cuts](bicubic-block/cuts.json)
each reimported as one valid solid. At 48 segments the largest relative
mesh volume and gradient errors were 1.12e-4 and 9.53e-4. The exact
[cut builder](../../crates/solidgrad-booleans/src/roof.rs) uses
the convex hull to certify clearance and trims the patch. Adding the
inner loop clears its full-grid flag.

The [clearance sweep](bicubic-block/clearance.json) reveals a remaining
failure. At d = 2 mm the tool extends to z = 10.00002 mm, just above
the highest control point. The actual roof reaches only 9.125 mm.
All six original exports succeeded. Four of twelve backward calls failed
at the 1e-4 step across the two tool types and two mesh resolutions.
A neighboring probe exited the certified domain, even though the
physical intersection stayed regular. Steps 1e-6 and 1e-8 returned
gradients. The Boolean identity check does not match spline supports.
Carrying their provenance through trims is the next priority. These
measurements establish neither arbitrary cut coverage nor reliable
derivatives near the current clearance limit.

## CPU cost

The [benchmark](../../scripts/profile_bicubic_block.py) uses eight active
parameters on the same 12 × 10 × 8 mm block and 32° rotation in each
process. The first kernel used an inset roof grid. The final kernel uses
a shared boundary and changes the number of output samples, so this
compares two ways of tessellating the same solid at the same requested
resolution. Timing excludes preparation of a fresh capture for each
velocity and reverse call. Replay reuses one capture. Each entry is a
median of three process medians, five warm calls after a first call.
The raw records include the first calls and the individual warm times.

| Work in ms | Inset 24 | Shared 24 | Inset 48 | Shared 48 |
| --- | ---: | ---: | ---: | ---: |
| Build and serialize STEP | 0.095 | 0.099 | 0.093 | 0.106 |
| Capture | 1.815 | 1.902 | 6.939 | 7.037 |
| Position replay | 0.207 | 0.205 | 0.748 | 0.761 |
| Split normal replay | 0.700 | 0.717 | 2.826 | 2.813 |
| One offset velocity | 0.166 | 0.135 | 0.518 | 0.523 |
| Position and normal pullback | 1.479 | 1.431 | 5.115 | 4.944 |
| Vertices | 633 | 629 | 2,409 | 2,405 |
| Split normals | 649 | 737 | 2,425 | 2,609 |

- Inset runs [1](bicubic-block/cost-1.json), [2](bicubic-block/cost-2.json), [3](bicubic-block/cost-3.json)
- Shared edge runs [1](bicubic-block/grid-cost-1.json), [2](bicubic-block/grid-cost-2.json), [3](bicubic-block/grid-cost-3.json)
- Repeat runs [1](bicubic-block/repeat-1.json), [2](bicubic-block/repeat-2.json), [3](bicubic-block/repeat-3.json)

The 48-segment batch showed a 14.5% increase in median build and
STEP time. A repeat yielded 0.1034 ms, still 11.1% above the inset
baseline. [STEP export](../../crates/solidgrad-core/src/program.rs) builds
the same B-rep independently of the requested mesh resolution. The
new constructor locates the roof face and sets grid metadata. The
STEP writer does not read that flag. Pooling the two identical STEP
workloads gives medians of 0.0943 ms before, 0.1064 ms after and
0.1024 ms on repeat. The repeat's process medians span 0.095–0.111 ms.
This leaves a possible build or export regression unresolved.

The apparent 18.4% reduction in one velocity at 24 segments did not
repeat. That median went from 0.166 ms to 0.135 ms and then 0.177 ms.
The 24-segment position replay also varied from 0.205 to 0.243 ms on
the same binary. At 48 segments the reverse pass ranged from 4.92 to
5.18 ms in the first candidate run and 5.01 to 5.45 ms on repeat.
Peak RSS including Python and dependencies was 676,280 KiB on the
inset build and 675,456 KiB across the shared runs. The CPU was an
AMD EPYC 9V74. These measurements support no general speed ranking.

## Regression checks

The [regression record](bicubic-block/regressions.json) includes 1,139
Rust passes with four ignored and 129 Python passes with five skips
requiring CUDA and nvdiffrast. All 31 earlier reports matched after
accounting for revision, binary, timing and memory fields. The original
geometry, derivative and failure records all remain reproducible.
OCCT was an exchange consumer. GPU reconstruction and comparative
kernel performance remain unverified.

## Reproduce

Use the [CPU quick start](../../README.md#cpu-quick-start). These runs
used Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0+cpu, CadQuery 2.8.0
and cadquery-ocp 7.9.3.1.1 on Linux. Reports record the source revision
and SHA-256 of the loaded Python extension. Use a separate release
build at each revision and keep timing runs separate from compilation.

- `e03aa7c6` has the frozen validator and no constructor.
- `8f99f766` has the first constructor. Use the boundary diagnostic from
  `5be5c3fd` on this revision. The initial reserved run exits 1.
- `7d32ac32` has the local replay timing correction and the same kernel
  as `8f99f766`. Use this for the first three cost runs.
- `7a495497` is the shared grid before the planar triangulation change.
  The development validator exits 1 here.
- `9dc19818` is the verified kernel. The cut probe, recheck wrapper and
  report comparison option are in this report's commit. They can be
  run from the development branch with the same kernel.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=target/block-$(git rev-parse --short HEAD)
mkdir -p "$out"
maturin develop --release --locked --uv
python scripts/validate_bicubic_block.py "$out/dev.json"
python scripts/validate_bicubic_block.py "$out/regression.json" --reserved
python scripts/validate_bicubic_block.py "$out/confirmation.json" --confirmation
python scripts/probe_bicubic_boundary.py "$out/boundary.json"
python scripts/probe_bicubic_cuts.py "$out/cuts.json"
python scripts/probe_bicubic_cuts.py "$out/clearance.json" --clearance
for i in 1 2 3
do
    python scripts/profile_bicubic_block.py "$out/cost-$i.json"
done
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
bash scripts/recheck_kernel.sh "$out/earlier"
```

The wrapper requires a fresh output directory. It verifies the recorded
source and reconstructed hashes, then checks the newly evaluated fields
against the same reports. It allows different revisions, extension
hashes, timings and peak memory. A mismatch calls for investigation
even when the new run met a tolerance. Use
`python scripts/verify_kernel_rechecks.py docs/results/bicubic-block/regressions.json`
to verify the recorded hashes alone.
