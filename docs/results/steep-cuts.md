# Shared edges on steep through-cut roofs

The [published stress test](roof-cuts.md#wider-shape-range) found
triangles whose geometric normals pointed away from at least one
analytical corner normal on the outside of the roof. On the same
32 cuts, the [original](steep-cuts/before.json) passed 22 and the
[repair](steep-cuts/regression.json) passed all 32. The
[32 independent cuts](steep-cuts/reserved.json) also passed.
This covers one centered square or circular opening on the bicubic
graph block, with a separate regression set for offset openings.
Small gaps near a side still have problems described below.

## Diagnosis and construction

The [uncut block](bicubic-block.md) shares uniform outer edge samples
with its planar sides. A Boolean opening invalidates the complete
patch grid. The earlier trimmed mesh joined a fine inset row to just
the two endpoints of each outer edge. Increasing the resolution kept
one triangle spanning each entire side. On a rapidly changing slope
the analytical normals could disagree with that triangle or the
neighboring fan even on a closed mesh of positive volume.

The [Boolean builder](../../crates/vcad-kernel-booleans/src/roof.rs)
now records the identity of the face retaining its natural outside
edges after cutting a complete patch. The untrimmed grid stays disabled.
[Topology](../../crates/vcad-kernel-topo/src/lib.rs) clears the new
reference on half-edge insertion and additional inner loops. Code
constructing a Rust `Topology` literal must account for the new optional
field. The Python API and exact STEP construction are unchanged.

For explicit segment counts the [edge sampler](../../crates/vcad-kernel-tessellate/src/edge_samples.rs)
uses the same material coordinates on the wall and the roof, reversing
the order on the twin edge. Each face has four corners and 4(n − 1)
additional shared samples. The [square](../../crates/vcad-kernel-tessellate/src/opening.rs)
and [circular](../../crates/vcad-kernel-tessellate/src/trim_ring.rs)
meshes connect corresponding intervals to the first inset row with two
triangles each. The diagonals are fixed by index. The inner rim,
moving circular rays and wall stations retain their existing recipes.
The [frozen plan](../../crates/vcad-kernel-tessellate/src/frozen.rs)
keeps the spline recipe at the shared seam. The ordinary welder keeps
the private inset range separate from both shared boundaries.

The [Rust test](../../crates/dcad-core/src/program/bicubic.rs) checks
two ordinary mesh entry points against the frozen plan, including
closure, nonmanifold edges and matching vertex and triangle counts
at 24, 31 and 48 requested segments. The grid rounds 31 up to 32.
The [Python test](../../tests/test_bicubic_cuts.py) verifies the
analytical width derivative (u, 0, 0) at all 25 stations along one
outer edge including both ends, and the reverse sum 12.5. Tolerance
meshing, arbitrary imported trims and changes of topology were outside
the evaluation.

## Verification

The [protocol](../kernel-targets.md#outer-edges-on-trimmed-spline-faces)
was recorded at `d994d16a` and the
[executable validation](../../scripts/validate_steep_cuts.py)
at `06dbfbff`. The latter uses the unchanged `b19a6ea9` baseline
binary. The independent draw used seed 653117 after committing
`91a4257c`. Each set pairs 16 stock shapes with two tools. Dimensions
range from 3 to 30 mm, offsets from −0.7H to H, rotation about Y from
−65° to 65°. Radius or half-width is 18% of the shorter side. The
entire cutter extends from −0.5H to 2.5H. The STEP edit raises the
first interior pole by 0.1H and increases the rotation by 5°.

| Segments | Original disagreements / triangles | Repaired disagreements / triangles | Independent disagreements / triangles | Worst cosine before → after | Independent minimum |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 34 / 89,676 | 0 / 95,564 | 0 / 95,780 | −0.7801 → 0.5988 | 0.5794 |
| 48 | 60 / 256,284 | 0 / 268,316 | 0 / 268,792 | −0.7802 → 0.8188 | 0.7875 |
| 96 | 111 / 911,880 | 0 / 936,200 | 0 / 938,720 | −0.7796 → 0.9171 | 0.8970 |

The [repeat localization](steep-cuts/boundary.json) also records
the worst triangles and their corner normals. All 192 candidate meshes
on these two sets had positive signed volume, positive triangle area
and exactly one oppositely oriented mate per edge. All 128 original
and edited STEP imports gave one valid OCCT solid. The
[reference integral](roof-cuts.md#independent-verification) uses the
actual width and depth. The worst relative mesh volume error at 48
on the regression set changed slightly from 8.162e-5 to 8.165e-5.

| Independent error | Median | Nearest-rank p95 | Maximum |
| --- | ---: | ---: | ---: |
| Relative mesh volume at 24 | 6.71e-5 | 4.33e-4 | 4.44e-4 |
| Relative mesh volume at 48 | 1.72e-5 | 1.10e-4 | 1.12e-4 |
| Relative mesh volume at 96 | 4.19e-6 | 2.77e-5 | 2.83e-5 |
| Forward velocity against fresh rebuilds | 1.48e-9 | 2.98e-9 | 3.03e-9 |
| Frozen versus fresh position rate | 5.33e-10 | 2.49e-9 | 2.84e-9 |
| Frozen versus fresh normal rate | 3.61e-11 | 2.47e-9 | 3.29e-9 |
| Reverse position projection against fresh builds | 1.02e-11 | 3.58e-11 | 3.72e-11 |
| Reverse normal projection against fresh builds | 1.21e-12 | 7.07e-12 | 8.20e-12 |
| Relative STEP volume | 3.33e-16 | 8.88e-16 | 1.55e-15 |
| STEP centroid, mm | 2.71e-14 | 4.33e-12 | 6.57e-12 |

Motion rows take the maximum over lift and rotation and both central
steps (1e-5 and 5e-6) per cut at 24 segments. Both reverse projections
also matched frozen differences to within 3.72e-11. STEP rows pool all
64 transfers in the independent set. Moderate cuts passed the earlier
ten-direction checks on [4 development](steep-cuts/dev.json),
[16 offset](steep-cuts/offsets.json) and [16 confirmation](steep-cuts/confirmation.json)
cases. Their largest scaled volume gradient error at 48 segments was
0.0833%. The [six controls](steep-cuts/controls.json) and
[vertical clearance sweep](steep-cuts/clearance.json) passed at both
resolutions. All three probe settings gave identical gradients on each
tool and grid.

## Narrow gaps

A separate [probe](../../scripts/probe_roof_clearance.py) uses a
12 × 10 × 8 mm block with 2 mm lifts. A square with 2 mm half-width
or disk of radius 2 mm is centered at (10 − gap, 5) in mm. The standard
edit grows the opening while shifting it left, preserving the gap.
A separate wheel built at `06dbfbff` reproduced the original binary
hash. The [baseline](steep-cuts/edge-before.json) and
[candidate](steep-cuts/edge-probe.json) each passed only three of
twelve calls on this additional sweep. The same nine calls failed
with the same errors on both revisions.

| Right gap in mm | Square | Disk |
| ---: | --- | --- |
| 0.5 | Passed | Passed |
| 0.12 | Changed indices at 24 | Passed |
| 0.03 | Changed indices at 24 and 48 | Changed indices at 24 |
| 0.003 | Changed indices at both resolutions | Changed indices at both resolutions |
| 0.00003 | Inconsistent implicit vertex equations in backward | Same error |
| 0.000005 | Uncertified intersection | Uncertified intersection |

The [earlier](steep-cuts/edge-mesh-before.json) and
[current](steep-cuts/edge-mesh.json) forward checks separate mesh
connectivity from the B-rep signature. All ten accepted builds produced
one valid STEP solid before and after editing. For these ten the
signature remained the same under height steps of ±1e-5 mm. Triangle
indices changed on 12 of 20 grids, including both resolutions at the
0.00003 mm gap. For example, the square at 0.12 mm and 24 segments
has 420 vertices at the base height, 417 at the positive step and
428 at the negative step. Both 0.000005 mm cuts are inside the 1e-5 mm
certification margin. Preserve those refusals.

The rectangular layout reserves a quarter-cell clearance to a fixed
interior row. The circular layout requires twice the inset distance
between the rim and the boundary. With smaller gaps the specialized
layout can decline, leaving a general triangulation whose indices depend
on the shape. Shared outer samples change that fallback mesh. At a
0.03 mm square gap and 48 segments the largest scaled shape gradient
error **increased from 1.11% to 1.49%**. At 0.003 mm the circular
error rose from 1.14% to 1.36%. Neither version met the 1% threshold
there. These local fitting failures remain open despite valid exports.
At the smallest accepted gap also check shared vertex identity and
the 0.001 mm generic matching tolerance. The measurements alone do
not identify which association failed.

## Cost and regressions

We used the [previous timing protocol](sliding-normals.md#cost) on
the same ten-parameter offset examples. The repaired meshes add
4(n − 1) unique positions and twice as many split normals. The table
reports CPU milliseconds from the initial candidate runs
[1](steep-cuts/cost-1.json), [2](steep-cuts/cost-2.json) and
[3](steep-cuts/cost-3.json), using the median of three process
medians of five warm calls. The JSON also records initial calls.

| Tool | Segments | Vertices / normals | Build with STEP | Capture | Positions | Normals | One velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square | 24 | 858 / 1170 | 0.569 | 4.60 | 0.562 | 2.66 | 2.85 | 10.79 |
| Square | 48 | 2555 / 2963 | 0.578 | 9.74 | 1.086 | 4.61 | 3.39 | 15.67 |
| Circle | 24 | 2116 / 2992 | 2.967 | 26.32 | 3.837 | 18.02 | 8.87 | 34.90 |
| Circle | 48 | 5764 / 6736 | 2.970 | 70.17 | 7.418 | 52.31 | 15.86 | 73.57 |

Maximum RSS including dependencies was 690,496 KiB. Against the
previous batch, capture at 24 segments rose 13% for the square and
14% for the circle. Circular capture at 48 rose 17%. Square position
replay rose 21% at 24 and 15% at 48, and square reverse at 48 rose 17%.
To check variability we ran another three processes per binary on
the same machine, alternating which binary ran first in each pair.
Raw results are available for the baseline
[1](steep-cuts/repeat-before-1.json), [2](steep-cuts/repeat-before-2.json),
[3](steep-cuts/repeat-before-3.json) and candidate
[1](steep-cuts/repeat-after-1.json), [2](steep-cuts/repeat-after-2.json),
[3](steep-cuts/repeat-after-3.json).

In the repeat, reverse medians changed from 10.55 to 10.86 ms and
13.79 to 14.27 ms for squares, and from 34.48 to 34.38 ms and 73.69
to 75.33 ms for circles. Circular capture and square position replay
changed by less than 5%. Square capture at 24 segments still rose
from 4.15 to 4.85 ms (+17%, candidate range 4.48–7.31 ms).
That mesh has 12% more positions and 19% more normals. Generating and
welding the additional samples increases capture work. Retain this
measured cost of the repair. Square STEP at 24 rose 10.5% in the repeat
(0.557 to 0.616 ms, candidate range 0.571–0.897 ms). This increase
did not appear in the initial batch or at 48 for the same STEP build.
The source of this variation is unresolved. The comparison script's
`--mesh-change` mode checks matched inputs and settings, reports
different output sizes and leaves the earlier fixed-size speed gate
unchanged.

The [regression manifest](steep-cuts/regressions.json) records 1,142
passing Rust tests with four ignored, 139 passing Python tests with
five CUDA and nvdiffrast skips and 35 matching earlier reports. The
verifier reconstructs the report hashes from the previous sources,
timings and metadata. Published inputs now serve as regression cases.

## Reproduce

Use Linux x86-64 and the CPU validation dependencies from the
[previous study](roof-cuts.md#reproduce). Measurements used AMD EPYC
9V74 with four virtual CPUs, Rust 1.100.1, Python 3.12.14, CPU PyTorch
2.16.0, CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1. Loaded extension
`python/dcad/_dcad.abi3.so` has SHA-256 prefix `ce989089bd8b` on the
candidate and `b8282bdfa754` on the baseline. Each report gives the full
hash. Use the probe and comparison scripts from this report.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
d=target/steep-review
mkdir -p "$d"
python scripts/validate_steep_cuts.py "$d/regression.json"
python scripts/validate_steep_cuts.py "$d/reserved.json" --reserved
python scripts/probe_bicubic_boundary.py "$d/boundary.json" --cuts
python scripts/validate_roof_cuts.py "$d/dev.json"
python scripts/validate_roof_cuts.py "$d/offsets.json" --reserved
python scripts/validate_roof_cuts.py "$d/confirmation.json" --confirmation
python scripts/probe_bicubic_cuts.py "$d/controls.json"
python scripts/probe_bicubic_cuts.py "$d/clearance.json" --clearance
python scripts/probe_roof_clearance.py "$d/edge-probe.json"
python scripts/probe_roof_clearance.py "$d/edge-mesh.json" --mesh
for i in 1 2 3
do
    python scripts/profile_bicubic_block.py "$d/cost-$i.json" --cuts
done
python scripts/compare_roof_costs.py docs/results/sliding-normals/cost "$d/cost" --mesh-change
cargo test --release --locked -p dcad-core --lib trimmed_roof_shares
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
bash scripts/recheck_kernel.sh "$d/recheck"
b="$d/recheck/block"
mkdir -p "$b"
python scripts/validate_bicubic_block.py "$b/grid-dev.json"
python scripts/validate_bicubic_block.py "$b/grid-regression.json" --reserved
python scripts/validate_bicubic_block.py "$b/confirmation.json" --confirmation
python scripts/probe_bicubic_boundary.py "$b/boundary-after.json"
python scripts/verify_kernel_rechecks.py docs/results/steep-cuts/regressions.json --compare "$d/recheck"
```

For the baseline, run the regression command at `06dbfbff` in another
directory. It returns a nonzero exit code after saving the 32 rows.
Run both right-edge probes with the same baseline build. For the
isolated recheck we used `maturin build --release --locked -i "$(command -v python)"`,
extracted the wheel and set `PYTHONPATH` to its contents in the separate
checkout. Compare the recorded hashes. Timing batches ran separately
from the test suites.

To check the alternating batch directly, run

```bash
python scripts/compare_roof_costs.py docs/results/steep-cuts/repeat-before docs/results/steep-cuts/repeat-after --mesh-change
```
