# Three circular through cuts on a bicubic block

Round 27 adds a third separate cylindrical through cut. Development
coverage rose from [0/18](three-bores/dev-before.json) to
[18/18](three-bores/dev.json). The [48 reserved orders](three-bores/reserved.json)
also passed. Each case checks two meshes, the derivatives of 16
parameters, and the original and edited STEP. A separate [tight-web
experiment](#local-edits-between-close-walls) found eight discrepancies
in 192 edits. An unchanged index buffer can hide a change in the
material coordinates of a mesh vertex.

## Scope and method

The [protocol](../kernel-targets.md#three-separate-circular-openings)
and [generator](../../scripts/validate_three_bores.py) at `b74c2dde`
preceded the kernel changes. Stock is 12 × 10 mm with a planar base
and four independent interior height offsets on a bicubic Bézier
roof. Three cylinders span the stock along its local Z axis. Each
of three development and eight randomized stocks uses all six tool
orders. Only the first [candidate](three-bores/initial/) at `602d7ba2`
had an unseen test on seed 871423. All inputs were known for the
final kernel `dd35b50a`.

The earlier recognizer accepted at most one previous circular wall
and one loop per cap. On the third cut the exact Boolean reported
an uncertified spline and cylinder intersection. The new path
follows each rim's half-edge twin to its own reversed cylinder,
checks all 384 stations on each rim and its base counterpart, and
requires distinct walls, compatible axes and radial clearance above
1e-5 mm from both previous walls. It retains both trims and appends
the new pair of rims. The retained derivative pass checks the
ordered wall owners before propagating the tools. The frozen plan
records wall slot, cap side and seam ordinal for replay.
See [recognition](../../crates/solidgrad-booleans/src/roof.rs),
[wall verification](../../crates/solidgrad-booleans/src/roof/bore.rs),
[derivatives](../../crates/solidgrad-core/src/seed/roof.rs)
and [capture](../../crates/solidgrad-tessellate/src/frozen.rs).

On the base, the [tessellator](../../crates/solidgrad-tessellate/src/opening.rs)
projects onto axes tied to the stock diagonal to keep the cut order
independent of the world frame. It uses the existing
[earcutr 0.4.3](https://docs.rs/earcutr/0.4.3/earcutr/) implementation
and checks the triangle count. The roof uses three windows in the
shared padded grid. This retains uniform edge samples and explicit
parameter coordinates on the graph. Mesh capture refuses a missing
conforming grid. Simultaneous unresolved overlaps of several
windows, a fourth cut, arbitrary Boolean histories and oblique
tools remain outside this support.

## Geometry and derivatives

For volume and first moments, sum three single-hole integrals and
subtract two uncut stocks. The [independent integration](../../scripts/validate_roof_cuts.py)
uses 8 × 8 Gauss points on the block, eight radial nodes and 32
angles on each disk. This covers the squared height in the first
moment. A 1e-20 imaginary increment differentiates the integral.
The 14 dimension errors use the height derivative, 120/16 for each
control, twice radius times height for each center component, and
the absolute reference derivative for each radius. Pose uses the
absolute volume derivative per degree.

| Metric | Development median / max | Randomized median / max |
| --- | ---: | ---: |
| Relative STEP volume error, both exports | 3.44e-15 / 3.64e-14 | 3.83e-15 / 1.04e-14 |
| STEP centroid error in mm, both exports | 5.39e-13 / 1.73e-11 | 1.44e-12 / 6.64e-12 |
| Relative mesh volume error at 48 | 9.64e-6 / 1.19e-4 | 2.05e-5 / 5.50e-5 |
| Largest scaled dimension error at 48 | 1.97e-3 / 1.97e-3 | 1.31e-3 / 1.49e-3 |
| Largest pose error at 48 | 6.90e-15 / 1.37e-14 | 2.37e-14 / 6.08e-14 |
| Position velocity at 24 | 6.55e-10 / 9.17e-10 | 5.31e-10 / 8.41e-10 |
| Fresh vs frozen normal derivative at 24 | 1.25e-10 / 1.78e-10 | 3.14e-10 / 5.38e-10 |

Each STEP import in Open CASCADE had one valid solid and three inner
wires on each cap. The edit increases the last radius by 0.2 mm.
As an additional check, [direct OCCT construction](../../scripts/reference_three_bores.py)
sews a Bézier face to the base and sides of a box and calls
`BRepAlgoAPI_Cut` three times. All [132 direct builds and 132 STEP
round trips](three-bores/occt.json) passed the same gates. The largest
relative volume error was 1.44e-10 or less and the largest center
error was below 1.42e-7 mm. Both paths use the same consumer for
mass properties. Differences below the gates do not establish
comparative accuracy or kernel parity.

At 24 segments we tested all 16 directions at ±1e-5 and ±5e-6 in
float64. Fresh captures had to retain the signature, indices, split
normal mapping and mesh layout. We compared forward position
velocities and separate reverse position and normal projections
(seed 217) with central differences, including frozen replay.
The worst reverse discrepancy across both cohorts was 5.96e-12 or
less. At both resolutions every retained capture used 48 analytical
steps and 33 Boolean provenance steps with zero local probes and
zero fallback parameters. These derivatives apply within a fixed
discretization.

All [18 development](three-bores/native-dev.json) and
[48 randomized](three-bores/native-reserved.json) ordinary f32 cases
passed at 24 and 48 segments. The two mesh entry points agreed,
directed edges paired and 1,248 or 1,344 roof vertices were shared.
The minimum projected roof area was 4.49e-4 mm² with no corner
normal disagreements. Across [36 zero-lift transitions](three-bores/flat.json)
at one, two and four wall subdivisions, all 72 replay directions
passed. Maximum position and normal differences were below 3.56e-15
mm and 1.20e-15 respectively. [Controls](three-bores/controls.json)
improved from [5/7](three-bores/controls-before.json) to 7/7. Both
capture and STEP refused contact with either prior wall, an overlap,
outside edge contact and a blind cut. The thin and vertical positive
cases passed.

## Local edits between close walls

Eight additional positions of the third tool expose overlapping
grid windows. All eight STEP imports passed throughout. The first
candidate had four failures in capture or ordinary meshes. Two
diagonal arrangements lacked a conforming grid. At 0.00002 mm
clearance, the mesh lost four shared vertices and had unpaired
edges. At 0.01 mm clearance, three triangles disagreed with the
analytic normals at 24 segments.

| Roof construction | Passed at both resolutions | Remaining failure |
| --- | ---: | --- |
| [Initial grid](three-bores/initial/spacing.json) | 4/8 | Two diagonals, open boundary, orientation |
| [Share one pair of windows](three-bores/initial/pair.json) | 5/8 | One diagonal, two orientation failures |
| [Bridge angular sectors](three-bores/initial/bridge.json) | 6/8 | One diagonal and one disagreeing triangle at each resolution on the smallest gap |
| [Relocate a divider and allow diagonal flips](three-bores/initial/flip.json) | 8/8 | Extra edit checks still needed |
| [Final with boundary guards](three-bores/spacing.json) | 8/8 | Same edit limitation below |

A squeezed side can produce an inverted fan near a tangent. Instead
the existing minimum-cost strip algorithm joins each side to the
quarter arc between its angular bisectors. A replacement diagonal
must have positive projected area on both triangles and agree with
all incident corner normals in double precision and after conversion
to f32. A shifted divider applies across a whole row, so the third
window needs a clearance check too. The 66 main cases retained
identical per-case results after the change.

For the additional [192 edits](three-bores/replay.json), each tool
center coordinate and radius of the last cut moved separately by
±5e-6 and ±1e-6 mm. All fresh and replayed meshes were closed,
positively oriented and had matching layouts. Only 184/192 passed
the 1e-7 coordinate and normal comparison. At X = 6.00002 mm the
positive X and negative radius edits failed at both step sizes
and resolutions. The largest discrepancies were 2.861e-6 mm for
positions and 1.765e-7 for normals.

For example, the material divider between X = 4.5 and 4.50002 mm
starts at 4.5000085831 mm. The grid rounds the midpoint to a
power-of-two fraction of the stock width using the gap size.
Increasing the clearance to 0.000021 mm changes the fresh divider
to 4.5000114441 mm. Replay retains the old coordinate. The measured
jump equals 12 × 2⁻²² mm. A derivative of the fixed chart cannot
represent this discontinuous change. A solver relying on matching
fresh samples should avoid this regime pending the [next
study](../kernel-targets.md#moving-grid-lines-between-bores).

## Regression coverage and cost

The feature screen improved from [12/13](three-bores/features-before.json)
to [13/13](three-bores/features.json). This is a development screen
of individual examples. The [derivative inventory](three-bores/feature-seeds.json)
found one local numerical probe step on six examples at each of
1e-4, 1e-6 and 1e-8. These were polygon extrusion, fillet, chamfer,
closed shell, drilled fillet and drilled chamfer. No example used a
full fallback. Polygon extrusion is a useful next analytical target
after moving dividers.

[Replaying both failed orders](three-bores/audit-failures.json) of
stock 7 from [the earlier audit](bore-costs/audit.json) reproduced
40 fresh index changes among 104 edits. All 104 fresh and frozen
meshes were valid. These are separate two-bore failures. Rechecking
a historical report means preserving its measured outcomes, including
known refusals.

The original single-bore manifest comparison failed because the
[native diagnostic](../../crates/solidgrad-core/examples/inspect_square_pair.rs)
counted only faces with exactly two holes. It now counts faces with
as many holes as the roof. In the [new records](three-bores/single-native.json)
this changed the count from zero to two in all 42 single-bore
builds. The [summary checker](../../scripts/summarize_three_bores.py)
compares each with the [old records](bore-rows/native.json) and
requires all other row data to match. The single-bore manifest uses
the new raw report for this diagnostic. Cargo rebuilt the example
during the test run. Its SHA-256 prefixes before and after were
`c38e1eb4` and `c2898c6e` at the same kernel revision.

The final revision was checked against 71 reports covering
[49 earlier regressions](three-bores/historical.json), [one bore](three-bores/single.json),
[two bores](three-bores/bores.json), [mixed tools](three-bores/mixed.json),
[two squares](three-bores/squares.json) and [120 rotated meshes](three-bores/rotated.json).
All comparisons passed with the documented diagnostic change.
[Rust](three-bores/suites.json) passed 1,152 tests with four
ignored. Python passed 212 with five skipped inverse tests
requiring CUDA and nvdiffrast. The installed extension at
`python/dcad/_dcad.abi3.so` had SHA-256 prefixes `322b626f`,
`1c52ce84` and `b0ca5ff2` at baseline, initial and final builds.

### Cost of adding a third tool

The [CPU profile](../../scripts/profile_three_bores.py) uses the same
asymmetric stock and the first two cuts in both programs, with 13
or 16 active parameters. The table gives the median of three process
medians in ms, with their range in brackets. Each process measured
one initial and five subsequent calls per stage on each grid with
two wall subdivisions. Only subsequent calls enter this table.
Replay changes one interior height by 1e-5 mm. Velocity uses that
parameter. Reverse combines random position and split normal loads
with a fresh capture prepared outside the timer.

| Segments | Stage | Two cuts | Three cuts | Ratio |
| ---: | --- | ---: | ---: | ---: |
| 24 | Build and STEP bytes | 5.571 [5.528, 5.865] | 9.235 [9.194, 9.553] | 1.66× |
| 24 | Capture | 22.452 [22.123, 22.782] | 30.628 [29.120, 31.739] | 1.36× |
| 24 | Position replay | 2.668 [2.597, 2.765] | 4.230 [3.834, 4.375] | 1.59× |
| 24 | Normal replay | 9.716 [9.534, 9.796] | 14.795 [14.098, 16.401] | 1.52× |
| 24 | Velocity | 11.968 [11.752, 12.025] | 17.660 [17.606, 18.009] | 1.48× |
| 24 | Reverse | 40.888 [40.456, 43.869] | 60.830 [60.571, 63.225] | 1.49× |
| 48 | Build and STEP bytes | 5.773 [5.571, 5.773] | 9.530 [8.727, 9.856] | 1.65× |
| 48 | Capture | 29.559 [29.235, 30.791] | 37.778 [35.943, 38.278] | 1.28× |
| 48 | Position replay | 4.425 [4.396, 4.504] | 5.684 [5.657, 5.817] | 1.28× |
| 48 | Normal replay | 13.714 [13.105, 14.178] | 17.480 [17.383, 18.853] | 1.27× |
| 48 | Velocity | 12.433 [11.933, 12.737] | 18.213 [18.067, 18.953] | 1.46× |
| 48 | Reverse | 46.187 [42.754, 47.671] | 65.092 [64.411, 72.437] | 1.41× |

Peak RSS in MiB including Python and imports was 671.3 [671.3, 671.3]
with two holes and 676.0 [674.5, 677.0] with three. At 48 segments the
capture grew from 4,511 to 5,468 vertices.
These ratios measure added work on this stock. The [raw runs](three-bores/)
include first-call timings and all warm samples.

## Reproduce

Linux x86-64, four AMD EPYC 9V74 vCPUs, Python 3.12.14, PyTorch
2.16.0 CPU, Rust 1.100.1, CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1.
Use this checkpoint's scripts with kernel `dd35b50a`. Run the
following in the activated repository with fresh output directories.
Reports identify the checked-out revision and loaded binary. For the
baseline, build `520ea4e5` and run the feature screen and the
development and control modes of the frozen validator from
`b74c2dde`. All three commands should report failures. Repeat
the main cases below on `602d7ba2` to generate the initial reports.
For each spacing trial, independently apply the matching
[pair](three-bores/initial/pair.patch), [bridge](three-bores/initial/bridge.patch)
or [flip](three-bores/initial/flip.patch) patch with `git apply`
to that candidate, rebuild only `inspect_square_pair` and rerun
the spacing script. The STEP extension stays at the initial build.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
d=target/review-three
mkdir -p "$d"/{rows,rotated}
for mode in dev reserved controls flat; do
    python scripts/validate_three_bores.py "$d/$mode.json" --mode "$mode"
done
python scripts/inspect_three_bores.py "$d/native-dev.json"
python scripts/inspect_three_bores.py "$d/native-reserved.json" --reserved
python scripts/check_three_bores.py "$d"
python scripts/probe_three_bore_spacing.py "$d/spacing.json"
python scripts/reference_three_bores.py "$d/occt.json"
python scripts/probe_kernel_features.py "$d/features.json"
python scripts/probe_feature_seeds.py "$d/feature-seeds.json"
cp docs/results/bore-costs/audit.json "$d/rows/"
python scripts/probe_unequal_replay.py --failures --group audit "$d/rows/audit-failures.json"
python scripts/probe_three_bore_replay.py "$d/spacing.json" "$d/replay.json"
```

The last command exits nonzero for the eight material-coordinate
differences. For rotation checks set `BEFORE` to the diagnostic
from `47222ad2` as in the [rotation study](rotated-mesh.md#reproduce).

```bash
p=docs/results/three-bores
python scripts/validate_bore_rows.py "$d/rows/dev.json"
python scripts/validate_bore_rows.py "$d/rows/reserved.json" --reserved
python scripts/probe_flat_bore.py "$d/rows/flat.json"
python scripts/check_bore_rows.py "$d/rows" --probe target/release/examples/inspect_square_pair
bash scripts/recheck_bores.sh "$d/bores"
bash scripts/recheck_paired.sh "$d/mixed"
bash scripts/recheck_openings.sh "$d/verified"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --reserved --previous "$BEFORE"
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
cp "$d/rows/native.json" "$d/single-native.json"
python scripts/verify_kernel_rechecks.py "$p/single.json" --compare "$d/rows"
python scripts/verify_kernel_rechecks.py "$p/squares.json" --compare "$d/mixed/squares"
python scripts/verify_kernel_rechecks.py "$p/historical.json" --compare "$d/verified"
for g in bores mixed rotated; do
    python scripts/verify_kernel_rechecks.py "$p/$g.json" --compare "$d/$g"
done
for j in 21 31 32 22 23 33; do
    python scripts/profile_three_bores.py "$d/time-$j.json" --cuts "${j:0:1}"
done
cp -r "$p/initial" "$d/"
python scripts/summarize_three_bores.py "$d"
```
