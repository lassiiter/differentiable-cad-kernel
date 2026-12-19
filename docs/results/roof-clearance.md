# Through cuts near the edge of a bicubic block

The [right-edge sweep](steep-cuts.md#narrow-gaps) includes ten supported
cuts and two gaps inside the 1e-5 mm construction margin. The old kernel
passed three supported cuts. A STEP solid could be correct while a small
change in height retriangulated the mesh or the adjoint failed.

## What failed

The [expanded baseline](roof-clearance/before.json) adds rotated cases on
the other three sides. Of 22 accepted cuts, three passed, eleven changed
triangle indices under a height edit and eight failed backward. All 22
produced a valid solid both before and after an edit. The two cuts at
5e-6 mm were explicitly refused. The [original mesh checks](steep-cuts/edge-mesh.json)
and [original derivative checks](steep-cuts/edge-probe.json) reproduced
exactly on the earlier binary, including the failing rows.

- For a square opening 0.12 mm from the right side, a quarter-cell
  margin reached beyond the inset grid. For a circular bore, coarse
  chords between neighboring rays could cross the rim. Both cases
  fell back to a general triangulation. A 1e-5 mm height change
  preserved the B-rep signature but changed the triangle indices.
- At 3e-5 mm clearance the [incidence search](../../crates/vcad-kernel-diff/src/seam.rs)
  could add the nearby exterior plane to a rim vertex. The tool center
  moved while the side stayed fixed. The resulting velocity equations
  had residual 1 for both tools. The [frozen](../../crates/vcad-kernel-tessellate/src/frozen.rs)
  and [ordinary](../../crates/vcad-kernel-tessellate/src/lib.rs)
  mesh welders also needed to distinguish close samples.

## Construction and motion

Changes apply to a single aligned cut on a marked graph block. The
builder already pairs every edge in this case. The derivative solver
takes incident surfaces from that topology. Other Booleans still use
the extra geometric search. Explicit shared grids use a 1e-8 mm match
tolerance for frozen vertices and 1e-8 mm hash cells for ordinary seam
samples. Interior samples stay private in the ordinary mesh.

The [square grid](../../crates/vcad-kernel-tessellate/src/opening.rs)
clips the quarter-cell buffer to the outermost row. Both tools use an
inset of 1/(n+2)² in normalized coordinates if the gap exceeds twice
that amount. Otherwise a thinner fixed band of eight single-precision
epsilons leaves room for the opening. When the gap is at most 1.5 times
that thin width, a power of two between one quarter and one half of
the gap is used. These choices keep the material coordinates fixed
within each regime. Changes across a band or cell threshold can require
a new plan.

For normalized gaps below 1/128 the [circular grid](../../crates/vcad-kernel-tessellate/src/trim_ring.rs)
pairs one ray with each of the 384 existing trim stations. The side
nearest the hole needs only one inset point on its shortest ray,
avoiding nearly coincident samples when positions are rounded to f32.
Other rays retain n/2 + 1 rows. The outer wall still uses n segments.
Two ordered rows with different counts are joined by interval midpoint
order. The split normal and position derivatives include tangential
motion of the inset point through the existing ray weights.

The [first candidate](roof-clearance/first-dev.json) at `adf5cc7c`
passed all 24 development outcomes, then passed only 27 of the
[32 reserved cuts](roof-clearance/first-reserved.json). On circular
cases 2, 4, 6, 10 and 14 a moving outer point blended with a rim
projection could pass its neighbor on an adjacent side. This inverted
a strip, triggered fallback and left open meshes. These cases became
regressions. The revised interpolation starts from the fixed corner on
each half-side. For side fraction u, the weight 4u(1−u) increases from
zero at each corner to one at the midpoint. The projected station also
advances toward the midpoint station, preserving the order. The same
weight carries its tangential derivative. No STEP construction or
Boolean clearance test changed.

## Evaluation

The [frozen protocol](../kernel-targets.md#lateral-clearance-on-a-graph-block)
and [generator](../../scripts/validate_roof_clearance.py) at `62bc6153`
use both tools on the same stock. Seed 871623 and the later confirmation
seed 364519 (reserved at `6eebe6eb`) each cover 16 placements on four
sides. On 12 × 10 mm stock the randomized gaps are log-uniform from
3e-5 to 0.5 mm. Blocks have heights 6–10 mm, four offsets within ±2 mm,
pose angles within ±55°, tool radius or half-width 1.3–2.2 mm and
remaining center coordinate within 1 mm of midspan.

The [through-cut checks](../../scripts/validate_roof_cuts.py) integrate
the polynomial roof independently, including the removed disk or square.
The STEP edit raises the second lift by 0.4 mm and grows the opening by
0.2 mm while shifting the center to preserve the gap. OCCT checks one
valid solid, relative volume within 1e-6 and centroid within 1e-5 mm.
For mesh derivatives the quadrature uses complex steps. At 48 segments
the height and radius errors are relative, lift errors are scaled by
7.5 mm² and center errors by 2rH. The limit is 1% for mesh volume and
each of the eight scaled errors. Both pose derivatives have a 1e-6
absolute limit.

At 24 segments each of ten directions uses fresh and frozen probes
at 1e-5 and 5e-6. Native velocities, positions, split normals and
independent pullback projections have a 1e-6 absolute limit. Signatures
and face indices must stay unchanged. At 24 and 48 segments an additional
height edit of ±1e-5 mm checks both invariants, positive volume, edge
pairing and orientation against all split normals.

## Results

On `0e84701e`, the [original sweep](roof-clearance/edge-probe.json)
passed all ten supported cuts and kept both refusals. In the
[mesh check](roof-clearance/edge-mesh.json) there were no height-induced
connectivity changes on 20 grids, down from twelve. The broader
development sample went from 3/22 to 22/22 accepted cuts with full
motion and geometry checks. Both refusals are additional outcomes.
All 86 accepted cases across the three final sets passed all 172 STEP
reimports. All previously reserved cases are now regression inputs.

Each entry below gives the median, 95th percentile and maximum of
per-cut errors. Motion takes the largest error across all directions,
steps and comparisons. The scaled gradient takes the largest of eight
components. STEP metrics take the worse of the initial and edited solid.

| Metric | [Development, 22/22](roof-clearance/dev.json) | [Regression, 32/32](roof-clearance/reserved.json) | [Confirmation, 32/32](roof-clearance/confirmation.json) |
| --- | ---: | ---: | ---: |
| Relative mesh volume | 2.05e-5 / 5.01e-5 / 5.02e-5 | 1.44e-5 / 3.66e-5 / 5.01e-5 | 1.78e-5 / 3.24e-5 / 4.33e-5 |
| Scaled shape gradient | 9.63e-4 / 1.28e-3 / 1.29e-3 | 9.30e-4 / 1.47e-3 / 1.47e-3 | 9.37e-4 / 1.36e-3 / 1.41e-3 |
| Absolute pose derivative | 9.99e-15 / 1.72e-14 / 2.85e-14 | 7.93e-15 / 2.42e-14 / 3.01e-14 | 1.05e-14 / 2.83e-14 / 3.31e-14 |
| Motion | 1.01e-9 / 1.57e-9 / 1.67e-9 | 1.00e-9 / 1.67e-9 / 1.80e-9 | 9.60e-10 / 1.61e-9 / 1.74e-9 |
| Relative STEP volume | 1.50e-15 / 7.96e-15 / 1.09e-14 | 6.66e-16 / 9.75e-15 / 1.15e-14 | 9.99e-16 / 1.18e-14 / 1.53e-14 |
| STEP centroid in mm | 3.50e-13 / 5.00e-12 / 1.00e-11 | 6.62e-13 / 1.51e-11 / 2.17e-11 | 4.62e-13 / 2.26e-11 / 3.18e-11 |

The [Rust regression](../../crates/dcad-core/src/program/bicubic.rs)
also checks both ordinary mesh paths against the frozen node and
triangle counts at 24, 31, 48 and 96 segments for a square, a circle
and a smaller off-center bore. It checks boundary and nonmanifold
edges and nonzero triangle area in the f32 output. The
[Python regression](../../tests/test_bicubic_cuts.py) checks that
the exterior wall has zero velocity and the nearest rim has unit
velocity in the direction of the center edit.

## Where replay still fails

An additional [transition test](../../scripts/probe_clearance_transitions.py)
moves the tool 2e-5 mm closer to the wall across selected thresholds.
[All 16 trials](roof-clearance/transitions.json) preserve the B-rep
signature. Fresh builds have no orientation disagreements. Four frozen
replays produce invalid triangles. The [previous binary](roof-clearance/transitions-before.json)
changed indices on nine of the same 16 edits and showed no orientation
disagreements. The four inversions are a regression introduced by
the new grid. Use fresh builds near these transitions and check
orientation before accepting a mesh.

- At 0.003 mm, all four trials agree with fresh positions to 8e-15 mm.
- At 12/128 mm, both circular trials switch layout. The triangle arrays
  differ at both resolutions. Both square cases agree.
- At 24/(n+2)² mm, both tools switch inset width with the same indices.
  Fresh and frozen positions differ by up to 0.01774 mm at 24 and
  0.00479 mm at 48. Both meshes retain positive local orientation.
- From 3.1e-5 to 1.1e-5 mm, the original band spans about 1.1444e-5 mm,
  wider than the remaining gap. Replaying it puts the moving boundary
  beyond the inset. For squares, 60 triangles at 24 and 68 at 48
  disagree with corner normals. For circles, two at each resolution
  disagree. Signature and indices agree and signed volume stays positive.
  The next safety gate must catch this before returning replay data.

This is a local result for explicit segment counts. It leaves open
tolerance-driven grids, extreme scales, simultaneous near-contact with
two sides and large edit paths. The tests establish no general kernel
ranking or GPU performance.

## A second opening

The [paired probe](../../scripts/probe_paired_openings.py) subtracts
a disk (C) or square (S) at (3, 5) with radius or half-width 1.5 mm
then optionally a second at (9, 5) of size 1.25 mm. Each cut is a
separate operation. The edit increases the last size by 0.2 mm.
All [18 cases](roof-clearance/paired.json) use 12 × 10 × 8 mm stock.

| Stock | Single cuts built | Pairs built | Pair failures |
| --- | ---: | ---: | --- |
| Plain cuboid | 2/2 | 4/4 | None |
| Flat bicubic graph | 2/2 | 0/4 | CC, SS, CS, SC |
| Four 2 mm lifts | 2/2 | 0/4 | CC, SS, CS, SC |

For all ten successful constructions, original and edited STEP imports
were single valid solids. Maximum relative volume error was 9.77e-15.
At 24 and 48 segments these ten meshes were closed and oriented with
relative mesh volume error below 0.020% and relative height and size
gradient errors below 0.106%. The reference sums two independently
integrated single cuts and subtracts one uncut stock volume. All eight
failures were explicit refusals on the second operation. The
[through-cut recognizer](../../crates/vcad-kernel-booleans/src/roof.rs)
requires six stock faces, no existing openings and a complete patch.
Future work needs a construction record for validated prior trims and
support for multiple boundary loops in tessellation and differentiation.

## Regression checks and CPU cost

The [compact rechecks](roof-clearance/regressions.json) preserve
the evaluated fields of 42 reports. They include the previous 35,
64 steep and 36 moderate cuts in five reports, the single-cut controls
and vertical clearance tests. The verifier reconstructs each file from
its prior contents and the recorded metadata and timings, then checks
the SHA-256 digest. The Rust suite passed 1,143 tests with four ignored.
Python passed 141 with five CUDA and nvdiffrast skips.
Rust emitted the existing unreachable pattern warning in
`tests/seam_conformity.rs`.

For the offset case in the [through-cut study](roof-cuts.md), the
[profiler](../../scripts/profile_bicubic_block.py) recorded the first
call and five warm calls in each of three fresh processes per revision.
The [baseline runs](roof-clearance/baseline-1.json)
([second](roof-clearance/baseline-2.json), [third](roof-clearance/baseline-3.json))
alternated with the [new runs](roof-clearance/cost-1.json)
([second](roof-clearance/cost-2.json), [third](roof-clearance/cost-3.json)).
The table uses the median of process medians in milliseconds.
The [narrow run](roof-clearance/narrow.json) moves the same tool to
a 3e-5 mm gap. That column is a descriptive median of five warm calls
in a single process. The narrow circle pays for a ray at each rim station.

| Tool | n | Capture before → after | Position replay before → after | Combined reverse before → after | Narrow vertices | Narrow capture / reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Square | 24 | 4.36 → 4.63 | 0.478 → 0.552 | 10.55 → 10.65 | 858 | 4.25 / 10.46 |
| Square | 48 | 9.59 → 10.11 | 0.995 → 1.109 | 13.93 → 14.42 | 2,572 | 9.60 / 13.55 |
| Circle | 24 | 23.61 → 24.86 | 3.565 → 3.706 | 33.13 → 33.05 | 5,848 | 61.73 / 78.68 |
| Circle | 48 | 59.99 → 61.12 | 7.103 → 7.141 | 77.91 → 73.29 | 10,540 | 110.64 / 122.16 |

Peak process RSS including dependencies was 690,532 KiB before,
690,492 KiB after and 691,268 KiB on the narrow run. The normal
offset circles have 2,116 and 5,764 vertices. The difference in sample
count matters for optimization cost. The thinnest circular grid at 24
cost more to capture and differentiate than the regular grid at 48.

Only square replay exceeded the 10% investigation threshold, up 15.5%
at 24 and 11.5% at 48. A [repeat](../../scripts/profile_square_replay.py)
reversed the process order and measured 100 warm calls each. Positions
and triangle indices matched byte for byte across all six runs. Comparing
the prior [1](roof-clearance/replay-before-1.json),
[2](roof-clearance/replay-before-2.json), [3](roof-clearance/replay-before-3.json)
with the revised [1](roof-clearance/replay-after-1.json),
[2](roof-clearance/replay-after-2.json), [3](roof-clearance/replay-after-3.json)
gave 0.4865 → 0.5046 ms and 1.018 → 1.057 ms. Both increases were under
4% on repeat. One earlier binary process measured 1.516 ms at 48.
The variation limits attribution of small timing differences.

## Reproduce

Tests used Linux x86-64, AMD EPYC 9V74 (4 vCPUs), Rust 1.100.1,
Python 3.12.14, CPU PyTorch 2.16.0, CadQuery 2.8.0 and cadquery-ocp
7.9.3.1.1. Loaded extension `python/dcad/_dcad.abi3.so` had SHA-256
prefixes `ce989089bd8b` for the baseline, `d05367555fd6` on the first
attempt and `55648027670d` for `0e84701e`. Reports include full hashes.
Use the scripts in this report with the indicated native revision. Write
fresh outputs outside the published results.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
d=target/clearance-review
mkdir -p "$d"
python scripts/validate_roof_clearance.py "$d/dev.json"
python scripts/validate_roof_clearance.py "$d/reserved.json" --reserved
python scripts/validate_roof_clearance.py "$d/confirmation.json" --confirmation
python scripts/probe_roof_clearance.py "$d/edge-probe.json"
python scripts/probe_roof_clearance.py "$d/edge-mesh.json" --mesh
python scripts/probe_clearance_transitions.py "$d/transitions.json"
python scripts/probe_paired_openings.py "$d/paired.json"
cargo test --release --locked -p dcad-core --lib narrow_through
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
bash scripts/recheck_kernel.sh "$d/verified"
b="$d/verified/block"
s="$d/verified/steep"
mkdir -p "$b" "$s"
python scripts/validate_bicubic_block.py "$b/grid-dev.json"
python scripts/validate_bicubic_block.py "$b/grid-regression.json" --reserved
python scripts/validate_bicubic_block.py "$b/confirmation.json" --confirmation
python scripts/probe_bicubic_boundary.py "$b/boundary-after.json"
python scripts/validate_steep_cuts.py "$s/regression.json"
python scripts/validate_steep_cuts.py "$s/reserved.json" --reserved
python scripts/validate_roof_cuts.py "$s/dev.json"
python scripts/validate_roof_cuts.py "$s/offsets.json" --reserved
python scripts/validate_roof_cuts.py "$s/confirmation.json" --confirmation
python scripts/probe_bicubic_cuts.py "$d/verified/controls.json"
python scripts/probe_bicubic_cuts.py "$d/verified/clearance.json" --clearance
python scripts/verify_kernel_rechecks.py docs/results/roof-clearance/regressions.json --compare "$d/verified"
for i in 1 2 3
do
    python scripts/profile_bicubic_block.py "$d/cost-$i.json" --cuts
    python scripts/profile_square_replay.py "$d/replay-after-$i.json"
done
python scripts/profile_bicubic_block.py "$d/narrow.json" --narrow
python scripts/compare_roof_costs.py docs/results/roof-clearance/baseline "$d/cost" --mesh-change
```

Run the default validation on `62bc6153` for the expanded baseline.
On `adf5cc7c` run both the default and `--reserved`. The expanded
baseline and first reserved draw exit nonzero after saving their rows.
Use `91a4257c` for the previous timing, replay and transition measurements
with a separate build. For the comparison, alternate one process per
revision three times with the same environment. The comparison flag
prints descriptive timing ratios without applying the earlier threefold
speedup gate against a different historical revision.
