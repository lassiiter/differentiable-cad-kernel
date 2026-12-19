# Moving dividers on staggered three-bore roofs

The [staggered roof gate](../kernel-targets.md#staggered-three-bore-roofs)
covers three circular through cuts on a bicubic block. The original
solid was valid even where a frozen mesh could not be built. On the
32 paired placements the kernel now supports **64/64 frozen captures**,
up from 44/64. The 16 reserved and 16 confirmation placements add
another 64/64. These measurements cover two grid resolutions and
one family of nonintersecting cutters.

## What changed

The old mesh builder put a padded grid window around each rim.
After cutting along sufficiently wide gaps, it could handle one
overlapping pair. When a middle window overlapped both neighbors,
the remaining third window could intersect the shared patch.
That stopped frozen capture. Ordinary rendering could take another
path, which explains the valid display meshes in the
[old run](staggered-roofs/before.json).

The [implementation](../../crates/vcad-kernel-tessellate/src/opening.rs)
at `2371a05f` recognizes a chain of three circular windows with
equal station counts and disjoint end windows. It chooses an
axis-separated pair by the fraction of transverse extent shared
by the two rims, using the smaller extent as the denominator.
One row follows the midpoint of the gap. The other two windows
form a diagonal patch. The row motion follows the two extremal
rim stations even after permuting the windows. The existing
divider rule propagates half of each support's motion along the
separation axis in chart coordinates. No new numerical probes
are needed.

A fan into a single tangent station failed the orientation check
at both resolutions. Instead, the shared patch uses monotone
strips along the exterior arcs, ending at the two supports of
the facing quadrant. A separate strip connects the isolated
end to the moving row. The path still checks signed areas in
double and single precision and corner normals on the roof.
The [rotated regression](../../tests/test_staggered_roofs.py)
failed for all six tool orders at both resolutions before the fix.
It now also tests a reflected arrangement, the other axis, invalid
radius edits and the subsequent diagonal switch.

The first candidate chose the shortest connecting edges. In the
[reserved run](staggered-roofs/initial/reserved-motion.json) a
positive 5e-6 mm change to X or radius on stock 7 at 24 segments
swapped a roof diagonal. The [difference](staggered-roofs/initial/switches.json)
shows two replaced triangles for X. The radius edit moved the
divider and flipped an additional diagonal, replacing four
triangles in total. All choices had positive
corner agreement and replayed positions matched the fresh build
to within 1e-7 mm. Still, a loss indexed by triangles would use
different correspondences. This also happened with the previous
kernel. The [solver guard](staggered-roofs/initial/guard.json)
shortened both proposals by backtracking three times for X
and once for radius.

At `b0df4c34` the exterior and staggered strips use the
[ordered bridge](narrow-web.md) already used on aligned webs.
For rows with m and n intervals the cost at stations i and j is
(i n − j m)². The monotone path minimizes the sum of these costs
subject to orientation checks. Relative progress stays fixed
under edits until the window, visible station set or feasible
triangles change. The dynamic program uses O(m n) time and
traceback storage per strip. No assumption of stable layout
outside the tested neighborhood is warranted.

## Results

The [static probe](../../scripts/probe_staggered_roofs.py) offsets
each of the 16 development centers by ±1e-6 mm in the transverse
direction. The [motion probe](../../scripts/validate_staggered_motion.py)
uses the centers directly. Seed 517249 followed the first candidate.
The [confirmation protocol](../kernel-targets.md#staggered-three-bore-roofs)
and diagonal regression were committed at `fe72491a` before
the second candidate. Seed 870413 was used only after that candidate.
For random placements the static and motion probes share centers.
Each cohort has 384 signed edits of the third tool and 448 derivative
checks. An unavailable capture costs all 12 edits and 14 motion
checks at that resolution.

| Cases and build | Captures | Signed edits | Derivative checks |
| --- | ---: | ---: | ---: |
| Development [previous](staggered-roofs/motion-before.json) | 44/64 | 264/384 | 308/448 |
| Development [first](staggered-roofs/initial/motion.json) | 64/64 | 384/384 | 448/448 |
| Reserved [previous](staggered-roofs/reserved-motion-before.json) | 24/32 | 286/384 | 333/448 |
| Reserved [first](staggered-roofs/initial/reserved-motion.json) | 32/32 | 382/384 | 445/448 |
| Development [ordered](staggered-roofs/motion.json) | 64/64 | 384/384 | 448/448 |
| Reserved [ordered](staggered-roofs/reserved-motion.json) | 32/32 | 384/384 | 448/448 |
| Confirmation [ordered](staggered-roofs/confirmation-motion.json) | 32/32 | 384/384 | 448/448 |

The [development](staggered-roofs/static.json),
[reserved](staggered-roofs/reserved.json) and
[confirmation](staggered-roofs/confirmation.json) STEP runs
gave 64/64 valid single solids in Open CASCADE, each with three
inner wires on both caps. Worst relative volume error was
3.14e-14 or less and the largest centroid error was below
1.55e-11 mm against polynomial integration. All 128 ordinary
meshes had paired edges, consistent orientation, 384 shared
stations per bore and four complete outer edges. Minimum area
was 3.057e-6 mm². These are STEP and sampled mesh checks on
different representations.

Every accepted final capture reported zero full fallback parameters
and zero local probe steps. Across 1,152 signed edits, the largest
absolute discrepancies from fresh builds were 8.89e-15 mm in
positions and 1.56e-15 in split normals or less. The 1,344 motion
checks cover X, Y and radius of both the first and third bores,
a mixed direction and two central steps. Maximum error across
forward velocities, projected position and normal gradients,
and forward versus reverse agreement was below 4.30e-9. Each
[Adam proposal](staggered-roofs/guard.json) now takes the full
step, with or without the guard.

## Volume derivatives

The separate diagnostic compares the centered slope of signed
mesh volume against complex-step differentiation of the
[integrated reference](../../scripts/validate_three_bores.py).
It includes all fresh samples, even those whose indices changed.
This measures discretization as well as layout sensitivity.
A derivative of a frozen mesh can be accurate for that mesh
while disagreeing with the continuous solid.

| Cohort | Segments | Relative volume median / max | Absolute slope error median / max (mm²) |
| --- | ---: | ---: | ---: |
| Development, first | 24 | 2.375e-4 / 2.596e-4 | 0.02791 / 0.09486 |
| Development, ordered | 24 | 2.393e-4 / 2.609e-4 | 0.03138 / 0.10247 |
| Development, first | 48 | 7.157e-5 / 7.411e-5 | 0.00898 / 0.04523 |
| Development, ordered | 48 | 7.187e-5 / 7.503e-5 | 0.01123 / 0.05305 |
| Reserved, first | 24 | 2.376e-4 / 2.587e-4 | 0.02316 / 0.35565 |
| Reserved, ordered | 24 | 2.379e-4 / 2.596e-4 | 0.02677 / 0.09843 |
| Reserved, first | 48 | 7.140e-5 / 7.409e-5 | 0.00963 / 0.04598 |
| Reserved, ordered | 48 | 7.170e-5 / 7.492e-5 | 0.01108 / 0.05395 |
| Confirmation, ordered | 24 | 2.396e-4 / 2.601e-4 | 0.03028 / 0.10286 |
| Confirmation, ordered | 48 | 7.176e-5 / 7.466e-5 | 0.01115 / 0.05413 |

The old diagonal changes on stock 7 amplified small volume
differences when divided by the finite-difference interval. At
24 segments and step 5e-6 mm the X slope error fell from 0.27673
to 0.00584 mm² and the radius error from 0.35565 to 0.06668 mm².
Across the two directly comparable cohorts the median slope errors
increased. At 48 segments the minimum cosine between a triangle
and its corner normals fell from 0.709 to 0.532 for development
and 0.544 for the reserved cohort. Material order can choose
longer edges and less accurate chords of a curved surface. Mesh
accuracy remains an open tradeoff.

## Regression coverage and cost

All 76 [angular boundary pairs](staggered-roofs/anchors.json)
passed both directions and the f32 rounding checks, up from 74.
The [regression manifest](staggered-roofs/controls.json) checks
the earlier unchanged reports against the [base study](three-bore-base.md).
All 384 footprint audits and 72 previous optimizer proposals
retained their earlier outcomes.

One of eight [spacing controls](staggered-roofs/spacing.json)
has different triangles with the ordered bridge. At center
(6.02, 3.1) mm the ordinary minimum area at 48 segments fell from
8.106e-5 to 6.699e-5 mm². In the [192 signed edits](staggered-roofs/after.json)
the worst slope error on this stock rose from 0.06917 to
0.07739 mm² at 24 segments and from 0.03132 to 0.03610 mm² at
48. The eight-stock medians and maxima were unchanged. All
192 layouts and replays passed. The change is confined to
connectivity on this one roof among the eight controls.

The 1,872 edits on the fixed narrow-web sweep retained the earlier
mesh volume and slope results. At 24 segments the median and
maximum relative errors were 2.629e-4 and 2.649e-4 for volume
and 0.03261 and 0.08036 mm² for absolute slope. At 48 segments
the corresponding pairs were 7.198e-5 and 7.421e-5, and 0.00897
and 0.03524 mm². The previous worst slope targets of 0.07212
and 0.03135 mm² remain open.

Overall the 3,984 earlier signed edits and 112 motion checks
passed. The 18 development and 48 reserved orders, seven controls
and 36 flat-to-lifted transitions also passed. The native order
runs used the same 66 programs.

Rust passed 1,156 release tests with four ignored (two diagnostics,
one fixture-dependent STEP check and a long flywheel optimization).
Python passed 256 tests and skipped five requiring CUDA and
nvdiffrast. The [suite record](staggered-roofs/suites.json)
distinguishes the probe built for the measurements from the example
rebuilt during the full Rust test command.

## Cost on CPU

On the earlier aligned web, each cell gives the median and range of
three process medians in milliseconds. Each process used five warm
calls. Old and ordered peak RSS including Python and PyTorch ranged
from 668.45 to 670.25 MiB and 667.83 to 670.99 MiB respectively.
No median changed by more than 10%. The largest apparent improvement
was in the 24-segment reverse pass, which had overlapping ranges.
These measurements do not establish a speedup.

| Segments | Operation | Previous ms | Ordered ms | Ratio |
| ---: | --- | ---: | ---: | ---: |
| 24 | STEP | 9.345 [8.805, 11.007] | 9.328 [8.625, 10.777] | 0.998 |
| 24 | Capture | 33.004 [32.962, 34.245] | 31.733 [30.093, 41.343] | 0.961 |
| 24 | Replay | 4.066 [4.001, 4.238] | 4.190 [3.839, 4.345] | 1.030 |
| 24 | Normal replay | 15.205 [14.931, 17.787] | 14.375 [13.701, 15.807] | 0.945 |
| 24 | One velocity | 16.686 [16.478, 16.769] | 17.516 [16.396, 18.265] | 1.050 |
| 24 | Reverse | 64.077 [62.926, 75.350] | 58.531 [58.055, 64.238] | 0.913 |
| 48 | STEP | 9.676 [9.077, 9.797] | 8.996 [8.896, 10.215] | 0.930 |
| 48 | Capture | 42.331 [40.038, 43.297] | 41.938 [41.937, 42.941] | 0.991 |
| 48 | Replay | 5.852 [5.753, 6.315] | 5.962 [5.956, 6.805] | 1.019 |
| 48 | Normal replay | 18.581 [17.842, 19.388] | 18.518 [18.356, 19.568] | 0.997 |
| 48 | One velocity | 17.884 [17.429, 18.965] | 18.043 [17.341, 21.023] | 1.009 |
| 48 | Reverse | 65.787 [63.395, 71.408] | 66.346 [62.451, 66.355] | 1.009 |

A separate 12-batch capture comparison alternated which warm
process went first. Compare the previous kernel to the ordered
kernel for aligned stocks. For staggered station 22, compare
the first candidate to the ordered kernel because the previous
kernel refused the X placement. Both runs match input parameters
and vertex and corner counts. The last column gives median and
range of paired ratios, each based on five warm calls per process.

| Placement | Segments | Reference ms | Ordered ms | Paired ratio |
| --- | ---: | ---: | ---: | ---: |
| [Aligned X](staggered-roofs/capture-24.json) | 24 | 32.006 | 31.741 | 1.005 [0.898, 1.163] |
| [Aligned Y](staggered-roofs/capture-24.json) | 24 | 32.813 | 32.395 | 0.980 [0.905, 1.079] |
| [Aligned X](staggered-roofs/capture-48.json) | 48 | 42.670 | 41.687 | 1.005 [0.897, 1.112] |
| [Aligned Y](staggered-roofs/capture-48.json) | 48 | 42.592 | 41.809 | 0.995 [0.865, 1.155] |
| [Staggered X](staggered-roofs/staggered-24.json) | 24 | 33.025 | 32.093 | 0.979 [0.878, 1.165] |
| [Staggered Y](staggered-roofs/staggered-24.json) | 24 | 32.839 | 31.887 | 0.965 [0.847, 1.055] |
| [Staggered X](staggered-roofs/staggered-48.json) | 48 | 40.971 | 40.681 | 0.986 [0.798, 1.124] |
| [Staggered Y](staggered-roofs/staggered-48.json) | 48 | 42.196 | 40.494 | 0.963 [0.797, 1.080] |

## Limits and next modeling screen

The new path still needs a positive projected gap for the moving
row, compatible circular samples and a valid remaining patch.
It does not cover cycles of overlapping windows or arbitrary
intersecting tools. A change of window or feasible triangles can
still require recapture. Keep the layout guard for indexed losses.
The [two-bore switches](bore-switches.md) and broader performance
and commercial-kernel comparisons remain open.

A separate [array screen](staggered-roofs/arrays.json) placed
0.75 mm radius holes at cell centers on 12 × 10 mm stock. Both
three-tool prefixes of the 2×2 array passed STEP and capture on
raised and rotated asymmetric roofs. All eight programs for
2×2, 3×2, 3×3 and 4×3 arrays stopped at the fourth difference.
STEP and both capture settings report an uncertified spline
and cylinder intersection at node 12. The
[stock recognizer](../../crates/vcad-kernel-booleans/src/roof.rs)
accepts at most two prior circular openings. The mesh and
[frozen station](../../crates/vcad-kernel-tessellate/src/frozen.rs)
paths also assume at most three holes. This is a measured limit
on history length even when cutters have ample clearance. The
[next gate](../kernel-targets.md#arrays-of-through-bores) includes
explicit rejection cases and checks edits of earlier tools.

## Reproduction

See the [build identities and suite results](staggered-roofs/suites.json).
The `revision` in each individual report identifies the harness
checkout. The SHA-256 fields identify the actual loaded extension
and probe, including runs of a previous binary with a newer harness.
Kernel sources were `d9e377d2`, `2371a05f` and `b0df4c34`.
The reference environment used Linux on four AMD EPYC 9V74 vCPUs,
Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0+cpu, CadQuery 2.8.0
and OCP 7.9.3.1.1.

Audit the committed outcomes directly with
`python scripts/check_staggered_roofs.py docs/results/staggered-roofs`.
For a fresh experiment, start from the checkpoint containing this
report and use the [CPU setup](../../README.md#cpu-quick-start).
Keep the other packages separate and run the cost probes without
other workloads. The saved [controls](staggered-roofs/controls.json)
contain hashes and changed metadata for the earlier raw reports,
including timing samples. The checker reconstructs the exact JSON
and compares hashes. A fresh measurement may have different metadata.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review-staggered
d=$t/results
mkdir -p "$d/initial"
for rev in d9e377d2 2371a05f; do
    dir="$t/$rev"
    mkdir -p "$dir/src" "$dir/wheels"
    git archive "$rev" Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$dir/src"
    (cd "$dir/src" && maturin build --release --locked --compatibility linux -j 2 --out ../wheels)
    python -m zipfile -e "$dir"/wheels/*.whl "$dir/pkg"
    (cd "$dir/src" && cargo build --release --locked -p dcad-core --example inspect_square_pair)
done
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The old static and motion runs, first reserved motion run and
array screen exit with status 1. Preserve their outputs. Run the
following commands in the same Bash session.

```bash
(
    export PYTHONPATH="$PWD/$t/d9e377d2/pkg"
    binary="$t/d9e377d2/src/target/release/examples/inspect_square_pair"
    python scripts/probe_staggered_roofs.py "$d/before.json" --binary "$binary" || test $? = 1
    python scripts/probe_staggered_roofs.py "$d/reserved-before.json" --reserved --binary "$binary" || test $? = 1
    python scripts/validate_staggered_motion.py "$d/motion-before.json" || test $? = 1
    python scripts/validate_staggered_motion.py "$d/reserved-motion-before.json" --reserved || test $? = 1
    for i in 1 2 3; do python scripts/validate_divider.py "$d/before-$i.json" --mode cost; done
)
(
    export PYTHONPATH="$PWD/$t/2371a05f/pkg"
    out="$d/initial"
    binary="$t/2371a05f/src/target/release/examples/inspect_square_pair"
    python scripts/probe_staggered_roofs.py "$out/static.json" --binary "$binary"
    python scripts/probe_staggered_roofs.py "$out/reserved.json" --reserved --binary "$binary"
    python scripts/validate_staggered_motion.py "$out/motion.json"
    python scripts/validate_staggered_motion.py "$out/reserved-motion.json" --reserved || test $? = 1
    python scripts/inspect_divider_switches.py "$out/reserved-motion.json" "$out/switches.json"
    python scripts/validate_divider_guard.py "$out/reserved-motion.json" "$out/guard.json" --crossings-only
    python scripts/validate_base_anchors.py "$out/anchors.json"
)
bash scripts/recheck_staggered_roofs.sh "$d"
python scripts/probe_bore_arrays.py "$d/arrays.json" || test $? = 1
for i in 1 2 3; do python scripts/validate_divider.py "$d/after-$i.json" --mode cost; done
for n in 24 48; do
    python scripts/profile_divider_capture.py "$d/capture-$n.json" "$t/d9e377d2/pkg" --segments "$n"
    python scripts/profile_divider_capture.py "$d/staggered-$n.json" "$t/2371a05f/pkg" --segments "$n" --staggered
done
python scripts/check_staggered_roofs.py "$d" --record-controls "$d/web"
```
