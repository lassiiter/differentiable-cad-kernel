# Motion of a grid line between three bores

Round 28 fixed all eight [earlier discrepancies](three-bores.md#local-edits-between-close-walls).
The [192 original edits](moving-divider/after.json) and [384 planned
randomized edits](moving-divider/reserved.json) passed at `c0d61045`.
The latter were first evaluated on `b70550dd` and became regression
cases during this round. A separate [confirmation](moving-divider/confirmation.json)
on the final kernel passed 373/384. All 11 failures changed triangle
connectivity. Fresh and replayed vertex coordinates still agreed on
these edits. Continuous fresh indexing near contact remains open.

## Why frozen differences missed the problem

With two overlapping grid windows and a third independent window,
a line of roof samples separates the adjacent cylinders. The old
tessellator rounded the midpoint to a power-of-two fraction of the
stock width. Frozen replay kept the old value. For an edit of 1e-6 mm
the fresh grid could jump 2.86e-6 mm. The indices stayed identical,
so comparing indices alone could not detect this failure.

The [new construction](../../crates/vcad-kernel-tessellate/src/opening.rs)
keeps the exact midpoint for that bridge. It locates the two extremal
stations on opposite rims after rotating the windows into strip order.
On an X separator, each surviving node of the column follows
`(u_left + u_right) / 2` and retains its own v. A Y separator swaps the
roles of u and v. The two supports have signed wall ownership and
must stay ordered. Rebuilding the solid enforces the geometric margin,
and replay checks orientation after updating dependent samples. This
change is scoped to the squeezed three-window bridge. Wider independent
windows can still use a rounded divider. The existing two-hole grid
and diagonal layouts retain their separate limitations.

[Capture and replay](../../crates/vcad-kernel-tessellate/src/frozen.rs)
reuse the moving spline samples introduced for [sliding
normals](sliding-normals.md). Each station at position x on surface
S has chart rate q′ given by solving `[S_u S_v] q′ = x′ − S_θ`.
The [derivative code](../../crates/vcad-kernel-diff/src/slide.rs)
averages the two chart rates in the sliding coordinate. The reverse
pass sums projected forces on the line and sends half to each
station, accounting for the motion of the surface itself. Only
sliding corners and moving trims need the additional position
term in the normal pullback. Higher-order behavior of the divider
was not independently evaluated.

## Measurements

The [protocol](../kernel-targets.md#moving-grid-lines-between-bores)
and [generator](../../scripts/validate_divider.py) at `e4ba38f6`
preceded implementation. All dimensions are in mm. The derivative
probe uses 24 and 48 segments and signed steps of 5e-6 and 1e-6.
For each of the two adjacent walls, test X, Y and radius. Also
test one mixed direction. X and Y separators each have a 0.00002
gap and a translated, rotated 0.0001 gap. The four stocks give
112 comparisons. Require closed oriented meshes, unchanged layout
and errors below 1e-6. Random position and split normal projections
use seed 365. The adjoint identity is checked on positions.

| Error | Previous max | Final median | Final max |
| --- | ---: | ---: | ---: |
| Position velocity vs fresh | 2.384 | 1.06e-9 | 4.09e-9 |
| Position velocity vs replay | 4.03e-9 | 1.30e-9 | 4.29e-9 |
| Reverse position vs fresh | 7.21e-3 | 1.26e-12 | 1.79e-11 |
| Reverse position vs replay | 1.58e-11 | 1.47e-12 | 1.53e-11 |
| Reverse normal vs fresh | 1.76e-4 | 4.48e-13 | 7.09e-12 |
| Reverse normal vs replay | 8.07e-12 | 4.43e-13 | 7.36e-12 |
| Position adjoint identity | 3.82e-17 | 6.56e-18 | 4.16e-17 |

[Before](moving-divider/motion-before.json), 72/112 passed, 38
exceeded the error gate and two required recapture. Previous maxima
cover the 110 completed measurements. [After](moving-divider/motion.json),
112/112 passed with zero local probes or fallback parameters.
The [permanent checks](../../tests/test_bicubic_cuts.py) test both
tool orders, a 0.5 derivative for each opposing support with sign
set by radius or center, normal replay, and explicit refusal below
the clearance margin.

The local edit screen tests the last X, Y and radius in both
directions at the same two steps and resolutions. Each randomized
set uses 16 stocks, alternating X and Y, with a uniform translation
in [−0.1, 0.1] and log-uniform web thickness in [1.8e-5, 0.01].
A pass requires a valid fresh and replayed mesh, identical signature
and layout, and positions and normals agreeing within 1e-7.

| Cohort | Previous | Moving line | First repair | Final |
| --- | ---: | ---: | ---: | ---: |
| Eight original layouts | [184/192](moving-divider/before.json) | 192/192 | 192/192 | [192/192](moving-divider/after.json) |
| Seed 418753 | [364/384](moving-divider/reserved-before.json) | [380/384](moving-divider/initial/reserved.json) | [376/384](moving-divider/trial/reserved.json) | [384/384](moving-divider/reserved.json) |
| Seed 760231 | [346/384](moving-divider/confirmation-before.json) | Unused | Unused | [373/384](moving-divider/confirmation.json) |

The archived `cf8a7aab` build used for the randomized comparisons
had the same binary hash as the original baseline. On the first
seed, the change resolved 18 coordinate mismatches and two index
changes. On confirmation, the previous kernel had 22 coordinate
mismatches, 12 layout changes and four replay refusals, counted
in disjoint categories with refusal taking precedence. Of 384
cases, 341 passed on both kernels, 32 improved, six still failed
and **five regressed**. The new failures were stock 1 at 48 segments
(X +5e-6, Y +1e-6 and radius −1e-6) and stock 7 at 24 segments
(Y −5e-6 and radius +5e-6). Treat both seeds as regression data.

The original coordinate discrepancy fell from 2.86e-6 mm to
7.11e-15 mm or less. The largest split normal component difference
on those cases fell from 1.76e-7 to 1.56e-15 or less.

## Diagonal selection

The [first candidate](moving-divider/initial/) passed the original
192 edits. In seed 418753, stock 6 at 48 segments changed layout
on four edits. Two also lost orientation and required recapture.
A narrow strip can have positive projected area and still nearly
face away from a corner normal. Waiting for inversion leaves a
small edit able to change the diagonal.

The [first repair](moving-divider/trial/) scored a shared diagonal
using the smallest alignment cosine across the two replacement
triangles, their corner normals and both double and f32 vertex
positions. Searching below a cosine of 0.5 eliminated the two
recaptures but passed only 376/384 on that seed and 107/112 on
the derivative check. A repair could produce the same oriented
faces in different slots, and the new threshold introduced another
layout switch.

The final version tries to improve triangles whose normals are
closer to the tangent plane than to a corner normal. It also rotates
each triangle cyclically to start at its smallest local index, then
sorts the triangles before welding corners. This preserves winding
and standardizes equivalent triangulations. A replacement must
improve the minimum alignment and have positive projected area in
both precisions. The criterion is a heuristic and can still switch
under perturbations.

## Independent confirmation

The [confirmation generator](../../scripts/validate_divider.py)
was committed at `328b94e2` before the two alignment candidates.
Seed 760231 remained unused until `c0d61045`. All 384 fresh and
384 replayed meshes were closed and positively oriented. The
[11 failing edits](moving-divider/switches.json) span these cases.

| Stock | Segments | Gap in mm | Failures out of 12 | Replaced triangles per edit |
| --- | ---: | ---: | ---: | ---: |
| 1 | 48 | 3.890e-5 | 7 | 2 or 4 |
| 7 | 24 | 8.468e-5 | 2 | 2 |
| 11 | 48 | 3.194e-5 | 2 | 2 |

All three separators were parallel to X, between walls separated
along Y. After cyclically matching oriented triangles, each switch
still replaced one or two diagonals. Sorting moved up to 38 slots.
The smallest corner cosine
on a removed triangle on stock 7 was 0.7094 in f64 and 0.7080
after rounding vertices to f32, near the 0.7071 repair threshold.
This is evidence of sensitivity, without isolating every branch of
the strip construction. The largest position difference per coordinate was
5.33e-15 mm. The largest absolute change in signed mesh volume was
6.73e-9 mm³. At stock 7 the change in a central volume derivative
reached 6.73e-4 mm². Small volume changes do not justify reusing
indexed losses across a switch.

For indexed losses use `TrustRegionAdam(require_same_mesh_layout=True)`.
A [one-step comparison](moving-divider/guard.json) covered all 11
proposals and the same 11 edits at the other resolution. With only
the B-rep signature check, all 11 crossings evaluated the loss on
changed indices. The layout check caught every crossing before
loss evaluation. It used 33 bisections in total, from one to seven
per proposal. All 11 reached a shorter aligned step and all 11
controls took the full step. This measures protection of a single
proposal. Multi-step recovery remains unverified.

## CPU costs

The [profile](../../scripts/profile_bicubic_block.py) uses the
0.00002 mm X gap with 16 parameters and two wall subdivisions.
Times in ms are medians of three process medians with ranges in
brackets. Each process runs one initial and five warm calls per
stage and resolution. Velocity and reverse use a new capture
prepared outside the timer. Velocity and replay use one roof lift.
Reverse combines random position and normal loads. Raw reports
include the initial calls, which are excluded from these medians.

| Segments | Stage | Previous | Final | Ratio |
| ---: | --- | ---: | ---: | ---: |
| 24 | Build and STEP bytes | 8.983 [8.540, 9.133] | 9.629 [9.403, 10.287] | 1.07× |
| 24 | Capture | 30.974 [30.089, 31.526] | 33.397 [30.279, 35.552] | 1.08× |
| 24 | Position replay | 3.989 [3.835, 4.301] | 4.111 [3.977, 4.568] | 1.03× |
| 24 | Normal replay | 13.848 [13.799, 15.039] | 14.621 [13.862, 16.381] | 1.06× |
| 24 | Velocity | 17.175 [17.031, 17.826] | 17.563 [16.196, 17.910] | 1.02× |
| 24 | Reverse | 60.356 [58.163, 61.492] | 63.182 [62.778, 63.603] | 1.05× |
| 48 | Build and STEP bytes | 9.274 [8.808, 9.460] | 9.647 [9.491, 10.297] | 1.04× |
| 48 | Capture | 40.369 [39.264, 43.747] | 46.075 [40.122, 49.717] | 1.14× |
| 48 | Position replay | 5.794 [5.567, 5.966] | 5.835 [5.574, 6.374] | 1.01× |
| 48 | Normal replay | 18.149 [17.786, 18.182] | 17.464 [17.198, 19.515] | 0.96× |
| 48 | Velocity | 18.052 [16.830, 18.160] | 17.280 [16.796, 17.853] | 0.96× |
| 48 | Reverse | 62.096 [61.467, 63.884] | 63.257 [59.802, 63.983] | 1.02× |

Process peak RSS in MiB including Python and imports changed from
667.9 [667.7, 669.7] to 669.0 [668.5, 669.0].

The 14.1% increase in 48-segment capture triggered a [paired repeat](moving-divider/capture.json).
Two warmed processes alternated which ran first across 12 batches
per axis, with identical dimensions and node counts. The median
X-separated batch rose from 38.61 to 40.61 ms and the median ratio
was 1.055 (range 0.956–1.324). The Y result rose from 38.97 to
41.13 ms with median ratio 1.060 (range 0.990–1.118). The repeat
supports a smaller but measurable cost. The alignment search, face
sorting and moving-coordinate handling all add capture work. Their
individual costs have not been isolated.

## Regression checks

[All 66 ordered cuts](moving-divider/orders/) passed, including
132 original and edited STEP imports, 16 parameter directions,
ordinary meshes and the unchanged 36 zero-lift comparisons. All
seven controls passed. The thin control changed at 24 segments,
with worst scaled derivative error moving from 0.004634 to 0.004635.
Its 48-segment values and all main cohort rows were identical.
All eight [ordinary spacing checks](moving-divider/spacing.json)
also passed.

Nineteen reports matched the preceding checkpoint across
[single openings](moving-divider/single.json), [paired bores](moving-divider/bores.json),
[mixed openings](moving-divider/mixed.json) and [paired squares](moving-divider/squares.json).
Both [two-bore failure orders](moving-divider/audit-failures.json)
still have 20 fresh layout switches in 52 edits each. Rust passed
1,152 tests with four ignored. Python passed 217 with five inverse
checks skipped for missing CUDA and nvdiffrast. Higher feature
counts, GPU derivatives, and comparisons with other kernels on the
new narrow layouts remain unverified.

## Reproduce

Use this checkpoint's scripts. The host has four AMD EPYC 9V74
vCPUs, Linux x86-64, Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0 CPU
and cadquery-ocp 7.9.3.1.1. The final installed extension at
`python/dcad/_dcad.abi3.so` has SHA-256 prefix `c652c3c6`.
Before the change the installed extension had prefix `b0ca5ff2`.
The [suite record](moving-divider/suites.json) lists revisions and
binary hashes. An archived build can have a different binary hash.
Use a clean output directory.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=target/review-divider
p=docs/results/three-bores
root=$PWD
mkdir -p "$d"/{orders,initial,trial,rows}
build_package() {
    local name=$1 rev=$2
    local work="$root/$d/$name"
    mkdir -p "$work"/{src,wheels}
    git archive "$rev" Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$work/src"
    (cd "$work/src" && maturin build --release --locked --compatibility linux -j 2 --out "$work/wheels")
    python -m zipfile -e "$work"/wheels/*.whl "$work/pkg"
}
build_package baseline cf8a7aab
build_package initial b70550dd
build_package trial 0e7e58d6
```

The validators return nonzero for an incomplete group. Keep those
reports. Run baseline, initial and trial checks independently,
without shell exit on a nonzero status. The baseline profile used
the previous installed extension. Run timing calls one at a time
with no other benchmark jobs.

```bash
(
    export PYTHONPATH="$root/$d/baseline/pkg"
    python scripts/probe_three_bore_replay.py "$p/spacing.json" "$d/before.json"
    python scripts/validate_divider.py "$d/motion-before.json"
    for mode in reserved confirmation; do
        python scripts/validate_divider.py "$d/$mode-before.json" --mode "$mode"
    done
    for i in 1 2 3; do
        python scripts/validate_divider.py "$d/before-$i.json" --mode cost
    done
)
for name in initial trial; do
    (
        export PYTHONPATH="$root/$d/$name/pkg"
        python scripts/probe_three_bore_replay.py "$p/spacing.json" "$d/$name/after.json"
        python scripts/validate_divider.py "$d/$name/motion.json"
        python scripts/validate_divider.py "$d/$name/reserved.json" --mode reserved
        (cd "$d/$name/src" && cargo build --release --locked -p dcad-core --example inspect_square_pair)
        binary="$d/$name/src/target/release/examples/inspect_square_pair"
        python scripts/probe_three_bore_spacing.py "$d/$name/spacing.json" --binary "$binary"
        if test "$name" = initial; then
            python scripts/inspect_three_bores.py "$d/initial/native-dev.json" --binary "$binary"
            python scripts/inspect_three_bores.py "$d/initial/native-reserved.json" --binary "$binary" --reserved
        fi
    )
done
```

Build the final kernel and run the checks in fresh Python processes.
The confirmation exits nonzero and its failed inputs drive the
triangle and optimizer diagnostics.

```bash
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/probe_three_bore_spacing.py "$d/spacing.json"
python scripts/probe_three_bore_replay.py "$p/spacing.json" "$d/after.json"
python scripts/validate_divider.py "$d/motion.json"
python scripts/validate_divider.py "$d/reserved.json" --mode reserved
python scripts/validate_divider.py "$d/confirmation.json" --mode confirmation
python scripts/inspect_divider_switches.py "$d/confirmation.json" "$d/switches.json"
python scripts/validate_divider_guard.py "$d/confirmation.json" "$d/guard.json"
for mode in dev reserved controls flat; do
    python scripts/validate_three_bores.py "$d/orders/$mode.json" --mode "$mode"
done
python scripts/inspect_three_bores.py "$d/orders/native-dev.json"
python scripts/inspect_three_bores.py "$d/orders/native-reserved.json" --reserved
python scripts/check_three_bores.py "$d/orders"
cp docs/results/bore-costs/audit.json "$d/rows/"
python scripts/probe_unequal_replay.py --failures --group audit "$d/rows/audit-failures.json"
python scripts/validate_bore_rows.py "$d/rows/dev.json"
python scripts/validate_bore_rows.py "$d/rows/reserved.json" --reserved
python scripts/probe_flat_bore.py "$d/rows/flat.json"
python scripts/check_bore_rows.py "$d/rows" --probe target/release/examples/inspect_square_pair
bash scripts/recheck_bores.sh "$d/bores"
bash scripts/recheck_paired.sh "$d/mixed"
m=docs/results/moving-divider
python scripts/verify_kernel_rechecks.py "$m/single.json" --compare "$d/rows"
python scripts/verify_kernel_rechecks.py "$m/squares.json" --compare "$d/mixed/squares"
for group in bores mixed; do
    python scripts/verify_kernel_rechecks.py "$m/$group.json" --compare "$d/$group"
done
for i in 1 2 3; do
    python scripts/validate_divider.py "$d/after-$i.json" --mode cost
done
python scripts/profile_divider_capture.py "$d/capture.json" "$d/baseline/pkg"
python scripts/check_divider.py "$d"
```

The last command reports all denominators, error distributions and
timings before returning nonzero for the open confirmation cases.
