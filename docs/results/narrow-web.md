# Stable meshes between nearby bores

Two changes to the roof mesh resolve the 11 known index switches
and all 27 found on a wider sweep. Across all four groups including
an independent confirmation, 3,206 of 3,216 edits pass, up from
3,166. No earlier pass was lost. Ten switches persist in the flat
base. The [full gate](../kernel-targets.md#stable-narrow-web-triangulation)
remains open.

## Why the diagonals changed

On a raised bicubic block with three through bores, two adjacent
walls can be much closer than the roof grid spacing. A moving
divider [previously](moving-divider.md) put grid vertices at the
right coordinates but left 11 switches in triangle connectivity.
All 11 repeated on the [baseline](narrow-web/confirmation-before.json).
The [new sweep](narrow-web/sweep-before.json) added 27 switches.
A valid solid and matching coordinates alone do not make a loss
indexed by triangle safe to differentiate across fresh captures.

The [implementation](../../crates/vcad-kernel-tessellate/src/opening.rs)
uses two changes. Both reuse existing wall vertices, derivatives
and the same B-rep.

1. At `6114aba6`, pair the middle half of each facing quarter arc by
   station index in opposite traversal order. Use this rule only
   when both rims have equal station counts, the projected pairs
   are strictly ordered along the divider and their enclosing grid
   interval fits inside both windows. Omit interior divider vertices
   there. Join each pair to its successor with a fixed diagonal,
   ending with one triangle at each retained grid endpoint.
   The rest of the grid line still follows the two supports. This
   prevents a long grid chord from crossing the thin center of the
   web. The existing surface-normal and projected orientation checks
   still apply in both precisions.
2. One [exterior diagonal](narrow-web/initial/switches.json)
   still changed at 48 segments on stock 31. Increasing the third
   center X by 5e-6 mm made the other diagonal shorter. All four
   triangles had minimum corner cosine above 0.9999. The largest
   vertex mismatch was 5.33e-15 mm. At `0055fe39` the remaining strips
   of the aligned pair instead minimize the sum of squared
   differences in fractional progress along the two rows.
   For row indices i and j and interval counts m and n, use
   (i n − j m)². This removes a common denominator and leaves
   exact integer ties independent of edits. Each step must still
   give positive projected area in f64 and after f32 conversion.

The monotone path is the strip construction used in
[Fuchs, Kedem and Uselton (1977)](https://doi.org/10.1145/359842.359846).
Here the cost favors correspondence and a central section is prescribed.
Staggered rims without ordered pairs retain the prior bridge rule.
Window changes, differently sampled rims, arbitrary unequal radii,
very large poses and longer optimization histories remain outside
the demonstrated domain. Keep using the layout guard for indexed
losses. The [older two-bore switches](bore-switches.md) remain open.

## Evidence

The [protocol](../kernel-targets.md#stable-narrow-web-triangulation)
and [executable sweep](../../scripts/validate_narrow_web.py)
at `21b011bd` preceded kernel changes. Each stock uses the same
12 × 10 × 8 mm block with four interior lifts of 2 mm, three
1.5 mm radii, 24 and 48 segments, and changes to X, Y and radius
of the third bore by ±5e-6 and ±1e-6 mm. Require a closed oriented
mesh, positive signed volume, identical signature, layout and
indices and replay errors below 1e-7 for positions in mm and split
normals. The 78-stock sweep takes 13 gaps from 2e-5 to 2e-4 mm,
two axes and three translations. The random placements use
log-uniform gaps between 1.8e-5 and 0.01 mm and axial translations
up to 0.1 mm. The first two seeds are regression data.

| Edits | Previous | Paired stations | Ordered strips |
| --- | ---: | ---: | ---: |
| Original eight stocks | 192/192 | 192/192 | 192/192 |
| Seed 418753 | 384/384 | 384/384 | 384/384 |
| Seed 760231 | 373/384 | 384/384 | 384/384 |
| 78-stock sweep | 1,845/1,872 | 1,871/1,872 | 1,872/1,872 |
| Seed 295817 | 372/384 | 374/384 | 374/384 |

See [previous](moving-divider/), [paired](narrow-web/initial/)
and [final](narrow-web/) measurements. The new seed was evaluated
only after the ordered candidate was committed and its sweep completed.
The older builds were then rerun on the new seed for comparison.
Among passing edits on the final build the largest fresh versus replay differences
were 1.07e-14 mm in position and 1.73e-15 in split normal components.

### Independent confirmation

Stock 15 of seed 295817 has Y separation with a 0.00908847 mm web.
At each resolution, increasing X by 5e-6, increasing Y by 5e-6
or 1e-6, or decreasing radius by either amount changes four triangles.
Every added and removed triangle lies at Z = 0. The
[diagnostic](narrow-web/switches.json) shows maximum position
differences of 3.56e-15 mm, unchanged signature and different
indices. All ten were already present on the baseline, along with
two other switches on stock 3 that are now resolved. The flat
three-hole face uses a separate Earcut pass in `opening.rs`.
Keep these cases for the next planar mesh investigation.

The [guarded optimizer](narrow-web/independent-guard.json)
protected the indexed loss at all ten crossings, taking smaller
steps after one to five bisections each, 34 total. Both resolutions
are crossings, so this check uses no added controls.

The separate [solver test](narrow-web/guard.json) replays the original 11
proposals at both resolutions, with and without the layout guard.
All 44 full steps preserved layout and succeeded without backtracking.
The [earlier guarded run](moving-divider/guard.json) needed 33
bisections. These are isolated steps with one free parameter.

### Shape and motion

For each build all [78 imported STEP solids](narrow-web/static.json)
were valid, with three inner wires on each cap. Maximum volume
error relative to the integrated polynomial was 3.42e-14. Maximum
centroid error was 1.80e-11 mm. All 156 ordinary f32 meshes per
build had opposite edge incidence, the expected shared stations
and positive projected roof area and corner normal agreement.
The minimum projected area increased from 2.40e-8 to 2.22e-7 mm².
Among all fresh edited meshes in the sweep, the lowest corner
cosine rose from 0.468 to 0.709.

An additional accuracy check includes every fresh mesh in the
sweep, including changed layouts. For each resolution compare 936
volumes against the independent polynomial integral, and 468
central slopes against complex steps of 1e-20 on the integral.
Each cell gives median / maximum absolute error.

| Segments | Build | Relative volume | Volume slope (mm²) |
| ---: | --- | ---: | ---: |
| 24 | Previous | 2.616e-4 / 2.625e-4 | 0.02777 / 0.07212 |
| 24 | Paired stations | 2.616e-4 / 2.624e-4 | 0.02763 / 0.07177 |
| 24 | Ordered strips | 2.629e-4 / 2.649e-4 | 0.03261 / 0.08036 |
| 48 | Previous | 7.166e-5 / 7.385e-5 | 0.00610 / 0.03134 |
| 48 | Paired stations | 7.166e-5 / 7.384e-5 | 0.00613 / 0.03136 |
| 48 | Ordered strips | 7.198e-5 / 7.421e-5 | 0.00897 / 0.03524 |

There is a discretization cost. The worst slope error grows about
11% at 24 and 12% at 48. The intermediate comparison isolates the
increase to the exterior and end-strip diagonal rule. It changes
the planar interpolation of the curved roof while preserving the
underlying solid. Finer sampling reduces both errors. On this sweep,
the largest discrepancy between fresh and replayed mesh volume
slopes fell from 0.03637 to 2.28e-7 mm². That consistency does
not guarantee a more accurate derivative of the solid.

All [112 motion checks](narrow-web/motion.json) passed with no
local probes or fallback parameters. As in the divider test, compare
both walls in six coordinate directions and one mixed direction,
at two perturbations on four stocks and both grids. Worst forward
velocity differences were 4.04e-9 against fresh builds and 4.29e-9
against replay. Worst position pullback errors were 1.71e-11
and 1.52e-11 respectively. Split normal errors were 5.89e-12 and
5.39e-12. Worst position adjoint discrepancy was 4.17e-17.

All 66 [ordered three-bore tests](narrow-web/orders/) passed,
including the 132 STEP comparisons, and all 36 zero-lift transitions
and seven controls passed. Both the captured and ordinary mesh
checks ran on the release build. The older single and paired
opening comparisons are recorded as reproducible manifests
([single](narrow-web/single.json), [bores](narrow-web/bores.json),
[mixed](narrow-web/mixed.json), [squares](narrow-web/squares.json)).
The [stock 7 audit](narrow-web/audit-failures.json) still has 40
layout changes in 104 edits, split evenly between tool orders.

Rust passed 1,152 tests with four ignored. The existing unreachable
pattern warning in the Boolean seam test remains. Python passed 221 tests.
Five tests require CUDA and nvdiffrast and were skipped.
These are CPU checks. GPU and comparative production performance
remain unverified.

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
| 24 | Build and STEP bytes | 9.039 [8.570, 9.069] | 8.760 [8.586, 9.030] | 0.97× |
| 24 | Capture | 31.529 [30.482, 32.571] | 30.975 [30.260, 31.383] | 0.98× |
| 24 | Position replay | 4.017 [3.860, 4.055] | 4.417 [3.851, 4.848] | 1.10× |
| 24 | Normal replay | 14.285 [14.122, 15.470] | 15.815 [15.336, 17.065] | 1.11× |
| 24 | Velocity | 17.307 [16.700, 18.652] | 17.084 [17.051, 19.735] | 0.99× |
| 24 | Reverse | 63.050 [57.229, 67.608] | 60.269 [58.442, 64.509] | 0.96× |
| 48 | Build and STEP bytes | 11.268 [9.597, 12.335] | 9.500 [9.270, 10.420] | 0.84× |
| 48 | Capture | 43.444 [41.413, 44.559] | 45.820 [41.698, 46.651] | 1.05× |
| 48 | Position replay | 5.932 [5.814, 6.859] | 5.981 [5.934, 6.132] | 1.01× |
| 48 | Normal replay | 18.796 [17.477, 18.854] | 18.835 [18.068, 19.241] | 1.00× |
| 48 | Velocity | 20.029 [18.994, 20.474] | 19.545 [18.080, 20.274] | 0.98× |
| 48 | Reverse | 62.561 [62.221, 66.627] | 63.080 [61.923, 63.134] | 1.01× |

Process peak RSS in MiB including Python and imports changed from
667.8 [667.1, 667.9] to 669.0 [668.0, 669.3].

To investigate the 11% increase in normal replay time, the nearby
position replay difference and the drop in STEP time, alternate
two warm processes on identical parameters. Allow output mesh
counts to change as the central row shrinks. The
[paired test](../../scripts/profile_divider_capture.py) records
both counts. Each axis has 12 batches of five warm calls for each
stage. The table shows median and range of the paired ratios of
batch medians. Neither the slowdown nor the STEP speedup repeated
consistently. Capture also stayed within 2% by this measure. These
noisy measurements do not establish a speedup.

| Stage | X | Y |
| --- | ---: | ---: |
| [48 capture](narrow-web/capture.json) | 0.983 [0.816, 1.183] | 1.019 [0.940, 1.274] |
| [24 normal replay](narrow-web/paired-normals.json) | 1.000 [0.977, 1.035] | 0.988 [0.782, 1.053] |
| [24 position replay](narrow-web/paired-replay.json) | 1.008 [0.839, 1.399] | 0.977 [0.806, 1.126] |
| [48 build and STEP](narrow-web/paired-build_step.json) | 1.018 [0.879, 1.189] | 1.010 [0.950, 1.064] |

## Next investigation

The [polygon extrusion screen](polygon-extrusion-baseline.md) found
open cap meshes in two aligned-hole examples. Give closure priority
over reducing numerical probes on those parts.

## Reproduce

The release environment used four AMD EPYC 9V74 vCPUs, Linux x86-64,
Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0 CPU, CadQuery 2.8.0
and cadquery-ocp 7.9.3.1.1. The [suite record](narrow-web/suites.json)
identifies the installed builds. The three extension SHA-256 prefixes
were `c652c3c6`, `5efa8d6c` and `72a88358`, loaded from
`python/dcad/_dcad.abi3.so`. Reports record HEAD when generated.
Use the binary hash for runs against an archived package. Rebuilding
elsewhere may change hashes. Use this checkpoint’s scripts.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=target/review-web
p=docs/results/three-bores
root=$PWD
mkdir -p "$d"/{orders,initial,rows}
build_package() {
    local name=$1 rev=$2
    local work="$root/$d/$name"
    mkdir -p "$work"/{src,wheels}
    git archive "$rev" Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$work/src"
    (cd "$work/src" && maturin build --release --locked --compatibility linux -j 2 --out "$work/wheels")
    python -m zipfile -e "$work"/wheels/*.whl "$work/pkg"
}
build_package baseline 09e5272e
build_package initial 6114aba6
for name in baseline initial; do
    (cd "$d/$name/src" && cargo build --release --locked -p dcad-core --example inspect_square_pair)
done
```

The baseline confirmation, baseline sweep, paired sweep, all
three independent runs and final checker return nonzero for the
recorded failures. Preserve all outputs.
Run the cost comparisons with no other jobs on the host.

```bash
(
    export PYTHONPATH="$root/$d/baseline/pkg"
    for i in 1 2 3; do
        python scripts/validate_divider.py "$d/before-$i.json" --mode cost
    done
    python scripts/validate_divider.py "$d/confirmation-before.json" --mode confirmation
    python scripts/validate_narrow_web.py "$d/sweep-before.json"
    python scripts/validate_narrow_web.py "$d/static-before.json" --mode static \
        --binary "$d/baseline/src/target/release/examples/inspect_square_pair"
)

check_web() {
    local out=$1 binary=$2
    python scripts/probe_three_bore_spacing.py "$out/spacing.json" --binary "$binary"
    python scripts/probe_three_bore_replay.py "$p/spacing.json" "$out/after.json"
    python scripts/validate_divider.py "$out/motion.json"
    for mode in reserved confirmation; do
        python scripts/validate_divider.py "$out/$mode.json" --mode "$mode"
    done
    python scripts/validate_divider_guard.py docs/results/moving-divider/confirmation.json \
        "$out/guard.json" --expect-stable
    python scripts/validate_narrow_web.py "$out/static.json" --mode static --binary "$binary"
    python scripts/validate_narrow_web.py "$out/sweep.json"
}
(
    export PYTHONPATH="$root/$d/initial/pkg"
    check_web "$d/initial" "$d/initial/src/target/release/examples/inspect_square_pair"
    python scripts/inspect_divider_switches.py "$d/initial/sweep.json" "$d/initial/switches.json"
)
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
check_web "$d" target/release/examples/inspect_square_pair
python scripts/validate_narrow_web.py "$d/independent.json" --mode independent
python scripts/inspect_divider_switches.py "$d/independent.json" "$d/switches.json"
python scripts/validate_divider_guard.py "$d/independent.json" "$d/independent-guard.json" --crossings-only
PYTHONPATH="$root/$d/baseline/pkg" python scripts/validate_narrow_web.py "$d/independent-before.json" --mode independent
PYTHONPATH="$root/$d/initial/pkg" python scripts/validate_narrow_web.py "$d/initial/independent.json" --mode independent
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
python scripts/verify_kernel_rechecks.py "$m/single.json" --compare "$d/rows" --record "$d/single.json"
python scripts/verify_kernel_rechecks.py "$m/squares.json" --compare "$d/mixed/squares" --record "$d/squares.json"
for group in bores mixed; do
    python scripts/verify_kernel_rechecks.py "$m/$group.json" --compare "$d/$group" --record "$d/$group.json"
done
for i in 1 2 3; do
    python scripts/validate_divider.py "$d/after-$i.json" --mode cost
done
python scripts/profile_divider_capture.py "$d/capture.json" "$d/baseline/pkg" --allow-remesh
for stage in normals replay build_step; do
    n=24
    if test "$stage" = build_step; then n=48; fi
    python scripts/profile_divider_capture.py "$d/paired-$stage.json" "$d/baseline/pkg" \
        --allow-remesh --stage "$stage" --segments "$n"
done
python scripts/check_narrow_web.py "$d"
```
