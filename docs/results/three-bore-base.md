# Stable base triangles between three bores

The [narrow web gate](../kernel-targets.md#stable-narrow-web-triangulation)
now passes all **3,216 prior edits** and 768 more across two new
seeds. Each of the ten formerly shortened Adam proposals succeeds
at full length. This change affects the sampled planar base of a
bicubic block with three circular through cuts. It preserves the
exact solid, parameterization and split-normal derivative path.

A [separate probe](#staggered-roofs) found a limitation of frozen
roof capture when the middle bore needs to share grid cells with
both neighbors. The previous release reproduced the same refusals.

## Diagnosis and two candidates

[Round 29](narrow-web.md) stabilized the roof but left ten changes
at stock 15 in seed 295817. The [previous release](three-bore-base/independent-before.json)
at `7e3d0a20` reproduced all ten. Five signed edits at each of
24 and 48 segments replace four oriented triangles at Z = 0.
The [diagnostic](three-bore-base/switches-before.json) shows that
the B-rep signature stays fixed and positions match replay to
3.56e-15 mm. The local choices between diagonals changed
during the projected Earcut sweep. The [new test](../../tests/test_three_bore_base.py)
at `7fcfddd9` failed at both resolutions.

The [implementation](../../crates/vcad-kernel-tessellate/src/opening/base.rs)
keeps the existing sweep to select the outer fans, junctions and
strip endpoints. For each pair of circular holes it collects the
triangles with all vertices on those two rims and points on both.
A directed link consists of one vertex from each rim. Each triangle
advances one of the two vertices to the next on its arc. Following
those links recovers the two arcs in matching order. A disconnected
or branched chain, cycle or single-point fan keeps its original
triangles. The method uses ordered maps and sets, with O(T log T)
time and O(T) extra space for T triangles.

Matching fractions along arcs of unequal extent can connect a
near-contact point to a distant point on the other rim. Instead,
assign zero to a pair of facing points and merge the **signed
integer offsets** on the two arcs, advancing the first on ties.
The excess at either end forms a fan. The strip boundary and
triangle count stay fixed. Require every proposed triangle to
have positive oriented double area above 1e-12 mm² before and
after rounding the coordinates to f32. If any check fails, keep
the original strip. These local tests assume the original simple
strip and the equal rim sampling supplied by the three-bore path.

The first implementation at `d7fd40fa` used the sample on each
circle nearest the other center. It passed the [old seed](three-bore-base/initial/independent.json)
and [new seed 839167](three-bore-base/initial/base.json). But
moving across an angular bisector could move the anchor by one
station and change the entire strip. The [bisector test](../../scripts/validate_base_anchors.py)
uses the sum of adjacent unit directions from the rational quarter
arc at samples i and i + 1, for i from 0 to 18. The axial center
separation is 3.01 mm. Change the transverse coordinate by ±1e-6 mm
about each bisector, with both axes and both mesh resolutions.

| Build | Stable | Changed | Refused |
| --- | ---: | ---: | ---: |
| [Previous](three-bore-base/anchors-before.json) | 74 | 0 | 2 |
| [Nearest sample](three-bore-base/initial/anchors.json) | 0 | 74 | 2 |
| [Fixed stations](three-bore-base/anchors.json) | 74 | 0 | 2 |

Every switch on the first candidate affected only base triangles,
112–233 slots per pair. The additional test at `5d872690` failed
on that build. The final candidate `90ed55e0` uses the stock's
intrinsic quarter stations. Both loops start at the negative V
extremum. Accept exactly one opposed quarter pair within the two
arcs. Zero or several matches leave Earcut's selection in place.
This avoids a nearest-distance comparison. The rule does not
guarantee correspondence if the sweep changes the boundary, the
chosen strip becomes invalid or the B-rep changes. Layout checks
remain necessary for indexed losses. The independent second sample
was reserved in `e643eeae` before committing this revision.

## Edit and motion evidence

| Cases | Previous | Final |
| --- | ---: | ---: |
| [Spacing](three-bore-base/after.json), [418753](three-bore-base/reserved.json), [760231](three-bore-base/confirmation.json) | 960/960 | 960/960 |
| [Grid and gap sweep](three-bore-base/sweep.json) | 1,872/1,872 | 1,872/1,872 |
| [295817](three-bore-base/independent.json) | 374/384 | 384/384 |
| [839167](three-bore-base/base.json) | 384/384 | 384/384 |
| [638021](three-bore-base/extra.json) | 380/384 | 384/384 |

The first two baseline rows are from the [previous verification](prism-stations/final/web.json).
Both [839167](three-bore-base/base-before.json) and [638021](three-bore-base/extra-before.json)
were rerun on the archived previous package after evaluating their
respective candidates. The two samples and bisectors are now
regression data. Vary the third bore's X, Y or radius by both signs
of 5e-6 and 1e-6 mm. Require valid fresh and frozen meshes, unchanged
indices, signature and full layout, position and normal errors below
1e-7. [All 112 motion checks](three-bore-base/motion.json) passed
with zero local probes or full fallbacks. Maximum velocity errors
were 4.04e-9 against fresh and 4.29e-9 against frozen differences.
Projected normal error reached 5.89e-12 and forward/reverse
discrepancy reached 4.17e-17.

[Before](three-bore-base/guard-before.json), guarded Adam needed
34 bisections over ten proposals. [After](three-bore-base/guard.json),
all ten guarded and ten unguarded trials took their requested step
within 1e-10 mm. The [44 older trials](three-bore-base/old-guard.json)
also kept full steps with stable indices. The old build changed
[four flat triangles](three-bore-base/extra-switches.json) on each
of four additional edits in seed 638021. All [eight optimizer
trials](three-bore-base/extra-guard.json) on those edits passed
on the final build. Each trial optimizes one
indexed coordinate for one step. Longer fits remain untested here.

## Geometry checks

The [footprint audit](../../scripts/inspect_base_strips.py) compares
[384 captures before](three-bore-base/strips-before.json) and
[384 after](three-bore-base/strips.json). It covers the 78-stock
sweep, all 66 ordered part cases and 48 randomized placements at
both settings. In every comparison, all vertex positions, triangle
ownership, base slot masks, non-base indices and non-base corner
normal values had identical byte digests. The 1,160 base triangles
changed connectivity or order in every case. Check cached indices
after upgrading. Do not reuse old captures.

Independently subtract the three polygonal footprints from the
120 mm² rectangle using the shoelace sum for four rational
quadrants with 96 intervals each. Maximum error was 4.27e-14 mm²
in double precision and 6.46e-6 mm² with rounded positions. This
compares sampled geometry with its intended polygon. The STEP
checks use circular holes. The worst signed f32 triangle area
remained positive at 1.08e-7 mm². The median across meshes of
the median triangle quality increased from 0.00625 to 0.00682
using 4√3 times area divided by summed squared edge lengths.
Very thin triangles remain, with a worst double precision quality
of 2.59e-8 on a scale where equilateral is 1. The earlier roof
volume slope discretization limitation remains.

The [78 sweep imports](three-bore-base/static.json) each produced
one valid STEP solid with two sets of three inner wires. Maximum
relative volume error was 3.42e-14 and centroid error was 1.80e-11 mm.
Both ordinary mesh paths agreed on all 156 meshes. The [eight
spacing cases](three-bore-base/spacing.json) and [order checks](three-bore-base/orders/)
also exercise STEP, native f32 meshes and derivatives. All 66
orders passed at both settings with 16 active parameters. Across
132 imports before and after editing, the worst relative volume
and centroid errors were 3.65e-14 and 1.73e-11 mm. Maximum scaled
gradient error at 48 segments was 0.00198. Agreement with numerical
mesh differences was within 9.17e-10. The mesh approximation still
limits agreement with the exact solid.

## Staggered roofs

The two bisector refusals led to a [wider diagnostic](../../scripts/probe_staggered_roofs.py)
using stations 15 through 22, both axes and both signs of the
transverse edit. The [32 STEP imports](three-bore-base/stagger.json)
and 64 ordinary mesh checks passed. Frozen capture passed only
44/64. The [previous](three-bore-base/stagger-before.json) and
[final](three-bore-base/stagger-after.json) Python outcomes match.

All refusals have the moving bore at X = 6.01 mm. The projected
gap to the first bore is 0.01 mm. The bounding rectangles of the
moving and far bores overlap in X by 0.01 mm. The available Y
gap between those two is 4 − Y mm. The [roof partition](../../crates/vcad-kernel-tessellate/src/opening.rs)
first tries to separate overlapping windows when a projected gap
exceeds half a grid cell. It can then handle one remaining pair.
For these inputs the second gap in cells is
(4 − Y) n / (10 (1 − 2/(n+2)²)). At 24 segments the gap falls
from 0.522 to 0.397 cells between stations 16 and 17. At 48 it
falls from 0.538 to 0.282 between 18 and 19. All 20 refusals
coincide with this second gap falling below half a cell. This
is a diagnostic for the next roof change. Valid exports and
display meshes alone cannot supply a differentiable capture.

The [central-placement baseline](three-bore-base/stagger-motion.json)
uses those 16 axis and angle combinations without the transverse
edit. Ten of 32 captures were unavailable. The remaining 22 passed
every signed third-bore edit and every position, normal and adjoint
probe on both nearby bores. This gives **264/384 edits** and
**308/448 motion checks**, with worst observed error 3.68e-9 and
zero numerical seed probes on the supported cases. The motion
check includes all six center and radius directions and one mixed
direction at two step sizes. These totals are separate from the
previously defined narrow web gate.

## Cost

The [cost protocol](../../scripts/validate_divider.py) uses a
0.00002 mm X gap, 16 parameters and two height intervals. Each
release process times one initial and five warm calls. The table
shows the median and range of three warm medians in milliseconds.
Velocity and replay use parameter index 3, a roof height. Reverse
combines position and corner-normal loads from seed 237. Captures
for derivative calls are prepared outside the timing interval.

| Segments | Stage | Previous ms | Current ms | Ratio |
| ---: | --- | ---: | ---: | ---: |
| 24 | STEP build | 9.192 [8.951, 13.311] | 9.241 [9.190, 10.037] | 1.005 |
| 24 | capture | 31.873 [31.501, 33.289] | 33.486 [31.748, 33.557] | 1.051 |
| 24 | replay | 4.354 [4.133, 4.668] | 4.367 [3.833, 4.936] | 1.003 |
| 24 | normal replay | 14.621 [14.196, 17.245] | 14.868 [14.407, 35.034] | 1.017 |
| 24 | velocity | 17.781 [17.070, 27.282] | 17.546 [17.096, 17.646] | 0.987 |
| 24 | reverse | 62.643 [60.282, 63.323] | 61.613 [60.302, 65.759] | 0.984 |
| 48 | STEP build | 9.954 [9.550, 13.704] | 9.518 [8.928, 9.770] | 0.956 |
| 48 | capture | 40.179 [40.063, 40.882] | 41.446 [41.139, 43.840] | 1.032 |
| 48 | replay | 5.805 [5.628, 5.825] | 6.002 [5.888, 8.866] | 1.034 |
| 48 | normal replay | 17.974 [17.406, 18.932] | 18.150 [17.989, 18.261] | 1.01 |
| 48 | velocity | 19.504 [17.748, 20.149] | 17.899 [17.461, 18.743] | 0.918 |
| 48 | reverse | 62.393 [62.385, 67.588] | 64.508 [60.341, 65.827] | 1.034 |

Peak process RSS including Python was 667.9–668.5 MiB before and
669.0–669.8 MiB after. The new strip pass adds work at capture.
A paired check alternated worker order over 12 batches per axis
and resolution. At [24 segments](three-bore-base/capture-24.json)
the median current/previous capture ratios were 1.001 for X
and 0.971 for Y. At [48 segments](three-bore-base/capture-48.json)
they were 1.061 for X and 1.022 for Y. Individual paired ratios
ranged from 0.877 to 1.342. The largest median increase was 6.1%.
No broad speed advantage is established. These measurements
cover the CPU release path on this host.

## Reproduction

The [suite record](three-bore-base/suites.json) includes hashes,
failures, ignored tests and skips. Rust passed 1,156 tests
with 4 ignored. Python passed 239 with five CUDA and nvdiffrast
skips.
Four AMD EPYC 9V74 vCPUs, Linux x86-64, Rust 1.100.1, Python
3.12.14, PyTorch 2.16.0 CPU, CadQuery 2.8.0, cadquery-ocp
7.9.3.1.1. The baseline, first and final release extensions at
`python/dcad/_dcad.abi3.so` have SHA-256 prefixes `54de6016`,
`c52f2570` and `6cead2d1`. The revision field is HEAD when running
each script. The binary hash identifies the actual build, including
archived packages. The examples were rebuilt during cargo tests.
Use the scripts at this checkpoint. Rebuilt hashes can vary.

To audit the committed reports in the prepared environment run
`python scripts/check_three_bore_base.py docs/results/three-bore-base`.
The checker expects the exact historical roof failures. A change
in these outcomes requires new evidence. To regenerate into a fresh
directory use Bash and avoid concurrent jobs during timings.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review-base
d=$t/results
p=docs/results/narrow-web
mkdir -p "$d/initial" "$t/rows"
for rev in 7e3d0a20 d7fd40fa; do
    dir="$t/$rev"
    mkdir -p "$dir/src" "$dir/wheels"
    git archive "$rev" Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$dir/src"
    (cd "$dir/src" && maturin build --release --locked --compatibility linux -j 2 --out ../wheels)
    python -m zipfile -e "$dir"/wheels/*.whl "$dir/pkg"
done
(cd "$t/d7fd40fa/src" && cargo build --release --locked -p dcad-core --example inspect_square_pair)
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

Run the following negative controls with automatic exit on error
disabled. The previous package fails the two original tests, seed
295817 and seed 638021. The first package fails the added tie
test. Every package has two refused bisector captures and the
previous and current packages have 20 refused staggered captures.
The central-placement script returns nonzero on ten unavailable
captures. The recheck script preserves the three failure reports.
The detailed historical runs on the first candidate stopped after
finding the anchor defect. Only the completed subsets reported here
are retained. All final suites were started afresh.

```bash
old=$PWD/$t/7e3d0a20/pkg
(
    export PYTHONPATH="$old"
    python -m pytest -q tests/test_three_bore_base.py -k base_edits
    for i in 1 2 3; do
        python scripts/validate_divider.py "$d/before-$i.json" --mode cost
    done
    for name in independent base extra; do
        python scripts/validate_narrow_web.py "$d/$name-before.json" --mode "$name"
    done
    python scripts/validate_divider_guard.py "$p/independent.json" "$d/guard-before.json" --crossings-only
    python scripts/inspect_divider_switches.py "$d/independent-before.json" "$d/switches-before.json"
    python scripts/inspect_divider_switches.py "$d/extra-before.json" "$d/extra-switches.json"
    python scripts/validate_base_anchors.py "$d/anchors-before.json"
    python scripts/inspect_base_strips.py "$d/strips-before.json"
    python scripts/probe_staggered_roofs.py "$d/stagger-before.json" --captures
)
(
    export PYTHONPATH="$PWD/$t/d7fd40fa/pkg"
    out="$d/initial"
    binary="$t/d7fd40fa/src/target/release/examples/inspect_square_pair"
    python -m pytest -q tests/test_three_bore_base.py
    for name in independent base; do
        python scripts/validate_narrow_web.py "$out/$name.json" --mode "$name"
    done
    python scripts/probe_three_bore_spacing.py "$out/spacing.json" --binary "$binary"
    python scripts/validate_narrow_web.py "$out/static.json" --mode static --binary "$binary"
    python scripts/validate_divider_guard.py "$p/independent.json" "$out/guard.json" --crossings-only --expect-stable
    python scripts/validate_divider_guard.py docs/results/moving-divider/confirmation.json "$out/old-guard.json" --expect-stable
    python scripts/validate_base_anchors.py "$out/anchors.json"
)
bash scripts/recheck_three_bore_base.sh "$d"
python scripts/check_three_bore_base.py "$d" --base-only
```

Reproduce the earlier single and paired opening checks. Two
[historical differences](polygon-caps.md#regression-checks) in
the square subdivision and a single derivative rounding step
make the two paired scripts exit with an error after writing
their reports. The full [native](three-bore-base/native-control.json)
and [derivative](three-bore-base/paired-control.json) control rows
are compared against round 31. The remaining 17 reports are
reconstructed from their original data and updated headers and
timings, then verified by hash.

```bash
prior=docs/results/prism-motion
cp docs/results/bore-costs/audit.json "$t/rows/"
python scripts/probe_unequal_replay.py --failures --group audit "$t/rows/audit-failures.json"
cp "$t/rows/audit-failures.json" "$d/"
python scripts/validate_bore_rows.py "$t/rows/dev.json"
python scripts/validate_bore_rows.py "$t/rows/reserved.json" --reserved
python scripts/probe_flat_bore.py "$t/rows/flat.json"
python scripts/check_bore_rows.py "$t/rows" --probe target/release/examples/inspect_square_pair
bash scripts/recheck_bores.sh "$t/bores"
bash scripts/recheck_paired.sh "$t/mixed"
cp "$t/bores/paired.json" "$d/paired-control.json"
cp "$t/mixed/squares/native.json" "$d/native-control.json"
for name in single mixed squares bores; do
    dir=$name
    if [[ $name == single ]]; then dir=rows; fi
    if [[ $name == squares ]]; then dir=mixed/squares; fi
    python scripts/verify_kernel_rechecks.py "$prior/$name.json" --compare "$t/$dir" --record "$d/$name.json"
done
for i in 1 2 3; do
    python scripts/validate_divider.py "$d/after-$i.json" --mode cost
done
for n in 24 48; do
    python scripts/profile_divider_capture.py "$d/capture-$n.json" "$old" --segments "$n"
done
python scripts/check_three_bore_base.py "$d"
```
