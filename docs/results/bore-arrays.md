# Arrays of through bores on a bicubic block

The [well-spaced array gate](../kernel-targets.md#arrays-of-through-bores)
now passes the fourth through twelfth cuts. The [original screen](bore-arrays/before.json)
accepted the two three-tool controls and stopped at cut four on
every longer program. The [recheck](bore-arrays/after.json) passes all ten.
The separate [spacing screen](#spacing-limit) exposes ordinary
mesh failures and unsupported capture layouts. The two samples
exercise different clearance regimes.

## Construction and differentiation

The baseline is `7e13bc27` with the last kernel change at `b0df4c34`.
The [protocol](../../scripts/validate_bore_arrays.py) and extended
[native inspection](../../crates/solidgrad-core/examples/inspect_square_pair.rs)
were frozen at `77038530`. Eight new positive tests failed on the
old binary. The overlap test passed for the wrong reason, since
it never reached the intended tool. The study checks the exact
failing Boolean node for each negative case.

The first candidate `9b6ed52c` removed two count limits in the
[roof Boolean](../../crates/solidgrad-booleans/src/roof.rs).
It still checks the stock, the counts of faces, edges and vertices
for the entire history, cutter clearance to every earlier bore,
and the wall and rim geometry. At capture, the rim stations
and their twins must be consistent. More than three holes need
separate padded grid windows on the roof. The
[flat base](../../crates/solidgrad-tessellate/src/opening.rs)
uses one Earcut offset per loop. A base with V boundary points
and H internal loops requires V + 2H − 2 triangles. Indexing by
rim pair avoids rescanning all triangles for every possible
[strip](../../crates/solidgrad-tessellate/src/opening/base.rs).
Junctions stay in the original triangulation.

All [24 development solids](bore-arrays/static-initial.json)
and their radius edits now passed STEP checks. Yet each
capture needed 17, 60, 147 or 261 local derivative probes for
4, 6, 9 or 12 holes respectively. On the eight row-major histories
[32 of 384 comparisons](bore-arrays/motion-initial.json) failed,
both step sizes and resolutions for every Z rotation.
All 768 edits still agreed between fresh builds and replay.
Worse, forward and reverse rules agreed with each other to
2e-17 while both missed the actual motion by up to 0.0131 mm
per degree. The [rigid rotation test](../../tests/test_bore_arrays.py)
at `f8784e4d` missed 9,184 of 15,819 components on just four bores.

The [derivative fix](../../crates/solidgrad-core/src/seed/roof.rs)
at `dd02e0a7` identifies circular walls by their complete ordered
support indices and propagates the roof frame and earlier wall
rates through each new cut. Eleven faces can mean five cylinders
or a square and a cylinder. Only the latter has linear trim
stations. No tested array now needs a local seeding probe or
a full fallback. The worst absolute pose slope of the mesh
volume at 48 segments fell from 0.00432 to 4.62e-14 mm³ per
degree on the development set.

## Measurements

The stock is 12 × 10 mm. A raised or tilted bicubic roof covers
a 2×2, 3×2, 3×3 or 4×3 array with 0.75 mm nominal radius.
Each program exposes height, four control lifts, two coordinates
and radius per tool, and two angles. Row-major, reversed and
column-major orders give [24 programs](bore-arrays/static.json).
Seed 628341 provided [eight more](bore-arrays/static-reserved.json)
with independent radii, jittered centers, random stock dimensions,
rotation and shuffled tool order. These were first evaluated
after the derivative fix and are now regression inputs.

Each STEP export and a second export after enlarging the last
applied radius by 0.1 mm imported into Open CASCADE as one valid
solid with N wires on each of two faces. The reference integrates
the stock once and subtracts the volume and first moments above
each disjoint disk. The error refers to those integrated quantities.
No bound on the full surface deviation follows from that check.

| Maximum error | Development | Reserved |
| --- | ---: | ---: |
| STEP relative volume, original or edited | 3.40e-14 | 5.56e-15 |
| STEP centroid distance, mm | 9.27e-12 | 1.40e-12 |
| 24 segment relative mesh volume | 2.73e-4 | 6.59e-5 |
| 48 segment relative mesh volume | 6.87e-5 | 2.30e-5 |
| 24 segment scaled volume slope | 3.94e-3 | 3.59e-3 |
| 48 segment scaled volume slope | 1.09e-3 | 1.13e-3 |
| 48 segment absolute pose slope, mm³/degree | 4.62e-14 | 5.30e-14 |

The integral slopes use complex steps of 1e-20, scaled by the
height slope, 120/16 mm² per lift, twice radius times stock height
for center edits and the absolute integral slope for each radius.
All 64 captures passed the oriented edge and corner normal checks
in f64 and after rounding positions to f32. For the separate
ordinary paths, [development](bore-arrays/native.json) and
[reserved](bore-arrays/native-reserved.json), the two mesh APIs
agreed. The minimum cosine over every corner with its own support
normal was 0.83999. Each roof shared 384 stations per bore plus
four times the segment count on its exterior. All
[ten negative controls](bore-arrays/controls.json) refused both
STEP and capture at the intended fourth or twelfth tool.

The [development](bore-arrays/motion.json) and
[reserved](bore-arrays/motion-reserved.json) motion studies use
both signs of 5e-6 and 1e-6 in parameter units on the first,
middle and last applied tools, the first lift and both rotations.
All 3,072 fresh edits preserved layout and signature. The worst
discrepancy with frozen replay was 8.88e-15 mm for positions and
6.66e-15 for split normals. All 1,536 central comparisons passed.
The largest absolute error against either fresh or frozen motion
was 4.63e-09 for position velocities,
2.56e-11 for a random position projection and
1.45e-11 for a random normal projection. The
forward and reverse position projections agreed to 2.26e-17.
This tests local changes within one topology.

## Cost

The table reports warm medians in milliseconds on the first raised
row-major stock of each size. Each count ran in a separate process
on the four-vCPU AMD EPYC 9V74 host with two Rayon workers and
one OpenMP and OpenBLAS thread. Each measurement records one
first call and five warm repetitions. Build plus STEP measures
in-memory export. Velocity and reverse exclude their setup
captures. Replay uses a 1e-5 mm lift edit. Peak RSS is per
process, includes Python and spans both resolutions.

| Tools | Segments | Build + STEP | Capture | Replay positions | Replay normals | One velocity | Joint reverse | Peak MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [4](bore-arrays/cost-4.json) | 24 | 14.92 | 50.11 | 5.98 | 70.50 | 24.21 | 83.42 | 673.0 |
| [4](bore-arrays/cost-4.json) | 48 | 13.32 | 52.95 | 7.87 | 23.72 | 36.00 | 82.92 | 673.0 |
| [6](bore-arrays/cost-6.json) | 24 | 22.00 | 66.98 | 10.29 | 29.88 | 33.77 | 116.89 | 688.0 |
| [6](bore-arrays/cost-6.json) | 48 | 21.57 | 102.33 | 11.78 | 33.56 | 36.71 | 131.42 | 688.0 |
| [9](bore-arrays/cost-9.json) | 24 | 34.88 | 112.98 | 18.60 | 53.42 | 50.15 | 173.09 | 707.2 |
| [9](bore-arrays/cost-9.json) | 48 | 37.85 | 131.26 | 28.08 | 54.21 | 53.41 | 177.63 | 707.2 |
| [12](bore-arrays/cost-12.json) | 24 | 55.32 | 171.81 | 31.31 | 67.61 | 69.57 | 252.57 | 737.9 |
| [12](bore-arrays/cost-12.json) | 48 | 54.36 | 207.25 | 30.98 | 72.30 | 74.93 | 245.24 | 737.9 |

At 48 segments the median capture time grew by 3.9× for a 3×
increase in cutters. Position replay was 6.7× faster than capture
at twelve tools. The six-tool capture took between 77.75 and
263.62 ms over the five warm calls. Normal replay on four tools
also shows a higher median at the lower resolution. These short
samples describe the tested workload and are too noisy to establish
a scaling law or an advantage over other kernels.

## Spacing limit

A [separate sweep](bore-arrays/spacing.json) uses two simultaneous
pairs in a 2×2 array. For each axis and gap the pattern is centered
or shifted by 0.08 mm. All 20 STEP imports passed. The 24-segment
grid captured 8/20 and the 48-segment grid 10/20. The difference
was the centered 0.2 mm gap on both axes. The shifted 0.2 mm gap
and both placements at 0.01 and 0.00002 mm refused capture at
both resolutions. Every refusal reported the lack of a conforming
trimmed grid.

Ordinary f32 meshes have two distinct problems on this build.
All eight meshes at the smallest gap lose 16 shared stations and
fail edge pairing. A Rust reproducer on the centered Y case identifies
non-manifold edges after welding, with no boundary edges. Two more at a centered 1 mm gap along Y retain
paired edges but reverse a thin base triangle. Corner cosines on
the roof alone miss this. These are failures outside the
well-spaced benchmark and must stay visible during follow-up.

## Reproduction

See the [source identities, extension hashes, tests and skips](bore-arrays/suites.json).
The release builds used Rust 1.100.1, Python 3.12.14, CPU PyTorch
2.16, CadQuery 2.8.0 and OCP 7.9.3.1.1. Both the dedicated release
example and the example linked by the workspace test build are
recorded. The active extension was `python/dcad/_dcad.abi3.so`.

Rust passed 1,156 tests with four ignored. Python passed 266 with
five CUDA and nvdiffrast skips. The
[single](bore-arrays/single.json), [double](bore-arrays/bores.json),
[mixed](bore-arrays/mixed.json), [three-bore](bore-arrays/web.json)
and [other rechecks](bore-arrays/prior.json) retain all evaluated
fields from 43 reports, including all 3,984 prior narrow-web edits,
1,152 staggered edits and the angled two-bore screen. They store
build metadata, timing samples and the two hashes needed to check
the exact source and reconstructed result.

The original two-bore checker stops on a historical square pair on
a cube. At both resolutions its first volume slope changed from
104.74999999999999 to 104.75. All 18 paired controls match the
[more recent baseline](three-bore-base/paired-control.json)
exactly. The reproduction script allows only that specific earlier
diagnostic before checking the newer reports.

Run `python scripts/check_bore_arrays.py docs/results/bore-arrays`
to audit the saved reports, including the earlier failing stages
and reconstructed controls. To regenerate, run the following in
a checkout of this checkpoint with the prepared environment.
Use the current scripts with isolated builds for the old kernels.
The JSON revision is the checkout running the script. Use the
binary digests to identify archived code in a fresh comparison.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review-arrays
d=$t/results
mkdir -p "$d"
for rev in 7e13bc27 9b6ed52c; do
    dir="$t/$rev"
    mkdir -p "$dir/src" "$dir/wheels"
    git archive "$rev" Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$dir/src"
    (cd "$dir/src" && maturin build --release --locked --compatibility linux -j 2 --out ../wheels)
    python -m zipfile -e "$dir"/wheels/*.whl "$dir/pkg"
    (cd "$dir/src" && cargo build --release --locked -p dcad-core --example inspect_square_pair)
done
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The old and initial screens, their static and native runs, the
initial motion and the extra spacing screen have expected failures.

```bash
for stage in before initial; do
    (
        rev=7e13bc27
        if [[ "$stage" = initial ]]; then rev=9b6ed52c; fi
        export PYTHONPATH="$PWD/$t/$rev/pkg"
        binary="$t/$rev/src/target/release/examples/inspect_square_pair"
        python scripts/probe_bore_arrays.py "$d/$stage.json" || test $? = 1
        for mode in static native; do
            python scripts/validate_bore_arrays.py "$d/$mode-$stage.json" --mode "$mode" --binary "$binary" || test $? = 1
        done
        if [[ "$stage" = initial ]]; then
            python scripts/validate_bore_arrays.py "$d/controls-initial.json" --mode controls
            python scripts/validate_bore_arrays.py "$d/motion-initial.json" --mode motion --shard 0 3 || test $? = 1
        fi
    )
done
python scripts/probe_bore_arrays.py "$d/after.json"
python scripts/validate_bore_arrays.py "$d/controls.json" --mode controls
for mode in static native motion; do
    python scripts/validate_bore_arrays.py "$d/$mode.json" --mode "$mode"
    python scripts/validate_bore_arrays.py "$d/$mode-reserved.json" --mode "$mode" --reserved
done
python scripts/probe_array_spacing.py "$d/spacing.json" || test $? = 1
bash scripts/recheck_array_controls.sh "$t/controls" "$d"
for n in 4 6 9 12; do
    python scripts/validate_bore_arrays.py "$d/cost-$n.json" --mode cost --count "$n"
done
```
