# Tracking nearly touching bore rims through local edits

Kernel `1aaa96c9` fixes the six original motion cases on bicubic
stock, up from two. All 312 signed edits now replay on matching
meshes. **The independent motion target remains open.** Fifteen
of 16 new stocks passed in both orders. On the stock nearest
the lower clearance limit, four edits required recapture to
avoid inverted triangles. Every original and edited STEP check passed.

| Check | Development | Independent |
| --- | ---: | ---: |
| Full motion, solid and gradient checks | 6/6 | 30/32 |
| Valid fresh meshes on signed edits | 312/312 | 1,664/1,664 |
| Same layout and valid replay | 312/312 | 1,660/1,664 |
| Ordinary mesh and native seeding, both resolutions | 12/12 | 64/64 |
| Original and edited STEP imports | 12/12 | 64/64 |

## What went wrong

At 0.001 mm clearance with radii 2 and 0.6 mm, the [baseline](bore-correspondence/before.json)
passed two of six motion tests. The [earlier exhaustive check](diagonal-bores/unequal-replay.json)
separates failures that a stop-on-first-error derivative test can conflate.

* At 45° the closest rim points lie on the line between the bore axes.
  When two vertices fell inside the 0.001 mm search radius, the generic
  resolver refused the match. This blocked 96 of 104 signed edits.
* At 30° a +5e-6 degree edit to the Z rotation changed the bottom
  triangulation in both cutting orders. The geometry and topology
  signature still agreed. A stock corner could not see the complete
  facing quadrant past the larger hole. The base fell through to the
  general planar triangulator.
* At 60° both orders passed.

The [first trial](bore-correspondence/trial.json) with a wider base strip
and explicit rim identity passed all six. On six additional development
stocks it passed five. On stock 3, lowering the first center's X coordinate
by 1e-5 mm changed a roof diagonal. Two competing paths through the strip
had nearly equal costs. This interim binary came from an uncommitted
working tree on `30f9fac9`. Its report records the binary hash and inputs.
For the final [layout check](bore-correspondence/layouts.json), use all
16 stocks from seed 74109, one order per stock, and both signs of 1e-5
for all 13 parameters.

## What changed

[Replay](../../crates/solidgrad-tessellate/src/frozen.rs) now records
the wall, cap and position around the loop for each rim vertex in this
specific graph construction. It requires two distinct cylindrical walls,
matching cap subdivisions, consistent seam starts and reciprocal half-edge
twins. Each vertex can belong to only one station. Rebuilds must reproduce
the canonical table. Only those vertices may use the verified station
instead of a geometric search. The displacement limit still applies.
The generic ambiguity check remains active elsewhere.

[Triangulation](../../crates/solidgrad-tessellate/src/opening.rs) first
tries the original facing quadrants. On an obscured base it can now
extend the strip through three quadrants of each circle, keeping the
two far quadrants and four stock edges fixed. The strip chooses
diagonals using nominal distances in the stock plane. It rounds centers,
radii and corner coordinates to a grid with spacing
`2^(floor(log2(min_radius)) - 5)` mm, then reconstructs rational quarter
circles for the costs. A 0.6 mm radius gives a 1/64 mm grid.
Visibility, winding, emitted positions, normals and derivatives use
the actual samples. The cost grid never sets physical clearance.

[Rust tests](../../crates/solidgrad-core/src/program/bicubic.rs) change the
seam origin, swap upper loops, remove the graph marker and revert to
one cut. [Python tests](../../tests/test_bicubic_cuts.py) cover both
orders, signed pose and radius edits, contact, overlap, negative stock
height and excess displacement. Two close square holes still trigger
the generic ambiguity error.

## Evaluation

The [protocol](../../scripts/validate_bore_correspondence.py) was
committed at `30f9fac9`. The candidate `1aaa96c9` was committed before
running seed 516293. The [development set](bore-correspondence/dev.json)
uses the three original angles. The [reserved set](bore-correspondence/reserved.json)
uses 16 new stocks with alternating ±45° separation, gaps sampled
log-uniformly from 0.0002 to 0.0009 mm and radii in [1.8, 2.1] and
[0.5, 0.7] mm. Test both orders. This is 16 independent stocks with
paired observations. Published inputs become regression cases.

For each stock and order, independently construct 96 rational samples
per quarter on each wall at both the base and the bicubic roof. Apply
the two rotations and match all 1,536 samples to distinct vertices
once per resolution. Every subsequent check uses the original indices.
At 24 segments perturb each of 13 parameters by ±1e-5 and ±5e-6 in
mm or degrees. Require identical topology signatures, triangles and
split-normal indices. Check directed edge pairing and triangle agreement
with corner normals in both fresh and frozen meshes. Require errors
below 1e-7 in each position coordinate and unit normal component.

Compare native forward velocities with fresh central differences.
Compare frozen and fresh position and normal differences and check
both reverse projections against both sets of differences. The maximum
absolute error limit is 1e-6. Finite differences are reference probes.
[Native diagnostics](bore-correspondence/native.json) separately check
derivative sources, ordinary mesh buffers and shared boundaries at
24 and 48 segments.

Use [independent quadrature](../../scripts/validate_roof_cuts.py) for
the block minus two disjoint disks and complex-step derivatives of
that integral. At 48 segments require relative mesh volume and
[scaled shape derivative errors](../../scripts/validate_paired_squares.py)
below 1% and absolute volume sensitivity to pose below 1e-6 mm³/degree.
Reimport native STEP in Open CASCADE before and after shrinking the
last cutter by 0.1 mm. Require one valid solid, two holes on each cap,
relative volume error below 1e-6 and centroid error below 1e-5 mm.

## Measurements

The [motion regressions](bore-correspondence/diagonal/unequal-motion.json)
now pass in both orders at all three angles. The [individual edits](bore-correspondence/diagonal/unequal-replay.json)
retain both index buffers and the signature, with valid meshes throughout.
The extra 16 development layouts passed all 416 signed fresh comparisons.

| Quantity | Cases | Median | 95th percentile | Worst |
| --- | ---: | ---: | ---: | ---: |
| Development relative mesh volume error | 6 | 8.35e-5 | 8.61e-5 | 8.61e-5 |
| Development max scaled shape error | 6 | 0.00190 | 0.00196 | 0.00196 |
| Development max motion discrepancy | 6 | 8.91e-10 | 9.22e-10 | 9.22e-10 |
| Independent relative mesh volume error | 32 | 1.75e-5 | 4.99e-5 | 5.13e-5 |
| Independent max scaled shape error | 32 | 0.00200 | 0.00217 | 0.00218 |
| Independent max motion discrepancy, completed cases | 30 | 7.89e-10 | 1.03e-9 | 1.05e-9 |

Volume and shape errors above use 48 segments. Pose sensitivity
stayed below 4.73e-14 mm³/degree. The two interrupted motion checks
completed their static geometry, volume gradient and STEP evaluations.
All 76 imports had relative volume error below 1.03e-14 and centroid
error below 7.90e-12 mm. Each ordinary mesh had 864 or 960 shared
boundary vertices, no disagreeing triangles and positive area. All
76 seeding reports recorded zero probes and zero fallback parameters.

### Four edits require recapture

[Stock 10](bore-correspondence/failures.json) has a gap of about
0.000203888 mm. The main motion test stops at the first changed
layout. Rerunning all 104 individual edits on that stock gave 100
matches and four failures. Count those edits once, replacing the
partial rows. All fresh meshes were valid. All observed station
errors were below 7.11e-15 mm. Where replay succeeded, positions
agreed within 5.33e-15 mm and unit normals within 7.00e-15 per component.

Increasing either radius by 1e-5 mm leaves a positive gap. It changes
eight triangles, four on each cap. At capture, two affected triangles
on the base have signed projected area about −4.39e-8 mm². Reusing
their indices on the new rim positions yields +1.29e-8 mm². The
roof has the opposite reversal. The fresh layout picks the other
diagonal and keeps the correct signs. Both frozen APIs explicitly
request recapture. A forced reuse would corrupt the mesh. Next,
test whether choosing a strip with greater clearance from zero area
can keep a common layout across the whole local neighborhood.

### Extra checks at decision boundaries

The [transition probe](../../scripts/probe_rim_transitions.py) uses
a 0.0005 mm gap at ±45° and both orders. Change the smaller radius
from 5e-6 mm below to 5e-6 mm above a nominal value, or rotate by
1e-5 degrees around Z at that value. Try replay in both directions.
These are additional development tests outside the reserved generator.

| Smaller radius | Same indices on radius edit | Same indices on pose edit | Valid replay directions |
| --- | ---: | ---: | ---: |
| 0.6 mm | 4/4 | 4/4 | 16/16 |
| 0.6015625 mm | 0/4 | 2/4 | 16/16 |
| 0.5 mm | 4/4 | 4/4 | 16/16 |

The [previous build](bore-correspondence/transitions-before.json)
kept the fresh layout on all 24 but refused replay. The
[candidate](bore-correspondence/transitions.json) kept all fresh and
replayed meshes valid. It introduced six fresh index changes at the
exact half-step of 38.5/64 mm. Even pose alone can shift the last
bit of the projected diameter and decide a tie. In the two directions
of replay the largest absolute discrepancy from fresh mesh volume was
below 3.90e-5 mm³. Do not assume fresh and frozen derivatives agree
across a layout change. Global continuity, smaller webs, deeper cut
histories, arbitrary periodic seams and general Boolean parity remain
unverified.

## Regression coverage

The [diagonal reports](bore-correspondence/diagonal/) pass the original
38 ordered evaluations, 42 angle cases, eight boundary transitions, 20
spacing outcomes, 40 unequal-radius stress tests and 32 additional
ordered stress checks. The [axis-separated](bore-correspondence/bores.json),
[mixed](bore-correspondence/mixed.json), [square](bore-correspondence/squares.json)
and [rotation](bore-correspondence/rotated.json) reports retained
their published results, including earlier limitations.
The [49 historical reports and suite record](bore-correspondence/regressions.json)
preserve source hashes, updated metadata, timings and skip reasons.
Rust passed 1,148 tests with four ignored. Python passed 175 with
five skipped because CUDA and nvdiffrast were unavailable.

A [new single-bore baseline](bore-correspondence/flat-baseline.json)
expands the flat-stock control to two stocks at both resolutions.
Only 8/24 combinations of sign, wall rows and resolution passed.
All eight passing cases requested one row. With two or four rows,
changing one lift by 1e-5 mm in either direction dropped 384 or 1,152
vertices. This also interrupted the central difference check on each
stock. The [protocol](../../scripts/validate_bore_rows.py) reserves
the new stock seed for a future candidate.

## CPU cost

The [first](bore-correspondence/cost-1.json), [second](bore-correspondence/cost-2.json) and
[third runs](bore-correspondence/cost-3.json) use the 45° development pair
at 0.001 mm from a fresh process each time. Report the median of three
process medians in milliseconds after one warm-up and five repeated
calls per operation. Replay moves one lift by 1e-5 mm. Velocity uses
one direction. Reverse includes positions and split normals. Both
derivative measurements exclude capture. The baseline refused replay
on this case.

| First radius (mm) | Segments | Vertices | Split normals | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 24 | 2,934 | 4,578 | 6.30 | 17.81 | 2.56 | 8.98 | 10.00 | 34.62 |
| 0.6 | 24 | 2,934 | 4,578 | 5.66 | 17.85 | 2.67 | 8.97 | 10.46 | 34.71 |
| 2 | 48 | 4,563 | 6,303 | 5.62 | 25.41 | 4.56 | 12.39 | 10.47 | 37.67 |
| 0.6 | 48 | 4,563 | 6,303 | 5.87 | 25.11 | 4.54 | 12.49 | 10.71 | 37.55 |

At 48 segments, process medians ranged from 25.01 to 25.89 ms for
capture and 37.41 to 38.88 ms for reverse. Peak process RSS was
689,944 KiB including libraries.

An [alternating comparison](bore-correspondence/control.json) uses
the previous axis-separated control at 48 segments. Load the release
extensions from `2bac525d` and `1aaa96c9` in separate processes.
Both orders had matching SHA-256 hashes for positions, triangle and
split-normal indices, normals, both replay buffers, one velocity and
the reverse gradient. STEP timing includes serialization. The mesh
hash check does not compare STEP files.

Run six paired batches per order, alternating which build runs
first. Each batch measures five calls after one warm-up. Position
replay fell from 5.64 to 4.74 ms and from 5.55 to 4.67 ms in the
two orders using medians of batch medians. Paired ratios ranged
from 0.76 to 1.07. No stage's median rose more than 5.4%.
This is a CPU comparison on one control geometry. It does not
establish a general speedup or parity with other kernels.

## Reproduce

Use the scripts at this checkpoint and kernel `1aaa96c9`. The CPU
runs used four AMD EPYC 9V74 vCPUs on Linux x86-64, Rust 1.100.1,
Python 3.12.14, PyTorch 2.16.0+cpu, CadQuery 2.8.0 and cadquery-ocp
7.9.3.1.1. The Python extension `python/dcad/_dcad.abi3.so` had
SHA-256 prefix `1b5dc4bbc358` for the baseline and `6af8134743ab`
for the candidate. The native JSON reports identify the separate
diagnostic binaries. Set `BEFORE` to the absolute path of the old
rotated diagnostic as in the [rotation study](rotated-mesh.md#reproduce).

The [recheck](../../scripts/recheck_bore_correspondence.sh) runs all
the paired-bore diagnostics before returning the strict check result.
At this revision expect a nonzero exit naming both orders of stock 10.
The saved reports fail that same criterion. The separate flat-stock
baseline also exits nonzero. Keep these results visible when running
the remaining commands.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
d=target/review-correspondence
p=docs/results/bore-correspondence
bash scripts/recheck_bore_correspondence.sh "$d"
python scripts/probe_rim_transitions.py "$d/transitions.json"
python scripts/check_bore_correspondence.py "$p"
python scripts/validate_bore_rows.py "$d/flat-baseline.json"

bash scripts/recheck_bores.sh "$d/bores"
bash scripts/recheck_paired.sh "$d/mixed"
mkdir "$d/rotated"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --previous "$BEFORE" --reserved
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
for group in bores mixed rotated
do
    python scripts/verify_kernel_rechecks.py "$p/$group.json" --compare "$d/$group"
done
python scripts/verify_kernel_rechecks.py "$p/squares.json" --compare "$d/mixed/squares"
bash scripts/recheck_openings.sh "$d/verified"
python scripts/verify_kernel_rechecks.py "$p/regressions.json" --compare "$d/verified"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for i in 1 2 3
do
    python scripts/profile_paired_squares.py --narrow "$d/cost-$i.json"
done
```

For the motion baseline, build the extension at `30f9fac9` and run
`python scripts/validate_bore_correspondence.py target/before.json`.
Expect a nonzero exit and four failures. For the alternating cost
comparison, build the previous release separately so the active
extension stays installed. Start from the repository root.

```bash
root=$PWD
mkdir "$d/old"
git archive 2bac525d Cargo.lock Cargo.toml crates python pyproject.toml LICENSE README.md | tar -x -C "$d/old"
(cd "$d/old" && maturin build --release --locked --compatibility linux --out "$root/$d/wheels")
python -m zipfile -e "$d"/wheels/*.whl "$d/oldpkg"
PYTHONPATH="$PWD/$d/oldpkg" python scripts/probe_rim_transitions.py --kernel-revision "$(git rev-parse 2bac525d)" "$d/transitions-before.json"
python scripts/profile_bore_replay.py --full "$d/control.json" "$d/oldpkg" "$(git rev-parse 2bac525d)"
```
