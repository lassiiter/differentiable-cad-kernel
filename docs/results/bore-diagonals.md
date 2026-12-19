# Choosing diagonals between nearly touching bores

Kernel `3bc53da0` fixes the four earlier orientation refusals and
both rotation-induced layout changes. All 1,976 signed edits on
published cases retained the same layout with valid replay.
**The independent motion gate is still open.** On one new stock,
reducing a radius crossed a rounding boundary. Both cutting orders
kept valid fresh and frozen meshes but chose different triangles.
All 140 STEP imports passed.

| Study | Complete ordered cases | Valid frozen edits | Matching layouts |
| --- | ---: | ---: | ---: |
| [Development](bore-diagonals/dev.json) | 6/6 | 312/312 | 312/312 |
| [Earlier reserved cases](bore-diagonals/reserved.json) | 32/32 | 1,664/1,664 | 1,664/1,664 |
| [New confirmation](bore-diagonals/confirmation.json) | 30/32 | 1,664/1,664 | 1,660/1,664 |

The [protocol](../../scripts/validate_bore_correspondence.py) at
`4c8400c2` preserved the [previous limits](bore-correspondence.md#evaluation).
Seed 934817 was first evaluated after the candidate commit. There
are 16 new stocks, each tested twice. Both orders share a geometry.
The four individual layout failures come from the [complete signed
diagnostic](bore-diagonals/confirmation-failures.json) on the two
interrupted cases. Count these 104 edits once in place of the partial
observations. No motion or geometry threshold was relaxed.

## Why a different diagonal helps

On [stock 10](bore-correspondence.md#four-edits-require-recapture)
from seed 516293, two circular openings leave a 0.000203888 mm web.
The original search minimized total squared bridge lengths over paths
that advance one rim station at a time. A very short edge could
produce a triangle almost tangent to the larger circle's neighbor.
When either radius grew by 1e-5 mm, four triangles reversed their
projected winding under the old indices. The orientation check
correctly requested recapture.

With the previous binary, the [104 signed edits](bore-diagonals/edits-before.json)
and [24 transition cases](bore-diagonals/transitions-before.json)
reproduced the earlier rows exactly. The selected projection here is
the stock plane. Both the base and the bicubic graph must cover that
plane without local inversions.

The first [trial patch](bore-diagonals/half-gap.patch) required the
opposite vertex of each bridge triangle to stand at least half the
gap beyond the rim chord. It fixed [all 104 edits](bore-diagonals/half-gap-edits.json).
It also moved the transition. On [development seed 74109](bore-diagonals/half-gap-layouts.json),
six of 416 edits changed eight triangles each. Opening the gap
switched the chosen diagonal on a different stock, also numbered 10.
That experiment used an uncommitted build on `4c8400c2`. Its extension
SHA-256 prefix is `56e0cf7957d1`.

## Clearance measured against the curved rim

The [candidate](../../crates/vcad-kernel-tessellate/src/opening.rs)
keeps the length objective and uses a stronger visibility preference
for the path between two circular rims. Let *g* be the actual gap in
the stock plane, *r* the radius of the rim whose chord forms the
triangle's base and *l* the projected chord length. The signed
altitude of the opposite vertex must meet

```text
altitude ≥ g − l²/(8r)
```

The chord cuts into the circle by a sagitta
`r − sqrt(r² − l²/4)`. The allowance `l²/(8r)` is a lower bound
on that distance. The preference adapts to angular resolution.
The search retries with the original strict visibility test if
no complete path meets the stronger condition. Both searches
require positive orientation. This is a triangulation preference.
It gives no bound on motion for arbitrary geometry or large edits.

Exact half-step ties in the strip cost grid can change sign when
reconstructing a diameter after rotation. The candidate resolves
these ties upward within 64 double-precision epsilons times the
larger stock span, including the grid-spacing decision. That
tolerance affects only nominal costs. Rim positions, clearance,
orientation and derivative calculations use the original geometry.
The [six focused Python cases](../../tests/test_bicubic_cuts.py)
cover both failure neighborhoods and the half-step tie in both
orders. Four failed on the previous extension. All six now pass.

## Local regression results

The [new evaluation of the 104 edits](bore-diagonals/edits.json)
agreed on every triangle, normal index and topology signature with
valid fresh and replayed meshes. The [extra layout cases](bore-diagonals/layouts.json)
kept their indices and signatures for all 416 changes. The
[transition set](bore-diagonals/transitions.json) improved from
10/12 to 12/12 aligned rigid rotations. The 12 radius changes
retained valid meshes in both directions. Four at 0.6015625 mm
still chose different indices. A change to a radius can genuinely
move a nominal cost across a rounding boundary.

The [neighborhood sweep](../../scripts/probe_bore_neighborhood.py)
changes the larger radius by −16 through +16 increments of 1e-5 mm
around each of the two development failures in both cutting orders.
Compare both directions between consecutive states at 24 segments.
All 132 fresh meshes were closed and oriented on each build.

| Build | Matching replay directions | Valid with changed layout | Refused | Invalid mesh returned |
| --- | ---: | ---: | ---: | ---: |
| [Previous](bore-diagonals/sweep-before.json) | 252 | 2 | 2 | 0 |
| [Candidate](bore-diagonals/sweep.json) | 256 | 0 | 0 | 0 |

## Accuracy and derivative coverage

Each row below reports median, 95th percentile and maximum across
ordered cases. Volume and scaled shape errors use 48 segments.
Motion uses the largest absolute discrepancy across the two step
sizes and all native forward, reverse and central difference
comparisons at 24 segments. The two interrupted cases contribute
to the static results. They have no complete motion score.

| Quantity | Cases | Median | 95th percentile | Worst |
| --- | ---: | ---: | ---: | ---: |
| Development relative volume | 6 | 8.35e-5 | 8.61e-5 | 8.61e-5 |
| Development scaled gradient | 6 | 0.00190 | 0.00196 | 0.00196 |
| Development motion | 6 | 8.91e-10 | 9.22e-10 | 9.22e-10 |
| Earlier reserved relative volume | 32 | 1.75e-5 | 4.99e-5 | 5.13e-5 |
| Earlier reserved scaled gradient | 32 | 0.00200 | 0.00217 | 0.00218 |
| Earlier reserved motion | 32 | 7.88e-10 | 1.03e-9 | 1.05e-9 |
| Confirmation relative volume | 32 | 2.02e-5 | 6.39e-5 | 8.60e-5 |
| Confirmation scaled gradient | 32 | 0.00199 | 0.00225 | 0.00227 |
| Confirmation motion | 30 | 7.98e-10 | 9.61e-10 | 9.86e-10 |

Across all three studies the absolute volume sensitivity to pose
was below 4.36e-14 mm³/degree. Maximum station errors were below
7.11e-15 mm. [Native diagnostics](bore-diagonals/native.json) passed
at both resolutions on all 70 evaluations. Both assembly paths
agreed, with 864 or 960 shared boundary vertices and no normal
disagreements. All 140 derivative records had zero local probes
and zero fallback parameters. The smallest measured triangle area
in the earlier reserved cases increased from 4.47e-8 to 1.06e-6 mm².

Native STEP imports into Open CASCADE retained one valid solid and
two inner wires per cap before and after shrinking the last radius
by 0.1 mm. Relative volume error was below 1.08e-14 and centroid
error below 7.90e-12 mm. These checks concern a pair of parallel
cylinders through a particular bicubic graph. Larger edits, arbitrary
periodic surfaces and general Boolean performance remain unverified.

## A radius can still change the layout

On confirmation stock 4 the larger radius is 2.0703137254440187 mm.
The half-step of the nominal cost grid is 132.5/64 = 2.0703125 mm.
Both negative probes cross it, and the positive probes stay on the
original side. Eight triangles change on each of the four negative
edits across the two orders. All 104 fresh and frozen evaluations
on this stock retained the topology signature, orientation, paired
edges and station identity. No edit needed recapture. The two
layouts differed by at most 4.85e-10 mm³ in volume on these edits.

The [signed records](bore-diagonals/confirmation-failures.json)
give central differences of mesh volume in mm² for the larger
radius. Subtract the two signed volumes and divide by twice the
step. Both orders agree to the displayed precision.

| Step (mm) | Fresh | Frozen | Absolute discrepancy |
| ---: | ---: | ---: | ---: |
| 1e-5 | −79.513694 | −79.513718 | 2.42e-5 |
| 5e-6 | −79.513670 | −79.513718 | 4.85e-5 |

The integrated solid derivative is −79.411084 mm². The mesh values
include discretization error. Halving the step doubles the difference
between fresh and frozen derivatives because only one side of the
central difference changes layout. A valid frozen gradient describes
the captured mesh. It cannot guarantee identical fresh connectivity
or a derivative across a discrete switch. The separate deliberate
radius transitions at 0.6015625 mm show a larger mesh volume
discrepancy, up to 3.90e-5 mm³.

## Earlier studies

The [diagonal controls](bore-diagonals/diagonal/) passed all 38
ordered cases, 42 angles, eight bidirectional boundary edits,
20 spacing outcomes, 40 stress and 32 independent static shape
tests. The six earlier unequal-radius cases retained their 312
successful local edits. The compact reports for [axis-separated
bores](bore-diagonals/bores.json), [mixed openings](bore-diagonals/mixed.json),
[two squares](bore-diagonals/squares.json) and [120 rotated meshes](bore-diagonals/rotated.json)
matched their reference measurements. The mixed report still
contains the earlier single-bore wall row failures.

All [49 historical reports](bore-diagonals/regressions.json)
matched. Rust passed 1,148 tests with four ignored. Python passed
181 with five skips for unavailable CUDA and nvdiffrast.

## CPU cost

The [first](bore-diagonals/cost-1.json), [second](bore-diagonals/cost-2.json)
and [third runs](bore-diagonals/cost-3.json) use the previous 45°
development geometry with a 0.001 mm gap. Each process takes
one warm-up and five measurements per stage. The table uses the
median of process medians in milliseconds. Replay moves one lift
by 1e-5 mm. Velocity covers that one direction. The reverse call
includes position and split-normal pullbacks. Neither derivative
timing includes capture.

| First radius (mm) | Segments | Vertices | Split normals | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 24 | 2934 | 4578 | 5.64 | 18.27 | 2.63 | 9.06 | 9.97 | 35.85 |
| 0.6 | 24 | 2934 | 4578 | 5.95 | 17.88 | 2.61 | 9.61 | 10.36 | 37.17 |
| 2 | 48 | 4563 | 6303 | 5.95 | 26.74 | 4.68 | 12.96 | 11.36 | 41.23 |
| 0.6 | 48 | 4563 | 6303 | 5.88 | 25.60 | 4.53 | 12.51 | 10.61 | 38.95 |

At 48 segments, process medians ranged from 24.94 to 29.76 ms
for capture and 38.31 to 44.19 ms for reverse. Peak process RSS
including libraries was 688,400 KiB. The new diagonal choices change
index buffers, so these times describe the candidate in isolation.

The [axis-separated control](bore-diagonals/control.json) compared
the previous and current extensions at 48 segments. Positions,
triangles, split normals and their indices, both replay buffers, one
velocity and the reverse gradient had matching hashes in each order.
Six paired batches alternated the build that ran first. Each batch
used one warm-up and five measured calls per operation.

Comparing medians of batch medians, capture rose from 26.93 to
27.56 ms and from 27.43 to 27.88 ms in the two orders. The largest
increase was 8.51% for reverse-order normal replay, from 12.96 to
14.06 ms. Individual paired ratios for that operation ranged from
0.953 to 1.383. Eleven of 12 control medians increased. None crossed
the 10% investigation threshold. This CPU comparison does not
isolate the cause of the timing changes or establish kernel parity.

## Reproduce

Use the scripts at this checkpoint with kernel `3bc53da0`, Linux
x86-64, Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0+cpu, CadQuery
2.8.0 and cadquery-ocp 7.9.3.1.1. The machine had four AMD EPYC
9V74 vCPUs. The loaded `python/dcad/_dcad.abi3.so` had SHA-256 prefix
`6af8134743ab` before and `4b09ee8bf94a` after. The native mesh
diagnostic has its own hash.

Build a second wheel for the previous extension in a separate directory.
Use the previous reports to identify all signed edits on the former
failures. The diagnostics retain the code revision in the report
header. The extension hash identifies the actual kernel.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
root=$PWD
d=target/review-diagonals
p=docs/results/bore-diagonals
mkdir -p "$d"/{old,before}
git archive 1aaa96c9 Cargo.lock Cargo.toml crates python pyproject.toml LICENSE README.md | tar -x -C "$d/old"
(cd "$d/old" && maturin build --release --locked --compatibility linux --out "$root/$d/wheels")
python -m zipfile -e "$d"/wheels/*.whl "$d/oldpkg"
cp docs/results/bore-correspondence/reserved.json "$d/before/"
PYTHONPATH="$root/$d/oldpkg" python scripts/probe_unequal_replay.py --failures "$d/before/edits-before.json"
PYTHONPATH="$root/$d/oldpkg" python scripts/probe_rim_transitions.py "$d/transitions-before.json"
PYTHONPATH="$root/$d/oldpkg" python scripts/probe_bore_neighborhood.py "$d/sweep-before.json" --kernel-revision "$(git rev-parse 1aaa96c9)"
python scripts/probe_unequal_replay.py --failures "$d/before/edits.json"
python scripts/probe_bore_neighborhood.py "$d/sweep.json"
```

For the intermediate trial, apply the small patch to a separate
checkout of `3bc53da0` with `git apply`. Build the release extension
there, copy the earlier reserved inputs as above and run
`probe_unequal_replay.py --failures` and `probe_rim_layouts.py`.
Return to the unpatched candidate for the following study.

The [study script](../../scripts/recheck_bore_correspondence.sh)
runs the original cases, new confirmation, both native resolutions,
transition probes and diagonal controls. The [strict checker](../../scripts/check_bore_correspondence.py)
exits nonzero for the incomplete motion gate. Both commands below
are expected to report this limitation.

```bash
bash scripts/recheck_bore_correspondence.sh "$d/motion" --confirmation
python scripts/check_bore_correspondence.py "$p" --confirmation
```

Set `BEFORE` to the old rotated diagnostic as in the
[rotation study](rotated-mesh.md#reproduce). Run timing jobs on
an otherwise idle machine. The [report verifier](../../scripts/verify_kernel_rechecks.py)
can now add `--record path/to/new.json` to a single comparison to
write its matching reports as a fresh manifest. Suite results are
recorded separately. A changed measurement outside the allowed
headers and timings still fails comparison.

```bash
bash scripts/recheck_bores.sh "$d/bores"
bash scripts/recheck_paired.sh "$d/mixed"
mkdir "$d/rotated"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --reserved --previous "$BEFORE"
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
python scripts/profile_bore_replay.py --full "$d/control.json" "$d/oldpkg" "$(git rev-parse 1aaa96c9)"
```
