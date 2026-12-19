# Faster reverse derivatives of moving spline normals

The [motion repair](roof-cuts.md) fixed the derivatives of aligned
through cuts. Its combined reverse pass took about 160 ms on a square
opening and 3.9 seconds on a circular opening at 48 segments. In
`ca9768c4` we froze a [performance and accuracy gate](../kernel-targets.md#sliding-normal-performance-protocol)
with a new confirmation seed. The candidate is `b19a6ea9`.
The baseline is the correct implementation at `6275a6d6`.

## How the pullback works

At a moving point x on a parametric surface S(u,v), the surface
coordinates depend on both the point's velocity and the motion of
the support. Previously each of three point directions, three
translations and up to 48 bicubic pole coordinates repeated the
projection and dual normal evaluation at every sliding corner.
A circular opening has an entire ring grid of these corners.

The [new implementation](../../crates/vcad-kernel-diff/src/normals.rs)
solves for the coordinates once per sliding corner. It reuses one 5 × 5
grid of initial guesses per surface within that call. Rebuilding the
grid each evaluation keeps it consistent with the edited surface.
Primal replay now evaluates the analytical normal directly.

For a regular patch, let U and V be the reciprocal tangent vectors,
with U·Sᵤ = V·Sᵥ = 1 and U·Sᵥ = V·Sᵤ = 0. A point displacement dx
and a fixed-coordinate surface change dS give du = U·(dx − dS) and
dv = V·(dx − dS). The [tangent frame](../../crates/vcad-kernel-geom/src/tangent.rs)
first maps the normal gradient to sensitivity vectors a and b for the
two tangents. The extra position gradient is then

    g = U (a·Sᵤᵤ + b·Sᵤᵥ) + V (a·Sᵤᵥ + b·Sᵥᵥ).

Send g to the mesh position and −g to the fixed-coordinate surface.
For a polynomial basis Bᵢ the resulting pole gradient is
a ∂ᵤBᵢ + b ∂ᵥBᵢ − g Bᵢ. Rational weights use the quotient rule.
Each active knot contributes both the tangent changes and the
position term −g·dS. The existing moving quadratic knot guard stays
in place. Fixed-coordinate corners have g = 0. The production
forward derivative remains an independent dual evaluation.

The [rational test](../../crates/vcad-kernel-diff/tests/rational.rs)
forces the projection path on two regular surfaces by clearing
stored coordinates while retaining the position recipes. It checks
the cancellation of spurious coordinate drift with simultaneous
weight and pole changes, including a case with moving interior knots.
Both normal projections agreed with forward mode within 1e-8.
Actual sliding is exercised separately by the polynomial through cuts.
These results do not certify arbitrary rational trims, singular patches,
nonunique projections or normals at continuity breaks.

## Correctness

All [four development](sliding-normals/dev.json) and
[16 regression](sliding-normals/regression.json) cuts passed.
Against the previous reports, only the two reverse normal projection
error fields changed, by at most 1.33e-18. The [clearance](sliding-normals/clearance.json)
and [control](sliding-normals/controls.json) checks also retained
their outcomes. The example in the [through-cut guide](roof-cuts.md#using-a-through-cut)
gave mesh volume 865.909 mm³ with derivatives −102.211 and 5.850 mm²
for radius and lift respectively.

All [16 new cuts](sliding-normals/confirmation.json) passed, with seed
548217 first used after committing the candidate. Both tools were
evaluated on each of eight stock shapes. All 32 meshes were closed
and all triangle normals agreed in orientation with their split
corners. All 32 original and edited STEP imports yielded one valid
solid. The [integration and motion checks](roof-cuts.md#independent-verification)
use the same absolute thresholds and normalizations as before.

| Confirmation error | Median | Maximum |
| --- | ---: | ---: |
| Volume, relative, 24 segments | 2.23e-5 | 1.03e-4 |
| Volume, relative, 48 segments | 6.33e-6 | 2.62e-5 |
| Largest scaled dimension derivative, 24 segments | 0.00245 | 0.00323 |
| Largest scaled dimension derivative, 48 segments | 0.000622 | 0.000818 |
| Absolute volume derivative per degree at 48 | 6.20e-15 | 2.38e-14 |
| Vertex velocity against fresh builds | 8.37e-10 | 1.31e-9 |
| Frozen versus fresh normal rate | 5.27e-11 | 1.78e-10 |
| Reverse position projection against fresh builds | 1.07e-11 | 2.13e-11 |
| Reverse normal projection against fresh builds | 1.57e-12 | 2.13e-12 |
| Reverse normal projection against frozen replay | 1.47e-12 | 2.46e-12 |
| STEP volume, relative | 4.44e-16 | 6.00e-15 |
| STEP centroid, mm | 1.62e-13 | 8.26e-12 |

For 16 observations nearest-rank p95 equals the maximum. The two
STEP rows pool 32 transfers with p95 errors 4.00e-15 and 5.22e-12 mm.
The [wider stress cases](roof-cuts.md#wider-shape-range) reproduce
the same 10/32 outer boundary failures. They remain open.

## Cost

The combined position and split normal pullback cleared the 3× target
on all four workloads. Each cell compares identical inputs, vertex and
corner counts, CPU, thread settings and build profiles. Timings in ms
are medians across three process medians of five warm repetitions.
The first column of candidate times is the median of three initial
calls with a fresh capture, excluding capture time. The ranges span
the warm process medians.

| Opening | Segments | Vertices / normals | Previous warm | New first | New warm | New range | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Square | 24 | 766 / 986 | 155.76 | 10.44 | 10.44 | 10.20–12.40 | 14.9× |
| Square | 48 | 2367 / 2587 | 159.97 | 14.01 | 13.37 | 13.30–13.67 | 12.0× |
| Circle | 24 | 2024 / 2808 | 1283.30 | 33.36 | 33.96 | 33.03–36.93 | 37.8× |
| Circle | 48 | 5576 / 6360 | 3915.38 | 72.69 | 71.82 | 71.24–75.45 | 54.5× |

| Opening | Segments | Build with STEP | Capture | Position replay | Normal replay | One velocity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Square | 24 | 0.578 | 4.07 | 0.465 | 2.50 | 2.74 |
| Square | 48 | 0.569 | 8.94 | 0.948 | 4.32 | 3.15 |
| Circle | 24 | 2.745 | 23.16 | 3.56 | 16.98 | 8.64 |
| Circle | 48 | 2.878 | 59.92 | 7.24 | 48.35 | 15.84 |

The [comparison script](../../scripts/compare_roof_costs.py) checks
recorded inputs, output sizes, thread and platform fields, then reports
all timing changes. No median regression exceeded 10% against the
[correct baseline](roof-cuts.md#cost-of-the-motion-repair).
The earlier 48-segment STEP increases on these cuts did not recur.
The square normal replay still costs more than the original shortcut
that lost trim motion. The speedups apply to these CPU workloads with
dense gradients on ten-parameter models. They do not measure an entire
optimization iteration or comparisons to external kernels. The peak
process RSS including Python dependencies changed from 689,808 to
690,384 KiB. Raw runs are available for the baseline
[1](roof-cuts/after-1.json), [2](roof-cuts/after-2.json),
[3](roof-cuts/after-3.json) and candidate
[1](sliding-normals/cost-1.json), [2](sliding-normals/cost-2.json),
[3](sliding-normals/cost-3.json).

The [regression manifest](sliding-normals/regressions.json) records
1,141 passing Rust tests, four ignored, 137 passing Python tests and
five GPU skips. All 35 required prior reports and the additional
cut boundary sweep matched on every evaluated field, including known
failures. The manifest stores the source and resulting hashes and
metadata needed to recover the complete JSON files.

## Reproduce

Use the CPU validation environment from the [motion study](roof-cuts.md#reproduce).
The candidate loaded `python/dcad/_dcad.abi3.so` with SHA-256 prefix
`b8282bdfa7`. Full hashes are stored with the results. Use the
comparison and verification scripts from this report. Run timing
batches with no competing test jobs. Measure the baseline the same
way at `6275a6d6`, saving the series in a separate directory for a fresh
comparison. The command below uses the published baseline.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
d=target/sliding-review
mkdir -p "$d"
for i in 1 2 3
do
    python scripts/profile_bicubic_block.py "$d/cost-$i.json" --cuts
done
python scripts/compare_roof_costs.py docs/results/roof-cuts/after "$d/cost"
python scripts/validate_roof_cuts.py "$d/dev.json"
python scripts/validate_roof_cuts.py "$d/regression.json" --reserved
python scripts/validate_roof_cuts.py "$d/confirmation.json" --confirmation
python scripts/probe_bicubic_cuts.py "$d/controls.json"
python scripts/probe_bicubic_cuts.py "$d/clearance.json" --clearance
cargo test --release --locked -p vcad-kernel-diff --test rational projected_normals
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
bash scripts/recheck_kernel.sh "$d/recheck"
b="$d/recheck/block"
mkdir -p "$b"
python scripts/validate_bicubic_block.py "$b/grid-dev.json"
python scripts/validate_bicubic_block.py "$b/grid-regression.json" --reserved
python scripts/validate_bicubic_block.py "$b/confirmation.json" --confirmation
python scripts/probe_bicubic_boundary.py "$b/boundary-after.json"
python scripts/probe_bicubic_boundary.py "$d/recheck/cut-boundary.json" --cuts
python scripts/verify_kernel_rechecks.py docs/results/sliding-normals/regressions.json --compare "$d/recheck"
```
