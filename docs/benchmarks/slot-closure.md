# A6 · Translated slot closure

At `a0b5f546` the exact difference path rejects 28 unpaired boundaries
that `e08b4f99` returned as analytic solids. The other 309 outcomes
in the [337-program study](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/summary.json) are unchanged.
No tolerance was changed. The fix is an earlier refusal. Recovering
solids for these configurations remains open.

## Reproduction

The [65 original controls](../history/kernel-targets.md#translated-slot-closure)
reproduced byte for byte. In a 20 × 15 × 10 mm block translated by
100,000 mm along x, place a radius 1 mm, span 6 mm slot at 15°.
Set the shift from the block midpoint to
10 − sin(15°) − 3 cos(15°) + δ mm. At δ = −10⁻⁷ or −9 × 10⁻⁸ mm
the analytic short strip lies below the local clearance for exchange.
General sewing left 188 of 246 directed uses without twins in each
result. STEP export detected the defect. The old capture returned
an open mesh. The new guard refuses both constructions, preserving
all 34 valid STEP results and 29 prior refusals. The 13 attempts
at x = 10⁸ mm in the original series still failed.

The [additional programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/design.py) vary scale, sign of k,
split versus whole ends, sketch versus tool placement and origin.
Compare translating both operands before cutting with placing the
finished local cut. The x offsets stay in millimetres. Measure the
actual operand gap before clipping and compare with the requested
offset. The largest absolute difference, 1.06 × 10⁻⁸ mm, is already
a substantial fraction of a 9 × 10⁻⁸ mm offset.

| Length scale | Translation | Attempts | Unpaired results blocked | Closed builds | Valid direct STEP |
| --- | --- | ---: | ---: | ---: | ---: |
| 0.001 | Before cut | 45 | 0 | 8 | 8 |
| 0.001 | After cut | 32 | 0 | 16 | 16 |
| 1 | Before cut | 107 | 22 | 35 | 35 |
| 1 | After cut | 76 | 0 | 46 | 46 |
| 1000 | Before cut | 45 | 4 | 25 | 21 |
| 1000 | After cut | 32 | 2 | 16 | 12 |

## What the kernel checks

The Boolean mesh report counts sampled defects. Seven unpaired
solids reported zero open or overused edges. Four had allowed motion
checks and zero loads. Three produced valid STEP solids despite
missing native twins. The previous exposed-edge test looked for
uncovered spans along two stock planes. A failure inside the cut
can escape that test.

The [exact difference path](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/api.rs)
now checks [reciprocal edge uses](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/validate.rs)
on analytic results for six-face planar stock and an arc sketch with
at least two straight rails in addition to its caps. A directed use
must have a reverse partner referencing the same edge and starting
at its destination. The check also runs without retained history.
[Regression cases](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
include the two open meshes and a clean mesh report at x = 50,000 mm.

The first candidate required this on all arc profiles cut from
six-face planar stock. It failed [15 single-chord tests](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/broad-failures.json).
Those cuts use a different construction with separately subdivided
wall and cap spans. We reused the slot constructor's existing wall
count to limit the check. All 132 focused tests passed on the
revised implementation. General closure for separately subdivided
coincident boundaries remains unproved.

Of all 337 programs, the kernel refused 99 Booleans and rejected
92 degraded results. The 146 retained solids each had one shell and
two closed meshes, at 48 and 128 segments, with oriented caps, Euler
characteristic two and positive signed volume. Relative mesh volume
error against local quadrature reached 1.60 × 10⁻⁵. The 104 regular
slots passed motion preflight and zero loads. Eight exact junctions
and 34 unverified constructions refused both. These checks cover
motion eligibility. The [earlier rate and edit screens](slot-strips.md)
were replayed separately with identical outcomes.

## Exchange at this revision

The [following STEP study](slot-step.md) addresses the validity and
area failures below. The inertia discrepancies remain open.

Of 438 direct and captured STEP files, 414 returned one valid solid.
All 24 failures came from eight programs at 1,000× scale, k = −1
and δ = −5 × 10⁻⁷ mm. The native boundary is closed. The [reader
diagnostics](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/check-step.txt) identify a self-intersecting
wire on the cylindrical wall. Even the invalid imports agreed in
volume within 4.74 × 10⁻¹⁰ relative error. A matching volume cannot
certify the boundary.

The [measured sweeps](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/surface.jsonl.gz) near 5.18 × 10⁻¹⁰
radians fall below the reader's 10⁻⁹ parametric confusion threshold.
Declaring a smaller STEP uncertainty did not fix them. Rotating only
the reference direction of the cylinder sometimes changed validity.
For example, in program 221 the face area shifted from 0.0051764 to
0.0050129 mm² in a passing reader variant. The largest edge tolerance
on that face grew from 10⁻⁷ to about 5.18 × 10⁻⁷ mm. The [frame
experiment](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/frame.py) is diagnostic. No such change ships.

We checked the [short face separately](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/area.jsonl.gz).
For each of 13 probes, compute the tangent and root angles from
the input dimensions in local coordinates at 65 decimal digits.
Multiply their difference by the radius and stock depth. Four valid
imports (27, 28, 189 and 190) missed this area by about 3.16%.
All nine passing reader variants among the 40 seam probes had a
similar error. The eight original invalid imports
had small area errors, at most 0.0033%. Both checks matter.

After translating back and normalizing dimensions, 27 other programs
(81 exports) exceeded 10⁻⁸ scaled error on ten properties, worst
3.38 × 10⁻⁵. All met the volume and bounds checks. Four of 51
independent local OCCT cuts exceeded the property limit against
section quadrature. Retain both discrepancies in the next study.

## Construction cost and regression controls

The [measurement scripts](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/manifest.json) interleave release
builds on 73 unit-scale programs at x = 100,000 mm. Times are group
medians of per-program medians over 11 warmed builds with history.
Peak requested heap is measured separately. Net live bytes returned
to baseline after drop.

| Outcome | Count | Median µs before → after | Median peak bytes before → after |
| --- | ---: | ---: | ---: |
| Kept | 47 | 99.5 → 102.1 | 80,616 → 80,616 |
| New refusals | 5 | 16,541.9 → 16,904.8 | 345,396 → 345,396 |
| Already refused | 21 | 13,624.8 → 13,046.9 | 425,766 → 425,766 |

The [wider replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/replay-cost.json) and [A5](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/budgets.json)
cost limits passed. See the [audit](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/audit.py) for denominators,
failed attempts and comparisons.
