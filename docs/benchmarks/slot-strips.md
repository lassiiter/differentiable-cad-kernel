# A6 · Short circular walls at a slot opening

At `0f596bdf`, 320 of 384 [offsets](../history/kernel-targets.md#short-strips-near-a-junction)
have a certified trim history and pass both the continuous and mesh
derivative checks, up from 192 at `82c7a587`. The remaining 64 would
leave circular edges below the exchange tolerance. See the
[measured results](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/summary.json), [replay instructions](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/manifest.json)
and [audit](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/audit.py).

## Which side of the endpoint survives

The right wall is at x = 20 mm. We shifted the 32 exact junctions
by ±10⁻⁴, ±10⁻⁵, ±2 × 10⁻⁶, ±5 × 10⁻⁷, ±10⁻⁸ and ±10⁻¹⁰ mm.
A positive shift clips a straight rail and discards the endpoint.
Even at 10⁻¹⁰ mm the retained rail can be long. A negative shift
leaves a circular wall between the endpoint and the crossing.
At 15° and −5 × 10⁻⁷ mm its chord measures 5.176 × 10⁻⁷ mm.
Previously, both signs entered general sewing within 10⁻⁶ mm.

| Offsets | Programs | Built before → now | Verified derivatives before → now |
| --- | ---: | ---: | ---: |
| Both signs, magnitude ≥ 2 × 10⁻⁶ mm | 192 | 192 → 192 | 192 → 192 |
| Both signs at 5 × 10⁻⁷ mm | 64 | 32 → 64 | 0 → 64 |
| Positive, 10⁻⁸ and 10⁻¹⁰ mm | 64 | 32 → 64 | 0 → 64 |
| Negative, 10⁻⁸ and 10⁻¹⁰ mm | 64 | 32 → 32 | 0 → 0 |

The [clipper](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs)
still tests exact incidence against the analytic root. Inside the
clearance band an ordinary crossing must clear a separate roundoff
bound of 64 machine epsilons times the sum of 1, the radius and
the norms of the cylinder center, wall origin and endpoint. Both
the projected straight direction and circle half-width must remain
transverse. The tests for tangency and global welding are unchanged.

For a retained short strip next to a line, one chord suffices when
the sagitta bound is at most 10⁻⁷ mm and either length is at most
10⁻⁶ mm or sweep is at most 0.0002 radians. The cylinder, parameters
and directed source interval survive. Endpoint tolerance balls of
radius 10⁻⁷ mm must be disjoint. This is a local safety margin.
In the [pilot](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/scale-pilot.jsonl.gz), OCCT sometimes read
a valid compound with **zero solids** below 10⁻⁷ mm. At 1,000×
length scale even some longer edges gave an invalid solid.

## Geometry and derivatives

- The 352 successful builds all had paired opposite boundary edges,
  704 closed, positively oriented meshes at 48 and 128 segments and
  1,056 valid single-solid native STEP reimports, direct and captured.
  Each had two opening roots. Maximum scaled property error after
  exchange was 1.46 × 10⁻¹⁰. For k = +1 the last 32 failed construction.
  For k = −1 general sewing returned 32 solids without certified trim
  history. These refuse continuous rates, direct motion and zero loads.
- The 320 supported histories matched independently clipped source
  fractions within 1.89 × 10⁻¹⁵ including discarded walls. Against
  [section quadrature](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/control.jsonl.gz), worst scaled errors
  were 1.61 × 10⁻¹¹ for ten properties, 1.87 × 10⁻¹³ for their four
  rates, 6.67 × 10⁻¹⁴ for the signed inertia pullback, 3.34 × 10⁻¹⁵
  for mouth velocities and 2.14 × 10⁻¹⁵ for mesh adjoint agreement.
  The limit is 10⁻⁸ with denominator max(1, absolute reference).
  All supported captures reported four Boolean provenance steps,
  zero local probes and zero full fallback parameters.
- Direct independent OCCT cuts were valid on 96 unique dimensions.
  Twelve differed from quadrature beyond 10⁻⁸, worst 3.01 × 10⁻⁶.
  [Repeating the Booleans](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/conditioning.py) with all lengths
  multiplied by 1,000 and converting mass properties back reduced
  the worst discrepancy to 2.18 × 10⁻⁹. The quadrature cross-check
  at 32 and 64 points differed by at most 2.56 × 10⁻¹¹. Keep the
  original disagreements when comparing kernel tolerances.

## Why fresh connectivity matters

The [edit study](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/edits.py) tested both signs of each of four
parameter changes, one larger outward shift and one move across the
junction at both resolutions. With short chords, 88 small edits changed
cap triangulation even though the distance test allowed replay.
[Edited short walls](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff/slot_replay.rs)
now use a fresh plan to veto a layout change after ordinary evaluation.
The derivative itself needs no new plan. The existing wider replay
check still handles distance failures.

Of 5,760 edits on the same side, 5,672 replayed with position and
normal errors below 7 × 10⁻¹⁵. All 88 layout changes and 640 moves
across the junction refused replay. All 640 one-sided shift checks
at 10⁻⁶ mm agreed within 9.46 × 10⁻⁷. Of 2,560 central probes, 88
changed layout. At the smallest step of 2 × 10⁻¹¹ mm, fresh vertex
differences lost precision, with scaled errors around 0.0002.
These are diagnostic. The analytic mouth checks above cover only
the opening, not every mesh vertex.

## Cost and limits

Median construction with history over 11 warmed calls per program,
in microseconds. Peak requested heap is the median in bytes above
the live baseline. All measurements returned to baseline on drop.

| Group | Count | Time before → now | Peak bytes before → now |
| --- | ---: | ---: | ---: |
| Earlier successes | 192 | 90 → 100 | 73,300 → 69,580 |
| Recovered, k = +1 | 64 | 14,382 → 105 | 429,962 → 73,292 |
| Recovered, k = −1 | 64 | 8,379 → 98 | 343,831 → 69,559 |
| Refused, k = +1 | 32 | 14,908 → 19,505 | 430,922 → 430,922 |
| No history, k = −1 | 32 | 9,782 → 12,765 | 384,871 → 384,871 |

These descriptive timings include concurrent work. The remaining
fallbacks were slower. The [wider replay gates](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/replay-cost.json)
and [A5 limits](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/budgets.json) were measured separately.
Sixteen of 48 neighboring crossings now have fewer vertices while
preserving their geometry, rates and refusal decisions. All 96
previous wider motion records matched byte for byte. Repeating the
[48 neighboring crossings](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/small.jsonl.gz) at ±5 × 10⁻⁷ mm
also passed the same checks. The seed and dimensions are reused.

The [65 scale and translation probes](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/verified-scale.jsonl.gz)
hold displacements fixed in mm. There were 34 valid exchanges,
including 8 at unit scale, 8 at 0.001×, 9 at 1,000× and 9 at
x = 100,000 mm. At that translation, −10⁻⁷ and −9 × 10⁻⁸ mm
produced two unpaired captures through general sewing. Both refused
STEP and mesh motion. At x = 10⁸ mm all 13 failed. The [subsequent closure check](slot-closure.md)
rejects both unpaired captures. The large translation refusals remain.
