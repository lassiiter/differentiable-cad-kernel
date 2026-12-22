# A6 · Rotation of split arcs far from the origin

At `6812f67c`, all **240 retained captures** passed the independent angular
velocity and signed load checks. These cover 33,504 samples on the
uncut semicircle. The parent missed on 108 captures. Derivative
results for the other 132 stayed unchanged. Positions, normals,
triangle indices, attribute indices and face ownership matched in
every pair. This fixes the [motion discrepancy](slot-volume.md)
observed after recovering distant slots.

## Which arc carries the shared edge?

At the redundant split, two cylindrical walls describe the same
surface. Their common vertical edge can slide around the cylinder
without violating any surface equation. The sketch fixes that motion
through the starting direction of the second arc.

In [case 81](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/joins.jsonl.gz), the measured difference
between the generator and the reference direction on surface 11
was 5.07 × 10⁻⁹ radii when moving both operands and 9.48 × 10⁻⁹
when moving the result. Locally it was 7.67 × 10⁻¹⁶. The original
10⁻⁹ comparison missed both distant placements. The solver then
used the lower index, surface 10, and the rate for a trim sample.
This dropped the tool's spin at both ends of the edge. Neighboring
samples interpolated the wrong endpoint motion.

The [new check](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/seam.rs) applies when
neither chart passes the original test on a split opening. It
requires marked reversed sketch walls on the same cylinder and
a reciprocal axial edge. The upward use identifies the chart
starting at that edge because the cut traverses the lower sketch
rail backwards. The check propagates the rounding of the point and
center through the cross product with the axis. Each endpoint
must support that choice and exclude the other chart. Rounding in
one coordinate cannot mask error along an unrelated axis. The
ordinary phase threshold and surface incidence rules stay unchanged.

The carry row stores the selected angular rate index and lever arm.
The forward pass, [transpose](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/adjoint.rs)
and [acceleration assembly](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/second_order.rs)
consume that selection. The [regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
checks the two cap positions under a signed load. Controls cover
the wrong orientation, two matching charts and a near miss at one
endpoint. The new quantitative comparisons cover first derivatives.

## Independent rotation and load measurements

For each known station, [compute the sketch vector](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/analytic.py)
from the span and the circular sampling angle. Rotate it about the
tool pivot, then differentiate the rotation in degrees and apply
any final rigid pose. Identify the corresponding mesh vertex uniquely
within 10⁻⁶ radii. World coordinates locate the vertex, while the
reference velocity comes from the design dimensions. Compare all
four inputs, signed loads on the mesh and a separate load on wall
normals. Check the recorded seeding path on both grids.

| Cases at 48 and 128 segments | Captures | Prior angular misses | Peak angular error before → after | Peak signed position load error after |
| --- | ---: | ---: | ---: | ---: |
| Eight tools, local and both placement orders | 48 | 16 | 0.01686 → 4.10 × 10⁻¹⁰ | 3.56 × 10⁻⁹ |
| 48 randomized tools, seed 153 | 96 | 36 | 0.01724 → 3.26 × 10⁻¹⁰ | 6.05 × 10⁻⁹ |
| 48 tilted parts and signed offsets, seed 154 | 96 | 56 | 0.01660 → 3.81 × 10⁻¹⁰ | 6.96 × 10⁻⁹ |

Angular units are radii per degree. The [largest error](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/summary.json)
over all four normalized inputs was 1.08 × 10⁻⁸ on the radius
derivative in the tilted series. Local controls passed 10⁻⁸.
Forward and reverse contractions agreed within 6.59 × 10⁻¹².
They agreed even on the old builds that lost the spin. The independent
signed load exposed the defect, with an old peak of 0.01449.
The new angular error for the signed normal load stayed below
1.69 × 10⁻¹¹. No local probes or full rebuild fallbacks ran.

At vertex 25 on case 81, 48 segments, the measured y velocity
changed from −0.05855586 to −0.06476261 radii per degree.
The independent result is −0.06476261. All [96 angle comparisons](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/split_rate.jsonl.gz)
kept their layouts. The largest difference from fresh positions
fell from 0.01686 at both step sizes to 0.000138 at 10⁻⁴ degrees
and 0.00160 at 10⁻⁵ degrees. At x = 100,000 mm a double precision
spacing of about 1.46 × 10⁻¹¹ mm is already 0.00146 radii per degree
when divided by the smaller step and a 0.001 mm radius.

The [128 central checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/rates.jsonl.gz) on the eight
recovered cuts also vary radius, span and shift. The largest
fresh and frozen position discrepancies at normalized step 10⁻⁴
were 0.000199 and 0.000211. At 10⁻⁵ both reached 0.00161. Signed
normal discrepancies reached 4.04 × 10⁻⁵ and 3.62 × 10⁻⁵ respectively.
Keep the world rounding and analytic reference results separate.

## Regression limits

The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/manifest.json) matched all 337 build decisions
and the earlier geometry screens, including 154 solids, 462 valid
STEP imports, 48 neighbors, 48 additional tools, and the existing
inertia and tilted cylinder misses. All 2,344 regression records
matched. Rust passed 1,311 with five ignored and five additional
trace tests. Python passed 1,253 with 18 optional skips. Both local
IDR cases and all 96 confirmations passed.

The [A5 budgets](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/budgets.json) and [replay limits](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/replay-cost.json)
passed. Across [48 paired measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/22e8cf766cb4da3b79957a4fc131c462b9001f08/results/architecture/a6-meridian-6812f67c/bench.jsonl.gz), the
median ratio of new to previous runtime was 1.009 for capture, 1.006
for the angular forward pass and 0.986 for a signed reverse pass.
Each measurement alternated the two builds and retained 11 trials
per build after four warmups.

The [192 weighted inertia cases](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/reverse.jsonl.gz)
are unchanged. Sixty refused a translated stock operand at this revision.
The [subsequent graph change](slot-stock.md) supports all 60.
