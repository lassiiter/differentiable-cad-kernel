# Short transverse arcs and translated plane origins

[SolidGrad `7144d700`](https://github.com/lassiiter/solidgrad/commit/7144d700c9859ee518d67042de338be574cb5bac)
restores **58 circular edges on 29 slot cuts**. OpenCASCADE reads
the intended arc on both caps and SolidGrad samples the same short
interval. Across the 78 completed cuts translated last, the largest
sampled discrepancy between adjacent faces fell from 3.53 × 10⁻⁸
to 9.57 × 10⁻⁹ in units of design scale. The same 15 solids still
miss the inertia limit after physical inverse translation.

The [subsequent construction study](slot-volume.md) recovers eight
more solids when translating the operands before cutting.

## Where the arc was lost

[Case 122](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/122-world.step) has a 0.001 mm radius and a displacement
of 100,000 mm. The [previous file](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/122-world.step)
used a 5.18 × 10⁻⁷ mm straight chord at edge 258.
[Inspecting the native faces](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/programs-surfaces.jsonl.gz)
showed a four-edge wall with one recorded sketch interval. Each
cap shares an edge with the wall. The edge has no intermediate
station to fit and its length is below the general fitting tolerance.

The [writer](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-step/src/writer.rs) now checks
the two supporting surfaces when the ordinary single-edge fit fails.
This applies to the marked one-step wall of a split opening with
paired, nonperiodic trims. The [short arc check](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-step/src/writer/short_rim.rs)
requires a transverse plane, both endpoints on the same support
circle within roundoff and an unambiguous traversal. It bounds the
coordinate error by eight machine epsilons times the largest relevant
point norm or radius. It declines recovery when that estimate exceeds
10⁻⁷ mm or a millionth of the radius.

The projected width must exceed both 10⁻⁷ mm and twice the radius
times 10⁻⁹ radians, plus the uncertainty at both ends. This avoids
the reader’s 10⁻¹⁰ radian full-turn cutoff and preserves the
[narrow wall treatment](slot-step.md). The earlier arc fit, seams,
chain reconstruction, unpaired edge handling and native CAD
operations are unchanged.

## Geometry and exchange

[Before](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/old-shape.jsonl.gz) and [after](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/new-shape.jsonl.gz)
checks cover all 146 built solids. All 438 direct and captured
imports were valid, each with one solid and one shell. All 191
construction failures remain. Of the 58 recovered edges, 32 are on
the 16 completed cuts from the [prototype study](slot-trim-closure.md)
and 26 on 13 cuts with placement before subtraction. The 76 previously
verified circular edges kept their centers and radii. On that same
subset [16 additional edges](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/supports-new.jsonl.gz) also match
their own walls.

The [Rust reader](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/new-read.jsonl.gz) kept every original vertex
and added eight interior samples per recovered edge. All 464 lie
inside their directed intervals. Maximum radial residual was
6.17 × 10⁻¹² mm. Against the angle between projected endpoints
times the support radius, relative length errors reached
4.03 × 10⁻¹⁰ in OCCT and 1.44 × 10⁻⁹ for the sampled Rust polyline.
The [regression test](../../tests/integration/test_short_step_rims.py)
failed on the parent at the origin, at 100,000 mm and under a 31°
tilt. It checks all six circular edges and both short lengths.

In [120 further programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/randomized.jsonl.gz) with seed 152, 91
built in both versions. Both refused the same 29. Of 68 changed
solids, 53 were tilted. All 136 new arcs matched the analytic
input width within 0.00223%. The separate 169 short-face controls,
436 tilted cylinders and 108 threshold probes matched byte for byte.
Five direct cylinder volume discrepancies remain open.

## Inertia and signed closure

The [2,340 shared edges](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/closure.jsonl.gz) use the previous
17-point comparison and bounded closest-point iteration.
The largest within-face gap was 3.48 × 10⁻⁹. The largest component
of the signed area residual rose slightly from 1.374 × 10⁻⁷ to
1.378 × 10⁻⁷. Changing the integration starting point moved a
normalized component by up to 2.76 × 10⁻⁷, down from 4.14 × 10⁻⁷.
The independent surface integral still missed on 18 programs.

| Physical inverse check | Passing before and after | Smaller peak | Larger peak |
| --- | ---: | ---: | ---: |
| [Changed primary solids](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/after.jsonl.gz) | 25/29 | 11 | 10 |
| [Neighbors](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/neighbor.jsonl.gz), 16 refused | 20/32 | 10 | 8 |
| [Signed offsets](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/sample-new.jsonl.gz) | 108/160 | 41 | 20 |
| [Y and Z placements](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/axes-new.jsonl.gz) | 28/80 | 21 | 10 |
| [Oblique rotations](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/rotation-new.jsonl.gz) | 0/80 | 14 | 18 |

No case crossed the 10⁻⁸ limit in either direction. On 98, 106,
114 and 122, the largest error among those four rose from
6.88 × 10⁻⁸ to 9.19 × 10⁻⁸. The overall peak remained
1.80 × 10⁻⁷ and 131 of 146 passed. The oblique median rose from
5.98 × 10⁻⁶ to 6.24 × 10⁻⁶. Direct world measurements still
missed on 57 of 78 with peak 0.253. [Splitting the translation](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/split.jsonl.gz)
equally between native geometry and a STEP occurrence recovered
three programs and lost six. The writer retains world coordinates.

## What rounding a plane changes

The [paired experiment](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/planes-new.jsonl.gz) replaced only the
local plane origins by their values after binary64 translation out
and back. Rounding just the caps left all 78 results unchanged.
Rounding axis-aligned sides caused eight xy misses. Rounding sloped
sides caused 11. Rounding all sides gave the same 11 misses as
rounding every plane.

For a sloped side with normal (nx, ny, 0), moving y by
−nx Δx / ny compensates for the rounding of x. The largest
displacement along the normal fell from 1.73 × 10⁻⁹ to
8.29 × 10⁻¹⁶ in normalized coordinates. Eight misses remained in
the isolated test. Applying the correction to real exports left
all 15 physical misses. The [native measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/planes-old.jsonl.gz)
show why restoring a single support is insufficient. The sloped
planes still missed adjoining line endpoints by up to 1.92 × 10⁻⁹
after correction. No plane change shipped.

The [local builds](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/local-surfaces.jsonl.gz) also expose a larger
construction gap. Of 197 programs that move the operands before
cutting, 50 closed locally and failed at the requested placement.
Twenty-one reported inverted volume, 26 an open stock trim, two
no material removed and one a watertightness change. Case 46 built
only in world coordinates. These outcomes warrant a direct check of
how the Boolean validates volume and preserves the cut history.

## Reproduction and cost

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/manifest.json) and [offline summary](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/summary.json)
record commands, revisions, hashes, seeds, refusals and paired results.
Rust passed 1,308 tests with five ignored and five separate trace
tests. Python passed 1,253 with 18 optional skips. OCCT passed
30 revolved cases, 42 rate checks and seven STEP checks. The
[wheel and editable builds](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/idr.json) agreed on both IDR cases.

All 832 development results and [2,344 regression records](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/regression.json)
retained their decisions and derivatives. Against the parent, 37
records changed STEP measurements by at most 5.83 × 10⁻¹¹.
[A5](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/budgets.json) and [wider replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/replay-cost.json) passed.
On the 29 changed captures, median [separate-process](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/second.jsonl.gz)
export times were 211.2 and 219.0 µs. The [interleaved test](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/paired-export.jsonl.gz)
gave a median per-program ratio of 1.011 across 174 rounds. Median
file size rose from 24,972 to 25,189 bytes.
