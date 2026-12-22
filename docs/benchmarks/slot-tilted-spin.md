# A6 · Tilted slot angular motion

At `eb510ad4`, all **192 placed meshes and 192 local controls** agree
with the independent rotation law within 10⁻⁶ mm per degree at every
vertex. The parent `c5dd5ce3` missed 35 cuts and 47 prisms.
All 48 additional oblique placements now pass, up from 11.

## Why rotation was lost

A [slot or its uncut tool](slot-tilted-mesh.md) rotates in the sketch
plane, tilts about X and translates by up to 10⁸ mm. The angle
parameter also moves the result along X. At any tool station, spin
adds the cross product of the tilted axis with displacement from
the tilted tool center, multiplied by π/180. Stock corners have
only the translation term. Surface equations alone cannot identify
a sample's tangential motion around the cylinder.

The [plan trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/trace.rs) checks mutual twins and counts
two levels of movement rules on each wall. Each semicircle starts
with eight intervals per rail. Across both walls that gives 28
intermediate sketch stations. The tessellator adds another 64
samples at 48 segments or 224 at 128. On original cut 0 at 48,
the [parent](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/before-trace.jsonl.gz) recorded zero of the
28 and only 43 of the 64. The [new capture](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/after-trace.jsonl.gz)
records every station on all 384 meshes.

The first missing evidence partitions the 82 placed failures.

| Captures | First loss |
| ---: | --- |
| 52 | Neither generator on at least one wall met the 10⁻⁹ mm axis test |
| 22 | Reconstructing a sketch station from rounded endpoints missed the 10⁻⁸ mm check |
| 8 | Sketch stations survived, but the projection lost one or more added samples |

[Frozen capture](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/frozen.rs)
uses the twin half-edges of explicitly marked walls to recognize
two runs on distinct perpendicular caps with a generator between
them on each side. For added samples it retains the wall's original
f64 point during capture. This preserves the point used by the
edge sampler before the two independent surface projections.

A separate roundoff check applies only with that independent
evidence. The gap must fit four times machine epsilon times the
coordinate norm and stay below one quarter of the station spacing.
The nearest-point search, weld and replay thresholds are unchanged.
The [permanent test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
failed on the parent even for the uncut prism at 48 segments.

## Independent derivatives

[Separate programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/split.py) give the final X placement
its own input. The spin column alone failed on the same 82
placements on the parent. On both builds the sum of separate
columns agrees with the shared one to within 10⁻¹⁵. That agreement
can persist when the two programs lose the same tangential motion.

| Maximum error after placement | Parent | New |
| --- | ---: | ---: |
| Cut angular velocity, mm per degree | 0.02293 | < 6.75 × 10⁻¹⁰ |
| Prism angular velocity, mm per degree | 0.02361 | < 6.75 × 10⁻¹⁰ |
| Mixed signed angle pullback | 0.00567 | < 7.56 × 10⁻¹¹ |
| Oblique angular velocity, mm per degree | 0.02361 | < 7.86 × 10⁻¹⁰ |

The [signed checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/laws.py) differentiate positions and
split normals separately and together using seed 158. Across the
angle, radius, tilt and Y shift, peak placed point velocity error
was below 2.75 × 10⁻⁸. The largest error on a normals-only load
was below 6.88 × 10⁻¹⁰. The common X displacement of both operands
gave 1.25 mm per unit within 9 × 10⁻¹⁶. No local probes or full
rebuild fallbacks were reported. The [oblique sample](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/split.jsonl.gz)
uses 48 extra rotations about independently generated axes at 96
segments. All 48 also retained reverse edge pairing.

## What finite differences can resolve

At 10⁻⁴ degrees on the frozen plan, the maximum placed component
difference fell from 0.02362 to 0.000231 mm per degree. The
[step sweep](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/roundoff.jsonl.gz) shows the effect of rounding.
Even a common translation with known velocity had a worst difference
of 0.00149 at 10⁻⁵, 0.000149 at 10⁻⁴ and 0.0000299 at 5 × 10⁻⁴.
The corresponding spin differences were 0.00230, 0.000231 and
0.0000334. Locally all six maxima were below 10⁻⁹. At 0.01 degrees
all 192 local probes passed and all 192 placed probes exceeded
the matching limit. At 0.1 degrees both groups refused all probes.
The largest combined position and normal difference at 10⁻⁴
across the four inputs fell from 0.00289 to 0.0000113.

All 192 local fresh angle stencils retained their layouts. Maximum
point and normal errors were below 7.45 × 10⁻¹¹. Of 192 placed
stencils, 69 retained layouts with peak errors of 0.000135 and
0.000159 respectively. [The other 123](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/layout.jsonl.gz)
changed layout on both builds despite unchanged B-rep signatures.
Six changed triangle counts. The other 117 changed at fixed counts.
These are the [next target](../history/kernel-targets.md#tilted-slot-layout-stability).

## Cost and checks

[One-thread measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/costs.jsonl.gz) alternate builds
and discard four warmups before eleven trials per case. Times
are medians across case medians, in microseconds. The second
column pair times the first forward angle derivative after capture.

| Placed shape | Capture before | Capture after | Spin before | Spin after |
| --- | ---: | ---: | ---: | ---: |
| Cut 48 | 577.8 | 582.6 | 112.9 | 111.5 |
| Cut 128 | 1129.3 | 1156.8 | 189.9 | 186.1 |
| Prism 48 | 454.8 | 457.4 | 105.9 | 105.4 |
| Prism 128 | 1069.9 | 1099.1 | 182.9 | 182.6 |

The temporary wall sample map uses additional memory. The
[Rust allocation trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/trace.rs) measured peak logical
heap increases from 218,828 to 223,068 bytes at 48 segments and
from 307,647 to 324,559 at 128. The largest retained allocations
were unchanged. These are capture costs on this machine.

Across all 192 pairs only motion records changed. The 384 closures,
192 paired inertia results and 192 valid STEP imports were preserved.
The earlier 192 inertia attempts retained all 172 transpose passes
and 20 build failures. Eight signed and ten component errors against
quadrature remain with operand-first placements.

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/manifest.json) records source revisions,
binary hashes and commands. The [offline audit](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/audit.py)
recomputes the [summary](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/summary.json) using the preceding
archive as a control. Rust passed 1,315 with five ignored and five
additional trace tests. Python passed 1,253 with 18 skips. OCCT passed
30 revolved cases, 42 rates and seven STEP round trips. The 337
construction outcomes, 462 imports, 240 station checks, 2,344
regression records and 832 development results excluding timing
matched the parent. Local IDR and replay budgets passed.

One of the [two initial A5 runs](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/initial-budgets.json)
exceeded the fillet build budget. Recorded build time was 2.334 ms
against 1.344 ms for capture, above the 1.730 ms limit. The
[three recorded block medians](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/initial-repeat.json) were
2.865, 2.334 and 1.274 ms. The modified code runs during mesh
capture, after this build phase. To check timing variability we
[pinned both paths](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/pinned.sh) to CPU 2 with the same
binary, inputs and limits. Both [repeats](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/budgets.json)
passed, with build times of 1.411 vs 1.382 and 1.373 vs 1.420 ms.
The cause of the initial spike is unconfirmed. Independent final
evaluation remains open.
