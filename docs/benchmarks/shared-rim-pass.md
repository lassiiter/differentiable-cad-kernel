# A4 · Sharing a reverse pass across through-cut rims

[Kernel 7d734055](https://github.com/lassiiter/solidgrad/tree/7d73405529e8d6ed2d372c7b052d9a77251766d6)
computes one parameter gradient for a weighted loss on all the final rim
positions. [Measurements and commands](https://github.com/lassiiter/solidgrad-benchmarks/tree/b599c4ab7d2aae1803fb7098e1ad8d83d398d068/results/architecture/a4-shared-7d734055)
include the previous per-rim path on the same inputs. This is the first
A4 checkpoint. The full mesh and continuous moments remain separate.

## Traversal and validity

[RecordedBuild::rim_graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/graph.rs)
uses the reached program nodes in construction order. Each cut owns the two
rims created there, including their final station indices after later cuts.
The reverse pass handles the later cut first. Its cap weights flow back
through the earlier plate. The two cutter placements contribute separately
to one cylinder before the radius is differentiated.

The [scalar program](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/linear.rs)
shares repeated expressions by operator and ordered inputs within a build.
Parameter identity matters even when the current values agree. Direct
parameter reads use existing slots. The expression lookup table is
discarded before differentiation.

A welded meridian can constrain the admissible parameter directions on
each cutter independently. The shared pullback preserves those constraints
even when opposing cap weights cancel. For a checked direction it runs the
scalar rates once in authored order, including the
[rounding regression](rim-parameters.md#a-cancellation-failure). A test
with two aligned holes at equal angles rejected each independent spin
with opposing weights and with zero weights. The first cut in isolation
correctly admitted a direction that became incompatible at the second.

## Work and numerical checks

The [trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_rim_motion.rs)
visited graph nodes 0 through 5 once in order and once in reverse.
The four local adapters previously bound cylinder 0 four times, with
two bindings each through placements 1 and 2. Both paths still solve
and transpose all 348 station systems. Neither used derivative probes,
rebuilds, seed walks or surface matching.

| Inputs | Local scalar steps including placement | Shared scalar steps | Shared placement visits |
| --- | ---: | ---: | ---: |
| r and x | 6 | 1 | 2 |
| r² and repeated x² | 14 | 3 | 2 |

Counts are per direction. The shared version moves placement arithmetic
into geometric operations. It differentiates r², x² and 20 − x² once
each in the second case. Both versions returned identical gradients on
these two examples. All seven translation controls visited each of the
200 stations once per direction. At depth 64, the graph visits 64 offset
placements plus the initial translation, cylinder, cube and cut, unchanged
for 1, 8, 32 and 64 parameters. The per-rim path traverses both chains of
64 offset additions. These counts exclude parameter vector allocation.

The [shared-tool sweep](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_motion.rs)
retained all 19 configurations and three perturbation sizes. All 18,642
station velocities matched the local path exactly. The weighted errors
below are absolute differences for one scalar loss across four rims.

| Comparison | Pairs | Median | Worst | Limit |
| --- | ---: | ---: | ---: | ---: |
| Sum of per-rim gradients contracted with the direction | 57 | 0 | 3.55e-15 | 1e-10 |
| Forward and reverse dot products | 57 | 3.55e-15 | 1.20e-14 | 1e-10 |
| Central difference of fresh builds | 56 | 3.14e-10 | 2.43e-8 | 1e-6 |

The [grid change](rim-motion.md#measurements) at case 14 and step 1e-4
still prevents a pointwise central comparison. The analytic and adjoint
checks ran there. The checked mesh reference reproduced all 1,312 station
comparisons and four contractions from A3. The [rotating offset cutter](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_parameters.rs)
also matched the five fresh weighted derivatives within 2.65e-9.

## Paired measurements

The table gives microseconds per call for the nine A0 plate programs.
Setup compiles a derivative query from an existing recorded build. The
reverse phase includes all station transposes and returns one aggregated
gradient from a prepared query. Each entry is the median of three runs
of 15 samples, with 12 calls per sample and two warmups per run. Local
and shared runs alternated order. Neither run used trace instrumentation.

| Case | Local setup | Shared setup | Local reverse | Shared reverse |
| --- | ---: | ---: | ---: | ---: |
| Single hole | 0.66 | 0.58 | 52.42 | 54.89 |
| Shared cutter | 4.35 | 4.20 | 108.23 | 109.33 |
| 1 input, depth 1 | 0.71 | 0.74 | 55.13 | 55.39 |
| 1 input, depth 8 | 1.18 | 1.04 | 54.30 | 56.19 |
| 1 input, depth 32 | 2.43 | 2.09 | 53.83 | 57.39 |
| 1 input, depth 64 | 3.98 | 3.30 | 60.38 | 61.73 |
| 8 inputs, depth 64 | 4.01 | 3.35 | 52.25 | 56.62 |
| 32 inputs, depth 64 | 4.07 | 3.27 | 57.83 | 57.83 |
| 64 inputs, depth 64 | 4.09 | 3.26 | 55.85 | 56.49 |

Shared setup took less time in eight of nine cases. There is no measured
reverse speedup. The largest increase in the median was about 8.4% at
eight inputs and depth 64. With the shared cutter, the ratios for the
three paired reverse runs were 1.03, 0.91 and 1.02. Both paths still
transpose every station. The graph also creates node adjoints and scalar
seeds. Isolate those costs before attributing the timing differences.
The largest absolute gradient difference in these nine cases was 1.82e-12
against a 1e-9 limit.

The default native work and heap trace, shared history samples and A2
geometry and STEP controls reproduced the previous results. This heap
check covers the older paths. The new graph's working memory still needs
a separate measurement.

## Reproduce

```sh
cargo test --release --locked -p solidgrad-core --test rim_motion --test rim_parameters -- --nocapture --test-threads=1
cargo test --release --locked -p solidgrad-core --features architecture-trace --test trace_rim_motion -- --nocapture
```

The manifest records exact versions, hashes and the
[release timing driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/b599c4ab7d2aae1803fb7098e1ad8d83d398d068/experiments/architecture/rim_reverse.rs).
The ordinary gradient path still uses the checked parameter loop. These
measurements cover the opt-in rim observation. They do not establish
the A5 performance gate or combined mesh and moment correctness.
