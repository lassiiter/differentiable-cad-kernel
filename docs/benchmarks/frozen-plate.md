# A4 · Frozen positions and continuous moments in one pass

[Kernel 43c6005c](https://github.com/lassiiter/solidgrad/tree/43c6005c509254a091583513eb8aec0f5de37845)
differentiates every frozen position on the two A0 through-cut examples.
A joint objective can also include volume and the three raw first moments.
The [archive](https://github.com/lassiiter/solidgrad-benchmarks/tree/aedd432315ca6efc0109ae7170d4e6c089e953ee/results/architecture/a4-mesh-43c6005c)
contains the source revisions, commands, checksums, comparisons, timings
and native work and allocation records.

## Binding and replay

[MeshGraph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/graph/mesh.rs)
captures its own plan on the recorded B-rep. The default shared-tool
control has 530 positions. Increasing circle and height segments to
128 and 4 adds circular edge samples and more interior rows.

| Position source | Default (24, 2) | Fine (128, 4) | Derivative |
| --- | ---: | ---: | --- |
| Stock corners | 8 | 8 | Center, rotated half-extents and cap height |
| Original rim stations | 348 | 348 | Implicit plane, cylinder and angular constraints |
| Circular edge samples | 0 | 348 | Signed angle between moving endpoints relative to the moving axis |
| Wall interiors | 174 | 1,044 | Interpolation between primary nodes |

The [binding](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/graph/mesh/binding.rs)
follows the retained faces through each Boolean and placement. An original
cube corner has one incident plane from each pair of opposing sides.
Every original rim station must have a unique slot in the final plan.
The existing tessellator identifies circular subdivisions at capture.
Both endpoints of each subdivision must belong to the same recorded rim,
and the cap and wall must agree with its construction faces. Unaccounted
positions or unsupported recipes prevent binding.

Reverse evaluation scatters interior loads to the two endpoints, then
circular sample loads to their endpoints and the tool axis. It adds
corner and [continuous](plate-moments.md) loads before the shared
traversal. A zero position load still checks the seam constraints.
The mesh-only path does not integrate moments. The continuous-only path
does not require a mesh.

Replay requires a new evaluation of the same program object. It checks
the topology signature, corner incidences, ordered grid directions and
seam witnesses. It interpolates using the frozen fractions and requires
a positive dot product between the original and replayed area vectors for
each triangle. This conservative local check can refuse large rotations.
It cannot certify every intermediate state along a finite edit.

## Evidence

The [mesh controls](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/mesh_graph.rs)
use one single-hole and two paired placements, each at four resolutions
and in two parameter directions. The 24 comparisons cover 19,024 position
rates, including 1,712 circular subdivisions and 10,272 ruling samples.
Both signs of each 1e-5 step reproduced the existing frozen evaluator's
positions exactly. The independent reference uses the existing checked
parameter loop and its own replay correspondence.

| Maximum absolute error | Observed | Limit |
| --- | ---: | ---: |
| Node velocity vs checked forward | 2.19e-15 | 1e-9 |
| Weighted mesh gradient vs checked reverse | 1.65e-14 | 1e-9 |
| Joint gradient vs separate mesh and moments | 2.14e-14 | 1e-9 |
| Joint adjoint identity | 1.43e-14 | 1e-10 |
| Velocity vs centered difference | 3.24e-10 | 1e-7 |
| Joint loss derivative vs centered difference | 5.67e-9 | 1e-6 |

The [moving plate](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/plate_graph.rs)
exercises nine independent directions on 883 positions, including stock
rotation and an orbiting cutter. Maximum velocity and weighted errors
were 9.74e-11 and 6.90e-10. The [seeded sweep](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_motion.rs)
checked 19 directions at three step sizes. All 57 joint adjoint comparisons
passed with maximum error 4.80e-14. Of 57 edit pairs, 56 retained the
grid. Across those 91,533 positions the median of per-pair maximum
velocity errors was 3.58e-10 and the maximum was 4.66e-9. Weighted
errors had median 6.53e-9 and maximum 8.48e-8.

In case 14 at step 1e-4 the negative edit had 92 grid stations instead of
91. Replay refused that side and the continuous derivative still passed.
A separate seam crossing from −0.02° to +0.02° kept the signature and
was also refused. An edit to −0.019° passed. A welded spin with zero
position weights still prevented a full joint gradient.

The [isolated trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_rim_motion.rs)
checked both the linear and squared branching programs on 1,748 positions
and four moments. Each direction visited all six construction nodes once,
with one or three scalar steps respectively. Both ran 348 station solves
and 348 transposes. Neither used parameter columns, surface comparisons,
numerical probes or rebuilds during differentiation.

## Paired costs

The [driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/aedd432315ca6efc0109ae7170d4e6c089e953ee/experiments/architecture/mesh_cost.rs)
compares ordinary Capture with the recorded position path in the same
uninstrumented release executable. Each cell gives **Capture / recorded**
in microseconds. Each run takes the median of three block medians. Each
block has two warm-ups and 15 fresh evaluations, with the order of the
two implementations alternating between blocks. The table gives the
first run. Both runs are in the archive.

| A0 input | Build | Setup | First | Repeat | Jacobian | Mixed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `bool_diff_hole` | 8700.9 / 8563.6 | 1042.4 / 998.7 | 566.6 / 58.0 | 473.7 / 52.0 | 61.1 / 6.4 | 523.9 / 52.9 |
| `shared_tool` | 22487.7 / 20292.9 | 1857.4 / 1774.1 | 1042.3 / 99.9 | 853.4 / 90.7 | 86.5 / 9.7 | 903.0 / 91.9 |
| `params1_depth1` | 8503.0 / 9563.8 | 949.1 / 983.5 | 472.6 / 57.7 | 454.0 / 52.3 | 11.8 / 6.8 | 484.8 / 53.3 |
| `params1_depth8` | 8968.8 / 9495.8 | 1045.5 / 1084.0 | 540.2 / 60.0 | 485.3 / 52.5 | 15.7 / 9.4 | 477.7 / 53.6 |
| `params1_depth32` | 8301.0 / 8249.4 | 938.4 / 934.0 | 492.0 / 56.7 | 449.4 / 53.0 | 17.3 / 10.1 | 460.9 / 53.9 |
| `params1_depth64` | 8806.2 / 9151.3 | 1004.6 / 1035.6 | 552.3 / 60.6 | 466.6 / 53.6 | 24.1 / 16.5 | 467.7 / 54.9 |
| `params8_depth64` | 8330.5 / 8907.8 | 946.7 / 1031.3 | 803.2 / 60.8 | 448.7 / 53.7 | 185.6 / 17.0 | 636.0 / 54.6 |
| `params32_depth64` | 9750.1 / 8124.0 | 1008.2 / 946.1 | 1052.4 / 57.0 | 476.9 / 53.5 | 427.3 / 14.1 | 906.4 / 54.6 |
| `params64_depth64` | 8447.2 / 9102.2 | 973.1 / 975.9 | 1247.5 / 60.2 | 484.4 / 53.8 | 635.6 / 16.7 | 1129.5 / 54.7 |

Build and setup are separate phases. Setup includes frozen capture.
Ordinary Capture also computes split normals. First and repeat use the
same weighted position objective. The Jacobian column times all four
moment outputs, including binding and four reverse calls on the recorded
path. Mixed compares a cached mesh backward plus a new contracted
Jacobian with one combined reverse pass including moment verification.
Each sample checked the captured positions and triangles exactly and
compared the returned gradients (largest scaled error 4.27e-14).

On the shared cutter the first position backward dropped from 1,042 to
100 μs and from 1,000 to 100 μs on repeat. Construction still costs
about 20 ms. The regular path synthesizes seeds on first use, visiting
nine nodes and making 286 surface comparisons, then contracts twice.
The new path uses 348 station transposes, one scalar step and six
construction pullbacks. Even on the cached call the existing path runs
the general mesh pullback. The recorded implementation is specialized to
the verified through-cut branch. These numbers measure a native position
objective and do not establish a general speedup for fitting or rendering.

At depth 64, increasing parameters from one to 64 leaves the same geometry
and only one physical direction of translation. The ordinary first pass
at 64 parameters made 2,144 seed visits, 4,032 surface comparisons and
64 contractions. The recorded pass visited 68 nodes once each and
transposed 200 stations, regardless of parameter count.

Both runs passed all 45 [timing limits](architecture.md#migration-budgets)
for these nine cases. Mixed is an additional measurement. The separate
instrumented runs passed all 27 heap limits. Live bytes at capture ranged
from 74.0% to 88.5% of A0 and peak bytes from 89.3% to 102.3%. All 27
warmed samples returned to their pre-build allocation count after drop.
The joint phase includes the moment check. The memory figures exclude
standalone Jacobian materialization. The current graph has no normal
output, and the comparison excludes the A5 fillet.

## Reproduction and scope

Run from the tested checkout with the matching release Python extension.
The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/aedd432315ca6efc0109ae7170d4e6c089e953ee/results/architecture/a4-mesh-43c6005c/manifest.json)
includes the temporary example, timing inputs and full regression commands.

```sh
cargo test --release --locked -p solidgrad-core --test mesh_graph --test plate_graph --test rim_motion -- --nocapture --test-threads=1
cargo test --release --locked -p solidgrad-core --features architecture-trace --test trace_rim_motion -- --nocapture
cargo build --release --locked -p solidgrad-core --features architecture-trace --example architecture_trace
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m benchmarks.gradients.native_trace target/release/examples/architecture_trace --recorded-mesh
```

This closes A4 for the tested through-cut positions and continuous
observations. The graph remains opt-in in Rust. The public Python path
and trimmed-plate guard are unchanged. Ambiguous construction history,
tilt, placements between cuts, general angular recipes and normal
derivatives remain outside this implementation. Fillet reuse, optimizer
behavior on events and the full A5 budget comparison remain open.
