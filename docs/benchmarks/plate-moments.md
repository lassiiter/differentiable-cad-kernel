# A4 · Continuous plate moments and a joint rim loss

[Kernel 9233204b](https://github.com/lassiiter/solidgrad/tree/9233204b9b675ce0eb60b9b3132530ec8eef7f8f)
can differentiate volume and all three first moments on a recorded
rectangular plate with independent vertical through-bores. A single reverse
pass also handles a loss on those properties and all final rim positions.
The [measurements and commands](https://github.com/lassiiter/solidgrad-benchmarks/tree/6d2b837fa40570b2414e8d943a959eb48f9b44aa/results/architecture/a4-moments-9233204b)
include the same 57 edit pairs as the [rim study](shared-rim-pass.md).

## What each output requires

[RecordedBuild::plate_graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/graph/moments.rs)
reads the four values from the final solid using the
[plate integrator](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate.rs). It checks
the two recorded splitting circles at each cut against its placed cylinder
and stock caps. It also checks each integrated component against the sum
over the original stock and removed cylinders, within 1e-10 times one
plus the sum of absolute contributions. There is no frozen plan, remapping
of inherited stations or parameter-by-parameter surface seeding in this path.

For each signed section of area A, height h and center c, the volume is
A h and the moment vector is A h c. The forward rule applies the product
rule to both. The reverse rule accumulates cap loads at the final plate
and the in-plane center and radius loads of each void at its placed tool.
Both placements contribute before the common cylinder runs. An axial
rotation after translation can move a tool center. A spin about its own
axis leaves the moments unchanged.

Calling `with_rims()` adds the final station identities and checks the
angular constraints on each rim. At a welded meridian the pure spin
direction had zero continuous derivative. The joint query refused that
direction and a full gradient even with zero rim loads. A checked lateral
motion still passed. Both sub-weld offsets with ambiguous construction
history remain outside the domain of both queries. The Boolean currently
certifies station history together with the cut. Separating those
certificates would need independent proof of the through-cut.

This opt-in Rust path supports stock dimensions, translations and axial
rotations before drilling. It rejects placement between cuts and variable
tilt. The ordinary Python and Capture paths, including the closure guard
for trimmed plates, are unchanged.

## Numerical evidence

The [plate controls](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/plate_graph.rs)
use one single-hole plate and two paired placements. Each uses circle
and height settings (16, 1), (32, 2) and (128, 4). All nine Capture values
and Jacobians agreed exactly with the continuous graph across 208 to 1,748
vertices. The largest scaled discrepancy from the closed forms was
2.04e-16. The opposed placements gave exactly zero x derivative in
all four outputs, including the first x moment. The single-hole x moment
instead changed by the negative volume of the hole per unit displacement.

A rotated, translated plate with a separately orbiting cutter passed all
nine coordinate differences at step 1e-5. Its largest scaled component
error was 4.55e-8 and its largest absolute adjoint error was 1.43e-14.
Scaled errors divide by the larger of one and the reference magnitude.

The [seeded controls](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_motion.rs)
use 19 directions and three steps. The first two rows below compare
derivatives at the base point, repeated for each step. The remaining
rows compare fresh centered differences of weighted losses.

| Absolute error | Pairs | Median | Maximum | Limit |
| --- | ---: | ---: | ---: | ---: |
| Joint forward vs reverse | 57/57 | 7.11e-15 | 4.98e-14 | 1e-10 |
| Joint vs sum of separate contractions | 57/57 | 5.33e-15 | 1.43e-14 | 1e-10 |
| Continuous loss vs fresh | 57/57 | 5.82e-9 | 1.01e-7 | 1e-6 |
| Joint loss vs fresh | 56/57 | 6.10e-9 | 1.04e-7 | 1e-6 |

At step 1e-4 in case 14, the base, positive and negative grids contained
91, 91 and 92 samples. The continuous error was 9.74e-10. A fresh joint
comparison lacks corresponding points at that step. Both smaller steps
passed for both losses.

## Work and cost

The [trace test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_rim_motion.rs)
checked the linear and squared branching graphs. Each visited nodes 0
through 5 once forward and once in reverse, with one or three scalar
steps per direction respectively. Continuous evaluation used zero rim
solves. The joint query solved and transposed 348 stations once each.
Neither derivative used probes, rebuilds, seed visits, moment columns
or surface matching.

The table shows median microseconds per gradient on retained inputs.

| A0 input | Capture Jacobian × load | Plate VJP | Separate VJPs | Joint VJP |
| --- | ---: | ---: | ---: | ---: |
| `bool_diff_hole` | 30.027 | 0.164 | 55.797 | 56.499 |
| `shared_tool` | 30.181 | 0.198 | 93.964 | 95.478 |
| `params1_depth1` | 3.507 | 0.185 | 54.670 | 54.393 |
| `params1_depth8` | 4.300 | 0.323 | 53.236 | 52.629 |
| `params1_depth32` | 7.680 | 0.875 | 77.685 | 68.347 |
| `params1_depth64` | 12.345 | 1.443 | 56.538 | 54.394 |
| `params8_depth64` | 141.780 | 1.358 | 55.675 | 54.304 |
| `params32_depth64` | 371.629 | 1.438 | 55.467 | 54.194 |
| `params64_depth64` | 582.946 | 1.430 | 56.625 | 55.279 |

The continuous path was faster on all nine inputs in both runs. At
depth 64, increasing the parameter count from one to 64 took the Capture
median from 12.3 to 583 μs. The recorded plate median stayed near 1.4 μs.
The repeat at 64 parameters gave 615 and 1.39 μs respectively. These
inputs span just one physical translation. The plate path reuses the
recorded supports and returns one weighted gradient, while Capture
synthesizes surface rates and integrates one column per parameter.

For the shared cutter, combining the two VJPs took 1.6% and 2.1% longer
than adding them separately. Both still transpose every rim station.
The apparent 12% saving at depth 32 disappeared on repeat (0.3% slower).
The table retains the first run. Both raw runs are archived. The largest
absolute discrepancy between paired gradients was 1.91e-11 (limit 1e-9).

The [timing driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/6d2b837fa40570b2414e8d943a959eb48f9b44aa/experiments/architecture/plate_reverse.rs)
measures incremental costs in microseconds per returned gradient after
setup. Medians pool three alternating pairs of 15 samples with 12 calls
per sample, using a single worker and an uninstrumented release build.
The Capture column computes and contracts all rows of its Jacobian.
The separate column adds the plate and rim graph gradients.

The ordinary native outputs, work counts and Rust heap measurements
matched the previous checkpoint. The new graph's retained and peak
memory and end-to-end cost still need measurement. Full frozen mesh
positions, replay and mixed mesh losses remain open in A4.

## Reproduction

Run the following from the kernel revision above. Use the pinned archive
manifest for the nine timing inputs, driver, hashes and regression commands.

```sh
cargo test --release --locked -p solidgrad-core --test plate_graph --test rim_motion -- --nocapture --test-threads=1
cargo test --release --locked -p solidgrad-core --features architecture-trace --test trace_rim_motion -- --nocapture
```
