# Architecture acceptance for through-cuts and fillets

**Decision.** All four [A5 checks](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#when-to-resume-feature-expansion)
pass for two recorded Rust examples. Resume feature work at A6.
The scope is fixed-axis through-cuts in a rectangular plate (positions,
volume and first moments) and an all-edge rectangular box fillet
(positions). These are development cases. The independent evaluation
in the [versioned targets](../history/kernel-targets.md#independent-evaluation)
remains open.

[Kernel and tests](https://github.com/lassiiter/solidgrad/tree/7ecee5113f4669ca951866339307e8a3364bdfb6) ·
[Reproduction manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/ed6036a07ec647b856ce84cb1c96b967b19c6944/results/architecture/a5-acceptance-7ecee511/manifest.json) ·
[Measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/ed6036a07ec647b856ce84cb1c96b967b19c6944/results/architecture/a5-acceptance-7ecee511/summary.json)

## 1. Native construction and shared traversal

[RecordedBuild](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/history.rs) binds
each operation's history to the parameter values and entities of one
evaluation. The [rim graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/graph.rs)
and [box graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/fillet_motion.rs)
supply their own geometry, direction checks and transposes. They share
[scalar differentiation](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/linear.rs)
and [node traversal](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/traversal.rs).
They use [recorded rim stations](through-cut-rims.md) and
[generating walls](fillet-history.md) to identify moving geometry.

The [instrumented example](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/examples/architecture_trace.rs)
checked actual node IDs in reverse order on first and cached position
passes and the nine joint plate losses. Across three samples of each
workload, all 87 backward phases had zero local or output probes, rebuilds,
seed visits and surface comparisons. There were no fillet wall searches.
The [branching test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_rim_motion.rs)
checks that two consumers accumulate into their shared cutter before its
pullback. The [fillet test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_fillet_history.rs)
checks a scalar product reused by two operations. The
[positive control](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_work.rs) still
detects a prism's local probe pair and two full builds without retention.

The recorded path is opt-in. Ordinary Python autograd continues to use
Capture, including its existing seeding and split-normal rules. The
through-cut seam restriction reaches ordinary captures. The position
timings below do not establish a speedup for rendering or fitting.

## 2. Independent derivative checks and shared inputs

The [plate tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/mesh_graph.rs)
combine a weighted position loss with four continuous outputs. The
[box tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fillet_motion.rs) include
ten input axes, repeated expressions, pose and near contact. Fresh
plus and minus builds use a step of 10⁻⁵ in the selected direction.
The table gives maximum absolute errors rounded upward.

| Test | Directions | Adjoint identity | Weighted central difference |
| --- | ---: | ---: | ---: |
| Plate at four grid settings | 24 | 1.43 × 10⁻¹⁴ | 5.67 × 10⁻⁹ |
| Box with fillets | 244 | 4.27 × 10⁻¹⁴ | 3.10 × 10⁻⁸ |

The plate control covered 19,024 position velocities. Independent
references include the [circular sections](plate-moments.md) and
[rigid and scaling fields](fillet-motion.md). The [order tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/construction_order.rs)
reproduced all 132 fillet and 54 plate rows from the [order study](construction-order.md).
All 45 nonidentity hole permutations changed triangle indices.

The [M13 regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/tests/m13_soundness_regressions.rs)
applies one unit of vertical translation to all 26 supports, then to
the top plane alone. For meshes of 104, 416 and 1,652 vertices, the
mean-height loss, its negative and their sum returned +1, −1 and 0
within 5.34 × 10⁻¹⁵ on the rigid motion. The plane alone broke tangency.
Forward motion failed on all three grids. Both checked contraction
and projection rejected all nine invalid requests, including all three
where the unchecked result was exactly zero. This complements the
[welded seam cancellation test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_motion.rs)
and the 504 [rank-deficient trim checks](motion-validity.md#rank-loss-at-a-rounded-corner).

## 3. Output validity, replay and optimization

- The [continuous graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/graph/moments.rs)
  needs no tessellation. The [nine comparisons](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/plate_graph.rs)
  with ordinary captures across three resolutions gave identical values
  and rates. The maximum scaled discrepancy against formulas was below
  2.04 × 10⁻¹⁶.
- All 57 seeded edit pairs passed the continuous derivative check.
  [Plate replay](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/graph/mesh.rs)
  accepted 56 pairs. In case 14 at step 10⁻⁴ one edit changed the grid
  from 91 to 92 stations. Replay correctly refused it. A separate
  meridian crossing preserved the topology signature and also failed
  correspondence.
- [Fillet replay](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/fillet_motion/replay.rs)
  checked generators, loops and material samples. The [regressions](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fillet_replay.rs)
  passed 240 edits and 32 near-contact perturbations. Generic replay
  accepted 80 of those 240 edits and refused all 32 near contact.
  The 56 closure checks passed. Radius 5 on a side-10 cube still fails
  construction, before any derivative request.
- The [optimizer](../../python/solidgrad/optim.py) and ordinary captures
  passed 21 [seam](../../tests/optimization/test_bore_events.py),
  [contact](../../tests/optimization/test_fillet_events.py) and
  [layout](../../tests/geometry/test_mesh_layout.py) tests. Restricted
  spin and nonfinite gradients stop before Adam. Invalid trials
  backtrack or restore the accepted variables. An indexed layout check
  alone cannot certify material correspondence. The optimizer uses fresh
  captures and has no general event detector.

## 4. Regression and cost limits

The release suite passed 1,286 Rust tests with five ignored. Three
instrumented tests passed separately. Both ignored STEP tests passed
over seven round trips. Two diagnostics and the long flywheel test
remain unrun. Pytest passed 1,173 with 18 optional joined-bore and GPU
skips. Open CASCADE passed 30 revolved solids and 42 derivative rows.
The [compatibility check](brep-compatibility.md), native traces and
[side-wall controls](construction-order.md) matched the previous
checkpoint byte for byte.

We repeated the native allocation measurements and recomputed the
[predeclared limits](architecture.md#migration-budgets) from both
[paired timing runs](https://github.com/lassiiter/solidgrad-benchmarks/tree/967a1f2c35a2154a4e03907e7ed05f99d2dc1ad0/results/architecture/a5-order-f266e8be).
The runtime code and loaded binary were unchanged. All 49 phase
comparisons in each run and all 30 memory comparisons passed.
All 30 warmed recorded samples returned to baseline after drop.

Times give **ordinary Capture / recorded graph** for the first
position backward in microseconds. Peak bytes give **A0 / recorded**
requested Rust heap, including transient trace storage. The count
is reverse visits per recorded pass.

| Input | Visits | Run 1 (µs) | Run 2 (µs) | Peak bytes |
| --- | ---: | ---: | ---: | ---: |
| bool_diff_hole | 4 | 564.0 / 56.6 | 597.6 / 60.4 | 415,365 / 424,629 |
| shared_tool | 6 | 976.3 / 99.9 | 915.9 / 97.0 | 620,016 / 553,869 |
| params1_depth1 | 5 | 481.1 / 57.1 | 496.9 / 56.2 | 418,440 / 427,712 |
| params1_depth8 | 12 | 476.3 / 57.0 | 479.4 / 56.8 | 440,027 / 449,299 |
| params1_depth32 | 36 | 483.1 / 57.0 | 510.5 / 56.7 | 514,019 / 523,291 |
| params1_depth64 | 68 | 484.6 / 58.0 | 507.7 / 58.1 | 612,675 / 621,947 |
| params8_depth64 | 68 | 664.4 / 58.2 | 655.0 / 57.9 | 612,731 / 621,947 |
| params32_depth64 | 68 | 919.5 / 58.5 | 909.0 / 57.2 | 612,923 / 621,947 |
| params64_depth64 | 68 | 1114.8 / 58.7 | 1150.1 / 57.2 | 613,179 / 621,947 |
| fillet_all | 2 | 617.3 / 521.0 | 650.4 / 510.0 | 722,404 / 655,856 |

Each run uses the median of three alternating block medians with
two warmups and 15 timed samples per block. Build, setup, cached
backward and plate Jacobian limits are checked separately. Joint timing
is exploratory. The ordinary capture also prepares normals. The seven
translation chains vary input count and depth independently while
preserving one physical direction. Their results cannot predict scaling
for many independent shape changes. Peak bytes exclude Python, stacks,
allocator overhead and standalone Jacobian materialization.

## What remains open

Continue the same contract on new operations. The subsequent
[continuous inertia study](inertia-confirmation.md) verified a separate
path for moving slot arcs. Both slot orders still refuse the same 28
of 64 side-wall inputs. General curved cuts, whole-program migration,
GPU behavior and broad production parity remain open.
