# A6 · Peak memory during slot replay

At [7444ec77](https://github.com/lassiiter/solidgrad/commit/7444ec770127963531f82a456976be75d9b12955),
median peak heap on the 40 ordinary slot edits fell **49% for positions
and 43% for split normals**. All 96 replay decisions and 64 additional
posed results matched the [previous study](slot-replay.md). The
32 wider recoveries still need a fresh tessellation to verify correspondence.

[Summary](https://github.com/lassiiter/solidgrad-benchmarks/blob/ca40e2b4d80a3118a13250c0976484f403320120/results/architecture/a6-memory-7444ec77/summary.json) · [Reproduction and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/ca40e2b4d80a3118a13250c0976484f403320120/results/architecture/a6-memory-7444ec77/manifest.json) ·
[Allocator snapshots](https://github.com/lassiiter/solidgrad-benchmarks/blob/ca40e2b4d80a3118a13250c0976484f403320120/results/architecture/a6-memory-7444ec77/new-profile.jsonl) · [Timing and memory checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/ca40e2b4d80a3118a13250c0976484f403320120/results/architecture/a6-memory-7444ec77/audit.py)

## Which allocations overlapped

The [old evaluator](https://github.com/lassiiter/solidgrad/blob/70b1cf6951c91ee3a0bbfa796f3adf680eca35d9/crates/solidgrad-core/src/diff.rs#L372)
held every input and intermediate solid in the edited build until
the output was ready. On the 40 ordinary successes, median live
heap was 72,283 bytes immediately before matching the mesh.
The peak occurred while matching and evaluating the points.

1. Resolve scoped keys while the operands are available. Preserve
   ordered face sources, stock interval ends, subdivision counts
   and any merged arc indices. Keep the output solid and release
   the rest of the edited build. Live heap before matching fell to
   23,384 bytes. A distance refusal still requires [checking both
   traversals and the original stations](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff/slot_replay.rs).
   Ordinary calls without history now borrow the output B-rep and
   avoid cloning it.
2. After resolving all faces, [release the temporary anchor lists](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/frozen.rs)
   before allocating the vertex grid and output mesh. This helps
   the denser ordinary meshes. The recovered edits peak during
   the fresh tessellation, after the first evaluation has returned.

## Measurements

Median peak requested bytes above the live baseline. Separate runs
measured complete calls and individual phases. All peaks agreed
per edit and output, and live bytes returned to baseline after
dropping each result. The intermediate column uses the new core
with the original tessellator.

| Cases | Previous, either | Intermediate, either | Final positions | Final normals |
| --- | ---: | ---: | ---: | ---: |
| 40 ordinary successes | 141,506 | 103,328.5 | 72,667 | 80,720 |
| 32 recovered | 244,412 | 178,423 | 178,423 | 178,423 |
| 8 changed meshes | 397,768.5 | 343,957.5 | 343,957.5 | 343,957.5 |
| 16 changed B-reps | 96,183 | 91,927 | 91,927 | 91,927 |

Both ordinary outputs are below the earlier 96,011-byte baseline.
All eight [heap limits](../history/kernel-targets.md#slot-replay-cost) passed.

Each time in µs is the median across cases of 11 warmed calls per
case. Runs alternated which revision went first in each block of six
edits, then reversed that order. All 16 timing checks passed. On
ordinary successes the second run's normal evaluation rose by 8.7%.
The measurements support a memory reduction. Timing varies on this
shared CPU.

| Cases | Positions, run 1 | Positions, run 2 | Normals, run 1 | Normals, run 2 |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 240 → 244 | 239 → 242 | 286 → 286 | 266 → 289 |
| Recovered | 1,078 → 1,038 | 1,111 → 1,059 | 1,116 → 1,084 | 1,183 → 1,098 |
| Changed mesh | 2,159 → 2,159 | 2,368 → 2,257 | 2,158 → 2,134 | 2,313 → 2,210 |
| Changed B-rep | 126 → 127 | 126 → 128 | 122 → 122 | 120 → 124 |

## Safety and coverage

- Each position or normal call built one edited solid. The
  [trace test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_slot_wall.rs)
  checks both outputs and rollback. The 40 ordinary successes and
  16 topology refusals did no fresh tessellation. Each of the other
  40 required one. The 64 additional poses retained 55 successes,
  eight changed topologies and one angular grid refusal.
- Positions, normals, analytical checks, signed loads, cancellation,
  STEP and finite-difference measurements matched the previous files
  byte for byte, including the short-face discrepancies. The same
  24 of 96 wider edits still require a new capture.
- [Rigid translations](https://github.com/lassiiter/solidgrad-benchmarks/blob/ca40e2b4d80a3118a13250c0976484f403320120/results/architecture/a6-memory-7444ec77/rigid.jsonl) used four random poses
  and two grids on each of eight shapes including a bored plate
  and a filleted box. All 64 retained and 64 value-only results
  agreed with the translation within 3.45 × 10⁻¹⁵ mm per component.
  Normal changes stayed below 3.11 × 10⁻¹⁵. For retained captures
  median peak fell from 40,685.5 to 36,975 bytes for either output,
  with 32 lower and 32 unchanged. This tests translation only.
- The earlier 352 slot meshes, 48 tilted controls, 80 junction
  meshes, 40 posed junctions and 96 confirmation cases matched.
  The 832 development rows matched excluding timings. All 30 A5
  heap checks and both sets of 49 [time limits](https://github.com/lassiiter/solidgrad-benchmarks/blob/ca40e2b4d80a3118a13250c0976484f403320120/results/architecture/a6-memory-7444ec77/budgets.json)
  passed.
