# A6 · Wider edits at a transverse slot exit

At [dacdaf15](https://github.com/lassiiter/solidgrad/commit/dacdaf15a82d8600897aee8c7fd3f517aa440f3d)
**72 of 96 edits** can reuse the original sampling instructions for
positions and split normals, up from 40. The other 24 require a new
capture. All 96 edited solids build and have valid continuous derivatives
on the tested inputs. A frozen evaluation answers a local geometry query.
Gradients at the new parameters still require a new capture.

[Summary by program and grid](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/summary.json) ·
[Reproduction and checksums](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/manifest.json) ·
[First refusals and trims](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/trace.jsonl) ·
[Edited results](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/results.jsonl)

## Establishing correspondence

The [junction study](slot-junction.md#wider-edits) varies angle and
translation together while keeping penetration fixed. At 0.0001 mm
penetration the trim can travel much farther than the change in wall
offset. On `junction-30` at 48 segments and −0.000020 mm offset, node
88 on a cap and a cylindrical wall failed the distance check at
0.004479 mm. The whole-arc control failed at node 80 with the same
distance. All 40 distance failures began at boundary nodes.

The [replay check](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff/slot_replay.rs)
runs only on a distance refusal for a retained transverse cut. It
keeps the global 0.001 mm guard. It resolves native keys inside each
build and compares the ordered stock planes, ends of retained stock
intervals, extrusion segments and arc subdivisions. A merged pair
must share authored center and endpoint expressions. The supported
traversal requires a positive extrusion and counterclockwise profile.

A fresh tessellation can veto the match. Check connectivity, face and
corner assignments, vertex and ruling instructions, boundary supports
and all angular sampling decisions. Recompute points from the original
instructions on the edited solid and require each within 10⁻⁸ mm of
its fresh counterpart. Evaluate normals on these points. Captures
without retained history still refuse the larger moves.

| End | Already accepted | Recovered | Changed triangles | Changed B-rep |
| --- | ---: | ---: | ---: | ---: |
| Whole | 24 | 20 | 4 | 0 |
| Split | 16 | 12 | 4 | 16 |

The eight connectivity switches occurred on the 128 grid. The 16
B-rep changes added a short arc face. Reverse edits gave the same
decisions. All 192 endpoint self-checks passed after replay attempts.
The [Rust regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
also exercises captures without history.

An additional [64 posed edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/poses.jsonl)
cover four walls, signed angles, varied dimensions and a final rotation.
55 replayed within 8.64 × 10⁻¹⁵, eight changed topology and one
changed the angular sampling grid with identical triangle indices.
In [neighbor 25](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/neighbors.jsonl) the
first mismatch on wall 11 kept four spans while the upper angle went
from 0.2396845 to 0.1917476 radians. This changed 32 sample records.
The [Python regression](../../tests/geometry/test_slot_moments.py)
requires recapture for both outputs. All 64 fresh STEP solids were
valid, with volume and volume rates within 2.55 × 10⁻¹² of the formulas.

## Accuracy and motion

Errors below divide each component by max(1, absolute reference).
The direct comparison limit is 10⁻⁸. All inputs are development data.

- Across the 72 accepted edits, maximum errors against fresh positions
  and normals were 6.64 × 10⁻¹⁶ and 5.56 × 10⁻¹⁵.
- All 96 fresh meshes were paired with positive area and volume. All
  96 captured STEP files reimported into OCCT as one valid solid each.
  Bounds, opening positions and ten mass properties agreed within
  8.74 × 10⁻¹¹. Continuous values and Jacobians matched analytical
  segment formulas within 2.06 × 10⁻¹² and 1.65 × 10⁻¹².
- [Opening velocities](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/motion.jsonl)
  matched analytical rates within 2.78 × 10⁻¹². Position forward and
  reverse contractions agreed within 1.45 × 10⁻¹². Signed position
  and normal loads added and cancelled within 6.15 × 10⁻¹⁵. Zero loads
  returned zero. Seeding recorded no local probes or fallback parameters.

Central differences at 10⁻⁷ mm or degrees retained layout in all
384 directions. On the original plan, 288 directions were eligible.
Two exceeded 10⁻⁶ position error, with a maximum of 1.12 × 10⁻⁶.
Normal and combined contractions stayed below 4.88 × 10⁻⁸.

Both local and fresh differences exceeded 10⁻⁵ position error in
36/384 directions. The worst errors occurred on the new short face
after recapture. Across those 16 edits, [halving the step](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/steps.jsonl)
from 2 × 10⁻⁷ to 10⁻⁷ to 5 × 10⁻⁸ reduced peak error from 0.00747
to 0.00186 to 0.000464. Five-point error reached 1.50 × 10⁻⁶ at
5 × 10⁻⁸ and increased at smaller steps.

A [64-digit solution](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/midpoint.py)
of the chord area equation checks the first displaced sample of each
new strip, both coordinates and all four parameters. Native rates
agreed within 3.76 × 10⁻⁹. On `junction-30` at +0.000010 mm, the
reference radius derivative of node 16's y coordinate was −1.46364775.
Even at high precision the central estimate at 10⁻⁷ was −1.46636983.
This explains the worst discrepancy. Other stations have only the
finite-difference and consistency checks above.

## Cost and regressions

Each entry is a median across edits. Times use 11 warmed single-worker
samples per edit. Heap is peak requested bytes above the live baseline
in a separate run. Times include the cost of refused evaluations.

| Group | Position µs before → after | Normal µs before → after | Peak bytes for either before → after | Fresh capture µs after |
| --- | ---: | ---: | ---: | ---: |
| 40 retained | 214 → 219 | 249 → 255 | 96,011 → 141,506 | 1,324 |
| 32 recovered | 119 → 1,108 | 115 → 1,162 | 71,808 → 244,412 | 1,136 |
| 8 triangle switches | 138 → 2,332 | 133 → 2,284 | 75,367 → 397,769 | 2,304 |
| 16 topology changes | 121 → 127 | 116 → 122 | 86,840 → 96,183 | 1,523 |

The recovered path costs roughly a fresh capture for each output.
On the previously accepted edits, retaining the recorded build through
evaluation raised median peak heap by 47%. The [subsequent memory
study](slot-replay-memory.md) brought both outputs below the earlier
baseline. These timings are from one shared host. Cached reverse heap was unchanged in every group.

Both [A5 timing runs](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/budgets.json)
passed 49/49 limits and all 30 heap checks passed. Earlier results
matched on 352 slot meshes, 48 tilted controls, 80 junction meshes,
40 posed junctions, 96 confirmation programs and 832 development
rows excluding their timings. These comparisons preserve prior
refusals and diagnostic failures.
