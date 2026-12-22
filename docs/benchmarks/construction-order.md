# A5 · Equivalent construction orders

At [f266e8be](https://github.com/lassiiter/solidgrad/commit/f266e8beeffbe7335878a4d5021e5e4159b03a89),
moving a rigid placement past a box fillet or a slot extrusion preserves
the tested gradients. Changing the order of three independent holes
preserves the tested moments and joint gradients even when triangle
indices change. Each program owns its own capture.

[Measurements and drivers](https://github.com/lassiiter/solidgrad-benchmarks/tree/967a1f2c35a2154a4e03907e7ed05f99d2dc1ad0/results/architecture/a5-order-f266e8be)
include the failing cases before each fix. The
[manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/967a1f2c35a2154a4e03907e7ed05f99d2dc1ad0/results/architecture/a5-order-f266e8be/manifest.json)
records intermediate revisions, input definitions, commands and hashes.

## Fillet before placement

The baseline built all 132 alternatives with the same indexed triangles
as rounding last. The largest vertex displacement was 1.31 × 10⁻¹³ or less.
All 132 failed to bind a derivative. The output was a placement and the
construction record belonged to the earlier fillet.

The [recorded graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/fillet_motion.rs)
now follows rigid placements back to the owner. The original walls keep
their signed identities. Later rotations carry the generating normals
into the final frame, where the graph evaluates the rolling contact.
A scale still stops binding. Replay across programs remains forbidden.

The [order tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/construction_order.rs)
use four fixed boxes, 16 seeded boxes and two poses of a side-10 cube
with radius 4.9999. For each input, compare rounding before rotation
or before translation against rounding last on three grids. All 132
comparisons passed. The table gives absolute maxima rounded upward.

| Quantity | Largest error |
| --- | ---: |
| Position velocity along a mixed direction | 1.15 × 10⁻¹¹ |
| Reverse gradient component | 4.91 × 10⁻¹³ |
| Adjoint identity | 3.34 × 10⁻¹⁶ |
| Velocity against central replay of fresh builds at step 10⁻⁵ | 6.10 × 10⁻⁹ |

A separate test interleaves translation and two rotations that reuse
angles, checking ten individual parameter directions. The
[instrumented backward](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_fillet_history.rs)
on a placed box checked 120 constraint rows and visited all four nodes
in reverse order with zero probes, rebuilds or surface comparisons.

## Independent holes

The same Rust suite permutes three cuts through a 24 × 12 × 6 plate.
Two radii also determine the third by multiplication. One parameter
moves all three centers with opposite signs. Across three inputs,
six orders and three grids, the largest absolute difference from
subtracting the three cylinders analytically was below 1.82 × 10⁻¹²
for volume and first moments and 4.55 × 10⁻¹³ for their Jacobian.

All 45 nonidentity permutations changed indexed triangles. Compare
the mean half squared position norm and the gradient of that loss
combined with a weighted sum of the moments. Their largest change was
below 8.25 × 10⁻¹³. The joint reverse product agreed with the analytical
moment rates and forward position contraction within 2.85 × 10⁻¹⁴.
This checks one symmetric loss. It gives no correspondence for arbitrary
per-vertex weights across different programs.

## Slot placement before extrusion

Placing the sketch first moved the arc directions. The previous
[extrusion rule](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/extrude/arc.rs)
used a numerical probe, preventing analytical moment gradients.
For a fixed axis and a unit radial vector, projecting its rate onto
the tangent gives the signed spin. Use it when both endpoints agree
on spin and radial rate. Changes in included angle still require a
separate trim rule and keep the existing probe path.

The [slot tests](../../tests/geometry/test_slot_moments.py) cover 12
combinations of solid or cut, split or whole arcs and three profiles
with different angles. Both orders passed the analytical moments,
Jacobian and reverse checks with zero local probes and full fallbacks.
Across 24 observations, central differences at 10⁻⁵ degrees gave
maximum absolute errors below 2.50 × 10⁻¹⁰ for position rates and
8.52 × 10⁻¹⁰ for a normal-only reverse product.

We also replayed 56 historical side-wall inputs plus eight positive
clearances with the [comparison harness](../../validation/adocct/bench.py).
Only SolidGrad ran. Counts below are per order out of 64.

| Placement | Passed before | Passed after | Construction refusals before and after |
| --- | ---: | ---: | ---: |
| Place the extruded tool | 36 | 36 | 28 |
| Place the sketch | 0 | 36 | 28 |

The 36 former sketch failures were gradient errors. All 72 accepted
results now pass volume and its four derivatives with maximum scaled
error below 2.50 × 10⁻¹⁵, zero local probes and zero full fallbacks.
Each STEP file reimported as one valid solid. The same 28 case IDs
remain unsupported in both orders, including the eight larger
side-wall crossings. These checks cover volume and validity only.

## Regression and cost checks

All ten [A0 workloads](architecture.md#migration-budgets) passed
both paired timing runs and the Rust heap limits. The largest scaled
difference in the timing driver was below 4.27 × 10⁻¹⁴. For the box
fillet, peak requested bytes fell from 722,404 to 655,856. The first
recorded position reverse pass took 0.52 and 0.51 ms, compared with
0.62 and 0.65 ms on the reference path. The reference also captures
normals. These timings cover position losses.
The uninstrumented grid measures the original A0 workloads. It does
not measure the separate order sweeps. The six native and compatibility
control files matched [the prior checkpoint](motion-validity.md)
byte for byte.
