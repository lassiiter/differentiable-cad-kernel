# A6 · A shared reverse pass for continuous inertia

At [9d742691](https://github.com/lassiiter/solidgrad/commit/9d742691a757be193b09554dec6aab77475bbf7e),
a single scalar loss on all six centroidal inertia entries can use one
reverse visit per reached CAD operation. On the centered slot the
[trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_plate_inertia.rs)
visits difference, box, translation, rotation and extrusion once each.
The [previous path](slot-history.md) visits 13 active node and parameter
pairs and computes four columns. Both paths remain available.

[Measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/summary.json) · [Reproduction manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/manifest.json)
· [Python regressions](../../tests/geometry/test_plate_inertia.py)

## Usage and limits

Using the [slot model](plate-inertia.md#usage), request the shared
pass for an individual weighted loss.

```python
weights = t.new_tensor([0.3, -0.7, 0.4, -0.2, 0.8, -0.5])
y = p.plate_inertia(t, circle_segments=48, pre_captured=cap, shared_reverse=True)
gradient, = torch.autograd.grad(weights @ y, t)
```

The default computes and caches the full analytical Jacobian. The
opt-in path caches a graph on the retained capture and applies it
to each new loss. A direct Rust or Python capture also exposes
`plate_inertia_pullback(weights)`. The gradient is first order.
The PyTorch binding transfers a six-element load to the CPU.

The shared rule accepts a fixed XY sketch, convex line-and-arc
profile, compatible endpoint motion and perpendicular extrusion.
A cut requires unplaced rectangular stock, a positive-depth tool,
in-plane Euler rotation and certified through clearance. The
tool may translate. The whole result can translate and rotate
with Euler angles. A standalone prism also supports negative
depth. Other frames, arbitrary-axis rotation nodes, changing
arc sweeps, partial cuts and general solids are outside this rule.
Unsupported motion raises an error even for a zero loss. No
numerical or Jacobian fallback runs in this path.

## From weights to design variables

1. The [section integrator](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/trimmed/inertia.rs)
   reuses the same rails and orientation checks as the value computation.
   For a straight edge, normal speed is linear between endpoints.
   An arc needs center velocity and radius rate. Integrating these
   local coefficients against centered position products gives the
   linear map from wall motion to the tensor. The centroid rate
   multiplies a vanishing centered first moment. Height contributes
   separately through the axial second moment. A common tilt rotates
   the complete tensor.
2. The [reverse traversal](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs)
   contracts those maps with the weights. At a cut, recorded face
   identities separate stock dimensions from tool loads. Reversing a
   line around a hole swaps the endpoint loads. Rotations return
   moments to the angle inputs and rotate the forces back into the
   preceding frame. The [Euler columns](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rotation.rs)
   are shared with the box fillet. Global translation contributes zero.
3. The [sketch binding](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia/profile.rs)
   checks the native wall order, point identities, cap elevations and
   arc frames. Before applying a loss, two scalar constraint checks per
   arc verify equal radius rates and equal angular rates at its ends.
   They act on all authored input directions, including shared expressions.
   This first-use cost depends on the scalar graph and the number of arcs.
   Later calls reuse the checks. Each loss accumulates all paths through
   one [scalar transpose](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/linear.rs).

## Development evidence

- The [native replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/reverse.jsonl) covered 104 prisms, 104 cuts
  and eight tilted unequal-radius cuts. Each first and repeated pass
  visited every reached node once in reverse order. Neither used
  seeding columns, surface searches, probes or rebuilds. Maximum scaled
  error relative to the analytical columns was 7.79 × 10⁻¹³ for the six
  unit loads and 3.18 × 10⁻¹³ for the signed load.
- The [Python replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/measure.jsonl) used the same 208 symmetric
  programs at 48 and 128 segments, with fresh and retained captures.
  All 832 evaluations passed the independent tensor, Jacobian, signed
  derivative and adjoint checks. The limit is 10⁻⁸ per component after
  division by the larger of one and the reference magnitude.
- [Final pose checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/pose.jsonl) used one fixed shape in four
  variants at six rotations, including ±90° middle angles. The largest
  scaled rate error against the independently rotated tensor was
  2.14 × 10⁻¹³. This agreement does not imply the Euler parameters
  are identifiable at singular orientations.
- [Clearance checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/wall.jsonl) kept 72 accepted cuts and 56
  construction failures across two operation orders. The maximum scaled
  rate error on accepted cuts was 2.28 × 10⁻¹³.
- [Fresh differences and recovery](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/reverse-checks.jsonl) retained
  all 208 passes at steps 10⁻³ and 10⁻⁴ and the 59 discrepancies above
  10⁻⁶ at step 10⁻⁵. Two prisms at displacement 10⁸ still failed section
  certification. In the 16 synthetic fits, adding inertia again raised
  the rank from two to four and recovered the parameters modulo 180°.

## Cost

The [paired CPU test](https://github.com/lassiiter/solidgrad-benchmarks/blob/4b0593528e47f82a8d9579b9afb1a06f6daa3427/results/architecture/a6-reverse-9d742691/scale.py) keeps one slot fixed while
increasing redundant radius parameters and adding tool translations.
Each row reports median microseconds over 30 alternating pairs after
two warmups on one worker. Both methods used the same release extension.
Timing starts after forward evaluation, with a fresh retained capture
per method. The first call includes binding or Jacobian construction.
A second loss reuses that work. The results include Python and PyTorch.

| Parameters | Extra translations | First, columns | First, shared | Repeat, columns | Repeat, shared |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 130.5 | 102.4 | 35.9 | 32.1 |
| 4 | 0 | 223.7 | 106.3 | 41.1 | 32.2 |
| 16 | 0 | 427.9 | 115.5 | 46.7 | 34.2 |
| 64 | 0 | 1475.9 | 147.5 | 55.9 | 39.0 |
| 1 | 16 | 142.6 | 114.4 | 38.4 | 34.2 |
| 1 | 64 | 161.1 | 135.6 | 39.2 | 35.5 |
| 4 | 64 | 338.3 | 141.7 | 46.2 | 37.3 |
| 16 | 64 | 722.2 | 146.8 | 47.7 | 38.7 |
| 64 | 64 | 2859.3 | 173.3 | 54.1 | 43.8 |

For 64 parameters and 64 extra translations, the first backward was
16.5 times faster in this test. The default can reuse all 64 rows on
the next call, narrowing the difference. The new path visited 69 CAD
operations once each. The reference made 4,352 active parameter and
node visits. This does not measure the cost of a general CAD assembly.

Separate instrumented runs measured peak requested Rust heap above
the live capture. On that largest input, the reference tensor and
Jacobian phase used 199,184 bytes and the first weighted pullback
used 49,904 bytes. The latter retained 40,504 additional bytes
including the returned gradient and trace storage. On the 216
development inputs the median peak was 18,448 bytes for both.
Stack and Python memory are excluded.

## Verification and next evaluation

Both runs passed all 49 original timing checks and the 30 heap
checks passed. The native traces for the original through-cuts and
fillets matched [A5](architecture-acceptance.md) byte for byte.
The release suites passed 1,289 Rust and 1,205 Python tests. Four
instrumented tests passed separately. Of five ignored Rust tests,
the two STEP tests passed on seven exchanges. Two diagnostics and
the flywheel canary remain unrun. Python skipped 18 optional GPU
or joined-bore tests. The workspace check and scoped Clippy completed
with existing warnings. The broader sphere test lint described in
[slot history](slot-history.md) remains outside the scoped check.

The original 208 baseline and 252 additional rows, including 224 STEP
imports, reproduced the prior files. OCCT passed 30 revolved solids
and 42 derivative checks. Run the following from the benchmark
repository at `4b059352` to check the archived reverse results.

```bash
python results/architecture/a6-reverse-9d742691/audit.py
```

The development method is fixed at `9d742691` for the
[reserved slot evaluation](../history/kernel-targets.md#continuous-centroidal-inertia).
No reserved placements were generated in this study. The subsequent
[confirmation](inertia-confirmation.md) passed all 96 programs.
