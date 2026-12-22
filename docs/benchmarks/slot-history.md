# A6 · Recorded face ownership for slot inertia

At [81008313](https://github.com/lassiiter/solidgrad/commit/81008313e77db27f23104c14e5e76a1360d5ae99), the
inertia derivative uses the stock and cutter face keys recorded
during construction of an enclosed tangent slot. On 112 cuts
the derivative no longer searches either operand for matching
surfaces. It still computes one column per active parameter.

[Measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/6b48e643f5ebf33846e5d9335e2df2afb14909dc/results/architecture/a6-slot-81008313/summary.json) · [Commands and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/6b48e643f5ebf33846e5d9335e2df2afb14909dc/results/architecture/a6-slot-81008313/manifest.json)
· [Regression tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)

## Which face moved?

A slot cut through stock retains the stock caps and side walls.
Each inner wall comes from a tool face with its boundary orientation
reversed. Its surface keeps the original parameterization, so its
velocity is copied with the original sign. A split circular end has
two walls on the same cylinder. An axis and a radius alone cannot
tell them apart.

The [profile walk](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent.rs)
records the generating tool face each time it appends a surface.
Stock surfaces keep their original indices. Recording commits only
after the complete contour has been assembled. This avoids carrying
a failed candidate into another construction path.

The [history verifier](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/history/slot.rs)
uses those indices to bind each output face to exactly one source.
It checks each copied frame once, checks the orientation and arc
subdivision, and walks the lower and upper rails. The lower rail
traverses the source backwards. Each station, including the one
borrowed from the next wall, must agree with the translated source
point. The opposite half-edges must belong to the correct cap loops.
Neither end cap of the cutter supplies an output face.

Use `Program::build_with_history` and
[RecordedBuild::slot](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/history.rs)
to inspect a cut. Resolve each source with `input` on that build.
Tests exercise tilted operands, shared stock and tool parameters,
edits, stale keys, disjoint operands and near tangency. A slot
does not qualify as a two-rim cylindrical bore.

Retained captures request history for candidate slots. Value-only
captures can omit it. The [inertia Jacobian](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs)
rejects a failed record for a candidate and validates motions
independently of the downstream loss. The mesh and four-component
moment derivatives still use their existing paths.

## Work and memory

The [native replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/6b48e643f5ebf33846e5d9335e2df2afb14909dc/results/architecture/a6-slot-81008313/after.jsonl) uses the [same inputs](https://github.com/lassiiter/solidgrad-benchmarks/blob/6b48e643f5ebf33846e5d9335e2df2afb14909dc/results/architecture/a6-slot-81008313/inputs.py)
as the [baseline](https://github.com/lassiiter/solidgrad-benchmarks/blob/6b48e643f5ebf33846e5d9335e2df2afb14909dc/results/architecture/a6-slot-81008313/before.jsonl) at `84294e09`. It covers the 208
original symmetric programs and eight more unequal-radius cuts.
All 216 tensors and Jacobians matched the baseline exactly at
48 segments. Each capture used one build. Differentiation used
zero numerical probes or rebuilds.

| Case | Inputs | Previous comparisons | Current comparisons | Direct transfers | Extra Rust heap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cut with whole arcs | 56 | 480 | 0 | 40 | 480 B |
| Cut with split arcs | 56 | 672 | 0 | 48 | 576 B |
| Uncut prism | 104 | 0 | 0 | 0 | 0 B |

Counts are per Jacobian. A whole-arc cut has ten faces and a
split-arc cut has twelve. Four active columns reach the difference,
including on the tilted examples where another parameter rotates
the final solid. Each transfer directly reads one source. The
comparison counter measures the previous search in differentiation.
The one-time checks during construction are separate. The heap
increase was identical for live capture and peak requested Rust
allocation on each input. The measurements exclude stack, allocator
overhead and Python.

## Numerical checks

- Every [Python replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/6b48e643f5ebf33846e5d9335e2df2afb14909dc/results/architecture/a6-slot-81008313/measure.jsonl) reproduced the previous
  [inertia study](plate-inertia.md) exactly apart from timing. All
  832 evaluations passed the 10⁻⁸ scaled limit for values, Jacobians
  and signed reverse contractions across two resolutions and both
  capture modes. Replaying the 208 baseline rows and 252 additional
  checks reproduced both files byte for byte. This covers 224 STEP
  imports, the 59 small-step discrepancies, two refusals at large
  offsets and the half-turn ambiguity in local fits.
- [Clearance checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/6b48e643f5ebf33846e5d9335e2df2afb14909dc/results/architecture/a6-slot-81008313/wall.jsonl) covered 64 inputs in both
  construction orders. The same 72 cuts succeeded and 56 failed to
  build. The smallest accepted gap was 1.01 × 10⁻⁸. Positive gaps of
  10⁻⁸ and 5 × 10⁻⁹ were refused along with contact and crossings.
  The maximum scaled errors for accepted cuts were 1.14 × 10⁻¹²
  for values and 1.23 × 10⁻¹³ for rates. The original STEP and
  volume comparison produced the same 128 rows as before.

At 48 segments the median Python forward time across 104 cut inputs
was 792 µs with a fresh capture and 82 µs with a retained one.
The first retained weighted backward took 271 µs. The earlier run
measured 777, 84 and 294 µs respectively. These runs were
unpaired. The transfer counts establish how much search work was
removed. The timings do not establish a speedup.

## Reproduction and remaining work

Run this from the benchmark repository at `6b48e643` to recompute
the summary from the published rows. The manifest gives the commands
for rebuilding and collecting measurements at both kernel revisions.

```bash
python results/architecture/a6-slot-81008313/audit.py
```

Both runs met all 49 [timing limits](architecture.md#migration-budgets)
on the original through-cut and fillet workloads. All 30 heap limits
passed. The three native trace files were byte-identical to the
[A5 acceptance run](architecture-acceptance.md).

The release suites passed 1,289 Rust and 1,188 Python tests. Four
instrumented tests passed separately. Of five ignored Rust tests, the
two STEP tests passed across seven exchanges. Two diagnostics and the
flywheel canary remain unrun. Python skipped 18 optional joined-bore
or GPU cases. OCCT passed 30 revolved solids and 42 derivative checks.
The workspace check and Clippy on the affected libraries and two
integration tests completed with warnings. Running Clippy on all
tests of those crates also reached the existing approximate constant
in [the sphere test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/trim.rs)
and failed there.

The [next checkpoint](inertia-reverse.md) sends all six inertia
weights through the shared reverse traversal once. It retains the
full analytical Jacobian as a development reference.
