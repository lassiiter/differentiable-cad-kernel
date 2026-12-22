# A6 · Weighted inertia of slots in translated stock

At `64872309`, **164 of 164 eligible captures** return a weighted inertia
gradient. The previous build returned 104. All 60 newly supported
gradients agree with the explicit Jacobian to within 7.94 × 10⁻⁹
under the original signed load. The four existing disagreements
remain. The [192 attempts](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/reverse.jsonl.gz) also include
20 failed builds and eight captures rejected by the closure check.
The other 132 outcomes, including those refusals,
match the [parent](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/original.jsonl.gz) exactly.

## Which operand moved?

A cutter and a translated box can be built in either order. The
[reverse graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs)
used to require a direct box as the stock input. Simply accepting a
shifted box would assign its translation the cutter's force whenever
the reverse walk had already visited the Boolean.

The capture now follows the actual stock input through translations
back to the box. For centroidal inertia a common translation leaves
the solid's mass distribution about its center unchanged. The
in-plane force on the stock is therefore the negative of the total
on the cutter. Store it in the cut frame before reversing any tool
rotation. Each stock shift receives that same force. Sliding either
operand vertically while the tool remains through contributes zero.
Changes of stock dimensions still use the stock face loads.

The [permanent test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
covers both node orders and shared motion. The [trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_plate_inertia.rs)
checks the first and cached calls. Each visits the graph in reverse
once and accumulates scalar loads without input columns, numerical
probes or rebuilds. A [separate test](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/refusal.jsonl.gz)
checks a stock rotation, a value-only capture, a blind cut and a
disjoint tool. Each rejected both zero and nonzero loads. A rotation
of the whole part remains supported.

## Physical accuracy

For [eight profiles at two scales](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/study.jsonl.gz) the offset
ranges from zero to 10⁸ radii. Place both operands before cutting or
shift the completed cut. Test six basis loads and one mixed signed
load at 48 segments. Scale length derivatives by radius, keep angles
in degrees, divide by radius to the fifth power, then divide absolute
error by the larger of one and the reference magnitude. The table
counts captures at or above 10⁻⁸.

| Check | New 60 | Previous 104 | Total misses | Peak |
| --- | ---: | ---: | ---: | ---: |
| Signed reverse vs Jacobian | 0 | 4 | 4 | 3.50 × 10⁻⁸ |
| Six reverse components vs Jacobian | 0 | 4 | 4 | 7.15 × 10⁻⁸ |
| Signed reverse vs section quadrature | 8 | 6 | 14 | 8.54 × 10⁻⁸ |
| Six reverse components vs section quadrature | 10 | 8 | 18 | 1.63 × 10⁻⁷ |
| Jacobian vs section quadrature | 10 | 10 | 20 | 1.63 × 10⁻⁷ |

All four signed transpose failures concern the rotation parameter on
71, 87, 103 and 119 at 0.001 mm radius after a 100,000 mm final
translation. On 71 the reverse result is 3.253346811, the Jacobian
gives 3.253346698 and section quadrature gives 3.253346896.
Agreement between two methods can still miss a physical error. All
14 signed quadrature misses occur at that same radius and offset,
including eight cuts placed before construction.

The [independent study](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/study.py) also tests 24 internal
slots with 15 inputs and a tilted final pose. Seed 155 varies stock
size, chained shifts, a shared expression, independent cutter motion
and final placement. Integrate the capsule analytically along its
axis and through the thickness, use 64 Gauss points across it and
differentiate the centered tensor with PyTorch. All 24 passed.
The largest six-component reverse error against quadrature was
7.25 × 10⁻¹³. Stock and tool forces canceled exactly. Stock vertical
position, common horizontal shift and final shift had zero load.

Fresh central edits used normalized steps of 10⁻⁴ and 10⁻⁵. All
720 randomized comparisons kept their layout. Peak signed errors
were 1.97 × 10⁻⁷ and 1.97 × 10⁻⁶. In the original placements,
four of 656 edits failed construction at the larger step and 12
at the smaller one. Of the successful pairs, 51 and zero changed
mesh layout respectively. Continuous signed differences peaked at
0.00321 and 0.0405. Keep these noisy comparisons separate from the
[analytic and quadrature checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/summary.json).

## Cost and regression checks

On the 60 newly supported cases the median first weighted call
took 45.12 µs. Reusing its graph took 0.87 µs per call. Forming
the full four-input Jacobian took 131.78 µs. These timings cover
different outputs and exclude capture. On the 104 prior successes
the median ratio of new to previous time was 0.993 for capture,
0.985 for first reverse and 0.990 for cached reverse. The
[paired runs](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/costs.jsonl.gz) alternated extensions and
retained 11 trials per case after four warmups. Each cached trial
averaged 20 calls.

Across 164 captures, the [native allocator](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/memory.jsonl.gz)
measured median peak additional allocation of 9,232 bytes for the
first reverse call and 1,064 for a cached one. The graph retained
a median 4,872 bytes. A warmed Jacobian peaked at a median 14,088
additional bytes. These are requested heap bytes and exclude
allocator overhead.

The [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/manifest.json) matched 2,344 regression records,
240 split arc motion checks, 337 construction outcomes, 462 STEP
imports, 48 neighbors and 48 additional tools. All prior property
misses remain open. Rust passed 1,312 tests with five ignored and
five extra trace passes. Python passed 1,253 with 18 optional skips.
Both local IDR cases, 96 confirmations, A5 and replay budgets passed.
The [next measurement](slot-centroid.md) isolates the four rotation discrepancies.
