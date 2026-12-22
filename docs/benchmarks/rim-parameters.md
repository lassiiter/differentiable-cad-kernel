# A3 · From program parameters to through-cut rims

[Kernel d636779a](https://github.com/lassiiter/solidgrad/tree/d636779a5944aea06967b19eb0f406c0492b853c)
connects the [implicit intersection rule](rim-motion.md) to a cylinder,
a cube and their placements. The [measurements and manifest](https://github.com/lassiiter/solidgrad-benchmarks/tree/50c76c67bd81f3fbe69822d1c72f029fc6acfafe/results/architecture/a3-bind-d636779a)
cover one local adapter per rim. The default Python and Rust gradient
paths are unchanged.

## What the adapter differentiates

[RecordedBuild::bind_rim](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/parameters.rs)
checks the original wall and cap identities, then uses a private copy
of the parameters that actually produced them. It rejects a rim from a
different evaluation even at identical input values. When a second hole
splits a previously trimmed cap, the adapter follows its retained fragment
back to the original cube. Only the upper cap depends on the cube height.

Tool placement starts at the cylinder origin. A translation adds an
offset. A rotation about global Z rotates the current center and adds
to the material angle. This order matters when the translation comes
first. The plate normal and tool axis remain fixed, both tool ends
must clear the plate and the grid and meridian must retain their roles.
The rule covers rim positions. Other observations have their own domains.

[Scalar linearization](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/linear.rs)
records local partials for constants, parameters, negation, arithmetic
and sine and cosine. Unary functions use dual numbers. A forward sweep
propagates the requested rates. A reverse sweep sums the weighted
contributions at each input using those same partials. The adapter
rejects unsupported expressions along these dependencies and requires
literal zero X and Y rotations. Variable tilt at zero is still unsupported.

## A cancellation failure

The [regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_parameters.rs)
sets the seam angle to `3a − b` degrees at `a = b = 0`. When the seam
and grid meet, their witnesses require zero spin. The first implementation
transposed this constraint into parameter coefficients. Distributing
the degree conversion changed rounding, reversing both decisions below
even with zero objective weights.

| Rates for a and b | Forward spin in radians | Initial reverse check | Corrected check |
| --- | ---: | --- | --- |
| 0.3 and `3 × 0.3` | 0 | Refused | Accepted |
| 0.3 and 0.9 | −1.94e-18 | Accepted | Refused |

The objective still uses its transpose. For variable spin at coincidence,
`contract_checked` separately evaluates the angular rate in forward
order on the small scalar program. It never rebuilds the solid. A full
gradient is available when spin is structurally constant or the seam
is free. The repeated parameter in `a − a` cancels by identity. More
general correlations may require a checked direction.

## Accuracy and work

The [shared-tool controls](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_motion.rs)
again compared 1,312 station velocities and four weighted contractions
against the checked parameter loop. The results were byte-identical to
the [local measurements](rim-motion.md#measurements). Each parameter
JVP also agreed point for point with the independently supplied rates.

| Check | Comparisons | Worst error | Limit |
| --- | ---: | ---: | ---: |
| Analytic velocity over 57 case and step pairs | 18,642 | 3.01e-15 | 1e-10 |
| Adjoint identity | 228 | 6.88e-15 | 1e-10 |
| Central difference of fresh positions | 18,276 | 3.12e-9 | 1e-7 |
| Central difference of fresh weighted loss | 224 | 8.84e-9 | 1e-6 |
| Translated then rotated tool, analytic velocity | 1,750 | 1.47e-15 | 1e-10 |
| Same tool, fresh positions | 1,750 | 1.56e-10 | 1e-7 |
| Same tool, fresh weighted loss | 20 | 1.33e-9 | 1e-6 |

The 19 configurations retained all three step sizes. As before, case
14 at 1e-4 crossed the 91 to 92 point grid boundary. The other 56
pairs admitted a fresh comparison. The additional five-direction case
translated by `x²/4 + sin(b)` before rotating by `a − b` degrees.
It checked position, spin, radius, plate height and a shared parameter
with a central step of 1e-5. Velocity errors are Euclidean distances.
Scalar errors are absolute. The CSV files include every sweep row.

All [seven translation chains](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_rim_motion.rs)
used 200 implicit solves and 200 transposes, with zero derivative
rebuilds, probes, seed visits or surface comparisons. At depths 1, 8,
32 and 64 the scalar work was 2, 16, 64 and 128 steps **per direction**.
At depth 64 it was unchanged for 1, 8, 32 and 64 parameters. This count
excludes allocation and the cost of reading or writing parameter vectors.
The two rims each traverse the same chain. A4 must share that work.

The opt-in history retained 16 additional heap bytes for two parameters
in all three warmed samples. Value-only construction was unchanged and
no measured allocations survived drop. The default A0 native workloads
and the A2 geometry, mesh and STEP controls matched the prior results.
A paired timing comparison of migrated paths remains due at A5.

## Reproduce

```sh
cargo test --release --locked -p solidgrad-core --test rim_motion --test rim_parameters -- --nocapture --test-threads=1
cargo test --release --locked -p solidgrad-core --features architecture-trace --test trace_rim_motion -- --nocapture
```

See the manifest for environment versions, full-suite commands and
artifact hashes. These checks cover independently drilled through-holes
on a fixed branch. Mesh replay, continuous integrals and the combined
graph traversal remain open.
