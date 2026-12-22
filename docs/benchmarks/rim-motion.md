# A3 · Local motion of a through-cut rim

[Kernel 5ab78374](https://github.com/lassiiter/solidgrad/tree/5ab78374d8c4c92759f28bcef39f8a0d8944e778)
adds an opt-in Rust rule for station positions on the
[shared cutter](shared-tool-history.md). The [raw comparisons and manifest](https://github.com/lassiiter/solidgrad-benchmarks/tree/5b1695c6f643bf60675a503aef437fae00440c10/results/architecture/a3-rim-5ab78374)
include the one change in sampling. The tests supply local input rates
explicitly. The existing checked parameter loop and Python API are unchanged.

## How a point moves

[RecordedBuild::rim_rules](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion.rs)
looks up the plane and cylindrical wall in the operands of the cut that
created each rim. It uses the final vertex after subsequent cuts. Keep
the plane normal, tool axis, sampling and branch fixed. Let `n` be the
cap normal, `u` the outward radial unit vector, `t` the unit tangent
around the tool axis and `ρ` the measured distance to that axis.
For point velocity `v`, plate translation `p`, tool translation `c`,
radius `r`, radius rate `dr` and spin `ω` in radians per unit input,
solve the following three constraints.

| Witness | Equation |
| --- | --- |
| Plate | n · v = n · p |
| Cylinder | u · v = u · c + (r / ρ) dr |
| Canonical grid or inserted meridian | t · v = t · c on the grid, t · v = t · c + ρ ω on the meridian |

A shared grid and meridian point must satisfy both angular equations.
Since ρ exceeds the weld tolerance, their difference requires zero spin.
The pullback carries this condition separately from the objective weights.
Apply it to the composed motion even if downstream contributions cancel.

Both directions check the support residuals against 1e-8 model units,
guard the radius before normalization and require an absolute determinant
of at least 1 − 1e-10 for the three unit rows. This bound is specific to
the perpendicular through-cut. The [implicit solver](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/implicit.rs)
solves the linearized equations and supplies their transpose.

## Measurements

The [controls](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_motion.rs) compare
four rims with the checked mesh path at (radius, x) = (1.5, 4) and
(1.2, 15) mm, including a reversal of the two placements. Both radius
and position directions ran without seed probes or full fallbacks.
Across 1,312 point comparisons and four weighted contractions the largest
errors were 8.01e-16 and 1.16e-14 respectively, against limits of 1e-9.

Three prescribed rotations and 16 seeded cases vary radius, placement,
spin, plate height offset and axial tool offset. Only the first placement
spins. Each case uses central steps 1e-4, 1e-5 and 1e-6. Each row in
`edits.csv` reports a maximum over the four rims at one step. Velocity
errors are Euclidean norms and scalar errors are absolute.

| Reference | Comparisons | Median row maximum | Worst | Limit |
| --- | ---: | ---: | ---: | ---: |
| Analytic velocity | 18,642 | 1.14e-15 | 3.01e-15 | 1e-10 |
| Local adjoint identity | 228 | 2.91e-15 | 6.88e-15 | 1e-10 |
| Fresh point positions, central difference | 18,276 | 2.17e-10 | 3.12e-9 | 1e-7 |
| Fresh weighted loss, central difference | 224 | 2.64e-10 | 8.84e-9 | 1e-6 |

The first sweep assumed all 57 pairs kept their layout. Case 14 failed
that assumption at 1e-4. The radius 1.6782435675 mm increased past
the [grid threshold](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/canonical_arc.rs)
near 1.6782481201 mm on the negative step. Each rim went from 91 to
92 grid points. The regression verifies the counts and retains the local
checks. It leaves the two central differences blank for that row.
Both smaller steps and all other pairs matched, giving 56/57 comparable
pairs. This is a test of the sampling boundary. Cross-build reuse still
needs its own invalidation checks.

The rule accepted a common translation. Both directions refused nonzero
spin at coincidence, including 1e-14 and canceled weights. Two sub-weld
seam offsets and one coincident tool end returned ambiguous history.
Injected tangent, almost tangent and displaced supports failed even at
zero motion or weight. The [trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_rim_motion.rs)
counted 348 solves and 348 transposes on the original six-node graph,
with two contractions per local pullback and no additional construction,
seed visits or probes. This measures local work only.

The default path reproduced A2 for all 11 native trace workloads,
including the prism control. Relative to A0, median live and peak heap
use each increased by at most 160 bytes. All stayed inside the
[migration budgets](architecture.md#migration-budgets) for memory.
The three geometry and STEP controls matched A2 byte for byte.

## Reproduce

From the kernel root with the release toolchain, run

```sh
cargo test --release --locked -p solidgrad-core --lib rim_motion
cargo test --release --locked -p solidgrad-core --test rim_motion -- --nocapture --test-threads=1
cargo test --release --locked -p solidgrad-core --features architecture-trace --test trace_rim_motion -- --nocapture
```

The manifest lists the full regression and compatibility commands. This
checkpoint covers fixed-axis rim positions. Program parameter propagation,
tilt, surface normals, continuous observations, capture reuse and a shared
reverse traversal remain outside its scope.
