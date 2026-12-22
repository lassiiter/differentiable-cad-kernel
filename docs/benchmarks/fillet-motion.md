# A5 · Recorded motion of an all-edge box fillet

[Kernel ec5df08a](https://github.com/lassiiter/solidgrad/tree/ec5df08a9a444e6f22c42101f0cf156a94c47733)
uses [construction history](fillet-history.md) for the frozen position
derivative of a box rounded on every edge. The opt-in Rust graph shares
[program traversal](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/traversal.rs)
and [scalar differentiation](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/linear.rs)
with the plate examples. The ordinary Python capture still uses the checked
parameter loop. The [evidence archive](https://github.com/lassiiter/solidgrad-benchmarks/tree/4c9e49c4dbc9ff76f69a422cfe6ebcd5ad2e6315/results/architecture/a5-motion-ec5df08a)
includes the failures that motivated a fix to both paths.

## Motion and validity

The [fillet rule](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/fillet_motion.rs)
follows recorded face keys back through rigid placements to the cube.
It propagates three length rates, center velocity, angular velocity and
radius rate. The six planes determine the directions of size changes.

At a patch reference point, start with the velocity of the rotating
box frame. For each tangent wall add its outward normal multiplied by
half the corresponding length rate minus the radius rate. The two ends
of a cylindrical strip contribute opposite axial size changes about
the center. Their midpoint retains the full rigid motion. A spherical
corner follows all three tangent walls. Planes have no radius offset.
Their frozen projection removes in-plane slide and normal spin.

The [solver](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/adjoint.rs) transposes
each dependent constraint into the ten local coordinates. The sum of
absolute coefficients bounds the residual for all component rates in
[−1, 1]. Reject a nonfinite bound or one above 10⁻⁶ before using the
objective. This checks every row once over the whole local space, even
if scalar parameters are shared or the loss is zero.

The [instrumented regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_fillet_history.rs)
compares the two paths on the same side-10 cube of radius 1.5.

| Backward work | Ordinary first | Ordinary cached | Recorded first and repeat |
| --- | ---: | ---: | ---: |
| Wall comparisons | 312 | 0 | 0 |
| Per-parameter seed visits | 3 | 0 | 0 |
| Parameter contractions | 2 | 2 | 0 |
| Dependent checks | 240 | 240 | 120 |
| Program nodes visited in the shared reverse pass | — | — | 2 |

The recorded path used zero derivative probes or rebuilds. One reused
product and one addition were each visited once. Corrupting the length
axis of any one of eight corner rules triggered a refusal at zero load.

## Near contact

For radii 4.99, 4.999 and 4.9999 on a 10-unit cube, the original
[incidence test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/seam.rs) rejected both
width and radius derivatives. At radius 4.99 a vertex on the x = 0
face is 0.02 from the next trim but only about 0.00004008 from an
extension of the neighboring cylinder. That falls inside the 0.0001
incidence tolerance. Adding the unrelated surface introduced a
contradictory equation.

An intact 26-face rounded box already joins four surfaces at each
welded trim. The solver now uses that complete adjacency in both
directions. All three cases recovered. Geometry builds still refuse
4.99999, 4.999999, 5 and 5.0001. The first two are below theoretical
contact and remain a construction limitation.

At 4.9999, adjacent vertices are 0.0002 apart. Generic frozen replay
correctly refused all four perturbed samples within its 0.001 ambiguity
radius. We kept that guard. Fresh meshes matched vertex slots, UV
samples and triangles, allowing an independent central difference at
step 10⁻⁵. Maximum position-rate error was 1.19 × 10⁻¹⁰ across 832
rates. This establishes local position accuracy only. The subsequent
[mesh and replay study](fillet-replay.md) found 84 open edges on this
mesh and corrected the weld. Use that study for closure and reuse.

## Accuracy

The [tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fillet_motion.rs) cover
four fixed boxes, 16 seeded cases, a shared expression with two rotations
at three resolutions, and three near-contact controls including a rotated
one. All 244 parameter directions passed. All 488 edited B-reps replayed
with the same triangle indices and positions within 10⁻⁹ of fresh
captures. The narrow case described above is counted separately.

| Maximum absolute error | Observed upper bound | Limit |
| --- | ---: | ---: |
| 6,344 patch motions vs checked seeds | 1.05 × 10⁻¹² | 10⁻⁹ |
| 110,744 position rates vs checked forward | 8.41 × 10⁻¹⁴ | 10⁻⁹ |
| Weighted derivative vs checked reverse | 1.33 × 10⁻¹³ | 10⁻⁹ |
| Forward and reverse inner products | 4.27 × 10⁻¹⁴ | 10⁻⁹ |
| Rebuilt position differences at 10⁻⁵ | 6.66 × 10⁻⁹ | 10⁻⁷ |
| Rebuilt weighted differences at 10⁻⁵ | 3.10 × 10⁻⁸ | 10⁻⁶ |
| 8,320 rates vs independent uniform scaling, spin and shift | 3.64 × 10⁻¹³ | 10⁻⁹ |

## Paired costs

All ten workloads met the [A0 limits](architecture.md#migration-budgets)
for time in two runs and for heap use in the separate instrumented run.
Each timing in milliseconds is the median of three block medians, with
two warmups and 15 samples per block. The order of the two paths
alternated across pairs. The [cost table](https://github.com/lassiiter/solidgrad-benchmarks/blob/4c9e49c4dbc9ff76f69a422cfe6ebcd5ad2e6315/results/architecture/a5-motion-ec5df08a/budgets.json)
includes the depth and parameter sweeps.

| Box phase | Ordinary | Recorded | Ordinary repeat | Recorded repeat |
| --- | ---: | ---: | ---: | ---: |
| Build | 1.3803 | 1.4834 | 1.4946 | 1.4934 |
| Capture setup | 0.7993 | 0.7017 | 0.8606 | 0.7269 |
| First backward | 0.7099 | 0.5755 | 0.7159 | 0.5393 |
| Cached backward | 0.5674 | 0.5143 | 0.6285 | 0.5546 |

For the fillet, live Rust heap after capture changed from 165,516 to
113,952 bytes. After the first backward it changed from 170,516 to
113,952 bytes. Peak requested bytes fell from 722,404 to 655,856.
All ten recorded workloads returned to baseline after drop. All nine
plate traces matched A4 byte for byte.

These measurements compare the uninstrumented Rust capture with a
recorded position graph. Ordinary capture also clones the final body and
evaluates corner normals. The recorded position graph omits both. The
measurements do not establish equivalent normal support or end-to-end
Python performance.

## Reproduction and limits

Use the [native commands](../../benchmarks/README.md#native-work-and-memory)
with `--recorded-fillet` and `--recorded-mesh`. Run the permanent
regressions from the kernel root.

```bash
cargo test --release --locked -p solidgrad-core --test fillet_motion -- --nocapture --test-threads=1
cargo test --release --locked -p solidgrad-core --lib reject_a_bad_corner
cargo test --release --locked -p solidgrad-core --features architecture-trace --test trace_fillet_history
```

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/4c9e49c4dbc9ff76f69a422cfe6ebcd5ad2e6315/results/architecture/a5-motion-ec5df08a/manifest.json)
pins the timing and contact drivers, exact inputs, checksums, source and
tool versions. Release Rust passed 1,274 with five ignored. Three trace
tests passed separately. Pytest passed 1,146 with 18 skips. Open CASCADE
passed 30 solids, 42 derivative rows and seven STEP round trips including
the two ignored exchange tests. GPU, optional joined-bore tests, two Rust
diagnostics and the long flywheel canary remain unrun.

A5 remains active. This result covers frozen positions on a freshly bound
box fillet. Rank loss, stale replay, equivalent construction orders and
optimizer behavior across events still need an acceptance review.
