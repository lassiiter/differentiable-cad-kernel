# A5 · Construction history for an all-edge box fillet

[Kernel b8292b97](https://github.com/lassiiter/solidgrad/tree/b8292b97f0eca9c4796fc88cdfd7ae1832e940df)
records which box faces, edges and corners generate each patch of the
rounded solid. The [measurements](https://github.com/lassiiter/solidgrad-benchmarks/tree/8c39af72934c6c2ba9fca36cafcc63d2cf8b5a29/results/architecture/a5-history-b8292b97)
cover construction and the existing derivative path. Migration of the
fillet derivative to the shared reverse pass remains open.

## What survives construction

The [planar builder](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-fillet/src/fillet_planar.rs)
and [corner builder](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-fillet/src/trim.rs) record
origins at face creation. Each key belongs to one operation and arena.
The [verifier](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-fillet/src/history.rs) checks the
final shell after pairing half-edges.

| Generated geometry | Recorded inputs and checks |
| --- | --- |
| 6 planes | Original wall, inset loop correspondence and normal |
| 12 cylinders | Edge, ordered endpoints and tangent walls, offset midpoint, axis and meridian |
| 8 spheres | Corner and three walls in trim order, offset center, pole and meridian |
| 24 welded vertices | Original wall and corner, final vertex shared by a plane, two strips and a sphere |

The [program](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/history.rs) returns a
record only for a verified box fillet. A successful cylinder blend retains
its solid and reports unsupported history. A failed construction returns
the build error. Keys from another evaluation fail lookup even when the
parameters match. Tests reject duplicate vertices, swapped strip walls
and a displaced trim.

## Geometry controls

The [regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fillet_history.rs)
uses four fixed and 16 seeded boxes with translation, rotation and size
changes. All 20 matched the ordinary topology signature, 416 frozen
positions, 828 triangles, corner data, attribute indices and face IDs.
For each of 480 trims, independent stock incidence gives three signed
distances. One must be zero and two must be minus the radius. The maximum
absolute error over 1,440 checks was 6.395 × 10⁻¹⁴ against a 10⁻¹⁰ limit.

For a side length of 10, both paths accepted radius 4.9999 with 0.0002
straight length remaining. At 5 and 5.0001 the same construction errors
were returned. The test repeats all three cases after a 23° rotation
about each axis. These are construction results. Motion near contact
needs separate validity tests.

## What backward still does

The [A0 fixture](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fixtures/fillet_all.json)
has width 10 and radius 1.5. At 24 circle and two height segments it has
24 topological vertices and 392 surface UV samples. The existing
[seed rule](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/fillet.rs) checks all six
walls for each of 26 output surfaces and each of two inputs. This bypasses
the general surface comparison counter. The new counter measures 312
wall tests on first backward and zero on cached backward. Each pass
performs two contractions and 240 dependent constraint checks.

The [low-level test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_fillet_history.rs)
changes one sphere radius at a time with zero loss weights. Unchecked
contraction returns zero in every case. Checked contraction rejects all
eight incompatible directions. This exercises the checked primitive
directly. The public backward shortcut for zero weights is separate.
Preserve validity independently of the loss when binding the new rule.

## Cost and regressions

The construction comparison retains the stock and rounded solid and excludes
tessellation. Timings use the median of three alternating pairs of release
runs with 15 samples per block after two warmups. Heap numbers are requested
Rust bytes over the pre-build baseline in three warmed instrumented runs.

| Path | Median ms | Live bytes | Peak bytes | After drop |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 1.4434 | 25,070 | 264,759 | 0 |
| Recorded | 1.5152 | 29,766 | 268,631 | 0 |

The build stayed below its 1.8543 ms allowance. Recording added
4,696 live bytes and 3,872 peak bytes, with no residual after drop.
The [A0 limits](architecture.md#migration-budgets) for capture and
backward still need a complete recorded fillet derivative. All nine
recorded plate traces and the shared-tool construction trace matched
A4. The ordinary native results matched across ten workloads and the
positive probe control after separating the new wall counter.

Release tests passed 1,268 Rust cases with five ignored and 1,146 Python
cases with 18 skips. Three instrumented tests passed separately. Open
CASCADE verified 30 solids, 42 derivative rows and seven STEP round trips,
including both ignored exchange tests. Two diagnostics, the flywheel
canary, optional joined-bore tests and GPU tests remain unrun.

## Reproduction

Run the [native build instructions](../../benchmarks/README.md#native-work-and-memory)
and then run these commands at the kernel root.

```bash
cargo test --release --locked -p solidgrad-core --test fillet_history -- --nocapture --test-threads=1
cargo test --release --locked -p solidgrad-core --features architecture-trace --test trace_fillet_history -- --nocapture
target/release/examples/architecture_trace --fillet-history
```

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/8c39af72934c6c2ba9fca36cafcc63d2cf8b5a29/results/architecture/a5-history-b8292b97/manifest.json)
includes the separate timing driver revision, commands, seeds, versions,
extension digest and file checksums.
