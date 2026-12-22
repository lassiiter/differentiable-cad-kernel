# A6 · Tilted slot mesh closure

At `07d2377f`, **all 384 captures are closed**. This includes the local
and placed versions of 48 [original pairs](slot-centroid.md) and 48
additional pairs, each at two resolutions. The change restores
eight previously refused inertia evaluations. The remaining
[rotation error](#motion-after-placement) affects mesh motion on
both builds.

## Finding the split

[Cut 6](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/seams-before.jsonl.gz) at 48 segments had an edge
from node 7 to 8 on cap 0. Wall 8 returned from 131 to 7. Nodes 8
and 131 were copies of the same interior station. Their projected
positions differed by 1.5315 × 10⁻⁸ mm, exceeding the 10⁻⁸ mm
weld threshold. Four such edge pairs were open. Cut 0 had 22
open pairs. The [solid check](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/rails.rs) found mutual
twins with matching endpoints in both placements. Both cylindrical
walls retained eight sketch intervals and 18 half-edges.

The [edge sampler](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/edge_samples.rs)
already emits a common sequence in opposite directions. The
[frozen capture](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/frozen.rs)
inverts and evaluates the surface coordinates independently on
the cap and the wall. Rounding after a large translation separates
those evaluations. It now recognizes an unambiguous original f64
sample on a split opening and pairs its half-edge and ordinal
with the reversed ordinal on the twin. The temporary map ends at
capture. Existing boundary refinement, spatial tolerance and reuse
checks still apply. A larger spatial radius could join distinct
trims. Rebuilding the cylinder at a different density could change
the cap stations.

The [permanent regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
had 24 single-use edges at 48 segments and an X offset of 70 million
mm on `fb6bac07`. It now checks both resolutions, a three-axis
offset, directed uses, Euler characteristic and continuous inertia.

## Matched builds

[Inputs and measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/probes.py) use seed 155 for
24 through cuts and their uncut tools, 156 for signed offsets, and
157 for new stock dimensions, inclinations and offsets. The count
of 12 failures on each original grid hides a change of membership.
Cut 6 closed at 128 on the parent and cut 7 opened.

| Pairs | Segments | Open before | Single-use edges before | After | Identical local and placed layouts after |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original 48 | 48 | 12 | 670 | 0 | 6 |
| Original 48 | 128 | 12 | 1,888 | 0 | 6 |
| Additional 48 | 48 | 2 | 118 | 0 | 28 |
| Additional 48 | 128 | 2 | 316 | 0 | 25 |

[Before](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/baseline.jsonl.gz) and [after](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/candidate.jsonl.gz)
agree on every previously closed pair. Every new mesh has one
reverse use per edge, no duplicate or zero-area triangles, positive
signed volume and Euler characteristic zero for through cuts or
two for prisms. Each pair has the same B-rep signature and the same
edge counts by adjacent face, including four semicircular runs of
24 or 64 edges. Different row counts and triangulations still
require separate captures.

The largest support residual was below 2.16 × 10⁻⁸ mm. Signed mesh volume,
calculated about the first vertex, changed by at most 1.48 × 10⁻⁹
relative to the local mesh. Chord error against the analytic volume
reached 8.86 × 10⁻⁴ at 48 and 1.25 × 10⁻⁴ at 128. Program and capture
STEP bytes matched. All 192 exports at 48 segments were unchanged
and reimported into OpenCASCADE as one valid solid with one shell.
After removing the final translation the peak relative volume
error was 1.07 × 10⁻⁹.

## Continuous gradients

Within every pair the tensor, Jacobian and seven pullbacks were
identical. The largest pullback discrepancy against the transposed
Jacobian was 2.35 × 10⁻¹¹ relative to max(1, absolute reference).
The [192 earlier attempts](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/reverse.jsonl.gz) kept all 164
previous successes and recovered all eight closure refusals. Their
largest signed error against [independent quadrature](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/study.jsonl.gz)
was below 1.03 × 10⁻¹³ using the [existing normalization](slot-stock.md).
Twenty construction failures remain. Placing the operands first
still gives eight signed and ten component errors above 10⁻⁸.

## Motion after placement

The [independent velocity](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/spin.py) rotates the tool about
its center by one degree per unit of angle, tilts the result and
adds the shared X translation. Only that translation moves the
stock corners. The local maximum error was below 3 × 10⁻¹⁶ mm
per degree. After placement the [same 82 captures](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/spin.jsonl.gz)
as on the [parent](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/spin-before.jsonl.gz) exceeded 10⁻⁶.
All passed the mesh motion guard. The peak on 96 cuts fell from
1.073 to 0.02293 mm per degree. The peak on 96 prisms stayed at
0.02361. In 52 failing captures both generators of at least one
wall miss the 10⁻⁹ mm axial check in sketch rim recovery. That
observation leaves 30 other misses to explain.

Same-plan central differences at 10⁻⁴ covered radius, angle,
Y translation and tilt. Placed point velocities differed from
those differences by up to 0.02362 and the combined position
and normal adjoint by up to 0.00289. All placed angle edits
at 0.01 and 0.1 degrees exceeded the correspondence limit.
The [angular motion study](slot-tilted-spin.md) retains these refusals.

## Cost and verification

The [paired timing](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/costs.jsonl.gz) alternates builds
on each placed case with one Rayon thread, four warmups and 11
trials. Median capture time across 48 cuts was 590 → 579 µs at
48 segments and 1,206 → 1,157 µs at 128. First angle velocity
cost 110 → 112 and 185 → 188 µs. The uncut controls took
444 → 444 and 1,069 → 1,043 µs to capture. These single-machine
observations include layout changes on the repaired cases.
The [Rust allocator](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/rails.rs) measured peak logical
capture allocations up to 218,828 and 307,647 bytes on the new
build, respectively.

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/manifest.json) records the binaries,
replay commands and hashes. The [reducer](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/audit.py)
checks the [results](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/summary.json) offline. Rust passed
1,314 tests with five ignored and five additional trace tests.
Python passed 1,253 with 18 skips. OCCT passed 30 revolved cases,
42 rates and seven STEP round trips. The 337 construction outcomes,
462 imports, 240 station checks, 2,344 regression records and
832 development results excluding timings were unchanged. Local
IDR, A5 and replay budgets passed. Downstream image replay and
independent final evaluation remain open.
