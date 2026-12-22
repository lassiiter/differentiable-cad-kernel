# A6 · A slot endpoint changes support

At `9281ad39` all 32 [exact line and arc junctions](../history/kernel-targets.md#exact-line-and-arc-junctions)
build and return continuous derivatives. The mesh cannot carry the
same moving samples through the event. Before the fix, 16 failed
construction and the other 16 gave local mesh velocities without
certified trim history. See the [summary](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/summary.json)
and [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/manifest.json) for the comparison with
`1877bd46`, commands, versions, input hashes and skips.

## When the opening ends at a vertex

The [profile clipper](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs)
already verifies tangent normals and a convex traversal. It now checks
a candidate vertex against the stock plane and the corresponding
analytic circle root. Both the straight edge's projected advance and
the circle's half chord must exceed the clearance. The distance
bound accounts for coordinate scale and root conditioning, capped at
10⁻⁹ mm. A small gap alone does not establish incidence.

Register the crossing once at the start of the next segment.
Classify each side using the direction of travel. Exclude that root
from the circle's interior so wrapping an angle cannot generate a
tiny extra face. [Native records](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/native.jsonl.gz) account
for all retained and discarded walls. Directed fraction errors were
at most 2.34 × 10⁻¹⁵ over the 96 programs including regular controls.
The [two-endpoint regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad/tests/tangent_opening.rs)
also covers a rounded rectangle. Its through-cut now has two verified
roots at y = 5.5 and 9.5 mm and three discarded walls. The earlier
test assumed that this construction was excluded. The blind-pocket
exclusion remains.

## Which outputs can move

The signed flux of a vanishing strip tends to zero. Differentiating
the ten continuous properties still uses the original surface
motions. On 48 and 128 segment meshes, all 64 exact captures were
paired with positive areas and volume. All 128 direct and captured
STEP files reimported in OCCT as one valid solid. Against [independent
section integrals](slot-mixed.md#geometry-and-derivatives), maximum
errors scaled by max(1, absolute reference) were 5.87 × 10⁻¹² for
values, 1.13 × 10⁻¹³ for four rates per property, 1.12 × 10⁻¹³
for individual inertia pullbacks and 3.72 × 10⁻¹⁴ for signed loads.
STEP bounds, opening and properties agreed within 8.74 × 10⁻¹¹.
The shared pullback visited each node once with zero moment columns.
Traces show no derivative rebuilds, local probes or face matching.

For [512 one-sided checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/limits.jsonl.gz), extrapolate
fresh native Jacobians from distances h through 4h using weights
4, −6, 4, −1. Use h = 0.0002 mm or 0.002° on each side separately.
The limiting Jacobians and signed losses agreed with the reference
within 1.21 × 10⁻¹². Differencing the values with a one-sided quartic
instead produced a maximum of 1.01 × 10⁻⁷. Of 512 differences, 140
exceeded 10⁻⁸ and none exceeded 10⁻⁶. Another [128 programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/additional.jsonl.gz)
with new dimensions, both placements and both partitions passed
continuous, STEP and refusal checks. The 64 regular controls on
both grids and 48 prior crossings reproduced the previous results.

The [motion guard](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs) checks
inputs to the affected cut before a mesh derivative, including
normal and zero loads. A separate post-cut pose can still supply a
directional derivative. The guard conservatively rejects every
parameter used in the cut, including any combination that might
preserve the junction. Both capture modes reject nontrivial edits
to or from the event. With ±0.0002 mm shifts, 128 of 256 comparisons
had identical connectivity. All [1,024 stale calls](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/motion-after.jsonl.gz)
for positions and normals in both directions failed safely. Replays
at the original point succeeded. [Adam tests](../../tests/geometry/test_slot_moments.py)
cover refusal before the first loss and restoring the proposed step
and auxiliary variable with loss-based rejection disabled.

## Short strips remain unresolved

The [offset study](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/band.jsonl.gz) includes 64 programs per
absolute shift using both signs on each of the 32 exact programs.
At 10⁻⁴, 10⁻⁵ and 2 × 10⁻⁶ mm all 192 build and return rates.
The [later short-strip repair](slot-strips.md) recovers 128 of the
192 unresolved cases below. At `9281ad39` and displacements of
5 × 10⁻⁷, 10⁻⁸ and 10⁻¹⁰ mm, 96 near k = +1 fail construction.
All 96 near k = −1 build through general sewing and retain valid
STEP but lack certified history and continuous rates.

In the [first implementation](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/pilot-clearance.jsonl.gz),
the latter 96 still returned mesh motion. A nearest-root comparison
against independent shift rates exceeded 10⁻⁸ in 32 cases and reached
9.10 × 10⁻⁷. The final builder marks a failed transverse trim proof
as incomplete lineage even after successful sewing. The [final
checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/clearance.jsonl.gz) preserve the solids and refuse
those derivatives and edits. No global tolerance changed.

## Resource checks

Median build with history, measured in µs over per-program medians
of 11 warmed calls. The [previous run](slot-mixed.md#cost-and-prior-checks)
and this one shared the host with other checks. The positive junction
comparison starts from a failed build.

| Group | Before → after in µs | Peak requested bytes before → after |
| --- | ---: | ---: |
| Exact k = +1 | 14,911 → 95.4 | 430,922 → 73,271 |
| Exact k = −1 | 9,876 → 91.4 | 352,455 → 68,674 |
| Mixed | 95.0 → 106.3 | 73,183 → 73,271 |
| Circular | 111.3 → 115.8 | 78,188 → 78,276 |
| Straight | 97.9 → 96.4 | 68,586 → 68,674 |

Candidate slots now check construction history even on captures
without retained operands. The [wider replay limits](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/replay-cost.json)
and [A5 limits](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/budgets.json) passed. Two runs concurrent
with compilation exceeded a separate 10 ms linear-pattern timing
assertion at 18.28 and 16.88 ms. The [ten repeats](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/timing.json)
after compilation had a 0.174 ms median and passed, as did the
subsequent full suite. The original timing threshold remains.
