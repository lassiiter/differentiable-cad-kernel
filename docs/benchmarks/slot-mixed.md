# A6 · Slot exits on straight and circular walls

At [afae0450](https://github.com/lassiiter/solidgrad/commit/afae045057463da71d5a919d6fd829a6cd4343e9)
all 64 regular programs build, export and return continuous derivatives.
The [v1.141 screen](../history/kernel-targets.md#mixed-line-and-arc-side-exits)
also includes 32 exact changes of support. Those remain open.
See the [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/manifest.json), [inputs](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/input.jsonl.gz)
and [summary](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/summary.json). The baseline is `e0931bbf`.

| Exit supports | Programs | Built before → after | Complete property rates before → after |
| --- | ---: | ---: | ---: |
| Two circular | 16 | 16 → 16 | 16 → 16 |
| Straight and circular | 32 | 0 → 32 | 0 → 32 |
| Two straight | 16 | 16 → 16 | 0 → 16 |
| Exact line and arc junction | 32 | 16 → 16 | 0 → 0 |

## Construction and history

At 15° and k = 0.5 the two endpoints on x = 20 mm lie at
y = 7.27585613 and 9.26804837 mm. The straight wall crosses
from a signed gap of −0.12941 to 5.66614 mm. Previously the
clipper required whole straight segments. The [general Boolean
trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/trace.txt.gz) shows 8, 12, 14 or 26 unpaired edges
after sewing, eight mixed programs per failure count.

The [clipper](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs)
now solves a crossing once along the oriented segment and shares
the point between walls and caps. A fully outside arc also needs
an extremum check on its sweep. [History](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/history/slot.rs)
accounts for every original tool wall, including discarded sources.
Against independent directed projections, the largest difference
in retained fractions was 2.03 × 10⁻¹⁵. For a line retained from a
to b, normal loads u and v on its ends give authored endpoint loads
(1 − a)u + (1 − b)v and au + bv. Apply that transpose before
computing rigid torque. Sliding along the line does not contribute
to continuous normal flux.

## Geometry and derivatives

All 128 regular meshes at 48 and 128 segments had paired directed
edges, positive areas and positive volume. OCCT read one valid solid
from each of 256 direct and captured STEP exports. Bounds, opening
coordinates and ten properties agreed within 1.17 × 10⁻¹⁰.
The [reference](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/oracle.py) integrates the cutter width in its
own frame, splitting at changes of support. It differentiates the
section in PyTorch and compares 32 and 64 Gauss nodes. Independent
OCCT cuts and their STEP reimports cover all 24 unique settings.

Errors below use absolute difference divided by max(1, absolute
reference). The direct limit is 10⁻⁸. The largest errors were
2.59 × 10⁻¹² for properties, 4.90 × 10⁻¹³ for their four rates,
4.16 × 10⁻¹³ for the six inertia pullbacks, 8.81 × 10⁻¹⁴ for
signed inertia loads and 5.62 × 10⁻¹⁵ for opening velocities.
[Native traces](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/native.jsonl) show one reverse visit per
program node for the signed inertia loss, zero moment columns,
zero geometry probes and zero rebuilds on the recorded paths.

At each central step all 512 edit pairs retained mesh layout.
Fresh and frozen positions and the signed normal loss agreed
within 5.20 × 10⁻⁸. Continuous finite differences exceeded
10⁻⁶ on 116/512 at 10⁻⁶ mm or degrees and 284/512 at 10⁻⁷.
Maxima were 9.77 × 10⁻⁶ and 1.27 × 10⁻⁴. For two difficult
angle cases the [60-digit semicircle and trapezoid calculation](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/refine.jsonl)
agreed with native rates within 2.68 × 10⁻¹⁴. At −35° a 10⁻⁷°
difference amplifies opposite errors around 4 × 10⁻¹¹ in the two
products of inertia. At 10⁻⁴° the maximum rate discrepancy falls
to 3.57 × 10⁻⁸. This explains those two examples only.

## Changing support

On [48 additional crossings](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/near.jsonl) with new dimensions
and offsets of 0.0002 or 0.02 mm, all 96 endpoints passed STEP,
rate and opening checks. All 192 stale position and normal calls
were refused in both directions combined. The original captures
remained usable.

At the [exact junction](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/events.jsonl), all 16 k = +1 cases
fail construction. The 16 at k = −1 export valid solids but lack
recorded slot history. On both grids they return local shift
velocities and reverse gradients even though ±0.0002 mm changes
layout on both sides. Their adjoint agreement cannot validate
that correspondence. Keep these 32 grids out of solver gradient
claims until validity is enforced independently of the load.

## Cost and prior checks

Median Rust build with history over 11 warmed calls per program.
Peak requested heap is measured separately above the live baseline.
The host was shared with other validation work. Comparisons involving
failures measure different outcomes.

| Group | Before → after in µs | Before → after in bytes |
| --- | ---: | ---: |
| Circular | 98.7 → 111.3 | 77,924 → 78,188 |
| Mixed, formerly failed | 13,137 → 95.0 | 422,367 → 73,183 |
| Straight | 8,047 → 97.9 | 337,331 → 68,586 |
| Junction, built | 8,923 → 9,876 | 352,455 → 352,455 |
| Junction, refused | 14,641 → 14,911 | 430,922 → 430,922 |

All [A5 checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/budgets.json) passed, 49 timing limits twice
and 30 heap limits. [Wider replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/fb7d96b0b9d5b522647ac583a88515ddd79b114d/results/architecture/a6-mixed-afae0450/replay-cost.json) passed
eight heap and 16 timing limits. The ordinary position median
grew 264 bytes to 72,931. Earlier replay and side-exit decisions
were unchanged. See the manifest for hashes, commands and skips.
