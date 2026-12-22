# A6 · A slot opening through one side

At [8386d5c2](https://github.com/lassiiter/solidgrad/commit/8386d5c25acb488baccdf875a9e10d33c0861d63)
all **48 previously rejected transverse exits** build as exact solids.
All 88 enclosed controls still build. The same 40 near-contact cases
remain uncertified. A further test at an arc junction found 12
construction failures, detailed below.

[Summary](https://github.com/lassiiter/solidgrad-benchmarks/blob/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2/summary.json) ·
[Replay, versions and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2/manifest.json) ·
[All measurements](https://github.com/lassiiter/solidgrad-benchmarks/tree/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2)

## How the cap stays paired

The [old splitter](slot-wall.md) cut different lengths out of the cap
and the side. The [profile builder](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs)
now solves the circle and plane intersections once, checks each root
against the directed arc, and uses the retained perimeter on both caps
and all walls. The opening splits a stock face into two strips. One
tool arc can also contribute two strips. [Construction history](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/history/slot.rs)
keeps a source face, output face and directed interval per strip.
Reverse accumulation adds the contributions sharing a support.

Each cell counts successful builds over attempts. Each order uses both
ways to draw an end. Original cases cover radii 1 and 2 mm at 0°.
Rotations use radius 1 mm at ±5° and ±25°. Span is 6 mm.

| Penetration | Placement | Original whole | Original split | Rotated whole | Rotated split |
| --- | --- | ---: | ---: | ---: | ---: |
| 0.0001 mm | Tool | 2/2 | 2/2 | 4/4 | 4/4 |
| 0.0001 mm | Sketch | 2/2 | 2/2 | 4/4 | 4/4 |
| 0.1 mm | Tool | 2/2 | 2/2 | 4/4 | 4/4 |
| 0.1 mm | Sketch | 2/2 | 2/2 | 4/4 | 4/4 |

All 136 solids had reciprocal half edges. All 272 meshes at 48 and 128
segments had oppositely paired triangle edges, positive volume and
nonzero triangle areas. The two stock intervals agreed with the
analytic opening to 6.22 × 10⁻¹⁴ mm. For the 96 crossing and 64 enclosed
evaluations with independent controls, all 320 direct and captured STEP
exports reimported through OCCT as one valid solid. The largest scaled
errors for bounds, opening coordinates and ten mass properties were
5.33 × 10⁻¹⁶, 1.01 × 10⁻¹⁴ and 1.46 × 10⁻¹⁰ respectively.

## Derivatives and fresh edits

Scale each entry by max(1, absolute reference). Against the [segment
formulas](slot-wall.md#reference-for-the-repair), the maximum errors
were 4.55 × 10⁻¹² for values and 4.46 × 10⁻¹² for the four columns of
the Jacobian. Inertia reverse rows and a signed loss agreed within
4.46 × 10⁻¹² and 1.25 × 10⁻¹³. Aperture velocity and the position
adjoint identity agreed within 4.55 × 10⁻¹² and 1.31 × 10⁻¹⁴.
The [native trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_slot_wall.rs)
and full replay recorded no derivative rebuilds, numerical probes
or surface searches. The shared inertia pass visited each graph node
once without forming moment columns.

For each crossing and grid, edit radius, span, angle and shift in
both directions. All 1,536 rebuilds preserved layout. Each cell below
gives the count above 10⁻⁶ out of 384 central differences and the
maximum error. Steps are in mm or degrees. The normal check uses a
signed loss on frozen corner normals.

| Quantity | Step 10⁻⁶ | Step 10⁻⁷ |
| --- | ---: | ---: |
| Fresh positions | 144 · 5.64 × 10⁻⁵ | 0 · 7.06 × 10⁻⁷ |
| Frozen positions | 144 · 5.64 × 10⁻⁵ | 0 · 7.06 × 10⁻⁷ |
| Frozen normals | 60 · 5.97 × 10⁻⁶ | 0 · 6.54 × 10⁻⁸ |
| Continuous properties | 168 · 1.29 × 10⁻⁴ | 262 · 1.17 × 10⁻³ |

The smaller step improves the mesh check and worsens the continuous
one. In the [repeated stencil](https://github.com/lassiiter/solidgrad-benchmarks/blob/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2/stencil.jsonl)
for the angle of `wall-12-tool`, the exact zz inertia rate is zero.
The two inertias differ by eight double-precision spacings near
149,731, enough to give a slope of magnitude 0.00116 at 10⁻⁷ degrees.
This explains one worst discrepancy. The other finite differences
remain diagnostics. The 10⁻⁸ analytical gate is unchanged.

## Cost and controls

Median of 11 recorded builds per program after warmup on one CPU
worker, then median across programs. Heap is the median peak bytes
requested above the live baseline, measured separately. Crossing
baselines timed rejected builds. The archive retains an additional
timing run under concurrent load.

| Group | Before, µs | After, µs | Before, bytes | After, bytes |
| --- | ---: | ---: | ---: | ---: |
| Original exits | 18,353 | 91.3 | 516,916 | 77,396 |
| Rotated exits | 16,471 | 87.2 | 505,107 | 77,396 |
| Original enclosed | 83.5 | 85.6 | 72,152 | 72,416 |
| Rotated enclosed | 82.9 | 80.2 | 72,152 | 72,416 |
| Uncertified | 52.4 | 54.3 | 49,787 | 49,787 |

Both runs passed all 49 [A5 timing limits](architecture.md#migration-budgets).
All 30 heap checks passed. The 96 earlier confirmation programs replayed
byte for byte. All 832 development results matched after excluding timing.
A separate 48-case sweep with seed 137305 used all four sides and a
final rigid rotation. All captured STEP exports reimported as one valid
solid. The largest scaled volume rate error was 1.13 × 10⁻¹².

## Open boundary at a sketch split

The [junction sweep](https://github.com/lassiiter/solidgrad-benchmarks/blob/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2/junction.jsonl)
rotates an end while preserving its penetration. The wall passes
through or near the vertex between two arcs on the same circle.
All 20 whole arcs build. Split arcs build in 8/20 cases at offsets
of ±2 × 10⁻⁶ mm. All 12 cases at zero and ±5 × 10⁻⁷ mm fail.
The builder declines a junction this close to the wall even though
the circle crosses it transversely. The 28 successful volume and
shift derivative checks agree within 4.55 × 10⁻¹³ mm³ and
1.36 × 10⁻¹² mm². The [follow-up study](slot-junction.md) resolves the 12 failures.
These cases are distinct from physical tangency.
Straight rail clipping, corner exits and multiple sides remain outside
the [tested domain](../history/kernel-targets.md#slots-through-one-side-wall).
