# A6 · Narrow cylindrical STEP faces

At `51f1d244`, [all 438 imports](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/summary.json) from the 146
closed slot cuts passed OpenCASCADE validity, up from 414 at
`592d0be6`. Each file contains one solid and one shell. The maximum
normalized bounds error was 3.00 × 10⁻⁹ and relative volume error
was 4.74 × 10⁻¹⁰. The same 191 of 337 programs failed during
construction. All native inspection records, mesh checks and motion
decisions matched the [closure study](slot-closure.md).

## Why the writer changed

For a 1,000 mm radius, a 5.18 × 10⁻⁷ mm arc spans about
5.18 × 10⁻¹⁰ radians. The two axial edges are farther apart than
the reader's 10⁻⁷ mm linear precision. Their angular separation
falls below its 10⁻⁹ parameter precision. At one orientation,
OpenCASCADE reported a self-intersecting wire. At another it
accepted a wall with 3.16% too little area. Moving the seam or
lowering the declared uncertainty did not reliably fix both.

The [writer](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-step/src/writer/sketch.rs)
uses a rational quadratic circle segment extruded along the cylinder
axis. A symmetric segment of half-angle α has end weights 1 and
middle weight cos α. The middle pole lies at the intersection of
the end tangents. The knot interval spans the chord length, so
one parameter unit is approximately one millimetre near the trim.
The arc extends a milliradian to either side of the first radial
direction. This keeps the middle weight distinct from 1 and both
trims away from the ends. The direction of increasing angle and
the original loop and edge data are preserved.

Only a one-step sketch arc on a split opening with no inner loops
and projected width at most 10⁻⁹ times the radius uses this chart.
It belongs to one face even if the underlying support is shared.
The native cylinder and construction history are unchanged.
OpenCASCADE classifies the new support as an extrusion. Consumers
requiring a cylinder entity may need to recognize the rational arc.

## Local fidelity

The [two regression tests](../../tests/integration/test_short_step_rims.py)
failed on the old wheel for validity and area respectively.
The [focused study](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/edges.py) computes the tangent and
intersection angles from the input dimensions at 65 decimal digits.
It checks both short edge lengths and the wall area against the
resulting arc and depth. It also measures four vertices, angular
span, radial residual and edge tolerances. Direct export and both
captures at 48 and 128 segments produced identical bytes per case.

| Inputs | Built | Previously invalid | Previously valid with >1% area error | Now valid within 1% area and edge length |
| --- | ---: | ---: | ---: | ---: |
| Original probes | 13/13 | 8 | 4 | 13 |
| Nearby sweeps and origins | 106/108 | 26 | 26 | 106 |
| Random dimensions and angles | 48/48 | 14 | 16 | 48 |

The first 13 are part of the 337. The 108 neighbors use radii
500, 1,000 and 2,000 mm with nominal sweeps from 0.4 to 2 times
the angular precision, both slot junctions and three origins.
Two 500 mm cases failed construction on both versions. The
random set uses seed 145 and angles from 7° to 39°.

All 94 changed supports passed. The other 73 built cases matched
byte for byte. Worst relative face area error fell from 3.177%
to 0.0102%. Short edge length error reached 0.0103%, angular
error 0.0183% and absolute radial residual 2.60 × 10⁻¹¹ mm.
Maximum edge tolerance on those walls was 10⁻⁷ mm after import.
These are development checks with CadQuery 2.8 and OCCT 7.9.3.1.

## Remaining inertia errors

The [follow-up study](slot-frame.md) recovered seven of the
27 cases below and kept all 438 imports valid.

The same [27 programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/analysis.jsonl.gz) exceed 10⁻⁸
scaled error in at least one of ten mass properties on all three
routes. The largest discrepancy in each program is the centroidal
xz term, expected to vanish by symmetry. The worst is 3.37 × 10⁻⁵
in normalized coordinates. The xy and yz terms miss the limit in
20 and 21 programs respectively. All other components pass.

[Diagnostic controls](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/properties.py) compare the same local
dimensions. Rescaling after reading cleared no misses. Subtracting
the placement from the serialized positions in decimal before
reading cleared three. Rebuilding at the local origin brought
26 within tolerance. Program 46 failed the local Boolean. These
experiments leave the original export scores unchanged. Separate
the effects of construction, serialization and reader integration
in the [next study](../history/kernel-targets.md#translated-slot-inertia).

## Cost and reproduction

Across 13 captures the median STEP file grew from 24,492 to
25,274 bytes. The median export took 216.0 and 218.0 µs in two
baseline runs and 219.9 and 216.3 µs after the change. Each
[run](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/export_cost.py) measures 31 warmed exports per
capture at 48 segments. These short runs do not establish a speed
difference. The first heap run omitted the single-thread setting
and failed the allocator balance assertion. With the baseline
setting `RAYON_NUM_THREADS=1` all 96 heap rows completed. Three repeats on each
binary with the variable unset matched all 96 rows exactly.
The initial failure remains unexplained.

The A5 and wider replay cost checks passed. See the [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/manifest.json)
for build identities, full commands, regression counts and checksums.
The [audit](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/audit.py) regenerates the summary from archived data.
