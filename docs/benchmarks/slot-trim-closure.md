# STEP trim closure on adjacent faces

**Keep the current writer.** Supplying explicit 2D curves on the
walls of 78 finished cuts left [the same 15 inertia misses](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/summary.json)
after physical inverse translation. It increased the largest endpoint
gap by nearly a factor of ten. A separate experiment identified a
real geometric discrepancy on short circular boundaries. The [native writer fix](slot-short-arcs.md) now preserves the short
arcs independently of how a reader reconstructs the 2D curves.

## What the two faces share

At [SolidGrad `42ba75b9`](https://github.com/lassiiter/solidgrad/commit/42ba75b9be7cb1354cb9f052eeb8e1b963c96ad1),
we matched each imported edge to its STEP vertices after undoing
the translation. Both ends matched in order. Each of 2,340 edges
had opposite uses on the expected pair of faces. Comparing the
3D LINE endpoints or the radial projections onto the STEP CIRCLE
with the imported curve ends gave a maximum difference of
1.18 × 10⁻¹³ in units of design scale. The curves themselves can
miss the vertices by up to 9.16 × 10⁻⁹.

The [trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/closest.jsonl.gz) maps each 2D curve back into 3D
through its surface. At 17 positions including the ends we compared
the two points at equal parameters, then searched for the closest
point on the other curve in both directions. The [bounded iteration](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/closest.py)
starts at the same parameter and checks the endpoints. This is a
sampled local estimate. On the worst original edge we could also
check the answer analytically.

| Maximum across 78 physical copies | Original | Explicit wall curves |
| --- | ---: | ---: |
| Gap between face uses at an endpoint | 9.57 × 10⁻⁹ | 9.39 × 10⁻⁸ |
| Gap inside an edge at equal parameters | 3.53 × 10⁻⁸ | 8.83 × 10⁻⁸ |
| Closest distance from an interior sample | 3.53 × 10⁻⁸ | 3.53 × 10⁻⁸ |
| Gap between successive edges in one face | 3.48 × 10⁻⁹ | 9.39 × 10⁻⁸ |
| Largest component of summed signed area vectors | 1.37 × 10⁻⁷ | 4.67 × 10⁻⁷ |
| Change with integration starting point | 4.14 × 10⁻⁷ | 1.21 × 10⁻⁶ |
| Independent surface integral misses | 18 | 33 |
| OpenCASCADE physical inverse misses | 15 | 15 |

Lengths use design scale and area uses its square. The property
limit remains 10⁻⁸ per [normalized component](../history/kernel-targets.md#translated-slot-inertia).
The independent 16 and 32 point rules agreed within 5.24 × 10⁻¹².
Joining consecutive endpoints in each parameter plane for integration
reduced starting point sensitivity to 5.70 × 10⁻¹² or less on both
sets. Both joined estimates missed on the same 15 programs as OCCT,
with different component errors. No connectors entered the STEP files.

## What changes on import

The [prototype](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/trace.py) kept the 3D curve authoritative. It
added 260 horizontal traces for circular rims and 292 traces
joining the projected ends of long wall edges. OCCT retained the
same measured 3D geometry, vertices and senses. The number of
B-spline parameter curves increased from 56 to 93. On
[334, edge 394](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/334-wall.step), the interior gap of 8.83 × 10⁻⁸
fell below 2 × 10⁻¹⁵ on closest approach. The start point of one
use still missed the other by 9.39 × 10⁻⁸.

In [nine perturbation tests](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/probe.jsonl.gz), moving the supplied
wall traces changed the measured uses every time. Moving the plane
traces produced no detectable change. The plane experiment omitted
192 reverse-sense circles. We also left spline walls to the reader.
Assuming that both ends of each long wall edge are at the same
angle gave 41 inertia misses and invalidated 336. The largest
lateral displacement between ends was 3.55 × 10⁻⁷ on 334.
[SolidGrad's reader](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/read.jsonl.gz) returned identical placements,
counts and points for all eight variants per program including that
negative control. Reading 3D geometry alone cannot detect this fault.

The [physical inverse check](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/test.jsonl.gz) still missed xy on
14 programs, xz on two and yz on two. Peak error remained
1.80 × 10⁻⁷. Measuring in world coordinates still missed on 57 of
78. The direct peak fell from 0.253 to 0.130, with 280 recovering
and 282 newly failing. Neither measurement justifies adopting
the extra curves.

## A short edge really is straight

In [122, edge 258](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/122-world.step), the 3D chord is straight
while the adjacent wall is circular. The midpoint's radial distance
from the cylinder is 3.52934838 × 10⁻⁸. The sampled distance between
the two face uses is 3.52934841 × 10⁻⁸ even after closest projection.

[Replacing 32 chords](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/arcs.jsonl.gz) on 16 solids with the
[circles of intersection](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/122-circles.step) reduced the panel's
largest sampled gap to 9.57 × 10⁻⁹. The Rust reader added eight
interior samples per arc and kept all original points and poses.
The affected group retained four inertia misses. Eight peak errors
fell, six rose and two stayed equal. The worst rose from 6.88 × 10⁻⁸
to 9.19 × 10⁻⁸. There were no changes in pass count or membership
among the affected [64 offsets](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/arc_sign.jsonl.gz), [32 quarter
turns](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/arc-axes.jsonl.gz) and [32 neighbors](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/arc-neighborhood.jsonl.gz).
These are edited files. A native fix needs evidence that each short
edge belongs to a transverse plane and cylinder, with a reliable
turn and distinct endpoints.

## Coordinate precision and verification

In a [local rounding experiment](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/rounding.jsonl.gz) all 78
unmodified local solids passed. Rounding only plane origins as if
translated out and back caused 11 xy misses. This isolates sensitivity
to plane origins. It does not assign those failures to a single
cause in the full export. [Splitting displacement](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/partial.jsonl.gz)
between local geometry and a STEP occurrence in quarters left at
least 20 physical misses at every split.

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/manifest.json) lists scripts, versions, hashes,
seeds, controls and replay commands. The 337-program screen used the
existing construction results, including 191 failures. All 438
native imports on the 146 built programs repeated exactly. The
neighbor, short-face, shared-rim, signed placement, rotation,
cylinder and reader results matched the previous records. All 32
focused Python tests passed. Both IDR checks reproduced. The
[full native, derivative, A5 and replay results](slot-cap-frames.md#verification-and-cost)
carry forward on the unchanged binaries.

Across six rounds on 22 captures, [separate processes](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/second.jsonl.gz)
measured 214.0 µs before cap alignment and 218.5 µs after. The
[interleaved median ratio](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/paired-export.jsonl.gz) was 1.0009.
These timings compare the same native binaries as the prior study.
They exclude the diagnostic text edits.
