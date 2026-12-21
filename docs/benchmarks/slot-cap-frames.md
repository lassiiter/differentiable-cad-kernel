# Opposite cap frames and signed face contributions

[SolidGrad `e76135fb`](https://github.com/lassiiter/solidgrad/commit/e76135fba2ba9a79182ff648a74aed6787c8cc1b) aligns
the in-plane reference direction of transverse STEP caps on distant
open cylinder cuts. **Five more programs pass the original inertia
check** after OpenCASCADE imports the world file and physically
translates it back. Cases 66, 74, 82, 90 and 328 recovered. Fifteen
still miss the 10⁻⁸ component limit. No passing program was lost.

## What the writer changes

On the [same 337 programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/after.jsonl.gz), 146 built, 191 failed
construction and all 438 direct and captured imports remained valid.
[Comparing STEP records](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/diff-new.jsonl.gz) with the
[baseline](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/diff-old.jsonl.gz) isolated the entire change to one
plane reference direction in each of 22 files. Vertices, 3D curves,
plane normals, face senses and topology were unchanged.

Opposite planes can have different parameter axes. Small gaps between
the ends of their reconstructed trims then affect the two integrals
differently. For a cylinder more than a million radii from its parallel
axis through the origin, the writer takes the dominant Cartesian
direction of the transverse displacement. It must lie in the cap plane.
Distant cylinders must agree on the axis and direction. Periodic seams
retain their previous frames.

We also tried [projecting oblique directions](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/projected.jsonl.gz)
into the cap. Median peak error on 80 rotations rose from 5.98 × 10⁻⁶
to 6.72 × 10⁻⁶. The final rule leaves these files and measurements
byte-identical. All 80 still miss.

## Exchange results

| Set | Previously passing | Now passing | Peak error before → after |
| --- | ---: | ---: | ---: |
| All successful programs | 126/146 | 131/146 | 7.81 × 10⁻⁷ → 1.80 × 10⁻⁷ |
| 48 neighbors, 16 failed construction | 16/32 | 20/32 | 4.98 × 10⁻⁷ → 1.09 × 10⁻⁷ |
| 160 signed offsets | 35/160 | 108/160 | 7.81 × 10⁻⁷ → 1.56 × 10⁻⁷ |
| 80 signed Y and Z placements | 0/80 | 28/80 | 7.81 × 10⁻⁷ → 3.14 × 10⁻⁷ |

On 78 completed cuts translated last, xz and yz each miss twice,
down from 20 each. The xy count stays at 14. Case 336 recovered xy
and 330 lost it. Both 330 and 336 have larger peak errors. The other
20 changed files improved. Measuring directly in world coordinates
still misses on 57 of 78. The peak there rose from 0.214 to 0.253.
See [per-component changes](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/summary.json), [offsets](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/sample-new.jsonl.gz),
[quarter turns](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/axes-new.jsonl.gz) and [placement controls](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/placements.jsonl.gz).

## Where the residual comes from

The [before](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/flux.jsonl.gz) and [after](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/flux-new.jsonl.gz)
traces cover 976 faces and 2,340 edges per group. The STEP files
supply 3D curves. OCCT reconstructs the two 2D curves on adjacent
surfaces. Every edge had opposite uses. At 17 parameters per edge,
the largest distance between the two lifted uses was 9.57 × 10⁻⁹
at endpoints and 3.53 × 10⁻⁸ in the interior, in units of design
scale. These maxima did not change. A gap at corresponding parameters
can also reflect parameterization error.

[Independent integration](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/flux.py) uses the divergence theorem
for volume, first moments and the full second moment tensor about
(10, 7.5, 5) in normalized coordinates. The integrand on each face
is polynomial along its linear ruling. We integrate that direction
exactly and apply boundary quadrature along the other, splitting
spline intervals at knots. The 16 and 32 point rules agreed within
5.22 × 10⁻¹² in normalized components. No cross terms are forced to
zero. All 78 local controls passed. The world estimate missed on
20 before and 18 after. The largest component of the sum of oriented
area vectors stayed near 1.37 × 10⁻⁷.

For [case 66](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/66-world.step), the two caps' signed xz contributions
to the raw second moment about the nearby center left a residual
of −5.57 × 10⁻⁷ before alignment and below 10⁻¹⁰ afterward.
For [336](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/336-world.step) it remained near −3.82 × 10⁻⁷.
The two caps alone cannot explain all the error.

Changing the integration starting point along each ruling should
leave a closed boundary integral unchanged. Moving it from the
midpoint to the lower bound changed a component by up to 4.14 × 10⁻⁷.
[Joining consecutive endpoints](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/links_uv.py) with straight
segments in each parameter plane reduced that sensitivity to
5.70 × 10⁻¹². The [diagnostic](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/links_uv.jsonl.gz) missed on
the same 15 programs as OCCT. The exported geometry contains no such
connectors. The next test should compare explicit 2D curves with
reader reconstruction and check agreement across both adjacent faces.

## Verification and cost

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/manifest.json) records source, seeds, dependencies,
tolerances, hashes and replay commands. All 76 shared rims and 169
short-face cases, 436 tilted cylinders, 108 threshold controls and
2,344 earlier regression records matched prior measurements.
The previous STEP placement test could select an empty product and
failed in 36 of 64 trials. Selecting the product containing the solid
passed all 64 repeats and all 98 STEP unit tests.

Across six rounds on the 22 changed captures, separate-process median
export times rose from 214.9 to 262.0 µs under shared CPU load. A
[second batch](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/second.jsonl.gz) after the other geometry sweeps
measured 227.0 and 229.9 µs respectively. The
[interleaved comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/paired-export.jsonl.gz) alternated the
two binaries per call, checked every file hash and used 31 timings
after five warmups. The median paired ratio over 132 program rounds
was 1.0013. This discrepancy leaves the size of any slowdown uncertain.
The [A5](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/budgets.json) and [wider replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/replay-cost.json)
memory and timing gates passed.
