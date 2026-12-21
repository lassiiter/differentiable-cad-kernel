# STEP placement and translated inertia

At [`1c54c472`](https://github.com/lassiiter/solidgrad/commit/1c54c47279f472482f60c5b6b18d02d2fcaab9e5)
SolidGrad preserves the pose of a standalone product with a single
directly anchored advanced B-rep representation and one nonidentity
axis. **Keep the current writer.** An instance preserved exact local
geometry, yet a physical inverse copy missed the inertia tolerance
on 21 of 78 programs. The original world export missed on 20.

## What changes for Rust callers

The [baseline reader](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/old.jsonl.gz) returned identity for all
76 nonzero standalone translations. Its assembly route knew those
placements. Both flat APIs discarded them. The [new reader](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/new.jsonl.gz)
agrees on the two routes for all 78 programs, including two zero
offsets. Local vertex arrays, face and edge counts matched exactly.
No faces were skipped. The 78 original world files and 78 local files
gave unchanged results.

- Use `solidgrad_step::read_step_with_report` or
  `read_step_from_buffer_with_report` for placed parts. Match
  `occurrences[].solid_id` to `report.solids[].solid_id`. Apply the
  row-major transform once to the corresponding local definition.
  Translations are in millimetres.
- Flat `read_step`, `read_step_from_buffer` and the `Solid::from_step*`
  methods now return an error if they would discard a known nonidentity
  pose. The high-level import report contains face diagnostics only.
  `ReadResult::into_flat` checks the same condition. Coincident copies
  still share a definition.
- The change follows the tested OpenCASCADE convention. Assembly
  relationships still own child placement. Competing standalone frames
  are rejected. Mixed representation graphs and malformed assembly
  links need separate coverage. The 78 mapped-item variants still
  fail in SolidGrad with no solids found. OCCT placed all 78.

The [oriented inputs](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/oriented.jsonl.gz) use the same 80 Euler
triples as the previous study. Each of the two [SolidGrad routes](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/oriented-read.jsonl.gz)
and OCCT reproduced the intended rigid matrix within 5.56 × 10⁻¹⁶
per entry. The largest vertex discrepancy against the 72-digit
transform was 7.35 × 10⁻⁹ in normalized coordinates. All 80 physical
inverse tests missed on each route. Undoing the location directly
on the solid passed all 80.

## What changes during a copy

We removed only the last translation on the 78 successful finished
cuts. Each [comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/placements.jsonl.gz) uses the original
section quadrature. The denominator per component is the larger of one
and the absolute reference after scale normalization by dimensional
power. The limit is 10⁻⁸. For the separate world measurement we
added displacement times volume to the reference first moment.
Centroidal inertia is translation invariant.

| Imported shape and measurement | Misses / 78 | Peak component error |
| --- | ---: | ---: |
| World export in world coordinates | 57 | 0.214 |
| World export physically translated back, original gate | 20 | 7.82 × 10⁻⁷ |
| Local export at origin | 0 | 1.17 × 10⁻¹⁰ |
| Local export physically moved out and back | 20 | 4.90 × 10⁻⁶ |
| Placed definition in world coordinates | 59 | 0.214 |
| Placed definition physically translated back | 21 | 5.91 × 10⁻⁶ |
| Inverse location on enclosing compound | 57 | 0.243 |
| Inverse location on solid or fresh compound of that solid | 0 | 1.17 × 10⁻¹⁰ |

Standalone, assembly and mapped placements gave identical OCCT
measurements. Case 320 was the additional physical miss. All 20
original misses included xz and yz, and 14 included xy. The
alternative physical copy missed xy on 20, xz on 21 and yz on 16.

**Coordinate rounding.** On the forward physical copy, 583 of 1,520
vertices, 249 of 260 circle centers, 174 of 822 plane origins and
140 of 146 cylinder origins differed from the high-precision sum.
All were correctly rounded to binary64. Evaluating the trim curves
at their endpoints added another source of error. Of 4,680 evaluations,
218 differed from rounding the original endpoint once. For the
placed definition, the physical inverse kept the positive location
and copied the underlying geometry to negative X. It lost the same
583 vertex coordinates on return. [Case 66](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/66-geometry.json)
has scale 0.001 and displacement 100,000 mm. [Case 336](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/336-geometry.json)
has unit scale and displacement 100,000,000 mm.

**Property integration.** The inverse location on the compound
preserved every measured vertex, trim and surface frame. Extracting
its sole solid and making a fresh compound restored the local
properties on all 78. This isolates a sensitivity to how the consumer
integrates the placed hierarchy even when the observed geometry agrees.

[Independent cap integration](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/caps.jsonl.gz) used each imported
line or circle over its trim interval with straight connectors to its
vertices. Green's theorem gives two independent estimates under the
assumption of a straight extrusion. Both caps passed on all 78 local
files. After physical inversion, one or both caps missed on 15 world
exports and 19 placed definitions. Changing from 16 to 32 quadrature
points changed normalized components by at most 4.27 × 10⁻¹¹.
This test cannot explain nonzero xz or yz by itself. A straight
extrusion forces both to zero. The [signed face study](slot-cap-frames.md) compares
both uses of the boundary curves and recovers five programs by
aligning the cap frames.

## Controls and cost

The [summary](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/summary.json) retains all 337 outcomes, 191 construction
failures and 438 valid STEP imports of 146 solids. All 76 shared
circles still match. Among 48 neighbors, 16 failed construction and
16 of 32 imports missed. Of 160 additional offsets, 35 passed. All
80 original rotations missed. These records, 169 short faces, 436
tilted cylinders, 108 threshold controls and 2,344 earlier records
matched the previous measurements byte for byte.

Across six interleaved rounds on the 22 earlier captures the median
export time was 213.3 µs before and 218.1 µs after. The ranges overlap
under shared CPU load. All timed files matched by SHA-256.
[A5](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/budgets.json) and [replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/replay-cost.json) passed
both timing rounds and the memory checks. The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/manifest.json)
records input hashes, software versions, test results and replay commands.
