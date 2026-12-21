# A6 · Tilted cylinder orientation

[SolidGrad `4b954a88`](https://github.com/lassiiter/solidgrad/blob/4b954a88737d330b0489ee708982113cc4362c81/crates/solidgrad-step/src/writer.rs)
eliminated all 24 negative signed volumes in 436 paired STEP imports.
All shapes passed OCCT validity on both builds. After undoing the
pose, the worst relative volume error is now 1.22 × 10⁻⁷, with
median 1.90 × 10⁻⁹. The maximum center error is 7.78 × 10⁻⁷ mm.
Five world-space measurements still exceed the volume budget.

## Where orientation changed

[Case 26 before](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/old-26.step) and
[after](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/new-26.step) differ in one line. A cylinder of
radius 3 mm and height 8 mm moves by (10⁸, −2 × 10⁸, 3 × 10⁸) mm
and then rotates 73° about x. The old file lists the wall first
in `CLOSED_SHELL`. The new one lists both planar caps first.

| Check | Wall first | Caps first |
| --- | ---: | ---: |
| Native wall and caps | Forward | Forward |
| STEP face senses | Three true | Three true |
| Imported orientations | Three reversed | Three forward |
| World signed volume, mm³ | −226.195 | +226.195 |
| After inverse rotation, mm³ | −226.195 | +226.195 |
| After inverse translation, mm³ | −226.195 | +226.195 |

The [native trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/native.rs) on the updated build checked
opposite cap normals, the wall axis, forward senses, reciprocal twins
and both uses of the seam. The [paired driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/check.py)
checked all 436 files from each build. Each circle was split into two
arcs. All five edges appeared once in each direction. The first
observed sign change was on import. This isolates an OCCT sensitivity
to face order without identifying a particular internal classification
routine.

The writer now reorders a three-face shell when a cylindrical wall
comes first, both remaining surfaces are planes and the axis is
farther than a million radii from the origin. The existing sketch
order takes precedence. The set of faces, senses, trim directions,
support type and placement stay intact. For 425 exports the SHA-256
of the new file matched the old one with just the shell list rotated.
The other 11 files were byte-identical.

## How broadly it worked

The [paired measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/summary.json) cover 428 distinct
parameter tuples. Eight neighbor rows repeat the original settings.
Each file contained one valid solid and shell. Direct and 32-segment
capture exports matched. Check the imported signed volume against
πr²h within 10⁻⁶ relative error and center against (0, 0, h/2)
within 10⁻⁵ mm after reversing the pose.

| Inputs | Attempts | Negative before | Negative after |
| --- | ---: | ---: | ---: |
| Original controls | 40 | 1 | 0 |
| Nearby angles, both signs and orders | 56 | 9 | 0 |
| Random x rotations and offsets | 100 | 9 | 0 |
| Random dimensions and rotations about all three axes | 240 | 5 | 0 |

The 24 inversions included 7 of 150 explicit seams and 17 of
286 ordinary curves. In [diagnostic variants](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/explore.py)
of 186 circular extrusions from the first 196 rows, supplying
paired seam curves left 16 failures. Both alternatives passed all 186 cases independently. One changed
the surface to a cylinder. The other listed the caps first and
preserved the exported surface and parameterization.
All [108 boundary probes](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/boundary.py) passed on both
revisions, including both sides of the distance threshold and the
threshold itself. Only the 36 above it changed order.

## What still depends on the measurement frame

For five of 436 cases, volume magnitude in the original world pose
missed the tolerance on both builds. Across all intermediate poses
and world positions, the same 12 cases missed at least once. The
largest relative magnitude errors were 6.95 × 10⁻⁴ in the original
pose and 8.11 × 10⁻⁴ across all poses. The sign stayed positive
throughout the new runs.

The [integration check](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/integrate.py) remeasured those
12 files. Requesting OCCT adaptive integration at 10⁻¹⁴ still left
five misses in the original pose. Translating the shapes near the
origin gave 12 passes with either the default integration method
or a requested precision of 10⁻¹² or 10⁻¹⁴. A request of 10⁻⁷
missed on all 12 even near the origin. The integration setting
alone cannot certify accuracy. Keep the world measurements separate
from the local acceptance results. These synthetic checks cover
one reader version and simple capped cylinders.

## Cost and regression checks

Across 40 captured cylinders the median of per-case export medians
was 34.9 and 34.6 µs before, 35.4 and 34.5 µs after.
Each measurement used 51 timed exports after five warmups in
old, new, new, old order. The file sizes were unchanged. The
[A5 limits](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/budgets.json) and [wider replay budgets](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/replay-cost.json)
passed all memory checks and both timing rounds.

The 337 translated slot programs, 169 short faces, 48 slot
neighbors and 2,344 earlier regression records matched the
[preceding study](slot-frame.md) byte for byte. All 20 outstanding
slot inertia failures remain. The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/manifest.json)
records versions, seeds, hashes, test counts and reproduction commands.
