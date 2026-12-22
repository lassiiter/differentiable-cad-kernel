# A6 · Shared cap circles after a distant translation

At [`d25265e2`](https://github.com/lassiiter/solidgrad/blob/d25265e2dc5ca5fa4c3e491a5dc6493696c6756f/crates/solidgrad-step/src/writer.rs), all 76
affected circular edges match their own cylindrical wall in
OpenCASCADE. Across the 20 original translated-slot misses,
the worst scaled mass-property error fell from 2.63 × 10⁻⁶ to
7.82 × 10⁻⁷. **All 20 still exceed the 10⁻⁸ target.** The other
126 built programs passed on both versions. All 438 world exports
remained valid, each with one solid and one shell. The same 191
of 337 programs failed construction.

## Where the error enters

The [native comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/stations.jsonl.gz) kept the same
inputs as the [precision study](slot-frame.md). Of 140 programs
that move the finished cut, 78 built and 62 refused both locally
and at the requested placement. Removing only the final translation
gives a direct correspondence between cap edges. Every world
coordinate equaled the result of adding the specified translation
to the local point in binary64. Subtraction lost precision on
3,855 of 5,024 vertices. Of 3,812 references to cylindrical
supports, 3,592 lost precision in the center coordinate.

| Native cap diagnostic, 78 built cuts | Local | After placement |
| --- | ---: | ---: |
| Worst scaled section error | 4.27 × 10⁻¹¹ | 1.46 × 10⁻⁷ |
| Cases over 10⁻⁸ | 0 | 15 |
| Ends disagreeing by more than 10⁻⁸ | 0 | 3 |
| Worst normalized radial gap | 3.24 × 10⁻¹⁴ | 1.37 × 10⁻⁸ |

The two cap estimates diverge on 330, 334 and 336 only after
placement. For 336, the long edges already have lateral offsets
up to 1.84 × 10⁻⁷ locally. This alone did not make the local cap
estimates disagree. For 66 they have zero lateral offset even
after placement. These estimates assume straight extrusion of each
cap. The four disagreements with independent OCCT cuts among 51
section controls remain open.

Of the 197 programs that move the stock and tool before cutting,
67 built in both frames, 79 failed in both and 50 built only at
the origin. Program 46 built only at its world placement. Different
Boolean decisions prevent a general correspondence for this group.

## What the writer can correct

The [previous writer](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/66-world.step) fitted a circle
through already rounded positions for each end of a wall. Even
when both rims come from a single physical cylinder, this can
produce different center coordinates and radii. The updated
writer takes the circle from the intersection of the cap plane
and the cylinder. It changes only an open arc chain on a distant
cylinder with a common pair of adjacent faces. The fitted normal,
traversal, radial and axial residuals must agree with the support.
The distance tolerance is bounded by both 10⁻⁷ mm and 10⁻⁶ of
the radius. The original fit remains if verification fails.

The [reader check](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/supports.py) follows each edge on its
own imported extrusion. In the 22 changed files, the largest center
offset perpendicular to the axis was 1.54 × 10⁻⁸ mm and the largest
radius error was 8.06 × 10⁻⁹ mm. Both are now zero on every affected
rim. The [regression test](https://github.com/lassiiter/solidgrad/blob/d25265e2dc5ca5fa4c3e491a5dc6493696c6756f/tests/integration/test_short_step_rims.py)
failed on the previous wheel. No change to native construction or
differentiation was required.

## Accuracy and tradeoffs

The [paired audit](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/summary.json) uses all ten properties
and the [original normalization](../history/kernel-targets.md#translated-slot-inertia).
Each row reports failures per built program. Poses and rotations
are synthetic development probes on the same 20 hard cuts.

| Group | Before | After | Smaller peak error | Larger peak error |
| --- | ---: | ---: | ---: | ---: |
| Original misses | 20/20 | 20/20 | 18 | 2 |
| Earlier neighbors, 16 other build failures | 16/32 | 16/32 | 12 | 4 |
| Random signed placements | 158/160 | 125/160 | 144 | 16 |
| Random rotations before placement | 80/80 | 80/80 | 40 | 40 |

The median peak error on the 20 fell from 1.33 × 10⁻⁶ to
2.83 × 10⁻⁷. On 66 it fell from 4.44 × 10⁻⁷ to 3.11 × 10⁻⁷
and on 336 from 1.80 × 10⁻⁶ to 1.06 × 10⁻⁷. On 98 and 106
it rose from 1.55 × 10⁻⁷ to 2.82 × 10⁻⁷. The xz term now
misses on those two. The xy term newly misses on 88 and 96
and passes on 328 and 330. All six programs already failed
another component.

[Replacing one cap at a time](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/ablate.jsonl.gz)
on 98 moved the signed xz error from +7.96 × 10⁻⁹ to
+2.7 × 10⁻⁸ for the lower cap alone and −1.3 × 10⁻⁷ for
the upper alone. The two effects oppose each other. At half
the offset, changing both caps reduced the xz error. We retained
the consistent circles because the geometry is verifiably closer,
no passing program failed and 33 additional placements passed.
This change does not improve every inertia entry.

## What remains

In the [placement controls](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/frames.jsonl.gz), all 20
pre-change local STEP files passed. Physically translating the
imported shapes out and back made all 20 fail without another STEP
write. A root placement preserved the local results when stripped
from each instance. Physically translating those placed shapes back
still failed all 20. Centering the integration or tightening its
tolerance did not recover the world results. Local diagnostics
count for no extra passes. Compare exact local-frame storage and
reader placement semantics before changing further curve fits.
The [placement study](slot-placement.md) follows this comparison
through both readers and the consumer’s physical inverse copy.

## Regression checks and cost

For the 22 changed captures, the first two rounds took 221.6 and
217.0 µs before, 281.1 and 247.3 µs after. We repeated in both
orders because of this difference. Across all six rounds, the
median of the round medians rose from 214.2 to 234.7 µs (+9.6%).
The ranges were 210.0–224.3 µs before and 210.0–284.5 µs after.
Each round took the median of 22 program medians, each from
31 timed exports after five warmups at 48 segments. Median file
size grew from 26,296 to 26,300 bytes. The separate
[A5 limits](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/budgets.json) and [wider replay budgets](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/replay-cost.json)
passed all memory checks and both timing rounds.

The 169 short-face cases, 436 tilted cylinders, 108 threshold
controls and 2,344 other regression records matched the previous
measurements byte for byte. The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/manifest.json)
includes versions, hashes, test counts, seeds and replay commands.
