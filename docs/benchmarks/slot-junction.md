# A6 · A side exit at a circular sketch junction

At [c86a9091](https://github.com/lassiiter/solidgrad/commit/c86a9091408a3198c7cb845dbc611cbe6f6735d7), all
**40/40** programs build, up from 28/40. The same circular slot
can cross the side of the block at the point where two sketch arcs
meet. The exit remains transverse. The [previous 40 near-contact
refusals](slot-notch.md) remain in place.

[Summary and distributions](https://github.com/lassiiter/solidgrad-benchmarks/blob/21959fda2e73cf1f8a98f91ca6690c4638b56b69/results/architecture/a6-junction-c86a9091/summary.json) ·
[Reproduction, versions and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/21959fda2e73cf1f8a98f91ca6690c4638b56b69/results/architecture/a6-junction-c86a9091/manifest.json) ·
[Native history and work counts](https://github.com/lassiiter/solidgrad-benchmarks/blob/21959fda2e73cf1f8a98f91ca6690c4638b56b69/results/architecture/a6-junction-c86a9091/native.jsonl) ·
[Earlier failures](https://github.com/lassiiter/solidgrad-benchmarks/blob/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2/junction.jsonl)

## Geometry and motion

The former endpoint guard rejected all 12 split cases with the vertex
on the plane or 0.0000005 mm to either side. Splits 0.000002 mm away
and all 20 whole arcs built. The screen uses a 1 mm radius, a 6 mm
span, 0.1 and 0.0001 mm penetration and both placement orders.

At a nearby split, the [profile walk](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs)
checks that two successive arcs share a center, radius, axis and
consistent sweep, with both outer endpoints inside the block.
It clips a single angular interval against the plane, keeping the
two ends of the opening on the circle. This removes a disappearing
strip between the sketch split and the intersection. The usual
endpoint test still applies to distinct circles and straight edges.

The [history](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/history/slot.rs)
keeps one primary frame per face. One surviving strip can include
an interval from each parent arc. At exact incidence, floating-point
roundoff initially produced spurious fractions as small as 2.22 × 10⁻¹⁶.
The final version resolves coincidence in the history using the
conditioning of the root. The solved intersection points stay fixed.
[Both directions of rotation](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
retain the expected angular measure and number of intervals.

The forward pass compares support motion. The reverse pass checks
the center Jacobians after validating the shared endpoint and
fixed arc sweeps. The [independent-motion control](../../tests/geometry/test_slot_moments.py)
holds the lower arc fixed and shifts the upper center as its radius
shrinks. The solid exists at zero offset, but both derivative paths
reject the incompatible motion, including a zero inertia load.

## Evidence

- All 40 native solids had paired half edges. Retained angle and
  stock intervals agreed within 3.32 × 10⁻¹³ radians and 1.51 × 10⁻¹³ mm.
  All 80 meshes at 48 and 128 segments were closed, consistently
  oriented with positive volume and free of zero-area triangles.
- All 160 direct and captured STEP reimports were valid single solids.
  Bounds, aperture positions and ten mass properties agreed within
  1.17 × 10⁻¹⁰. The independent OCCT control used ten distinct shapes
  and their external STEP round trips.
- Maximum errors against the segment formulas were 1.58 × 10⁻¹²
  for the continuous values, 1.08 × 10⁻¹¹ for the four-column Jacobian
  and reverse inertia rows, and 1.79 × 10⁻¹³ for the signed inertia loss.
  The aperture velocity error was at most 1.06 × 10⁻¹¹. The position
  adjoint discrepancy was at most 5.03 × 10⁻¹⁵. Scale each component
  by max(1, absolute reference) for the 10⁻⁸ check.
- Native traces saw no numerical probes, surface searches or derivative
  rebuilds. The shared inertia reverse visited each graph node once.
  An additional 40 posed cuts with varied dimensions, both rotation
  signs and all four side directions passed the analytical volume
  and rate checks and STEP reimport. Seed 138014 gave a maximum
  scaled volume derivative error of 4.92 × 10⁻¹³.

All 640 central pairs across both step sizes kept their layout.
Each cell gives the number above 10⁻⁶ out of 320 directions and the
worst scaled error. Units of the half step are mm or degrees.
Continuous differences remain sensitive to subtraction at small steps.

| Comparison | Step 10⁻⁶ | Step 10⁻⁷ |
| --- | ---: | ---: |
| Fresh positions | 120 · 2.21 × 10⁻⁵ | 0 · 9.01 × 10⁻⁷ |
| Frozen positions | 120 · 2.21 × 10⁻⁵ | 0 · 9.01 × 10⁻⁷ |
| Frozen normal loss | 40 · 3.50 × 10⁻⁶ | 0 · 3.84 × 10⁻⁸ |
| Continuous properties | 148 · 1.06 × 10⁻⁴ | 250 · 2.10 × 10⁻³ |

## Wider edits

[Move the junction](https://github.com/lassiiter/solidgrad-benchmarks/blob/21959fda2e73cf1f8a98f91ca6690c4638b56b69/results/architecture/a6-junction-c86a9091/expanded.jsonl) from zero offset to
±0.000007, ±0.000010 and ±0.000020 mm, keeping the penetration
constant. All 96 fresh builds matched analytical properties and
rates within 2.06 × 10⁻¹². The two frozen outputs agreed on which
edits to reject. Accepted positions and normals agreed with fresh
results within 4.89 × 10⁻¹⁵.

| End | Replayed | Distance refusal, same layout | Distance refusal, changed layout | Changed B-rep |
| --- | ---: | ---: | ---: | ---: |
| Whole | 24 | 20 | 4 | 0 |
| Split | 16 | 12 | 4 | 16 |

The 16 topology changes occurred at the larger positive offsets,
where a short portion of the second arc becomes a separate face.
The distance refusals occurred at shallow penetration in both
representations. Holding the penetration fixed while rotating the
slot can move a mesh node beyond the 0.001 mm correspondence
threshold. The [subsequent replay check](slot-replay.md) recovered
all 32 unchanged layouts using recorded trim and sample identity.
The other 24 edits still require a fresh capture.

## Cost and regressions

| Cases | Before, µs | After, µs | Before, bytes | After, bytes |
| --- | ---: | ---: | ---: | ---: |
| Whole arcs, 20 | 76.6 | 75.8 | 67,015 | 67,543 |
| Split controls, 8 | 108.4 | 102.0 | 90,947 | 91,471 |
| Repaired splits, 12 | 16,437.4 | 101.6 | 480,648 | 91,471 |

Each time is the median over programs of 11 single-worker recorded
builds per input after warmup. Heap entries are median peak bytes
requested above the live baseline in separate runs. The earlier time
for the repaired group measures failed builds.

Across the earlier 48 transverse exits, median build time moved
from 90.8 to 96.4 µs and peak heap from 77,396 to 77,924 bytes.
For the 88 enclosed cuts, the medians moved from 85.6 to 90.7 µs
and from 72,416 to 72,944 bytes. Each group has one timed run per
revision. Timing differences at this scale need confirmation.

The 176 previous native rows, 352 grid evaluations, 48 tilted
controls and 96 confirmation programs matched byte for byte.
All 832 development rows matched after excluding timings.
All 30 [A5 heap limits](architecture.md#migration-budgets) passed.
The first [timing run](https://github.com/lassiiter/solidgrad-benchmarks/blob/21959fda2e73cf1f8a98f91ca6690c4638b56b69/results/architecture/a6-junction-c86a9091/budgets.json) passed 48/49 limits.
For the one-parameter, depth-eight build, 11.884 ms exceeded the
11.345 ms limit. This cylinder and box case has no sketch arc.
Individual recorded timings ranged from 8.46 to 86.95 ms. The
second run and two further runs each passed 49/49 at unchanged
limits. The three recorded build medians were 8.68, 8.38 and
8.29 ms. The initial miss did not reproduce. Its cause is unconfirmed.
