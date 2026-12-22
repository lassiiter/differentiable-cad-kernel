# A6 · Signed volume and distant slot construction

At `fa2556c5`, **eight more cuts build with native history**. The
[337-program comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/summary.json) now has 154 closed
builds and 183 refusals. All 146 prior successes retained identical
STEP bytes. All 462 direct and captured imports were valid single
solids with one shell. The eight new solids miss the inertia target.
Four also have a rotation derivative error on a split arc.

## Why the volume changed sign

Of 197 programs moving stock and tool before cutting, 50 previously
built only at the local origin. For the 21 reporting inverted volume,
the specialized constructor had already declined. General sewing
left all 21 native boundaries unpaired. The [instrumented run](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/instrument.py)
at `0f19a8af` reproduced all 337 original decisions. The retained
and value-only calls agreed on the route, operand meshes after
membrane removal and result mesh before fallback.

For each triangle, express the stored single-precision coordinates
as integers with a shared power-of-two denominator. Sum signed
determinants exactly before dividing by six and restoring units.
Repeat around the first vertex. The [integer sums](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/determinants.py)
agree with the original world signs in all 21 cases. The largest
relative discrepancy was 5.0 × 10⁻¹⁴. All 21 signs turn positive
around the nearby point. A closed mesh has the same sum at either
origin. These had 13 to 154 unmatched directed triangle edges each.
Eight had incorrectly oriented horizontal cap triangles as well.

| Case | Radius, mm | World sum, mm³ | Nearby sum, mm³ | First failed check |
| --- | ---: | ---: | ---: | --- |
| 52 | 1 | −258,816,267.8 | 2,358.59 | Vertex on tool plane |
| 53 | 1 | −258,816,585.7 | 2,358.59 | Vertex on tool plane |
| 65 | 0.001 | −0.772738 | 3.276 × 10⁻⁶ | Profile turn and tangency |
| 66 | 0.001 | — | — | None, cut completed before translation |

The [trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/decision.jsonl.gz) also shows lost precision in
the operands. In case 52 at x = 10⁸ mm the 20 mm stock spans just
16 mm on the float mesh. Its volume is 2,400 instead of 3,000 mm³.
Neither moving the summation origin nor taking an absolute value can
repair the missing topology. Signed volume, reciprocal boundary and
unchanged difference checks remain in force. Tests include reversed
shells, missing twins, a skipped interior cut and disjoint operands.

## Repair before sewing

The [profile recognizer](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent.rs)
estimated an angular step from the first chord. Multiplying that
estimate by the station count amplified subtraction error. Case 65
missed a full turn by 2.61 × 10⁻⁸ radians and its end normal by
5.08 × 10⁻⁹. At the local origin these errors were below 2 × 10⁻¹⁴.

When world coordinate rounding exceeds the angular tolerance times
radius, estimate the resolution of each station coordinate using
its derivative with respect to sweep. Use the best resolved one to
propose one Newton correction. Check every sample in each coordinate
against the radius-scaled angular tolerance and coordinate rounding.
The existing absolute position, full turn, tangent, spacing and trim
checks still apply. An unresolved correction leaves the original
estimate in place. Stock, tool and solved intersections stay in their
world frame. The new path never substitutes a translated local cut.

The eight [recovered cases](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/after-native.jsonl.gz) are 65, 71,
81, 87, 97, 103, 113 and 119. The tool moves after extrusion.
The 13 remaining inversions include eight plane failures at 10⁸ mm
and five sketch placements. Cases 60 and 61 both measure zero gap
and remain refused. Case 46 still builds only in world coordinates.
The 26 open trims, two no-removal reports and one watertightness swap
are unchanged, leaving 42 local-only builds.

## Geometry and derivative limits

Both grids (48 and 128) have paired triangles, outward caps, positive
signed volume and Euler characteristic two on all eight. Against
[section integration](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/reference.py),
peak relative volume error was 1.60 × 10⁻⁵ on the meshes and
2.41 × 10⁻¹⁰ on [STEP reimport](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/after.jsonl.gz). Maximum
component error after inverse translation was 5.54 × 10⁻⁷, above the
10⁻⁸ target. The earlier 15 inverse and 57 direct world misses
remain on the 78 completed cuts translated last. Count the eight
new misses separately. Of [48 neighbors](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/neighbor.jsonl.gz),
40 now build, up from 32. Twenty miss the property target. In
[48 additional random placements](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/extra-new.jsonl.gz)
(seed 153), all 48 build and import against zero prior builds.
Only 14 meet the full property target. This is development evidence.

On [16 retained captures](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/probes.jsonl.gz) the two opening
positions and their rates agree with the independent section within
7.77 × 10⁻¹⁰ and 1.48 × 10⁻⁸ respectively. Mesh transpose checks
agree within 1.69 × 10⁻¹⁰ with zero local probes or full fallbacks.
The volume Jacobian peaked at 9.91 × 10⁻⁹ error, inertia Jacobian at
1.63 × 10⁻⁷. Value-only captures exported the same files. Forward
probes without history refused at all three sizes.

**Rotation error on split ends at `fa2556c5`.** All 128
retained central comparisons kept their layouts. At 10⁻⁴ and 10⁻⁵
degrees, both frozen and fresh velocities differ from the analytic
result by up to 0.01686 radii per degree. [Station comparisons](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/split-rate.jsonl.gz)
locate this on the opposite circular end of 81, 87, 113 and 119.
It also occurs when translating last. The local controls agree
within 2.40 × 10⁻¹⁰. Matching forward and reverse implementations
alone cannot detect this. The [subsequent correction](slot-meridian.md)
restores the missing rotation at the shared edge.

The [weighted inertia graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs)
requires a direct cube as the left input to a difference. It
refused all 16 retained calls on the recovered cuts. Of [192
placement controls](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/reverse.jsonl.gz), 20 failed construction,
eight required a closed capture, 60 refused the reverse pass and
104 returned it. All 60 refusals used translated stock. Four of
the returned pullbacks differed from the weighted Jacobian by
more than 10⁻⁸ after normalization. Keep this separate from mesh
motion and from the eight strict property misses.

## Verification and cost

[Release checks and replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/manifest.json) include 1,310 Rust
passes, five ignored, five trace passes, 1,253 Python passes and 18
optional skips. Both local IDR controls, the 96 confirmations and all
2,344 regression records matched their prior results apart from
binary identity. Existing cylinder, placement, short-edge and trim
checks matched, including five tilted cylinder volume discrepancies.
[A5 budgets](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/budgets.json) and [replay cost](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/replay-cost.json)
passed. On the 146 unchanged solids the median paired ratio for
[direct export](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/cost.jsonl.gz) was 0.9994. On the eight new
solids a successful export took a median 449 µs versus 9,949 µs
to refuse previously. These calls perform different work.
