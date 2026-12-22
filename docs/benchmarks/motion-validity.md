# A5 · Motion validity at a bore seam and a tangent fillet

[Kernel d34b4c42](https://github.com/lassiiter/solidgrad/tree/d34b4c42ffbac3d488082789a1cf42f614efc7dd)
brings the [recorded seam constraint](rim-motion.md) into ordinary
Rust and Python captures. A through-hole can have a well-defined
volume derivative while the indexed mesh has no full gradient.
The [evidence archive](https://github.com/lassiiter/solidgrad-benchmarks/tree/b43846e6e3b551813650ec1e2900167d53c1277b/results/architecture/a5-validity-d34b4c42) includes both outcomes and the
earlier failures.

## A shared point with two required velocities

Consider a radius-1.5 cutter through a 20 × 10 × 6 plate. Spinning
the tool around its own axis leaves the solid unchanged. The grid
used to split the cap stays fixed. The cylinder's chart meridian moves
at 1.5π/180 per degree. When the two share a vertex the requested spin
cannot satisfy both constraints. A finite derivative from just one
of the two witnesses can therefore be wrong.

| Cutter angle in degrees | Previous peak mesh speed | Current spin result |
| --- | ---: | --- |
| 0, ±360 | 0.02618 | Refused at coincidence |
| ±0.000001 | 0 | Refused for ambiguous correspondence |
| ±0.02, 5, 90 | 0.02618 | Accepted with unchanged rates |

These nine captures retained the intermediate solids. The same
restrictions applied to the full position pullback, normal-only
pullback and zero-weight pullback. All nine volume rates for spin
were zero. All nine radius columns had unit peak position speed.
With `retain_for_grad=False`, numerical matching previously returned
zero spin speed even in the four regular cases. All nine requests for
spin now fail explicitly in that mode. Recreate the capture with
`retain_for_grad=True` to differentiate a free meridian. The radius
columns still work. The moments Jacobian already required retained
solids.

[Ordinary capture](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion/capture.rs)
requests construction history during the original build for a
potentially moving axial tool. It keeps the affected parameter
indices and the reason for refusal. The [gradient checks](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs)
run before the zero-weight shortcut. They leave independent columns,
continuous observations and value-only use available. A repeated
scalar subexpression subtracted from itself can establish constant
spin. More general cancellations may need the recorded directional
API. The check covers axial XYZ rotations of cylindrical cutters
through translations, subsequent cuts and rigid output placements.
It does not certify arbitrary tool tilts or other Boolean families.

The [two-hole regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/rim_motion.rs)
compares ordinary capture with the recorded graph at two resolutions.
Both refused the four incompatible spin columns and corresponding full
gradients. The other 36 columns agreed to within 8.35 × 10⁻¹⁶. All
four regular full gradients agreed within 10⁻⁹.

The [optimizer tests](../../tests/optimization/test_bore_events.py)
first reproduced nine failures in ten tests. The ten now pass along
with two backtracking checks. An initial refusal stops the mesh solver
before loss evaluation or Adam. From 0.02°, a trial clamped to 0° was
rejected with the loss guard disabled and layout changes permitted.
With one attempt the optimizer restored the angle and auxiliary
variable. With two it accepted 0.01° and the half step in the auxiliary
variable. The new check supplements the existing layout guard. Ordinary
accepted gradients still use the checked parameter loop.

## Replaying earlier controls

The [original spin sweep](through-cut-rims.md#spin-and-replay) and
20 neighboring angles produced 29 closed meshes with zero volume
rate. The nine original angles are in radians. At zero and ±10⁻⁷,
the motion check stopped before the replay loop. Of the remaining
78 central comparisons, 76 passed with maximum component error
1.02 × 10⁻⁸ or less. At ±5.5 × 10⁻⁷ rad, the 10⁻⁵ degree step
changed topology and replay refused both cases. The smaller steps
passed. The original sweep attempted 27 comparisons and accepted
22. The same nine angles now yield 16 accepted comparisons, two
topology refusals and nine unattempted comparisons. Six prior matches
at ±10⁻⁷ rad are no longer claimed. Their frozen grid was stationary
but ownership of the meridian could not be established.

## Rank loss at a rounded corner

A box fillet needs a different response to redundant constraints.
At each trim the wall, two cylinders and a sphere have parallel
normals. Those four equations constrain just one velocity component.
The minimum-norm solution for a unit radius increase is effectively
zero. The actual trim moves inward along both adjacent walls.

The [rank regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fillet_motion.rs)
checks all 24 trims on 20 fixed or seeded boxes and a side-10 cube
at radius 4.9999. Four additional tangency equations supply two
independent in-plane directions. For each trim, subtract the original
corner from the trim point and divide by radius to get its expected
velocity. The squared length is two, so using these vectors as
weights gives a radius gradient of 48 per box.

- All 504 completed solves and graph velocities agreed with this
  reference to within 6.01 × 10⁻¹⁵. Maximum reverse error was
  1.07 × 10⁻¹³. All 504 deliberately inconsistent systems failed.
- The [rim unit test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/rim_motion.rs)
  also rejects injected parallel and nearly parallel cap and wall
  normals even for zero motion and zero loads. Those are synthetic
  support faults. The fillet rank deficiency occurs on valid geometry.

## Verification

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/b43846e6e3b551813650ec1e2900167d53c1277b/results/architecture/a5-validity-d34b4c42/manifest.json) records commands, hashes, limitations and
test counts. All ten A0 workloads met both paired time budgets and
the heap limits. The native traces and compatibility check matched
the prior checkpoint byte for byte. The A0 timings do not measure
the extra recording cost for an independently spinning tool.

During parallel compilation and testing, the existing pattern
synthesis check measured 19.35 ms against a 10 ms limit. The test
passed in isolation and in a subsequent full Python run after the
other jobs finished. The timing threshold is unchanged.
