# Six renderer reports on one CPU build

All six examples pass on kernel `7615292e`, package `target/occt_inner/pkg119`. The native SHA-256 is `c37b91b8feebd89042570e3a042f79eea58f32921f308d5f698f7a854599228c`. The [summary](integration_report119.json) verifies that each result used this binary. The [PowerShell commands](integration_commands119.json) run from the CAD root using the validation scripts from this report. Only the literal short-edge replay needs the external photo program. The [standalone shoulder](../../../../validation/occt_inner/short_side.py) includes its dimensions.

| Reproducer | Check on this build |
| --- | --- |
| [0.05 mm tangent edge](stub_native119.json) | 55 vertices. Backward succeeds on mean squared coordinates. Largest absolute error over five parameters and two fresh central steps is 3.99e−8. |
| [Post on a curved shoulder](crest_fixed119.json) | One valid solid. Volume 48278.6151298 mm³. Sampled distance to and from the independent OCCT boundary below 4.5e−14 mm. |
| [Hollow jar](jar119.json) | 401383.654044 mm³ at height 105 mm with square corners. All eight combinations of two heights, square or rounded corners and solid or hollow pass geometry and derivative checks. |
| [Hollow taper](step_repeat119.json) | One SHA-256 over 32 exports of the same compiled part in one process. The unique file passes OCCT checks including symmetric difference. |
| [Cone](bindings119.json) | Mean radial distance derivatives agree with (96/194, 96/194, 0) within 1.51e−13. The projected position and normal tests also pass. |
| [Five-ring loft](loft_points119.json) | The 160 original points give derivatives (27018.2399913, 7190.1757402, 125915.627528) in double precision. |

## Comparing the same loft loss

The [full vertex objective](loft_objective119.json) now sums 20,160 vertices at 32 input points per ring. Its gradient therefore depends on the additional samples. Its autograd derivatives agree with fresh differences at 16 and 32 profile points, using both mesh dtypes.

The [profile test](../../../../validation/occt_inner/loft_points.py) locates each original point uniquely by position, requires the runner-up distance to exceed twice the nearest distance and sums only those squared coordinates. It matches each fresh build again and uses the original indices for frozen replay. The closed form follows because the squared sine and cosine each sum to half the ring count. For n points, semiaxes a and b and height z, the ring contributes n × ((a² + b²)/2 + z²). For 32 points on each of five rings, the exact derivatives in height, radius and depth ratio are (27018.24, 7190.175744, 125915.62752).

Across both counts and both dtypes, maximum relative error against the formula is below 1.06e−8 and against the two difference methods below 1.05e−8, normalized by the analytic derivatives. Differences use double precision. A 0.001 mm height step hit the local replay tolerance. The final steps are 0.0005 and 0.00025 mm for both lengths, and 0.00001 and 0.000005 for the ratio. This tests a fixed set of material points. A loss summing every vertex changes when sampling changes.

## Nearby controls

All twelve [short sides](short_side119.json) pass for lengths 0.002–0.5 mm before and after a 23° rotation. Five [post variants](crest119.json) and their [position and split-normal probes](crest_fields119.json) include reversed operands and a near-shoulder placement. Three [arc sweeps](arc_span119.json) cover both sides of a half turn. Together with the jars these give 214 integral derivative probes and 198 field probes. These CPU checks concern geometry and differentiation only.
