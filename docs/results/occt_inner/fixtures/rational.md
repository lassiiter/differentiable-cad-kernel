# Rational curve and surface evaluation

A polynomial and a rational quadratic arc on [-2, 3] had endpoint tangent magnitudes of 1.4000 and 0.98995 at the left end. The correct magnitudes were 2.8 and 1.979899. Clamping the finite difference at the endpoint halved its span while the denominator stayed unchanged. A second failure came from a fixed threshold on the homogeneous weight sum. Scaling all weights by 1e-40 collapsed both the quarter circle and its cylindrical extrusion to the origin. Inserting a knot could also discard legitimate small weights.

The evaluator now computes analytic basis derivatives on the active span, with the interior limit at endpoints. Rational sums use a common weight scale and a local Cartesian origin. Surface derivatives apply the quotient rule through second order. Homogeneous conversion preserves nonzero small weights. This covers finite positive weights in the tested range. It does not establish accuracy for arbitrarily ill-conditioned weight ratios.

## Independent checks

The [CPU probe](../../../../validation/occt_inner/rational_probe.rs) evaluates a radius 7 mm arc and quarter cylinder of height 12 mm at common scales 1, 1e-40 and 1e40. [OCCT](../../../../validation/occt_inner/rational_reference.py) independently constructs the rational surface with ordinary weights and the polynomial surface with unit weights. The lower boundary provides the curve and its U derivative. Geometry must stay unchanged across all common scales. Six curve and five surface locations per scale include both endpoints. Each row requires all vector errors below 1e-11.

| Maximum Euclidean error | Before | After |
|---|---:|---:|
| Arc position, mm | 7 | 9.16e-16 |
| Position after knot insertion, mm | 7 | 2.52e-15 |
| Polynomial tangent | 1.401 | 4.48e-16 |
| Rational tangent | 2.32 | 5.56e-16 |
| Surface position, mm | 13.893 | 1.99e-15 |
| Surface U / V partials | 2.32 / 4 | 1.00e-15 / 1.45e-15 |
| Unit normal | 1.415 | 3.15e-16 |

The [raw comparison and test log](rational129.json) records 33 failing rows before the change and zero afterwards. All 26 NURBS crate tests passed, including analytic cylinder curvature and endpoint checks. The separate parameter differentiation probe still reports `DowncastFailed(BSpline)` in this revision. [PowerShell replay](rational_commands129.json) uses baseline `370380bf`.
