# Moving spline knots and recovery from measured heights

Automatic seeding previously compared degrees and control points but omitted the knot vectors. With a moving interior knot, the [quadratic reproducer](../../../../validation/occt_inner/knot_motion.rs) reported zero normal motion at (0.26, 0.42). Independent rebuilds measured -0.352427034. With a simultaneous pole edit the predicted rate was +0.307607158 and the measured rate was -0.044819875. The baseline missed eight of twelve OCCT comparisons at a tolerance of 1e-7. The corrected kernel passes all twelve with worst absolute error 2.14e-10.

The kernel now tracks simple interior knot motion in both directions, differentiates the basis recurrence and carries pole and knot contributions through forward and reverse calculations. Automatic synthesis estimates rates from neighboring builds. Callers can also supply knot rates and accelerations directly. The public Rust seed enum gains `BSplineKnot`. Both lifted spline variants now wrap the polynomial patch in `SeededSpline`, which exposes the original patch by dereferencing. Code constructing these variants directly or matching all seeds may require updates.

## Checks

The [full measurements](knot128.json) include the previous results, fresh kernel and OCCT differences, mesh probes, fit histories, held-out samples, STEP hashes and cut volumes. The [audit](knot_report128.json) records maxima and regression counts.

* The [Rust tests](../../../../crates/vcad-kernel-diff/tests/knot_motion.rs) move a knot in each direction and one interior control point of a bicubic patch. Six material locations at two steps agree with independently constructed OCCT surfaces within 2.67e-15 mm for position, 3.82e-8 for velocity and 4.95e-8 for acceleration.
* On a frozen 272-node plan, forward and reverse contractions of position and corner-normal derivatives agree within 5e-15. Maximum errors against rebuilt surfaces evaluated with that same plan are 6.14e-8 for position rate, 2.84e-7 for acceleration and 1.32e-7 for normal rate. These tests hold the sampling plan fixed.
* A moving quadratic knot can have a well-defined position rate and an ambiguous normal rate. An extra corner placed exactly on the knot verifies that the checked pullback rejects that direction while a pole-only contraction remains finite. The unchecked contraction returns NaN for invalid knot directions.

## Independent inverse problem

The [OCCT driver](../../../../validation/occt_inner/knot_motion.py) intersects vertical lines with each of three surfaces, providing 16 heights at fixed physical XY locations. The [Rust evaluator](../../../../validation/occt_inner/knot_samples.rs) receives the current parameters and XY locations. It solves for U and V by bisection on this separable, monotone XY net, then uses the implicit constraint to compute height rates at fixed XY. Only the measured heights enter the residual. The three unknowns are U knot, V knot and one pole's vertical offset in mm. The base and remaining pole geometry are known.

Each target uses the same three starts (0.25, 0.32, 1.25), (0.75, 0.73, -0.95) and (0.5, 0.5, 0). Bounds are 0.1 to 0.9 for knots and -2 to 2 mm for the offset. All nine fits took six to eight residual evaluations. The worst knot error was 1.92e-13 and the worst offset error 1.01e-13 mm. Nine additional physical measurements per target were withheld. Their largest error was 1.02e-13 mm. The final Jacobian condition numbers ranged from 1.84 to 3.52. These noiseless cases are well conditioned. Across 288 Jacobian entries at two steps, maximum absolute error was 1.03e-9 against independent fresh kernel builds and 1.12e-9 against OCCT.

## STEP and reference integration

Each reference and each kernel STEP import had one valid solid and one shell. Both directed cuts measured zero volume for every pair. Sampled distances in both directions were at most 1.78e-15 mm on the vertices, edges and face interiors checked.

Default CadQuery volume differed between the two representations of the first roof by 0.02404 mm³. For this separable bicubic graph, integrate height times the XY Jacobian over each knot rectangle. The integrand has degree at most five per axis. Four-point Gauss quadrature per axis suffices on each span. This check uses OCCT surface derivatives independently of OCCT solid mass properties. It gives 1050.9975 mm³ on the first roof. The largest absolute volume discrepancy across all six solids fell from 0.02175 mm³ at default settings to 3.30e-8 mm³ with OCCT adaptive integration at 1e-10 tolerance.

## Scope and replay

Use the [PowerShell commands](knot_commands128.json) from the repository root. CPU release tests passed 1,057 with four ignored. All 28 Python tests, 27 surveyed operations, the [short shoulder](stub_native128.json) and [three fillet controls](six_fields128.json) passed. The Python module in `target/occt_inner/pkg128` has SHA-256 `400e7a41c3169809d23fd856b03c190a4367f7438b58b357db84e2867286897f`.

Moving-knot support is for polynomial surfaces with simple internal knots and stable span structure. Position rates require degree at least two along the moving axis. Acceleration requires at least three. Automatic matching uses a knot displacement tolerance of 0.001 times the knot range per probe. Moving repeated knots, endpoints, rational weights and changing topology are outside the validated scope. See the [fixed-knot tests](patch.md) for moving intersections and grid convergence.
