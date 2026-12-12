# Angular acceleration in frozen CAD derivatives

The [rim study](rim_motion.md) stopped at first order for rotation. At kernel `cc5114d0` the [new mixed-motion regression](../../../../crates/vcad-kernel-diff/tests/rim_band.rs) failed immediately on a torus with a Rotate seed. The Rust directional second derivative now accepts rotations on planes, cylinders, spheres, cones and tori. Use world-space derivatives for the reference point, spatial angular velocity in the velocity seed and its derivative in the acceleration seed. The implementation combines multiple angular seeds before computing the quadratic terms.

## Implementation and failure checks

- The [nested dual lift](../../../../crates/vcad-kernel-diff/src/lift.rs) differentiates each direction d using d' = w cross d and d'' = alpha cross d + w cross d'. The [implicit equations](../../../../crates/vcad-kernel-diff/src/implicit.rs) evaluate curvature in a moving frame and restore centripetal and Coriolis acceleration.
- The [second-order solve](../../../../crates/vcad-kernel-diff/src/second_order.rs) reuses the first-order choice of constraint rows, including contact, material and partial revolution constraints. Spin about a meridian plane's own normal cannot change its cut. The changing-sweep test adds 0.8 rad per parameter unit of that spin. Both frames give the same volume curvature to within 2e-13.
- A boundary point satisfies t dot (x - B) = 0 for the moving branch anchor B and tangent t evaluated at B. Holding the tangent fixed missed an acceleration of 0.9232 in the cylinder cap test. The second derivative includes twice the dot product of t' with x' - B'. On the cone, small residuals divided by the squared step also mattered. [Replay](../../../../crates/vcad-kernel-tessellate/src/frozen.rs) now tries one extra Newton step near convergence and keeps it only when the residual decreases.
- [Band motion](../../../../crates/vcad-kernel-diff/src/band.rs) differentiates the moving axis as well as both endpoint spins. Across 12,180 vertices of a five-arc fillet, fresh rebuilds at steps 0.001 and 0.0005 gave maximum velocity and acceleration errors of 4.40e-6 and 3.03e-6. Rotation was combined separately with height, radius and arc-center motion, plus a rigid control.

The [development logs](angular_development126.json) include a failed test assumption. Complete circular rims follow the original ray projected into the tilted plane. The initial pointwise test incorrectly assumed that spin around the axis would move that ray. The [corrected tests](../../../../crates/vcad-kernel-diff/tests/angular_second.rs) check projection analytically and compare against replay with both supports rotating together or only the cap rotating. Across eight replay probes the maximum velocity and acceleration errors were 1.28e-8 and 1.13e-6.

## Independent geometry and derivative comparisons

The [OCCT driver](../../../../validation/occt_inner/angular_second.py) constructs a box, sphere, cylinder, truncated cone, torus, rounded box, drilled box and annular sector. [All eight STEP imports](angular126.json) are valid with one solid and one shell each. Both subtraction directions report zero volume. The worst of 902 vertex and edge samples was 1.12e-14 mm from the opposite shell or closer. These samples do not bound the unsampled boundary. Relative STEP volume and area discrepancies stayed below 9e-16 and 5e-16. The tessellated volume error reached 2.02e-4 relative.

At 145,178 mesh nodes the maximum analytic velocity and acceleration errors were 1.63e-14 and 1.06e-14. For a second check we integrated the moving mesh centroid and compared with five-point differences of independently transformed OCCT solids at steps 0.004 and 0.002. Peak centroid, velocity and acceleration gaps were 5.50e-5, 4.29e-5 and 3.90e-5 in mm and its derivatives. For the nonrigid sector with sweep 137 degrees plus (0.45 t - 0.16 t^2) radians and x tilt 0.3 t radians, native volume curvature was -212.795631 against -212.8 from OCCT and the section formula.

## Recovering sweep and yaw

The [Rust evaluator](../../../../validation/occt_inner/angular_mesh.rs) supplies position derivatives along each coordinate and their sum. The [solver](../../../../validation/occt_inner/angular_fit.py) uses polarization for the mixed term and a damped Newton iteration on the two planar centroid coordinates. It shifts indefinite Hessians, caps steps at 0.65 rad and backtracks on the actual loss. Radii 7 and 12 mm and height 14 mm are known. Only the two OCCT centroid coordinates enter the objective. Bounds are 50 to 275 degrees for sweep and -100 to 100 degrees for yaw. Both starts (89, -32) and (238, 32) were used for both withheld pairs (131.4, -22.5) and (204.2, 8.8).

| Evaluator | Successful fits | Maximum sweep error | Maximum yaw error |
| --- | ---: | ---: | ---: |
| [1,028 nodes](angular_fit126.json) | 4/4 | 0.002387 deg | 0.001194 deg |
| [2,052 nodes](angular_dense126.json) | 4/4 | 0.000597 deg | 0.000299 deg |
| OCCT rebuilds with numerical derivatives | 4/4 | 2.80e-9 deg | 5.63e-9 deg |

Every native prediction exported as one valid solid with one shell. Maximum imported centroid error fell from 8.62e-5 to 2.16e-5 mm with refinement. At the denser setting, peak directional second derivative errors at the starts were 4.74e-6 against fresh meshes and 5.87e-5 against OCCT. These are noiseless tests on a known family. Mesh bias remains measurable.

## Reproduction and scope

Run the [recorded PowerShell commands](angular_commands126.json) at the CAD root. The [audit](angular_report126.json) includes the raw angular test output, 1,048 passing Rust tests, four ignored tests, 28 passing Python tests and 27 CPU operation checks. [Three rotated fillet controls](six_fields126.json) passed. These are directional second derivatives in Rust on fixed topology. No second-order Python binding or general implicit spline acceleration is established here.

## Two-resolution recovery

For a circular sector with equal angular subdivisions of width d, the polygon's centroid along each bisector has a factor cos(d/2). Continuous angular integration gives sin(d/2)/(d/2) instead. The radial factors are identical for the two polygons bounding this annulus. The ratio of polygonal to smooth centroid is therefore (d/2) cot(d/2), with leading error proportional to d squared. Halving d allows Richardson extrapolation of the centroid, its Jacobian and its Hessian on this fixed branch.

The [refinement check](../../../../validation/occt_inner/angular_refine.py) evaluates both meshes at every trial and combines each result as (4 fine - coarse)/3. It requires 1,028 and 2,052 nodes, corresponding to four rails of 256 and 512 intervals each. This is a validation-level calculation specific to the sector family. The kernel still returns each individual mesh's derivatives.

[All eight fits](angular_refine126.json) passed, including the original four and both starts for two new withheld pairs (106.9, 17.6) and (243.1, -45.7) degrees. The loss still uses only the two centroid coordinates from OCCT. The maximum sweep and yaw errors were 7.00e-9 and 4.38e-9 degrees or less. All eight predicted STEP models imported as one valid solid and one shell, with maximum centroid discrepancy below 3.78e-10 mm.

At six additional points the largest component errors against independent polar integration were below 1.10e-10 for each of the centroid, Jacobian and Hessian, using radians. Across the original starts and three directions at two steps, first and second directional derivative errors were below 5.61e-6 and 4.75e-6 against both rebuilt meshes and OCCT. Both original single-resolution JSON results reproduced byte for byte. The exact-data accuracy here does not establish performance on noisy measurements or other topologies.

## Explicit reruns of ignored tests

The [supplemental audit](angular_extra126.json) and [PowerShell commands](angular_extra_commands126.json) cover all four tests ignored by the default suite. Both rim diagnostics ran, with zero boundary and non-manifold edges. The native STEP reader passed on [six OCCT cavity models](void_external126.json), including a solid with two cavities.

The [flywheel optimizer](flywheel126.json) stopped at printed dimensions of 12 and 4.9586 mm. At those rounded values the smooth mass decrease is 13.305% and the inertia shortfall is 0.597%. The objective penalizes inertia deviation while rewarding mass reduction. The separate Python model passed STEP and derivative checks at both printed endpoints.
