# Differentiating rational patches

The [quarter cylinder](rational130.json) previously failed to lift in both differentiation orders. It now succeeds for common weight scales 1, 1e-40 and 1e40, while retaining the [geometry correction](rational.md). The public Rust `SurfaceSeed` enum adds `NurbsWeight` for the absolute rate of one rational weight at a fixed Cartesian pole. Exhaustive matches may need updating.

The kernel separates poles, weights and knots during seed synthesis. A fixed common scale normalizes the homogeneous derivatives. The position pullback uses B times (pole minus surface position) divided by the weight sum. For material normals, the kernel also differentiates this expression in both parameter directions. A basis function with zero value can still have a nonzero boundary derivative. Affine propagation preserves knot and weight rates and transforms the Cartesian poles.

## Geometry, fields and mesh accuracy

The [Rust tests](../../../../crates/vcad-kernel-diff/tests/rational.rs) use a single-span roof and a roof with moving internal knots along U and V. Both vary three interior weights and one pole. [OCCT](../../../../validation/occt_inner/rational_motion.py) builds each weighted surface independently and sews it to five planar faces. Both native STEP imports and references have one valid solid and shell. The two directed cuts measure zero volume in both cases. The largest sampled two-way distance is 4.36e-15 mm over vertices, edge samples and face interiors.

* Across 84 comparisons at fixed surface coordinates, OCCT position, velocity and acceleration errors are below 7.33e-15 mm, 4.54e-8 and 1.38e-7. The two steps are 0.0005 and 0.00025. Reference weights stay at natural scale for all three common scales tested.
* At requested resolution 16, fresh mesh rebuilds preserve triangle indices and agree on vertex rates, acceleration and split normal rates within 7.19e-8, 2.93e-7 and 1.95e-7. The combined forward and reverse contractions agree within 7.11e-15. Scaling every weight together gives a reverse rate bounded by 2.71e-14.
* The earlier multi-span plan had 68 edges with incorrect incidence. Explicit grids now accept ordered straight natural boundaries with variable parameter speed. Curved or backtracking edges fail that test. Both roofs have zero bad edges and zero inverted roof triangles at 16, 32, 64, 128, 256 and 512. The grid floor is 24.

[Raw results](rational_motion130.json) compare mesh volume and derivatives against a five-point reference that integrates height times the projected Jacobian on each OCCT knot rectangle. Both quadrature orders 16 and 24 and steps 0.01 and 0.005 are retained.

| Relative error at 512 | Volume | First derivative | Second derivative |
|---|---:|---:|---:|
| Single span | 2.72e-7 | 5.53e-6 | 4.25e-5 |
| Multiple spans | 7.73e-7 | 2.35e-5 | 8.57e-4 |

The multi-span second derivative has 31.9% relative error at the coarsest setting. Differentiating a coarse mesh can be accurate for that mesh and still miss the continuous quantity. The [direct integration check](../../../../validation/occt_inner/rational_quad.rs) uses nested duals on the base knot rectangles. The [independent OCCT check](../../../../validation/occt_inner/rational_quadrature.py) moves the knots and integration limits on each rebuild. At order 32 the worst absolute errors across all six OCCT stencils per shape are 3.08e-8 for volume derivatives and 1.22e-8 for roof area derivatives. This [integration experiment](rational_quad130.json) uses full patches and vertical walls. Public mesh volume semantics are unchanged.

## Recovery from physical measurements

The [trial evaluator](../../../../validation/occt_inner/rational_samples.rs) solves for both surface coordinates at each XY by Newton iteration. It obtains the height Jacobian from the implicit normal constraint. It receives trial parameters and XY positions only. The independent reference uses OCCT line intersections. The base dimensions, remaining poles and other weights are known. Sixteen heights enter the residual. Nine other heights are withheld.

Three fixed starts (1, 1, 0), (2.5, 0.35, -0.8) and (0.3, 2.4, 1.3) use weight bounds [0.15, 3] and vertical offset bounds [-2, 2] mm. The targets are (1.7, 0.6, 0), (0.65, 1.45, 0.8) and (2.15, 1.85, -0.5). All nine noiseless fits took six to nine residual evaluations. Maximum errors are 2.46e-12 in weights, 4.21e-13 mm in offset and 3.06e-13 mm in withheld heights. Across 288 Jacobian entries, maximum absolute error is 1.98e-10 against fresh kernel differences and 1.12e-9 against OCCT.

With noise of 0.001 and 0.01 mm RMS, the same fixed start (1, 1, 0) and bounds are used in six comparisons with a separate finite-difference OCCT solve. The optimizers agree within 9.68e-9 in weights and 9.05e-10 mm in offset. The underlying parameters are sensitive to noise. The maximum absolute weight error reaches 0.272 and the offset error 0.0718 mm. The largest withheld RMS error is 0.00802 mm. These are deterministic samples using seed 73013.

## Limits and replay

At this revision, tolerance-based meshing still bypasses the grid. The [audit](rational_report130.json) records 68 open edges for all four multi-span chord settings. At requested 0.002 mm the largest measured vertical errors at triangle centroids and edge midpoints are 0.0142 and 0.0189 mm. Vertical error on these graph surfaces can exceed the shortest distance. The four requested settings are 0.2, 0.05, 0.01 and 0.002 mm.

Only positive finite weights, simple moving interior knots in the supported degree range and stable topology are covered. This is Rust kernel coverage. The [fillet controls](six_fields130.json) and [short shoulder](stub_native130.json) exercise the Python package separately. [Exact PowerShell commands](rational_commands130.json) include the earlier failed mesh check and the final replay order.

The fresh release rerun passed 1,063 Rust tests with four ignored. The CPU package passed all 28 Python tests and the 27-operation survey. The native SHA-256 is `5eb47dc59ca1e46a975f92a1f9720e2c2a68031a7bdecde7f926036a81650d63`.
