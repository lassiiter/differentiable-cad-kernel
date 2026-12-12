# Moving spline intersections and inverse roof fits

The [baseline and final Rust logs](patch_report127.json) show the previous second-order rejection of bilinear and polynomial B-spline constraints. Both now return analytic acceleration rows. Separate from the constraint failure, a fresh tessellation could change the order of interior samples on a cubic roof. Comparing by index then gives spurious large derivatives. The new grid keeps material coordinates and connectivity fixed on complete clamped single-span patches of degrees one through three with linear, uniformly parameterized edges. Holes, trimmed boundaries and adaptive requests retain the trimmed mesher. Equal-length candidates there now use edge indices to break ties.

## Surface checks

At a sliding intersection, solve for the two parameter velocities from the vertex velocity minus the material velocity. Project the sum of material acceleration, the two mixed terms and the quadratic form of the second surface partials onto the unit normal. This eliminates parameter accelerations. A rank-deficient frame, unsupported seed or disagreement of derivative limits across a crossed knot returns an error in the tested cases.

The [Rust probes](../../../../crates/vcad-kernel-diff/tests/patch_second.rs) and [independent OCCT evaluator](../../../../validation/occt_inner/patch_second.py) use a bilinear patch and a nonuniform degree (3, 2) patch with moving poles. Each has four moving sample locations and two central steps of 0.0005 and 0.00025. The [16 comparisons](patch127.json) give maximum position and unit normal errors of 1.84e-15 mm and 3.73e-16. Velocity error stays below 3.15e-7 and the normal acceleration residual below 2.84e-8. Two orthogonal trim planes supply X and Y acceleration from fresh kernel differences, so only Z in the solved vector is inferred from the patch row. Maximum full-vector error against OCCT is 4.79e-8.

## Solids and curvature

The [solid tests](../../../../crates/vcad-kernel-diff/tests/patch_solids.rs) export a twisted ruled loft and a box with a bicubic roof. OCCT builds separate references by lofting two rectangles and by sewing a spline face to five planar faces. Both STEP imports are valid with one solid and one shell each. Both directed cuts have zero measured volume. Maximum sampled distance in either direction is 2.95e-15 mm over vertices, three points per edge and twelve per B-spline face. Sampling cannot certify a global distance bound.

The loft volume is h times (56 + 152 cos(phi)/6) from the interpolated section determinant. For the roof each cubic Bernstein polynomial integrates to 1/4. Lifting two pairs of interior poles by A and B gives volume 120 times (h + (A+B)/8). Five-point OCCT volume differences at steps 0.01 and 0.005 agree with analytic first and second derivatives to 3.61e-10 relative or better.

| Solid | Analytic V, V', V'' at zero | Relative error of mesh V'' at 16 / 32 / 64 / 128 |
|---|---|---|
| Loft | 644.366251, 47.890248, -35.820755 | all below 4.1e-15 |
| Roof | 1039.5, 100.5, -21 | 0.0024594 / 0.0013882 / 0.0003484 / 0.00008717 |

The explicit roof grid has a minimum resolution of 24. All eight meshes have one incidence in each direction per edge. The reverse volume derivative agrees with the forward contraction within 1.88e-12 absolute. Fresh rebuilds at steps 0.001 and 0.0005 retain triangle indices. Maximum vertex velocity and acceleration errors are 2.17e-7 and 1.09e-7.

## Inferring the hidden heights

Only OCCT volume and centered Y first moment enter the [solver](../../../../validation/occt_inner/patch_fit.py). Base dimensions are known. The [Rust evaluator](../../../../validation/occt_inner/patch_objective.rs) receives a resolution and the two trial heights. It contracts volume and moment gradients with the kernel pullback. Both observables are affine in the heights for fixed XY, so one linear solve suffices. Starts (1, 5), (5, 0.5) and (2, 2) mm are reused for every target. The targets (3.2, 2.1), (0.75, 4.3) and (3.65, 3.65) mm are used to generate measurements and score solutions. Nine surface heights per target are held out for scoring via OCCT.

| Discretization | Worst Jacobian error vs OCCT | Worst fitted parameter error, mm | Worst held-out height error, mm |
|---|---:|---:|---:|
| 64 | 0.02193 | 0.003831 | 0.001068 |
| 64 and 128 | 1.106e-5 | 1.719e-6 | 4.490e-7 |
| 32, 64 and 128 | 9.446e-7 | 1.512e-7 | 4.021e-8 |

The two-level result uses (4 fine - coarse)/3 on values and Jacobians. It narrowly misses the 1e-5 OCCT derivative target. Combining two such pairs with weights 16/15 and -1/15 clears it. The [27 fits and derivative checks](patch_fit127.json) include direct fresh mesh and OCCT differences at the first start, with steps of 0.01 and 0.005 mm. Worst fresh mesh error across methods is 7.81e-10. These are well-conditioned, noiseless two-parameter fits. The fixture does not establish recovery with unknown dimensions, moving knots, rational weights or changing topology.

## Replay

Use [the exact PowerShell commands](patch_commands127.json) from the CAD root. The [audit](patch_report127.json) binds the survey and Python controls to the extension hash. The [0.05 mm shoulder](stub_native127.json) again yields 55 vertices with all five gradients within 3.99e-8 of fresh central differences. All [twelve shoulder controls](short_side127.json) pass for lengths from 0.002 to 0.5 mm before and after rotation. The [three fillet controls](six_fields127.json) check positions and split normals.

Release tests passed 1,054 with four ignored. All 28 Python tests and 27 surveyed operations passed on CPU. The Python extension SHA-256 is `4ff35fbd10970b2b6419aba8babe81b08e8bff266e93cfc54a325c1901ee346a`.
