# A rectangular through-cut in a curved roof

The [earlier STEP trial](trim.md) identified a failure when the kernel had to make the cut itself. At `92cc267b`, subtracting a box from an imported roof triggered a volume disagreement and fell back to 2,328 triangle faces. The result lost 0.15887552 mm³. The same public difference now keeps ten faces without a fallback. OCCT imports one valid shell and solid with 24 edges.

## Geometric construction

The new path requires a rectangular block with a complete single-span polynomial roof and straight edges. The planar coordinates of its control net must be affine in the spline parameters. The cutter must be an aligned rectangular block strictly inside the perimeter and extend below the bottom and above the control hull. These conditions give four isoparametric intersections. Contracting one direction of the control net yields the exact spline for each edge. The boundary representation retains four shared curves and 48 chord intervals per edge for meshing. Blind cuts, open notches, oblique walls, non-affine control grids and other Boolean operations continue to use existing paths.

The [independent OCCT check](../../../../validation/occt_inner/roof_check.py) builds four solids at X rotations of 0, 23, -31 and 57 degrees, each translated by (2, -3, 1) mm. Cases include a depressed roof, off-center openings and two poses of the same roof. For the five parameters (rise, x, y, width, depth), the uncut surface height is 8 + 16 rise u(1-u)v(1-v). Integrating over the base and subtracting the opening gives volume and its exact gradient. OCCT central differences with steps 0.002 and 0.001 mm agree with this gradient within 5.45e-7 mm². The largest OCCT reference volume discrepancy is 4.35e-8 mm³.

The [public API probe](../../../../validation/occt_inner/roof_cut.rs) repeats every case at 24 and 128 segments. All eight STEP checks pass. The largest absolute error in the STEP volume against the integral is 5.69e-13 mm³. The largest sampled distance between the exported and OCCT edge sets is 5.28e-8 mm. The test checks vertices and five interior samples per edge in both directions. The frozen meshes have no incidence defects.

## Differentiating the moving opening

The roof and wall constraints alone leave each interior trim sample free to slide. At a fraction t between the two opposing end planes, signed distances satisfy (1-t) d₀ − t d₁ = 0. The kernel now uses this third equation in forward, reverse and second-order solves. Rust code using a `Topology` struct literal needs its new `trim_stations` field. The stations describe this construction and are not persisted as edit history in STEP.

The [raw comparisons](roof142.json) include a control that clears the 188 stations on the first 24-segment case. The STEP hashes are identical. The control's forward and reverse contractions agree within 3e-15 but miss central differences by up to 1.779. Its largest per-vertex velocity error is 1.0365. After the fix the following are maxima over all 80 checks, using two steps of 0.0005 and 0.00025 mm and rebuilding both perturbed solids with the same mesh plan.

| Quantity | Maximum absolute error |
|---|---:|
| Vertex velocity, Euclidean norm | 1.30e-11 |
| Vertex acceleration, Euclidean norm | 2.12e-7 |
| Weighted position derivative against central differences | 7.60e-11 |
| Weighted position derivative, forward against reverse | 3.56e-15 |
| Volume derivative against central differences | 4.98e-8 |
| Volume second derivative against central differences | 1.36e-4 |

## Mesh limitations

Fixed-plan derivatives describe the triangles. The largest volume gradient gap to the smooth integral is 0.3891 mm² at 24 and 0.1232 mm² at 128. Recapturing the mesh on both sides of each perturbation changes triangle indices on at least one side in all 80 checks. Fresh mesh volume differences miss the integral derivative by as much as 79.51 mm² at 24 and 13.16 mm² at 128. This remains a separate accuracy problem.

## Reproduction

Run the [PowerShell entries](roof_commands142.json) from the CAD root. The [regression audit](roof_report142.json) records 1,068 passed Rust tests with four ignored, 28 Python passes and 27 passing operations. The [renderer integration checks](integration_report142.json) and [fillet fields](six_fields142.json) use the same CPU extension in `target/occt_inner/pkg142`, SHA-256 `1a4c36c23cdaa6d51c1bb4aa6cb86c2774fe6231227ef503c817f5d9e059e5c9`.
