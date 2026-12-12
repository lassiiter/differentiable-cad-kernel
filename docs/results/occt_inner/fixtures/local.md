# Local spline refinement and recovery from volume

Both roofs from the [adaptive grid audit](adaptive.md) now pass the 0.0001 mm sampled chord check within the previous vertex budget. The [OpenCASCADE search](dense134.json) found its largest distance at 0.0000999984 mm. That leaves very little margin. The measurements cover two rational bicubic roofs on planar boxes and cannot certify an arbitrary surface or a continuous maximum.

## Preserving the surface and its seams

Before spending the remaining budget on a uniform grid, the kernel bisects shared edges that exceed a requested limit. Each pair of adjacent triangles uses the same new surface sample. Triangles with one, two or three split edges are retriangulated in their original winding. The four straight outer edges are untouched. The point budget is the four corners plus 257² interior samples, excluding the other faces. The trial can split for up to four passes. If it cannot pass within the budget, it is discarded and the capped regular grid remains the fallback. The API still does not signal when that fallback exceeds tolerance.

| 0.0001 mm chord request | Single span | Multiple spans |
|---|---:|---:|
| Previous held-out peak (mm) | 0.000121892 | 0.000427979 |
| New held-out peak (mm) | 0.000093912 | 0.000097592 |
| Largest distance found by additional search (mm) | 0.0000999970 | 0.0000999984 |
| Previous solid triangles | 132,110 | 132,110 |
| New solid triangles | 76,910 | 129,454 |
| Open or incorrectly paired edges | 0 | 0 |
| Inverted roof triangles | 0 | 0 |

The [mesh audit](local134.json) checks two display paths against differentiable capture for node and triangle counts. It tests orientation and two-sided edge incidence on the frozen mesh. The [independent evaluator](../../../../validation/occt_inner/local_patch.py) reads 309,520 roof edges in material coordinates. It evaluates OCCT at 1/8, 3/8, 5/8 and 7/8 and measures distance to the finite 3D segment. The separate search checks the midpoint of each edge and 100 equally spaced interior samples on edges longer than 0.01 in UV. For the 964 edges with an observed distance above 0.000098 mm in this search, it runs a bounded scalar optimizer over [0, 1].

The largest vertical residuals over 825,376 triangle centroid and edge midpoint samples are 0.00009699 and 0.00012695 mm. At the two worst vertical samples, [OCCT nearest-point projection](normal134.json) gives distances 0.00009699 and 0.00009916 mm. The vertical and shortest distances differ on a slope. Only those two samples were projected.

### Why inspect between samples

The [first local trial](local132.json) checked three interior fractions and missed a 0.000100989 mm deviation on a long corner edge. Checking 19 fractions on corner edges [passed the held-out checks](local133.json), but a [separate scalar search](dense133.json) found 0.0001000764 mm at fraction 0.4297393. The final implementation also searches the interval around the largest sampled deviation if its square exceeds 90% of the squared limit. The additional search changed the multi-span count from 64,728 to 64,729 nodes.

## Differentiation across edits

The [motion test](../../../../crates/vcad-kernel-diff/tests/rational.rs) uses simultaneous changes to three weights, one pole and the applicable knot positions, as in the [rational study](rational_motion.md). Against central differences on the same material mesh at ±0.0001, maximum velocity error was 3.50e-9 across 103,186 nodes. The 26 OCCT velocity comparisons had maximum error 1.99e-9. The fourteen earlier chord and angular settings retained their node and triangle counts and passed fresh velocity checks again.

| Absolute volume derivative difference | Single span | Multiple spans |
|---|---:|---:|
| Frozen, step 1e-4 | 2.19e-8 | 1.94e-8 |
| Fresh, step 1e-4 | 4.74e-4 | 8.74e-4 |
| Fresh, step 1e-5 | 6.58e-8 | 1.30e-7 |
| Fresh, step 1e-6 | 2.84e-6 | 4.71e-7 |

At 1e-4 fresh meshes changed connectivity. Single-span node counts were 38,457 and 38,458. Multi-span counts were 64,731 and 64,729. The two smaller perturbations retained connectivity. Frozen derivatives describe the fixed material mesh. No derivative through a change of triangulation is assumed.

Compared with the [order-32 OCCT integral stencil](rational_quad130.json) at step 0.005, maximum relative errors across both models are 2.55e-6 in volume, 3.34e-5 in its first derivative and 1.56e-3 in its second derivative. A chord tolerance does not specify the accuracy of an integral derivative.

## Inverse problem

The [trial kernel](../../../../validation/occt_inner/adaptive_fit.rs) receives only the family, resolution and trial weight. The [optimizer](../../../../validation/occt_inner/adaptive_fit.py) changes one interior weight, keeping the remaining control net and dimensions known. It starts at 0.65 or 2.35 with bounds [0.2, 3]. The hidden weights are 1.2 and 1.9. Each recorded trial uses at most nine evaluations and stops when the proposed Gauss–Newton step is below 1e-6. The reported estimate minimizes observed residual among those evaluations. There is no target-weight penalty, start selection or ranking by parameter error.

The first objective uses volume divided by the 120 mm² footprint. The second adds a vertical height at XY (2, 2) mm with equal weight in mm. The OCCT target integrates over knot spans at orders 24 and 32 and intersects a vertical line with the surface. The kernel uses either a newly tessellated mesh at each iterate or direct order-24 quadrature with dual numbers on the roof. The other five faces contribute zero to the flux of (0, 0, z). The direct mode is a validation control for these roofs. The height derivative uses the implicit surface constraint at fixed XY.

[Independent OCCT root finding](roots134.json) gives two solutions on the multi-span roof for each target volume. Weights 1.2 and 1.98882601535 both give 1051.18320009967 mm³, with heights differing by 0.02910 mm. Weights 1.26596596255 and 1.9 both give 1051.19143010182 mm³, with heights differing by 0.02343 mm.

| Method | Observations | Maximum weight error | Within 0.0001 | Volume residual below 0.000001 mm³ |
|---|---|---:|---:|---:|
| 0.01 mm mesh | Volume | 0.411 | 0/8 | 6/8 |
| 0.01 mm mesh | Volume and height | 0.00453 | 0/8 | 0/8 |
| 0.0001 mm mesh | Volume | 0.762 | 0/8 | 8/8 |
| 0.0001 mm mesh | Volume and height | 0.0000798 | 8/8 | 0/8 |
| Direct integration | Volume | 0.789 | 6/8 | 8/8 |
| Direct integration | Volume and height | 0.000000500 | 8/8 | 8/8 |

All [48 traces](adaptive_fit134.json) include the fitted weight and measurement residuals. Three coarse volume-only runs used all nine evaluations, including the two that missed the volume threshold. All eight tight volume-only runs matched volume but missed the weight threshold. In paired fits the height helps recover the underlying parameter while leaving a residual from mesh integration. With direct integration the paired fits also match volume. These are noiseless cases with known family and other parameters.

Against independent OCCT central differences at the fitted weights with step 0.0001, maximum absolute volume derivative errors were 0.00151 mm³ on coarse meshes, 0.0000767 mm³ on tight meshes and 2.32e-9 mm³ for direct integration. Maximum height derivative error was 6.09e-11 mm.

## Reproduction

The [PowerShell commands](local_commands134.json) include the two previous variants for historical replay on a separate source copy. [Round 133](local_report133.json) passed the existing regression suite despite the small between-sample miss. The [final report](local_report134.json) also checks the independent peak search, projection and fits.

The final CPU package is `target/occt_inner/pkg134` with native SHA-256 `066ce0f302ecbd3db1a36ca668b102f79ad63de43b243b894fc8d2bcf88027db`. The [six renderer reproducers](integration_report134.json) all passed, including the [short shoulder](stub_native134.json), [cone](bindings134.json), [ruled loft](loft_objective134.json), [original loft profile points](loft_points134.json), [hollow taper](step_repeat134.json), [jar](jar134.json) and [post](crest_fixed134.json). All three [fillet controls](six_fields134.json) passed. The release regression run passed 1,064 Rust tests with four ignored, 28 Python tests and the 27-operation survey.
