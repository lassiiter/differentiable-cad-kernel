# Stable meshes and inverse recovery for a moving rectangular opening

The [native through-cut](roof.md) preserved the exact spline and its derivatives on fixed meshes. Rebuilding the mesh changed triangle indices on every perturbation pair in that report. With this update the same 80 pairs all preserve triangle indices. Each freshly generated vertex position matches the position from replaying the original plan on the edited solid. The largest absolute error of a volume derivative against fresh central differences is 4.78e-8 mm². A separate test below locates discontinuities at grid changes.

## Independent comparisons

The [Rust driver](../../../../validation/occt_inner/roof_cut.rs) uses both the ordinary display mesh and the differentiable mesh. The [OCCT driver](../../../../validation/occt_inner/roof_check.py) tests four shapes and poses at 24 and 128 segments. Each density has 40 checks across five parameters and two central steps. All eight STEP files are byte-identical to their corresponding baseline export. The final display meshes have no open or non-manifold edges. Their signed volumes agree with the fixed-plan meshes within 2.73e-5 mm³.

The table gives maxima across the four cases per resolution. Gradient errors compare fresh mesh volume differences with the smooth integral derivative. Volume errors compare the fixed mesh with the exact integral. The [audit](roof_report144.json) includes the underlying forward, reverse and second derivative errors.

| Build | Segments | Changed index pairs | Volume error (mm³) | Gradient error (mm²) |
|---|---:|---:|---:|---:|
| [Baseline](roof142.json) | 24 | 40/40 | 0.772381 | 79.507343 |
| [Fixed roof grid](roof143.json) | 24 | 28/40 | 0.275887 | 0.137944 |
| [Grid and planar faces](roof144.json) | 24 | 0/40 | 0.275887 | 0.137944 |
| Baseline | 128 | 40/40 | 0.154251 | 13.152245 |
| Fixed roof grid | 128 | 28/40 | 0.009919 | 0.004976 |
| Grid and planar faces | 128 | 0/40 | 0.009919 | 0.004976 |

The kernel keeps the exterior spline grid, removes cells around the opening, and connects the remaining grid to the rim in order of sample fraction. The [intermediate face comparison](slots143.json) at 24 segments isolates the remaining index changes to the base and two walls (slots 0, 6 and 8). The new planar path matches the two base rectangles by corner and triangulates each wall from its feet. It declines any proposed fan with reversed or collapsed triangles.

## Limits of the derivative

This path needs the native rectangular opening's station metadata and explicit segment settings. Other trim shapes, STEP reimports without construction history, insufficient grid clearance and tolerance-driven sampling use existing paths. At a grid change the ordinary fresh mesh can jump. The [threshold test](roof_transition144.json) sets the left edge exactly a quarter cell past a grid line. At 24 segments the fixed derivative is -0.80190 mm². Fresh central differences give -0.20158 and +0.37136 mm² as the step halves. At 128 segments the corresponding numbers are -1.00319, -0.97541 and -0.94843 mm². At ±0.002 mm from each threshold connectivity stays fixed and both steps agree with the analytical mesh derivative within 4e-9 mm². Use a frozen plan for differentiating that mesh across a change. The smooth CAD integral has its own derivative.

## Inverse recovery

The [optimizer](../../../../validation/occt_inner/roof_fit.py) receives seven OCCT integrals and an initial guess. It knows the 12 by 10 by 8 mm stock, pose and family. It fits the roof rise, opening x and y, width and depth. The target parameters enter only the independent measurement and scoring. Both targets use both starts, in mm.

| Trial | Rise | x | y | Width | Depth |
|---|---:|---:|---:|---:|---:|
| Start A | -0.2 | 3.3 | 2.8 | 4.8 | 4.4 |
| Start B | 1.0 | 1.7 | 2.2 | 5.3 | 5.6 |
| Raised target | 1.6 | 2.65 | 3.5 | 6.1 | 3.1 |
| Depressed target | -1.3 | 4.15 | 1.6 | 3.1 | 6.2 |

The [kernel objective](../../../../validation/occt_inner/roof_fit.rs) integrates signed tetrahedra for volume and three first and three diagonal second moments about the stock centre. It contracts the node velocities for each of the five trial parameters. The reference uses OCCT volume, centre and central inertia with a parallel-axis shift. Moment residuals are scaled by the corresponding stock half-dimension or its square. On the [280 Jacobian entries](roof_moments144.json) across both starts, two resolutions and two step sizes, scaled errors against fresh mesh differences stay below 1.29e-7 mm². Against OCCT differences the maximum falls from 0.09811 at 32 to 0.006385 mm² at 128.

The [four clean fits](roof_fit144.json) used least squares with backtracking. The worst dimension error after each successive resolution was 0.003302 mm at 32, 0.000211 mm at 128, 0.0000534 mm at 256 and 0.0000139 mm at 512. Independently rebuilding the final recovered solids in OCCT gives a maximum volume discrepancy of 0.000524 mm³.

For the [noisy fits](roof_noise144.json), one seeded Gaussian vector per target perturbs the seven scaled observations with standard deviation 0.1 mm³. Both starts for each target see the same noise. The four fits have worst dimension error 0.02260 mm or less. Two noise draws cannot characterize reliability on a population of shapes.

## Reproduction

The [PowerShell commands](opening_commands144.json) include a separate intermediate build with the planar path disabled. Its strict connectivity regression is expected to fail. The final release suite passed 1,069 Rust tests including the new connectivity regression, with four ignored. All 28 Python tests and 27 survey operations passed. The [renderer integration checks](integration_report144.json) and [fillet field checks](six_fields144.json) use CPU package `pkg144` with SHA-256 `a3c38ed279b11bb3fa8910903795d40dfa9199bd8e0b8f382503d60d09556468`.
