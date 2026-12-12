# Recovering a round opening from mass properties

Four clean fits and four noisy fits per method use two synthetic OCCT targets and two imperfect starts. The fitted quantities, in order, are the roof rise, centre X, centre Y and radius in mm. Stock dimensions (12 × 10 × 8 mm), family, pose and parameter ordering are known. The optimizer receives only seven observations and a start. Ground truth is used for generating the observations and scoring.

| Parameters | Rise | X | Y | Radius |
|---|---:|---:|---:|---:|
| Target A | 1.65 | 3.6 | 6.45 | 1.85 |
| Target B | −1.2 | 7.8 | 3.6 | 2.55 |
| Start 1 | −0.4 | 5.2 | 4.1 | 2.7 |
| Start 2 | 1.1 | 7.3 | 5.9 | 1.4 |

The starts miss at least one dimension by 2.30 to 3.70 mm. CadQuery builds each cut independently. OCCT supplies volume, first moments and diagonal second moments about the stock centre. Divide the latter two groups by the corresponding stock half-lengths and their squares to put all seven on a volume scale. The noisy trial uses one Gaussian draw per target, standard deviation 0.1 mm³ per scaled entry and seed 162. Both starts and all methods use the same observations.

## Maximum absolute parameter error in mm

| Method | Clean | Noisy |
|---|---:|---:|
| Native signed tetrahedra, 32 segments | 0.001729 | 0.004874 |
| Continue at 128 | 0.0001125 | 0.003999 |
| Continue at 256 | 0.00005755 | 0.003954 |
| One extra correction with OCCT readback | 1.952e−9 | 0.003939 |
| Native surface quadrature experiment | 6.293e−10 | 0.003939 |
| Independent OCCT solve with central differences | 1.610e−10 | 0.003939 |

These values describe this synthetic inverse problem. Two noise draws give little information about other parts or measurement processes. Errors below the reference integration accuracy describe numerical agreement of parameters and should not be interpreted as physical tolerances.

### Mesh and independent solves

The [mesh objective](../../../../validation/occt_inner/roof_fit.rs) differentiates the signed tetrahedral integrals with native seam velocities. The [optimizer](../../../../validation/occt_inner/roof_bore_fit.py) uses least squares with backtracking and feasibility checks, without a distance-to-parameter penalty. The OCCT solve uses the same scaling and acceptance rules, recomputing a central Jacobian at step 0.001. The [rectangular control](rect_control162.json) returned identical values and derivative columns on both earlier starts at 32 and 128 segments.

Across 224 [Jacobian entries](bore_jac162.json) at the two starts, two resolutions and central steps of 0.0005 and 0.00025, the largest error against fresh mesh rebuilds was 6.80e−7 mm². Against OCCT the maximum fell from 0.06336 to 0.00582 mm² as resolution increased. The difference between differentiating the mesh and differentiating the smooth part matters even with stable connectivity.

The [clean](bore_fit162.json) and [noisy](bore_noise162.json) histories record accepted iterates, line searches and singular values. All eight [mesh fits exported to STEP](bore_replay162.json) passed the geometry checks. The separate [hybrid experiment](bore_hybrid162.json) takes one least-squares step from each final mesh solution. Its residual uses OCCT measurements on that exported STEP and its Jacobian uses the native mesh at 128 segments. It reduced all eight residuals. All eight corrected exports also passed. Across these 16 exports the largest volume error against the corresponding disk integral was 4.13e−9 mm³ and sampled boundary distance was 5.87e−8 mm. See the [fit audit](bore_fit_report162.json) and [repeat comparisons](bore_repeat163.json).

### Direct surface experiment

The [Rust quadrature](../../../../validation/occt_inner/roof_flux.rs) operates on the native cut B-rep using the known stock frame, face slots and seed directions for this fixture. It is a validation experiment, outside the production mass API. The integral over the stock footprint subtracts the disk integral, using a ten-point Gauss–Legendre rule on each Cartesian or radial interval and 32 equally spaced angular samples. The bicubic height raised to the third power gives radial degree at most 18 before the polar area factor and angular harmonics through order 18. This explains why doubling the angular count made little difference.

The derivative integrates each moment density times outward normal speed over moving faces. Roof rise uses the lifted surface's vertical velocity. The cylinder contribution uses the lifted wall velocity dotted with the inward radial direction and the height-integrated density. The same [fit loop](../../../../validation/occt_inner/roof_flux.py) uses these native values and derivatives. OCCT supplies the original observations and independent checks.

On both starts and two near-corner cuts, doubling angular sampling changed values or derivatives by at most 1.71e−12. Maximum differences against the analytic disk integral were 1.14e−12 mm³ for volume and 1.28e−13 mm² for volume derivatives. The largest discrepancy across all seven moment derivatives was 7.42e−9 mm² against Richardson-extrapolated fresh differences. OCCT central differences disagreed by up to 1.92e−5 and 5.38e−5 mm² at the two steps. The smaller step did not improve that comparison. See the [raw comparisons and fits](bore_flux163.json) and [audit](bore_flux_report163.json).

## Reproduction and regression

The [PowerShell commands](bore_fit_commands163.json) cover compilation, reference calculations, fits and regression checks. All runs used CPU. The [release report](bore_regression161.json) for `801d07a4` records 1,075 Rust passes, four ignored tests, 28 Python passes and 27 surveyed operations. This is bounded coverage. The four ignored tests are listed in the JSON.

[Integration summary](integration_report161.json) covers the [short tangent edge](stub_native161.json), [post](crest_fixed161.json), [jar](jar161.json), [cone and bindings](bindings161.json), [32 STEP repetitions](step_repeat161.json), [loft objective](loft_objective161.json) and [loft points](loft_points161.json). The [six-field sweep](six_fields161.json) includes three parameter settings. An intermediate filename substitution also changed depth in the tangent-edge command. The saved run reinstates the supplied 32.90401593316443 mm and the audit verifies all original parameters.
