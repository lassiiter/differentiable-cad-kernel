# Recovering an elliptical extrusion from mass properties

On kernel `4a8d09fa`, all six fits recovered two semi-axes, height and base translation within **0.000029 mm**. The largest sampled gap between the recovered STEP shell and the target was **0.0000161 mm**. These are noiseless, axis-aligned tests of a known shape family.

## Independent observations

CadQuery constructs three native elliptical extrusions. The [solver](../../../../validation/occt_inner/periodic_fit.py) receives volume, three centroid coordinates and three diagonal covariance terms from OpenCASCADE. It starts twice per target, using the same two starts throughout. Every component differs from the corresponding reference. Reference dimensions are used for creating the observations and scoring the results. They do not enter the residuals, steps, bounds or stopping rule.

The [Rust probe](../../../../validation/occt_inner/periodic_fit.rs) starts with one fixed [rational cylinder](periodic_sources146.json) of radius 3 and height 6 mm for all trials. It scales and translates the imported solid, evaluates six analytic velocity fields and differentiates signed tetrahedral moments. The solver normalizes the moments, uses a full-rank least-squares step with backtracking and enforces positive dimensions. Fixed residual units are 200 mm³, 4 mm and 5 mm². Each finer stage starts with the previous solution. The trials run on CPU.

| Requested segments | Largest parameter error in mm | Largest volume derivative error against OCCT in mm² | Largest volume derivative error against fresh meshes in mm² |
|---|---:|---:|---:|
| 32 | 0.001184 | 0.065576 | 1.54e-9 |
| 128 | 0.0000812 | 0.004507 | 1.50e-9 |
| 512 | 0.0000287 | 0.000689 | 3.13e-9 |

The [six trajectories](periodic_fit151.json) include every attempted step, fitted dimensions and OCCT rechecks. The final answers from the two starts differ by at most 2.23e-14 mm per component. The [audit](periodic_audit151.json) separates the seven observables in the order volume, centroid x/y/z and variance x/y/z. Each resolution includes both starts, six parameters and two central steps of 0.001 and 0.0005 mm. These 72 pairs test 504 scalar entries against both fresh kernel builds and OCCT.

One component did not improve on refinement. The worst axial variance derivative error against OCCT increased from 6.32e-6 to 8.17e-6 mm. At 512, its error against fresh meshes stayed below 8.53e-11 mm. The analytic mesh gradient agrees with finite differences even where the discrete geometry still limits accuracy. The [periodic mesh study](periodic.md) also found persistent rim sampling error.

## Checking the reference itself

The [first run](periodic_fit150.json) used the adaptive overload of `BRepGProp.VolumeProperties_s` with epsilon 1e-10. Both starts agreed, yet the largest parameter error at 512 was 0.012797 mm. We checked the three targets and two starts against the exact volume πabh, centroid (x, y, z + h/2) and variances (a²/4, b²/4, h²/12).

The [integration comparison](periodic_reference151.json) found up to 0.037111 mm² of covariance error in that adaptive path. On these native ellipses the standard overload and Gauss–Kronrod with centroid and inertia enabled both agreed with closed form to within 1.1e-12 in each observable's own units. The second run changed only the reference integration to the standard overload. Both histories remain available.

The same choice does not generalize to all surface representations. For a [rational STEP control](periodic_sample151.json) with semi-axes 5.8 and 1.9 mm and height 8.1 mm, CadQuery's default volume was 282.840813 mm³. Gauss–Kronrod and closed form both gave 280.424843 mm³, differing by less than 2e-11 mm³. Use a cross-check before treating any integration mode as ground truth.

## Recovered exports

The [six STEP reimports](periodic_boundary151.json) each yielded a valid solid with one shell and three faces. Each directed comparison samples 48 periodic stations at five axial levels including the two rims, plus the two cap centres. Distances are to the opposite shell. These 2,904 samples do not certify a global maximum. Gauss–Kronrod volume on the recovered files differed from native OCCT at the fitted dimensions by at most 1.73e-11 mm³ and from the unmodified targets by at most 0.001763 mm³.

Use the [exact commands](periodic_fit_commands151.json) in order from the CAD root. The export probe reuses the trial construction. The fit and reference scripts preserve the earlier adaptive control as the default and select the validated native-ellipse observations with `--standard`.
