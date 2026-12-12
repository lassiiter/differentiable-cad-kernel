# Differentiable integration on an existing fillet rim

The [operation recovery survey](operation_recovery.md) found that requesting up to 512 segments left the selected-edge fillet bias essentially unchanged. A [validation estimator](../../../../validation/occt_inner/blend_quadrature.py) uses two polygonal integration rules on one native mesh. It applies to this convex rounded rectangle extruded along Z with four vertical edges filleted. The production mesh and exported STEP are unchanged.

## Method

The estimator extracts the bottom and top outlines by altitude, sorts around their centers and splits at four edges longer than ten median edge lengths. Each of the four runs must have an odd number of points and a matching run on the other rim. The fine outline has 516 points per cap. Retaining alternate samples within each run, including both ends, gives 260. The estimator verifies the signed moments of the fine prism against the original mesh at every call. It then combines the native and coarser moments as (4 × fine − coarse)/3.

Torch differentiates the moments through the selected samples and the native kernel. Sorting and index selection are discrete. The derivative assumes this partition stays stable. It uses no reference radius, surface equations or target dimensions. The two starts initialize separate models. Only an independently constructed OCCT target's volume, centroid and covariance enter the fit.

## Results

| Start (mm) | Recovered radius (mm) | Jacobian evaluations | Absolute relative error |
|---:|---:|---:|---:|
| 0.75 | 1.499999997655 | 6 | 1.57e−9 |
| 2.70 | 1.499999998373 | 5 | 1.09e−9 |

Both [fits](blend_quadrature180.json) passed the starting and final fresh derivative checks and the OCCT STEP checks at the recovered radius. The original 128-request fit had a worst relative error of 4.54e−5.

The [ten-radius sweep](blend_sweep180.json) spans 0.25–4.5 mm. For scoring only, volume is 3000 − 10(4 − π)r² in mm³. Its derivative is −20(4 − π)r in mm². The maximum absolute volume error fell from 0.015968 to 4.81e−7 mm³. Maximum absolute slope error fell from 0.007097 to 3.73e−7 mm². All ten corrected moment derivatives passed central differences of both fresh native evaluations and OCCT rebuilds at 1e−4 and 5e−5 mm. Bounds round up.

Exact equality of the original fitted parameters across runs failed. A [repeat probe](blend_repeat180.json) compared the saved baseline and three new runs per start and sampling policy, using the original estimators. Maximum within-group spread was below 5.73e−13 mm. All twelve new runs passed the geometry and gradient checks. The [PowerShell commands](blend_commands180.json) include the exact-equality diagnostic and the independent spread measurement.
