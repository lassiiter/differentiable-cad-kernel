# Circular prisms under shear

The [original study](oblique.md) found wrong solids despite valid STEP imports and incorrect derivatives at zero shear. Build 117 passed all [13 geometry cases](oblique_split117.json), including reversed depth, a rotated placement, a steep direction, a two-arc disk and shoulders with circular holes. See the [summary](oblique_report117.json) and [PowerShell replay](oblique_commands117.json).

## Representation

An oblique extrusion translates both endpoints of each circular arc by the extrusion vector. A right cylinder aligned with that vector projects the original radius onto a different plane. The new path constructs ruled spline panels. Each row uses the same clamped degree-eleven Hermite approximation of the arc, translated by the full extrusion vector on the second row. Each span is at most 45°. Adjacent faces share the boundary controls. Native sampling, STEP and differentiation all see the same panels. This representation is polynomial and approximates the circle. The existing local sketch probes supply surface velocities for the derivative engine.

For an active transverse parameter the program selects panels at zero shear too. Scalar depth on a normal sketch keeps its usual cylinders. Python compares the symbolic trees of both coordinates before closing a loop, avoiding a spurious final segment. The [intermediate build](oblique_flat116.json) also returned meshes with zero volume for directions lying entirely in the sketch plane. All [four controls](oblique_flat117.json) now reject these directions.

## Independent comparisons

| Largest discrepancy | Result |
| --- | ---: |
| STEP relative volume | 1.51e−15 |
| STEP relative area | 7.78e−16 |
| Sampled boundary in both directions | 1.31e−14 mm |
| Imported tolerance | 1e−7 mm |
| Relative mesh volume at 192 segments | 1.65e−4 |
| Mesh covariance | 0.00460 mm² |
| Scaled derivative against fresh or frozen mesh differences | 1.89e−9 |
| Scaled derivative against OCCT or the continuous formula | 9.31e−4 |

The [integral checks](oblique_grad117.json) use volume, area and centroid at two step sizes for seven parameters in 13 programs. Some parameters have zero influence in the controls. The [182 field probes](oblique_fields117.json) compare fresh and frozen vertex and corner-normal velocities, plus three seeded reverse projections per field. Maximum absolute projection differences were 7.31e−10 for positions and 1.32e−9 for normals. The largest absolute horizontal volume derivative was 1.08e−7 mm² against zero. The [unsplit reference](oblique_solid116.json) retains the OCCT area integration issue. The table uses the independent subarc construction from the original report.

## Seven-dimensional recovery

The [solver](../../../../validation/occt_inner/oblique_fit.py) receives 11 measurements of a rounded plate with an offset bore. These are volume, centroid, central covariance and area. It solves for three extrusion components, corner radius, bore radius and bore center. It receives the same two starting vectors and search box for both the axial and tilted targets. The withheld dimensions are used to construct the OCCT observations and score the fit. Native STEP exports were checked at the fitted dimensions and with the horizontal displacements reversed.

| Method | Original weighting | Adjusted weighting | Largest adjusted dimension error |
| --- | --- | --- | ---: |
| OCCT central differences | [2/4](oblique_fit0_117.json) | [4/4](oblique_fit0_planar117.json) | 1.28e−11 mm |
| Native 192 | [2/4](oblique_fit192_117.json) | [4/4](oblique_fit192_planar117.json) | 0.001348 mm |
| Native 384 | [2/4](oblique_fit384_117.json) | [4/4](oblique_fit384_planar117.json) | 0.000336 mm |

Both solvers initially stalled near the same wrong bore placement. After observing this failure, the XY covariance scale changed from 5 mm² to the geometric mean of the fixed XX and YY scales, √(140 × 80) mm². Every adjusted fit took nine function evaluations. These are repeated trials on the same targets. They do not establish global convergence.

## Remaining discrepancy

The [stationary-point fix](stationary.md) covers the following two failures and new moving-frame cases.

The [stationary shear probes](oblique_stationary117.json) include displacement a² and 1 − cos(a). At a = 0 the first derivative vanishes. Build 117 chooses the right cylinder there but switches to panels on either side, causing a topology rejection in the backward pass. The linear shear control passes.

The release suite passed 1,032 tests with five ignored. All 28 selected Python tests, the 27-operation survey and 33 control records passed.
