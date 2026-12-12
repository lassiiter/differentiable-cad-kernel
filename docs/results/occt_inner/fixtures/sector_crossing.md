# Bores interrupting a partial revolution

A Ø1.8 mm hole removes material from a 14 mm tall sector. A through cutter spans Z = −1 to 17 mm. A blind cutter spans Z = 5 to 23 mm. The annular stock has inner and outer radii of 7 and 12 mm. The center is 11.7 or 7.3 mm from the axis at 45° for the curved boundaries and (9.5, 0.3) mm for the starting plane. A seventh case drills a solid sector across its outer rim. The 227.5° stock uses a reversed sketch.

CadQuery revolves an independent profile, then cuts an OCCT cylinder. A second reference integrates the two circular segments of the lens. For the inner rim, subtract that lens from the cutter disk. The segments' moments about their circle centers cancel along their common chord. The cutter segment contributes the translation term for the first moment. At a radial plane the reference uses a single circular segment. The [driver](../../../../validation/occt_inner/sector_crossing.py) also accounts for the material below the blind floor.

Each case compares one solid, one shell, STEP mass properties, area, both directions of sampled boundary distance and OCCT subshape tolerances. The 128-interval mesh check includes directed edge counts and triangle areas. The gradient test compares volume, area and three centroid coordinates at 192 requested intervals. Parameters are outer radius, inner radius, height, degrees of sweep, cutter radius, X and Y. The inner parameter is inactive on the disk. Central steps are 1e−4 and 5e−5 in the respective units. [Per-output scales](../../../../validation/occt_inner/bore_grad.py) bound the denominator near zero. The tests require scaled error below 1e−6 against both native difference methods, below 0.002 against the reference derivatives, and below 1e−7 between the two independent references.

## Quarter-turn investigation

| Build | STEP properties | Boundary | Mesh | Gradients | All checks |
|---|---:|---:|---:|---:|---:|
| [70](sector_crossing70.json) | 4 | 3 | 6 | 0 | 0/7 |
| [71](sector_crossing71.json) | 7 | 7 | 6 | 0 | 0/7 |
| [72](sector_crossing72.json) | 7 | 7 | 5 | 1 | 0/7 |
| [73](sector_crossing73.json) | 7 | 7 | 5 | 5 | 4/7 |
| [74](sector_crossing74.json) | 7 | 7 | 7 | 5 | 5/7 |
| [75](sector_crossing75.json) | 7 | 7 | 7 | 7 | 7/7 |

1. All seven baseline imports were valid. At an outer crossing a shared vertex sat 0.00007422 mm inside the cylinder. A cap had intersected a chord while the wall used the true circle. For a short chord with both endpoints on an adjacent cylindrical support the cap now uses the same analytical ruling as the wall when the root is unique. Maximum imported tolerance across the seven fell from 7.43e−5 to 1e−7 mm.
2. The original strips cease to describe clipped walls. Keep the angular coordinate only for uniquely matched surviving vertices on copied carriers. Reverse whole connected groups of inward-facing patches when every edge has two uses and all exposed ends agree. The six annular topology probes had 90–832 open half-edges each before repair and zero after. The [Rust test](../../../../crates/vcad-kernel-booleans/tests/sector.rs) checks reciprocal uses, cylinder residuals, absence of old strips, station angles and mesh closure at four resolutions.
3. The [motion probe](crossing_motion72.json) found that 365 of 485 middle-row points lost sweep motion while both end rows followed the correct angle. Interpolating between each moving pair of endpoints brought the largest velocity discrepancy against rebuilt positions below 1e−11 mm per degree in [build 73](crossing_motion73.json) and [build 74](crossing_motion74.json). This probe compares every replayed position derivative and eight random autograd projections.
4. The outer blind cut changed from 903 to 904 vertices at 90.0001°. A horizontal sampling seam separated two patches on the same cylinder beyond the recess. Remove that seam only for a single closed rectangular strip with two axial ends. Align the ends before joining the two rails. Retain genuine floor vertices and triangulate their vertical column from the next column. The inner blind cut had 294 bad directed edges in build 73. The radial cut had zero-area triangles. Both passed in build 74.
5. The [projected corner test](crossing_projection74.json) found zero cutter-radius velocity on the opposite cap where the splitting line continued below a blind floor. An axial edge on a single stock cylinder can carry the missing constraint from its other end when that end actually meets a parallel cutter. The [12 points](crossing_projection75.json) at the two crossings on the bottom, floor and top now agree with analytically differentiated circle equations within 2.23e−16.

## Wider sweeps and release regression

[Build 75](crossing_wide75.json) passed 3/7 cases at 180° and 4/7 at 227.5°. At half a turn both end planes occupy the same infinite plane, but their angular velocities differ. A vertex already attached to one end must not inherit the other merely from intersecting bounding boxes. [One radial case](crossing_flips75.json) also had a collinear triangle. At 227.5° three cases had a triangle invert in frozen replay after a 0.0001 mm change. Fresh rebuilds retriangulated the caps and masked the area error.

The workspace test of a sectioned plate that was merged and then slotted caught a folded edge. The new choice of triangle at a split end now requires aligned columns. The clipped cap path uses interior Lawson flips to reduce the risk of a nearly tangent diagonal inverting on replay.

## Verified measurements on build 76

All [seven 90°](sector_crossing76.json) and [fourteen wider-angle comparisons](crossing_wide76.json) passed. Every STEP contained one valid solid with one shell. Maximum relative errors against OCCT were 1.11e−15 in STEP volume, 1.45e−15 in STEP area and 7.13e−5 in mesh volume. The largest sampled shell distance was 2.28e−14 mm and the maximum imported tolerance was 1e−7 mm. The [four direct triangle probes](crossing_flips76.json) had neither zero-area nor inverted triangles after the repair.

| Sweep | Central probes | Fresh vs autograd | Frozen vs autograd | OCCT vs autograd |
|---|---:|---:|---:|---:|
| 90° | 98 | 2.59e−7 | 5.42e−9 | 1.64e−4 |
| 180° | 98 | 1.29e−7 | 4.71e−9 | 3.72e−4 |
| 227.5° | 98 | 1.01e−7 | 1.30e−8 | 3.87e−4 |

All 294 central probes met the scaled limits. OCCT differences agreed with the closed forms within 4.96e−9. These measures concern integrated properties and the explicit vertex probes. Bidirectional samples are not a proof of a continuous distance bound. These cases cross one edge of the cross-section with the axis of the cutter parallel to the axis of the turn. Tangency, oblique cutters, simultaneous crossings of two boundaries and derivatives through changes of solid topology remain outside this matrix.

## Seven-parameter recovery

The [solver](../../../../validation/occt_inner/crossing_fit.py) observes OCCT volume, three centroid coordinates, six independent covariance entries and area. The floor at Z = 5 mm and the model family are known. The free variables are outer and inner radii, height, sweep, cutter radius, inset divided by cutter radius and cutter bearing. The polar parameterization lets the tool follow an edited stock radius. Bounds, residual scales and both starts are fixed independently of the target. The withheld vector supplies observations and scoring only. The native solver uses an autograd Jacobian. The OCCT control rebuilds solids for three-point differences.

| Run | Outer mm | Inner mm | Height mm | Sweep ° | Cutter mm | Inset ratio | Bearing ° |
|---|---:|---:|---:|---:|---:|---:|---:|
| Start A | 10.9 | 6 | 11 | 95 | 1.35 | −0.10 | 30 |
| Start B | 13.3 | 7.6 | 16 | 140 | 0.8 | 0.55 | 55 |
| Withheld | 12.2 | 6.7 | 13.6 | 112.5 | 1.1 | 0.25 | 42 |
| Native, both starts | 12.200193 | 6.699947 | 13.599996 | 112.499814 | 1.100676 | 0.249032 | 41.998494 |

The [traces and post-fit checks](crossing_fit76.json) show 22 and 24 native function evaluations. The largest errors were 0.000676 mm for the four length parameters, 0.001506° for the angles and 0.000968 for the dimensionless inset ratio. Each OCCT control recovered each parameter within 2.19e−9 in its own units. Both native models passed the STEP, mesh and boundary checks at the fitted values and after a further seven-coordinate edit on the same compiled graph. This is a noiseless inverse problem.

## Reproduction

Use the [PowerShell commands and trial patches](crossing_commands.json) and [verified summary](crossing_summary76.json). The summary script checks native SHA-256 values against the individual measurements and saves raw topology logs, the intermediate release failure and the final workspace results. The final CPU extension hash is `9d58aa2ec0fe339267c3243503a90a33517cdb5d7105a469217432ebdea8ed05`. The [uncut rim controls](sector_bores76.json), [counterbore orders](stepped_bore76.json), [jar controls](jar76.json) and 27-operation survey passed. The full Rust release run reported 1,015 passed and four ignored. All 28 Python regressions passed.
