# Cutting an already trimmed extrusion

[All 13 examples](recut_solid122.json) originally stopped with an uncertified spline–plane intersection. [All 13 now pass](recut_solid123.json), including two cuts that yield disconnected solids. Replay the [PowerShell commands](recut_commands123.json) from the CAD root. The [summary](recut_report123.json) checks the native hashes, case counts and measurements. Package 122 uses kernel `307963f1`. Package 123 uses this commit.

## Why the second cut failed

The [section routine](../../../../crates/vcad-kernel-booleans/src/prism.rs) expected the same displacement between both ends of every straight line spanning a wall. Two nonparallel cutting planes leave those lines parallel but of different lengths. The routine now verifies both rows of spline controls and the endpoints of straight edges. Each pair must lie on the two supporting planes, face in the same direction and have clearance. Affine projection along that direction takes each affected row onto its new plane. The tests include a moved interior control with unchanged corners and a flush contact. Both are rejected by the specialized path.

This path requires complete ruled panels and one pair of active end planes across the control hull. It does not cover changes of active plane within a wall, grazing contact or general spline intersections.

## Geometry and derivatives

The [driver](../../../../validation/occt_inner/recut.py) repeats the Boolean sequence independently with CadQuery arcs and planar stock. Cases include one retained end, a third trim, swapped operands, negative lean, an annular cutter, a through hole, two bosses and a split tool. The formula integrates the surviving sections and adds or subtracts their first moments. A separate control changes only slopes erased by a later trim. Both corresponding columns of all five native outputs are exactly zero.

| Largest error against OCCT | Reimported STEP | Mesh at 320 requested segments |
| --- | ---: | ---: |
| Relative volume | 3.91e−9 | 6.43e−5 |
| Relative area | 5.82e−9 | 4.50e−5 |
| Centroid, mm | 1.93e−8 | 3.54e−5 |
| Covariance, mm² | 2.47e−8 | 6.71e−4 |

Each STEP file imports as a valid shape with the expected solid count. The largest sampled boundary discrepancy in either direction is below 6.16e−8 mm. The [normal check](recut_normals123.json) classifies triangles from their positions and tests signed plane and tube normals at 97,920 corners. The largest vector discrepancy is below 1.61e−14 and the minimum winding dot product exceeds 0.99994.

[Integral comparisons](recut_grad123.json) cover 13 cases × seven parameters × two step sizes. For volume, area and centroid the worst scaled errors are 5.25e−8 against fresh differences and 6.85e−8 against frozen differences. Both use 1e−5 and 5e−6 in parameter units. Against the smooth formula and the [refined OCCT reference](occt_accuracy.md), both maxima are below 0.000293. The OCCT inner steps are 0.01 and 0.005 mm, divided by 20 for slopes. The OCCT and formula columns agree within 7.26e−9 after the same normalization. All 182 reference checks pass 1e−7. Another 182 [field probes](recut_fields123.json) give projected position and split-normal errors below 7.77e−10.

## Recovery

The [fit](../../../../validation/occt_inner/recut_fit.py) uses OCCT volume, centroid, six covariance entries and area for a through hole cut with the previously trimmed tool. Two starts and the same bounds and residual scales are used for both targets. Only observation vectors enter the [solver](../../../../validation/occt_inner/pocket_fit.py). Withheld parameters are used to generate observations and score the predictions. The dimensions are radius, lateral displacement, extrusion height, stock elevation, stock thickness and two slopes.

All [eight runs](recut_fit123.json) converged. Across the four native fits at 384 requested segments the largest length error was 0.000133 mm or less and the largest slope error was below 1.25e−8. The four three-point OCCT fits stayed below 5.71e−9 mm and 8.64e−12 respectively. Each native prediction also passes STEP and boundary checks against an OCCT rebuild at that prediction. These are noiseless fits for known model families.

## Other checks

* All 880 comparisons of the new mesh derivatives to the scaled OCCT observations from the previous round pass 0.002, with a worst error below 0.000426. Raw controls cover [parallel geometry](prism_cut_cross123.json), [derivatives](prism_cut_composite123.json), [fields](prism_cut_fields123.json), [wedges](transverse_solid123.json), [wedge derivatives](transverse_grad123.json), [wedge fields](transverse_fields123.json), [normals](transverse_normals123.json), [rotations](transverse_pose123.json) and [zero tilt](slope_limit123.json). The wedge and rotation logs retain the original unrefined OCCT diagnostics.
* The [0.05 mm tangent edge](stub_native123.json) returns 55 vertices and five derivatives within 3.99e−8 absolute of fresh central differences. All [12 nearby controls](short_side123.json) pass. This confirms the [previous repair](integration119.md) on the new package.
* The summary includes the 27-operation CPU survey, 1,038 Rust passes with five ignored tests and 28 passes across three Python test files.
