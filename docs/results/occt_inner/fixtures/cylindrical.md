# Differentiable mass properties for coaxial circular walls

The [window experiment](windows.md) left a 0.031 mm recovery error even though the native derivatives agreed with central differences on the mesh. Replacing the straight chords with circular arcs **in the measurement only** reduced the maximum dimension error to 2.58e−10 mm. Both estimates used the same 192-segment request and the same dcad binary.

## What changed

The [integration routine](../../../../validation/occt_inner/cylindrical_moments.py) reads native positions, triangles, split normals and their index arrays. It classifies each shared edge between a horizontal face and a circular side. A sector of radius r and signed angle θ encloses r²θ/2 in the XY plane. Subtracting the triangle between the two endpoints and the axis gives the missing signed area. Applying the same subtraction to first and second moments gives the integral of each circular segment.

The calculation adds each segment's oriented extrusion from zero to the rim height z to the base mesh moments. The integrals of 1, height and height squared along that extrusion are z, z²/2 and z³/3. Opposite rims cancel the unwanted portions of the extrusion. Surface area includes both the cap corrections and the extra lateral area from arc length minus chord length. The radial sign reverses on a cavity wall. The result is volume, center, the six independent entries of the central covariance matrix and area.

Continuous quantities come from the native differentiable vertex graph. Normals and indices select edges discretely. The method assumes a closed, consistently wound, indexed solid with horizontal caps, vertical planar faces and circular walls centered on the Z axis. Its use here is an opt-in CPU float64 validation experiment. It does not change the triangle mesh, the default simulator mass properties or the public API. A mesh alone cannot prove that a faceted wall was intended to be circular.

## Checks

The [paired fits](cylindrical_fit98.json) use the two original starts, OCCT measurements, scales, parameter bounds and stopping conditions from [the prior run](window_fit98.json). The [solver](../../../../validation/occt_inner/pocket_fit.py) receives no reference evaluator for either native fit. It evaluates a different measurement function for the arc calculation. The held-out vector is used for scoring after each fit. All four estimates and the same four parameter edits passed mesh, native STEP reimport and two-way sampled boundary checks against new OCCT builds at those dimensions.

| Measurement | Maximum length error | Maximum yaw error | Solver function evaluations |
|---|---:|---:|---:|
| Chords | 0.031041 mm | 0.003139° | 24 and 34 |
| Arcs | 2.58e−10 mm | 4.05e−12° | 24 and 31 |

The [ten checks](cylindrical_checks98.json) use the previous blind slots and through-wall windows in solid and hollow stock, including four rotated and vertically shifted placements. All 116 central stencils cover eleven output components at 1e−4 and 5e−5 in mm or degrees. The five closed-form outputs are volume, area and centroid. The independent OCCT and mesh differences include covariance as well. Of 232 perturbed builds, 31 changed triangle index arrays and seven changed normal index arrays. The comparison integrates each fresh build using its own connectivity. It makes no inference about a change of solid topology from an index permutation.

| Maximum scaled error | Value |
|---|---:|
| Integrated values against OCCT and closed forms | 7.03e−13 |
| Gradient against closed forms | 5.59e−9 |
| Gradient against OCCT differences | 6.07e−9 |
| Gradient against fresh builds | 5.71e−8 |
| Gradient against frozen replay | 6.00e−8 |

The [stencil implementation](../../../../validation/occt_inner/cylindrical_checks.py) divides absolute errors by the larger of reference magnitude and a per-output floor, recorded with every raw trial set. The [additional controls](cylindrical_controls98.json) check solid cylinders, annuli, blocks and central bores against OCCT. The routine rejected the translated off-axis cylinder, tilted cylinder, taper and open mesh. These tests cover specific negative inputs. They do not certify all out-of-family geometry or derivatives across topology changes.

## Reproduction

Use the [PowerShell commands](cylindrical_commands98.json), [fit script](../../../../validation/occt_inner/cylindrical_fit.py), [controls](../../../../validation/occt_inner/cylindrical_controls.py) and [verifier](../../../../validation/occt_inner/cylindrical_report.py) to reproduce the [summary](cylindrical_report98.json) on the CPU extension from `1b27035a`. This is a noiseless measurement experiment with known geometry class and fixed radius. The numerical fit accuracy does not indicate manufacturing tolerance or performance on photographs.
