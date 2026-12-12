# OCCT comparisons for the renderer's hollow boss arrays

See the [trim and cap fixes](raised_fix.md) for the follow-up and remaining radius-edit failure.

The frozen programs contain two 2 × 2 shoulder arrays and two 4 × 2 bridge arrays. Each has a fitted version, a 10% height increase and a pitch change to 15.5 mm. All twelve [original programs on build 104](raised_native104.json) failed the union at node 3. All twelve [on build 110](raised_native110.json) exported one valid solid. These records use the renderer's actual program builder with no refit. The [standalone CAD reproducer](../../../../validation/occt_inner/raised.py) uses the saved dimensions, so testing the geometry needs no renderer source. Pose is external to the part.

## Geometry

The reference cuts one or two wings of a box with transverse cylinders, subtracts the opening and joins hollow rings at the top. The native model extrudes a sketch, joins overlapping posts and cuts bores. A third calculation integrates the circular segments and the first moments of the removed material. For a ring, the removed area of the top equals the new horizontal annulus. Both vertical cylindrical walls contribute to area.

The [standalone exports](raised_solid110.json) matched the original renderer program STEP hashes in this run. The [summary and traces](raised_before110.json) include the hashes and numerical comparisons. OCCT found zero remaining faces in both Boolean differences for all twelve. The maximum common-volume discrepancy was 7.28e−11 mm³, the largest relative STEP volume error was 1.12e−15, and two-way shell samples agreed within 3.38e−14 mm.

## Failures on build 110

The [density study](raised_density110.json) separates integration accuracy from the error of a finite polygon approximating a continuous surface. The [driver](../../../../validation/occt_inner/raised_density.py) reads the integer subdivisions, checks shoulder coordinates and ring uniformity, integrates the XZ polygon using Green's theorem and adds the regular polygonal annuli analytically. Across 72 meshes the largest absolute discrepancy over volume, centroid and covariance entries was 1.75e−10 in the respective units. Edge pairing passed throughout.

| Requested segments | Passing OCCT mass and area limits out of 12 | Largest covariance error (mm²) | Cases with zero-area triangles |
| ---: | ---: | ---: | ---: |
| 96 | 6 | 0.155904 | 0 |
| 128 | 6 | 0.153937 | 0 |
| 192 | 6 | 0.088029 | 0 |
| 256 | 8 | 0.055876 | 0 |
| 384 | 12 | 0.028584 | 2 |
| 512 | 12 | 0.017315 | 4 |

The six failing 128-segment meshes are the bridges. They exceed the 0.05 mm² covariance threshold. The independent polygon calculation confirms a resolution effect. Increasing the count also exposed [two zero-area triangles per affected cap](raised_flat110.json) through four equally spaced ring stations. Traces show the triangulation work limit reached with those triangles still present.

At 192 segments, [two of 240 derivative probes](raised_grad110.json) failed on I01's original and height-edited versions. The [frozen connectivity check](raised_move110.json) shows a triangle with altitude 9.05e−7 mm inverting as boss radius increases by 0.0001 mm. Fresh positions and signed volume alone missed the error in surface area.

A separate [short shoulder](stub_native110.json) with a 0.05 mm upright at the end of an arc failed backward evaluation. The infinite cylindrical support passed within 2.57e−5 mm of both bottom corners. The trace shows an extra cylinder constraint there. The [length sweep](short_side110.json) reproduced this on eight of twelve cases including a 23° rotation.

## Replay

Use the [PowerShell commands](raised_commands110.json) from the CAD root. The historical renderer driver reads local frozen inputs under `target/layer`. The two standalone drivers and [short-edge tests](../../../../validation/occt_inner/short_side.py) take their inputs from this checkout. Expected failing invocations exit nonzero after writing their records. The diagnostic patch for build 111 only logs the candidate constraints and exhausted work limits.
