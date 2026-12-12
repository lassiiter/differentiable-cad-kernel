# Adaptive meshing of whole rational patches

A multi-span roof had **68 open edges** at each of four chord settings. With this change all eight chord cases are closed and consistently oriented. Both display entry points and frozen capture agree on vertex and triangle counts for all fourteen cases, including the angular and combined controls. The separate 0.0001 mm stress test still exceeds the requested deviation on both roofs.

## What changed

The test solids have the same 12 by 10 mm footprint, degree-three roof, planes, weights, pole motion and moving interior knots as the [rational derivative study](rational_motion.md). An untrimmed patch with four ordered straight natural edges can keep its four corners as the entire outer mesh boundary. This lets the face refine independently without leaving unmatched edge samples on adjacent planes. The display path retains the original tolerance for those patches. A hole, split boundary or nonmatching corner still disqualifies the grid.

The grid starts at an even count of at least 24 and doubles up to the automatic limit of 256. An explicit segment request can still exceed 256. On each candidate below the limit, sample the surface at fractions 1/4, 1/2 and 3/4 of each interior edge in UV. Check distance to the finite 3D segment and twice the turning angle at the intermediate point when the respective limits are set. The angular measure equals the subtended angle on a circular arc. It does not bound the variation of surface normals.

The display weld formerly put a corner and an interior sample **0.0005173 mm apart** in one 0.001 mm cell, losing two triangles. [Reapplying the original quantization](weld131.json) to the new multi-span mesh reproduces the collision. The weld now excludes the known interiors of these grids while retaining the usual seam tolerance for their corners. Both display meshes now have 74,510 triangles at 0.002 mm.

## Measured errors

The [raw results](adaptive131.json) include the [previous measurements](rational_report130.json). Vertical error uses every roof triangle centroid and its three edge midpoints, solving for matching XY on the exact kernel surface. Edge error uses OpenCASCADE at held-out UV fractions 1/8, 3/8, 5/8 and 7/8. A vertical displacement and the distance to a chord segment are different measurements.

| Roof | Requested chord (mm) | Open edges before → after | Peak vertical before → after (mm) | Peak OCCT edge deviation (mm) |
|---|---:|---:|---:|---:|
| Single | 0.2 | 0 → 0 | 0.01596 → 0.005867 | 0.01209 |
| Single | 0.05 | 0 → 0 | 0.01596 → 0.005867 | 0.01209 |
| Single | 0.01 | 0 → 0 | 0.01123 → 0.001517 | 0.003272 |
| Single | 0.002 | 0 → 0 | 0.01419 → 0.0003852 | 0.0008484 |
| Multiple | 0.2 | 68 → 0 | 0.04217 → 0.03561 | 0.04001 |
| Multiple | 0.05 | 68 → 0 | 0.04119 → 0.03561 | 0.04001 |
| Multiple | 0.01 | 68 → 0 | 0.01499 → 0.002517 | 0.002952 |
| Multiple | 0.002 | 68 → 0 | 0.01887 → 0.0006414 | 0.0007563 |

| Angular limit (rad) | Chord limit (mm) | Single peak (rad) | Multi-span peak (rad) |
|---:|---:|---:|---:|
| 0.35 | — | 0.16260 | 0.19452 |
| 0.15 | — | 0.08692 | 0.09954 |
| 0.12 | 0.01 | 0.08692 | 0.09954 |

The combined setting selects the same meshes as the 0.01 mm chord setting. The [OCCT audit](../../../../validation/occt_inner/adaptive_patch.py) reads the actual [triangle corners](../../../../validation/occt_inner/rational_quad.rs) with their material UVs. Seven distinct roof meshes give 186,392 edges and 745,568 held-out evaluations. Maximum vertex discrepancy is 1.25e-14 mm.

The [motion test](../../../../crates/vcad-kernel-diff/tests/rational.rs) fixes material coordinates and compares with independently rebuilt solids at ±0.0001. All fourteen settings preserved connectivity across those edits. Maximum velocity discrepancies are 3.50e-9 over 87,726 node comparisons against fresh kernel differences and 1.63e-9 over 182 sampled positions against independent OCCT differences. Samples repeat across identical meshes. The test does not establish differentiability at a change of grid level.

## Limits and replay

At a [0.0001 mm request](adaptive_limit131.json), both grids hit the 256 limit and returned 132,110 triangles each. The largest held-out deviations are 0.000122 and 0.000428 mm. Both occur on the diagonal nearest the low-U, low-V corner. Finite samples cannot certify a global error bound. This change also increases mesh size. At 0.002 mm the multi-span solid goes from 1,124 to 37,257 nodes.

[Exact CPU commands](adaptive_commands131.json) and the [regression report](adaptive_report131.json) reproduce the checks. The native extension in `target/occt_inner/pkg131` has SHA-256 `10e778750bf6fa31ebe2ec6fa441c9b373f5644dddb22ab72e615c8e9d2f022e`. Release tests passed 1,064 Rust cases with four ignored, 28 Python cases and all 27 operation controls.

The [renderer rerun](integration_report131.json) uses this same package. The [0.05 mm tangent edge](stub_native131.json) retains 55 vertices, with maximum absolute gradient error 3.99e-8. The [post](crest_fixed131.json) imports as one valid solid, and all eight [jar variants](jar131.json) pass. The [taper](step_repeat131.json) gives one hash in 32 exports. The [cone](bindings131.json) has maximum radial derivative error 1.51e-13. Both the [full mesh](loft_objective131.json) and [original profile points](loft_points131.json) pass at both profile counts and precisions. Three [six-arc fillet controls](six_fields131.json) also pass.
