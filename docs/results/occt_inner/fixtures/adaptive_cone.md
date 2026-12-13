# Adaptive tessellation of a conical union or pocket

**36/36 adaptive frozen meshes now close.** Before this change, the [same 36 runs](adaptive253.json) had 320 to 1,200 unbalanced edges each. The signed tetrahedron sum of those open surfaces differed from OCCT volume by up to 0.6813%. A rigid turn of the block gave a spurious volume derivative as large as 449.91 mm³/rad. The frustum is rotationally symmetric, so the result should turn as a rigid body and preserve volume.

With explicit chord or angular tolerances the frozen plan skipped the [conical strip](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) and the grid used by both caps. Removing both exclusions keeps the trim stations, cap samples and derivative recipes on the same rays. The existing minimum sampling density already exceeds the requested density in these cases. The [Rust regression](../../../../crates/vcad-kernel-booleans/src/cone_block.rs) now checks closure and volume identities for the intersection, both differences and the union at all four settings.

## Geometry and motion

The [Rust probe](../../../../validation/occt_inner/cone_adaptive.rs) makes a 40 mm frustum with radii (12, 26), (26, 12) or (18, 20) mm. It adds or subtracts a 23 × 8 × 6 mm block based at (12, y, 17) mm with y equal to −4 or 1 mm. Request 96 fixed segments, chord 0.01 mm, angle 0.05 rad or both a 0.002 mm chord tolerance and 0.03 rad angle. The [comparison](../../../../validation/occt_inner/adaptive_occt.py) constructs separate CadQuery bodies and requires each OCCT reference to be valid with one solid and one shell.

* [All 48 runs](raw254.json) passed. The 12 fixed-resolution rows were unchanged. The worst relative volume error was 2.377e-5. For unit angular speed, the largest vector errors against ẑ × p and ẑ × (ẑ × p) were below 2.67e-14. The largest absolute first and second volume derivatives were 2.15e-11 and 9.14e-11 in mm³ per radian and per radian squared.
* For the 12 combined requests every directed edge occurred exactly once with one reverse edge, all vertices were used, all triangle areas were positive and the Euler characteristic was two. Maximum relative area error was 1.293e-5. The greatest sampled boundary discrepancy was 0.000651 mm across 168,936 vertices, edge midpoints and triangle centers compared with OCCT shells, and 6,859 OCCT samples compared with the nearest mesh triangles. This does not bound the distance between samples.
* The [translation probe](../../../../validation/occt_inner/cone_motion.rs) moves the block along y or z for the combined requests. [All 48 comparisons](motion254.json) passed, including fresh rebuilds at ±0.01 and ±0.005 mm. Twelve comparisons changed triangle indices on at least one side. The scalar volume comparisons do not require vertex correspondence.

For an independent integral let x(y,z) = √(r(z)² − y²) on the front wall, with r linear in z. Over the block footprint in the yz plane, the volume added to the stock integrates 35 − x for a union and 12 − x for a pocket. For translation in either coordinate the derivative integrates x at the lower endpoint minus x at the upper endpoint over the other coordinate. For the second derivative replace x by its partial derivative, −y/x or r′r/x. The [commands](adaptive_commands254.json) include numerical quadrature and central differences on both native and OCCT rebuilds.

| Reference | Worst first error | Worst second error | Limits |
| --- | ---: | ---: | --- |
| Fresh native | 1.817e-7 | 2.904e-5 | 1e-5, 1e-4 |
| OCCT | 4.584e-5 | 2.246e-4 | 0.001, 0.001 |
| Independent integral | 4.589e-5 | 2.242e-4 | 0.001, 0.001 |

Errors divide the absolute difference by max(1, absolute reference). The [summary](adaptive_metrics254.json) includes 1,108 passed and four ignored workspace tests. The comparison covers regular rectangular cuts contained between both caps. It does not establish derivatives at a change of sampling count, tangency or topology transition.

## Reproduce

Run the [PowerShell entries](adaptive_commands254.json) in order from the CAD root in separate processes. For the first three entries use source 32cc1d3a with this commit's validation scripts in a separate copy. The baseline comparison exits 1 by design. Keep its adaptive253.json for the final collector. Run the remaining entries on this commit. The Rust library suffixes can vary with the toolchain. Use the library pair emitted by the corresponding workspace test. The commands use [pkg253](attachment_moments.md) only for Python imports. All tested kernel geometry and derivatives come from the Rust executables. The Cargo environment inherits the same historical pkg189 directory as the build instructions for pkg253.
