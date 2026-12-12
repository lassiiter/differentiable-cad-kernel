# Copied curved panels in arrays and cavities

Sewing an intact spline panel discarded its grid. The adjacent caps then used straight chords in STEP, and meshing treated the wall as a generic trimmed surface. A two-plate linear pattern gained **65.4163 mm³** even though OCCT accepted both solids. Preserving the source grid in `copy_faces` restores the curved boundaries. A cavity changes face orientation but keeps the loop order. Adding a hole still clears the grid in the topology layer.

The Rust test `copied_prism_panels_keep_their_boundary_controls` checks the reversed walls of an internal oblique cutter. The [before log and exact PowerShell commands](panel_commands119.json) record zero surviving panels of ten. The [verified summary](panel_report119.json) includes package hashes and the full operation matrix. Baseline 118 is `c0845800`. Build 119 includes the sewing change in this commit. Run the commands from the CAD root with the validation scripts in this commit. Use `sunit118` on the baseline with just the test added, then `sunit119` with the fix. Commands listed under `expected_nonzero` retain diagnostic failures.

## Oblique plate

[Build and references](../../../../validation/occt_inner/panel_array.py) use a 40 × 30 mm rectangle with a radius-6 hole at (2, −2), extruded by (4, 3, 12) mm. OCCT uses eight analytic ellipse arcs and a linear extrusion. Disjoint reference parts form compounds. Cavities use an OCCT cut. Volume and centroid also follow from the planar moments and half the extrusion vector. Area uses the ellipse tangent crossed with that vector, integrated at 512 angles.

| Geometry check | [Before](panel_array_solid118.json) | [After](panel_array_solid119.json) |
| --- | ---: | ---: |
| Passed all checks | 3/11 | 11/11 |
| STEP valid with expected shell and solid counts | 10/11 | 11/11 |
| Largest sampled boundary gap, mm | 0.33959 | 5.18e-14 |
| Largest OCCT tolerance, mm | 0.33959 | 1e-7 |
| Largest relative STEP volume error | 0.00267 | 4.19e-16 |
| Largest relative mesh area error | 0.00729 | 2.18e-5 |

Maxima cover imported valid cases. Nonuniform scaling after the pattern originally rejected the build. For the linear pair OCCT gives 26085.6639473 mm³. The export changed from 26151.0802228 to 26085.6639473 mm³ and from zero to 60 spline curves. The 96-segment setting gave 12,352 vertices before and 616 after. Checks include directed mesh incidence, triangle area, mass, area, centroid, covariance and STEP tolerances. Boundary samples run in both directions from vertices and three interior points per edge to the opposite shells. These are sampled distances.

## Derivatives and recovery

The initial [integral](panel_array_grad119.json) and [field](panel_array_fields119.json) runs used steps of 1e-4 and 5e-5. Scale can move a point by 88 times the step in mm. Frozen replay rejected some correspondences beyond its local matching range. We kept the same derivative thresholds and used 8e-6 and 5e-6 on both meshes.

| Requested segments | Failed probes | Worst fresh FD error | Worst smooth formula error |
| --- | ---: | ---: | ---: |
| [96](panel_array_grad96_119.json) | 22/132 | 8.67e-8 | 0.01101 |
| [320](panel_array_grad320_119.json) | 0/132 | 9.54e-8 | 0.001075 |

Errors divide by the larger of the absolute reference derivative and the metric scale in the JSON. The 22 misses are area with respect to hole radius. The coarser mesh differentiates its own triangles correctly here but falls outside the smooth target of 0.002. The finer mesh passed against fresh and frozen central differences, OCCT differences and the smooth formula. The [132 position and normal probes](panel_array_fields320_119.json) matched rebuilt and frozen velocities with maximum random projection error below 5.4e-9.

[Recovery](../../../../validation/occt_inner/panel_fit.py) uses 11 OCCT measurements of mass, centroid, covariance and area to estimate lean, height, hole radius, spacing and either angle or stretch. Each topology uses two independent starts with fixed bounds. The fit sees only observations, with the withheld dimensions used for reference generation and scoring. The [eight runs](panel_fit119.json) include four native autograd fits at 320 segments and four OCCT three-point fits. Both methods took 8–9 objective evaluations as counted by SciPy. Native worst errors were 0.000439 mm, 4.69e-7 degrees and 2.65e-6 in stretch. OCCT recovered lengths within 5.64e-12 mm. All four native solutions passed STEP and sampled boundary checks.

## Helical arrays

[Two pairs of tubes](../../../../validation/occt_inner/panel_helix.py) exercise the other producer of these panel grids. [Before](panel_helix118.json), one pair imported with a relative area error of 0.226 per solid and the other failed the valid two-solid check. [After](panel_helix119.json), both passed geometry. Grouping coincident seam normals by a fixed 2e-13 radius produced ambiguous group counts under perturbation. The [incident triangle check](panel_incident119.json) labels caps from the end stations, checks analytic positions and normals on all 50 base and perturbed builds, and matches the original unrounded fields. All 24 derivative probes passed. The largest sampled STEP gap from or to the smooth tube was 6.65e-11 mm.

The 27-operation survey, 28 Python tests and 1,034 Rust tests passed with five ignored Rust tests. The earlier 13 oblique [geometry](oblique_split119.json), [gradient](oblique_grad119.json) and [field](oblique_fields119.json) controls passed. This round covers intact panels and does not establish correctness for arbitrary intersections trimming a panel.
