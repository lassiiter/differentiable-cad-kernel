# Refining both ends of a closed spline extrusion

On the [earlier mesh](periodic.md), refining the wall left the original sampled polygon at each cap. The wall therefore tapered slightly near the ends. The [earlier fit](periodic_fit.md) found that the height derivative of axial variance was particularly sensitive to this approximation.

For compatible spline extrusions, the wall and both planar caps now use the same refined profile. The kernel checks both trim loops, their correspondence, projections and triangle orientations before accepting the grid. Original trim vertices remain in the mesh. Added samples follow the curved support even when a planar cap is visited last. The [Rust test](../../../../crates/vcad-kernel-diff/src/seam.rs) changes the radius with the cap planes fixed.

This path covers explicit segment requests on linearly extruded periodic spline walls with matching end trims and single-loop spline caps. It requires a visible fan centre on each cap. It does not apply to arbitrary trimmed walls, holes in the caps or tolerance-driven meshing. The two cut roofs in the earlier study remain controls. Mesh consumers should rebuild cached indices.

## Geometry

The [mesh and motion records](periodic153.json) cover the same [eight OCCT sources](periodic_sources146.json) and four segment requests. The largest sampled radial errors on the axis-aligned ellipse are below. Samples include each triangle centroid and all three edge midpoints. They do not bound the entire surface.

| Requested segments | Prior error in mm | New error in mm | New absolute volume error in mm³ |
|---|---:|---:|---:|
| 24 | 0.00390024 | 0.00173492 | 0.120961 |
| 64 | 0.00173492 | 0.00043395 | 0.030243 |
| 128 | 0.00173492 | 0.00010850 | 0.007561 |
| 256 | 0.00173492 | 0.00002713 | 0.001890 |

All six closed extrusions improved in absolute volume error at every tested resolution. The two roof volumes stayed within 1e-9 mm³ of the previous meshes. All 32 meshes passed the display and frozen edge checks. No frozen triangles were degenerate and none of the tested walls or roofs were inverted. Across these eight parts, the largest sampled wall error at 256 was 0.000221 mm on the round opening.

The [42 pairs of OCCT volume differences](periodic_occt153.json) include three steps per eligible affine motion. At 128 segments the largest first and second derivative gaps were 0.000387 mm³ per step and 0.00000310 mm³ per step squared. Across all 28 mesh motion cases, maximum node velocity error against frozen central differences was 7.73e-11. Fresh node positions stayed within 1.02e-13 mm of replay with identical triangles.

## A discrepancy hidden by volume

The [stationary plane probe](../../../../validation/occt_inner/periodic_slide.rs) enlarges the cap supports and holds them fixed while changing both semi-axes or sliding the profile in the plane. A preliminary version used the mean of the sampled boundary coordinates as the cap centre. Fresh captures moved both centres at (0.32, -0.27, 0) mm per step during sliding, while their fixed surface coordinates gave zero velocity on replay. That error was invisible to the integrated volume.

The centre is now fixed at the midpoint of the supporting patch's parameter domain. In the [paired probes](periodic_slide153.json), the largest fresh velocity discrepancy at the centres fell from 0.418688 to zero. The four error columns are replayed profile, replayed centre, fresh profile and fresh centre. The final checks cover one and four height intervals, three resolutions, two motions and two central steps. Edge incidence passed and both sides of every perturbation retained the triangle indices. Largest fresh velocity error was 6.07e-12. Volume derivatives agreed with fresh differences within 7.63e-10 mm³ per step.

## Repeating the inverse problem

The [new fits](periodic_fit153.json) use the same seven independent observations, two starts, three targets and solver settings as the [prior recovery](periodic_fit.md). The solver never sees the six reference parameters. The [numerical audit](periodic_audit153.json) compares all 504 scalar derivative entries to fresh central differences and independently built OCCT ellipses.

| Segments | Prior largest parameter error in mm | Current error in mm | Current axial variance derivative gap to OCCT in mm |
|---|---:|---:|---:|
| 32 | 0.001184 | 0.000941 | 5.33e-12 |
| 128 | 0.0000812 | 0.0000588 | 5.35e-12 |
| 512 | 0.0000287 | 0.00000418 | 5.22e-12 |

At 512 the largest volume derivative difference to OCCT was 0.000232 mm². The difference to fresh mesh derivatives rose from 3.13e-9 to 8.51e-9 mm², still within the original 1e-8 limit. The two starts gave results within 9.60e-14 mm. This experiment is noiseless, with a fixed family and known axis directions.

The [six exported STEP files](periodic_boundary153.json) each imported as one valid solid and one shell. The maximum gap across 2,904 directed shell samples was 0.00000418 mm. Gauss–Kronrod volume on those solids agreed with the native fitted ellipses within 1.73e-11 mm³. The largest difference from a target volume was 0.000548 mm³.

## Replay

The [PowerShell commands](periodic_commands153.json) use the validation sources at this report. The historical control reconstructs the moving fan centre in a disposable source copy. Current geometry and gradient checks start at `link153` with the previous STEP fixtures. The [release report](periodic_report153.json) checks 1,070 Rust passes with 4 ignored, 28 Python passes and all 27 survey operations.

The CPU build in `target/occt_inner/pkg153` has SHA-256 `f5384968f6b84831d3fb84c14d01f90d4db5368d93be1b6f8fe8bd0dcf7d140d`. The [integration audit](integration_report153.json) verifies the [short tangent side](stub_native153.json), [post](crest_fixed153.json), [jar variants](jar153.json), [STEP repeatability](step_repeat153.json), [cone](bindings153.json), [loft objective](loft_objective153.json) and [profile derivatives](loft_points153.json). The [three six-arc controls](six_fields153.json) check STEP, boundary, mesh and derivative behaviour.
