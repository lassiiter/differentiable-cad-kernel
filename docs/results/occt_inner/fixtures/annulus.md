# Frozen edits on annular caps

See the [convex rim fix and inverse comparisons](annulus_fix.md) for the follow-up.

The [initial failure](raised_fix.md) occurs even with one hole in a plane. The [Rust reproducer and commands](annulus_commands114.json) use 408 outer and 460 inner stations. With fixed triangle indices, increasing the bore radius by 0.0009 mm makes the signed double area of triangle (1, 750, 751) negative. The [logs](annulus_logs114.json) include the failure and the twelve-post control. Build 114 is a rejected experiment. Its source changes are stored as replay data only in this commit.

## Sweep

The [edit driver](../../../../validation/occt_inner/raised_edits.py) evaluates the existing vertex map at two signs of a 0.0009 mm edit to each radius. It checks winding in double precision and after rounding coordinates to float32. For a k-sided wall of height h, changing radius r by d adds 2kh d sin(π/k) to surface area. Volume changes by kh(2rd+d²) sin(2π/k)/2 with a sign reversal for the bore. Horizontal annuli, shelf and floors cancel from the change in area. These comparisons apply to fixed polygon counts.

| Measure | [113](raised_edits113.json) | [114](raised_edits114.json) |
| --- | ---: | ---: |
| Failed edits out of 288 | 7 | 0 |
| Flipped or flat triangles in double precision | 12 | 0 |
| Flipped or flat triangles after rounding | 16 | 0 |
| Maximum absolute error in area change (mm²) | 4.08e−5 | 4.33e−12 |
| Maximum absolute error in volume change (mm³) | 1.89e−8 | 1.11e−8 |

All three H01 variants failed at 384 segments on 113. The H02 pitch variant also failed after rounding at 256. The [before](raised_radius113.json) and [after](raised_radius114.json) derivative comparisons use fresh meshes, frozen indices, OCCT solids and an analytic model. Two of 16 probes failed before the change. The maximum scaled discrepancy against frozen differences fell from 2.32e−4 to 2.96e−9. The original smaller step missed the inversion.

## Why this candidate was rejected

Applying the multi-hole edge flips to every single-hole cap passed the [72 nominal quality checks](raised_quality114.json), [integration checks](raised_density114.json), [120 field probes](raised_motion114.json), and the 27-operation survey. The [release suite](annulus_report114.json) caught a loss of analytic geometry on twelve filleted posts joined to a ring. The analytic tessellation had 12 unpaired edges. The Boolean referee selected a closed mesh after comparing volumes of 7478.3 and 7452.9 mm³. All six separate processes reproduced the rejection. Retaining the analytic path is a required control.

## Inverse check

The [recovery driver](../../../../validation/occt_inner/raised_fit.py) uses the part family and measurements extracted from independent OCCT solids. It receives two common initial designs in clearance coordinates. Neither the bounds nor the loss include the withheld parameter vector. The measured data include extents, areas, top perimeter, absolute Y centroid of the top annuli, shelf elevation and volume. The bridge adds base area and ceiling level. Some measurements directly constrain dimensions. This is a known-family inverse problem with exact measurements.

The [native fits](raised_fit114.json) recovered nine shoulder and eleven bridge dimensions from both starts within 0.01905 mm at 192 segments. The largest error was in the shoulder drop. [Finite differences through OCCT](raised_ref114.json) gave a maximum error below 4e−8 mm. The native STEP comparisons check each recovered part and a further 2 mm height edit against OCCT at those same dimensions. They check export accuracy separately from recovery error.
