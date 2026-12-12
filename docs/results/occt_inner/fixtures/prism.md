# Parallel cuts through oblique spline walls

[All 16 baseline cases](prism_cut_solid119.json) stopped at an uncertified spline–plane intersection. [All 16 new cases](prism_cut_cross121.json) build, export and pass independent OCCT geometry checks. The [command record](prism_commands121.json) includes the intermediate edits, raw failures and PowerShell commands from the CAD root. The [summary](prism_report121.json) verifies the binary hashes and complete probe counts.

[OCCT derivative accuracy](occt_accuracy.md) adds four refined differences for every parameter in these 16 cases.

## Construction and limits

The [kernel](../../../../crates/vcad-kernel-booleans/src/prism.rs) recognizes a translated profile from the two cap planes, the wall topology and the spline controls. Each ruled panel has a linear second parameter with the same displacement between every pair of control points. Moving a cut parallel to the caps changes only the depth interval. A control row at a new depth is the original row translated by that fraction of the displacement.

The stock must be planar and convex. Each crossing needs one supporting face. The hull of the clipped control rows must be strictly inside all the other side planes. These checks keep the complete curved rims. The path declines oblique cuts relative to the caps, flush contacts, split panels, or a crossing that reaches a side wall. The narrow-stock regression checks the exact-mode rejection. General intersections still go through the existing pipeline. The construction uses the existing workspace NURBS crate directly.

Intersection takes the overlapping interval. Subtracting the stock retains one or two outside intervals. For a union the outside intervals join the stock at their cut caps. For a bore, the overlapping portion becomes a reversed cavity wall. Each removed cap's outer loop bounds the opening, and its inner loops become planar islands.

The [first implementation](prism_cut_solid120.json) imported valid STEP on all 16 but gave 260 and 520 badly oriented directed edges at the island and separated core. Those caps inherited the stock frame even though their rings came from inner loops. Reversing the removed cap's frame preserves each ring's winding as an outer boundary. The [initial field checks](prism_cut_fields120.json) passed despite the defect. The [initial integral checks](prism_cut_grad120.json) missed the analytic derivative tolerance on 20 probes. Both the frozen Rust test and the final Python test require paired directed edges.

## Geometry at the final build

The [driver](../../../../validation/occt_inner/prism_cut.py) checks both intersection orders, through and blind bores, single and double bosses, a two-piece cut, rotated and mirrored inputs, and a rounded plate with an eccentric hole. The rotated case transforms both operands. OCCT intersects, cuts or fuses independently built solids. A second calculation integrates the full and removed sections separately in OCCT. The analytic calculation integrates the extrusion walls and combines signed volumes and first moments.

| Maximum over 16 cases | STEP versus OCCT Boolean | Mesh versus OCCT Boolean |
| --- | ---: | ---: |
| Relative volume error | 1.96e−9 | 9.74e−5 |
| Relative area error | 4.36e−9 | 7.86e−5 |
| Centroid error, mm | 1.47e−8 | 2.01e−5 |
| Covariance error, mm² | 9.12e−8 | 0.00173 |

The mesh requests 256 circle segments. OCCT accepts the expected solid and shell counts, including two solids for the central cut and separated core. The largest sampled boundary gap in either direction is 4.31e−8 mm and the largest OCCT tolerance is 1e−7 mm. Sampling covers vertices and the three quarter stations on every edge. The largest absolute volume differences from the formula were 1.05e−5 mm³ for the direct OCCT Boolean, 7.28e−12 mm³ for the OCCT section sum and 2.19e−11 mm³ for imported STEP.

## Gradients and finite-difference sensitivity

Each probe covers the five outputs volume, area and centroid coordinates. Divide absolute error by the larger of the reference magnitude and the recorded output scale. The native checks use the same Jacobian at all four step sizes. The 0.002 threshold compares a mesh gradient to a smooth target. The 1e−7 threshold checks the numerical OCCT reference against the differentiable formula independently.

| Central step, mm | Native versus direct OCCT misses out of 80 | Direct OCCT versus formula misses out of 80 |
| --- | ---: | ---: |
| 0.00005 | 2 | 68 |
| 0.0001 | 1 | 74 |
| 0.005 | 0 | 64 |
| 0.01 | 0 | 66 |

Both the [local stencils](prism_cut_grad121.json) and the [wider stencils](prism_wide121.json) exit nonzero because of the reference checks. With direct Boolean evaluation the largest scaled reference difference falls from 0.00621 at 0.0001 mm to 0.0000241 at 0.01 mm. Increasing the step does not resolve every reference discrepancy. The [wider-step driver](../../../../validation/occt_inner/prism_stencil.py) changes only the OCCT evaluations, leaving the local mesh replay radius intact.

At the two smaller steps, all 160 [OCCT section probes](prism_cut_composite121.json) pass with unchanged thresholds. Their worst scaled OCCT versus formula difference is 2.18e−9. Native gradients agree with the formula within 0.000426 and with fresh and frozen mesh differences within 3.84e−8. All 160 [field probes](prism_cut_fields121.json) pass. Three random projections per field give maximum position and split-normal errors of 1.04e−9 and 4.37e−10.

## Inverse fit

The [solver](../../../../validation/occt_inner/prism_fit.py) receives eleven measurements from a direct OCCT Boolean, two imperfect starts per topology, fixed scales and bounds. It recovers radius, horizontal shear, tool height, stock elevation and thickness. The known through or blind family determines the thickness range. Withheld dimensions generate the observations and score the predictions. All four native 384-segment fits and four OCCT three-point controls converge in 8–10 objective evaluations. Worst absolute errors are 0.000140 mm and 1.47e−8 mm respectively. All native fitted solids pass STEP and boundary checks. [Traces and predictions](prism_fit121.json) include the alternate OCCT component calculation and every optimizer call.

The [array geometry](panel_array_solid121.json), [array gradients](panel_array_grad320_121.json), [field comparisons](panel_array_fields320_121.json) and [helical arrays](panel_incident121.json) also pass. All 27 survey operations and 28 selected Python tests passed. The release Rust run passed 1,036 tests with five ignored.
