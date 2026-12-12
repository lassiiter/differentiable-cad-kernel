# Annular caps and differentiable recovery on two extrusion axes

Build 115 extends the cap repair to a single hole when both rims are convex. The [rejected candidate](annulus.md) also changed concave trims. Keeping the original triangulation rule there preserves the analytic twelve-post union. This is a change to the interior triangulation. It preserves the sampled boundary and leaves Boolean fallback criteria unchanged.

The local CPU build is `target/occt_inner/pkg115` with Python 3.12 and extension SHA-256 `1e672be9e5860fbedabf69c06fcb826a1a61bc4aad2d8d9d15bbb0cf7910fbf9`. Run the [PowerShell commands](annulus_commands115.json) from the CAD root. See the [machine-readable comparison](annulus_report115.json).

## Fixed connectivity

The [288 radius edits](raised_edits115.json) cover twelve parts at six resolutions with both radii changed independently by ±0.0009 mm. Seven edits previously caused inversions. All 288 retained orientation in float64 and after rounding to float32. The largest absolute discrepancy from the regular-polygon area change fell from 4.08e−5 to 4.33e−12 mm². Across [16 derivative probes](raised_radius115.json) the maximum scaled error was 2.96e−9 against frozen finite differences, 3.35e−9 against fresh differences and 1.01e−4 against OCCT. These bounds describe sampled edits. They do not certify every intermediate state or a topology change.

All [72 nominal meshes](raised_quality115.json) passed the area and corner-normal checks in both precisions. The [independent field reconstruction](raised_motion115.json) passed 120 probes. The [density study](raised_density115.json) still requires 384 or 512 segments among the tested counts for every part to meet the continuous OCCT mass and area limits.

## Inverse problem

The [driver](../../../../validation/occt_inner/raised_fit.py) uses the same two starting designs, observations and bounds for each of two part families as the [OCCT baseline](raised_ref114.json). The reference solids are cut from box stock with cylindrical tools, then joined to annuli. Native fits use sketch arcs, extrusions, overlapping posts and drilled bores. The objective sees measurements only. Neither the initial geometry nor the residual uses the withheld parameter vector. Measurements include extents that directly constrain several dimensions. This is a noiseless known-family problem.

| Measurement | Requested segments | Largest dimension error (mm) |
| --- | ---: | ---: |
| [Native chords](raised_fit115.json) | 192 | 0.019047 |
| [Native chords](raised_dense115.json) | 384 | 0.006222 |
| [Native circular segments](raised_arcs_fit115.json) | 96 | 8.28e−8 |
| [OCCT with central differences](raised_ref114.json) | — | 3.97e−8 |

The [circular integration experiment](../../../../validation/occt_inner/raised_arcs.py) uses only vertex and split normal fields from the native graph. Each angular wall edge gives the turn θ from the signed angle between its two normals. The chord length divided by the norm of their difference gives the radius r. Edges shared between two wall triangles cancel. For an edge on a cap, the oriented segment area is r²(θ − sin θ)/2. Multiplying by the axial coordinate and summing over opposite caps gives the volume correction. The shoulder axis is Y and the boss axes are parallel to Z. Cap areas and perimeter receive corresponding corrections. The top centroid measurement uses symmetry of the regular rings.

This measurement assumes known circular walls along these axes, with paired angular stations, planar caps and no crossing of the two rows across Y = 0. It is local to the validation code. Default mesh measurements still integrate straight chords. OCCT level grouping rounds elevations to eight decimal places in mm, which matters at the smallest residuals. STEP reimports compare each recovered design and a 2 mm height increase to newly built OCCT parts at the predicted dimensions.

The [80 derivative probes](raised_arcs_grad115.json) cover all clearance coordinates at both starts with two central steps, 0.0001 and 0.00005 mm. After dividing by the fixed observation scales, the largest absolute discrepancy was 1.64e−10 against fresh OCCT builds and 1.38e−10 against fresh native builds.

## Regression controls

The twelve-post union retained the analytic path in six separate processes. The [diagnostic trace](annulus_logs115.json) also shows zero open edges for both operand orders. The release suite passed 1,030 tests with five ignored, including successful runs of the annulus and twelve-post regressions. All 27 survey operations, 54 control records and twelve [short-side cases](short_side115.json) passed. The [0.05 mm renderer input](stub_native115.json) differentiates with maximum absolute error 3.99e−8 against fresh differences.

Under concurrent compilation and validation, a Python timing assertion recorded 24.0242 ms against a 10 ms threshold for a rotated linear pattern. That log is preserved with the post diagnostics. The identical suite passed all 28 tests in 25.35 s after the concurrent jobs finished. This independently verifies the functional tests. It leaves timing under load unresolved.
