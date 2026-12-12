# Transverse cuts and the zero-tilt limit

The [parallel section path](prism.md) built only the level control among [15 inputs](transverse_solid121.json). At that control it [rejected the slope perturbations](transverse_level121.json) required for differentiation. Build 122 passes geometry checks on [all 15](transverse_solid122.json), with another [five rotated solids](transverse_pose122.json) exercising simultaneous pitch and roll. The [verified summary](transverse_report122.json) checks package hashes and sample counts. Replay the [PowerShell commands](transverse_commands122.json) from the CAD root, with kernel 94249d59 for 121 and this revision for 122.

## Construction

The [Boolean routine](../../../../crates/vcad-kernel-booleans/src/prism.rs) intersects one straight generator with the half-spaces of a convex planar solid. The entering and leaving faces are candidates. For each spline control point and straight edge endpoint, it checks that these same faces bound a positive interval inside the extrusion, strictly clear of every competing plane. All tests are affine in the starting point. Consequently the same inequalities hold over the entire control hull.

Projection of a point p along the extrusion displacement d onto the plane through o with normal n gives p − d ((p − o) · n) / (d · n). This affine map acts on every control in a row. Projecting both cap axes preserves the winding and frame under tilt. The method is exact for the polynomial walls supplied to it. A circular sketch already uses [polynomial approximations](oblique_fix.md). The method still declines contacts lacking clearance, split panels and cuts where different parts of the rim meet different stock faces.

## Geometry

The [wedge driver](../../../../validation/occt_inner/transverse.py) varies lower and upper slopes independently, including level and equally tilted faces. It covers both operand orders for intersection, bores, bosses, annular cutters, islands and two disconnected pieces. OCCT constructs solids from circular arcs and a trapezoidal extrusion before applying its Boolean. The independent formula integrates the station interval along each generator. For an initial x coordinate u, plane height z + a x and displacement (dx, 3, h), the station is (z + a u) / (h − a dx). Area uses a 512-point angular integration of the wall metric. The [two-axis driver](../../../../validation/occt_inner/transverse_pose.py) rotates the stock alone, applying pitch then roll in OCCT.

| Worst difference across the 15 wedge cases | STEP versus OCCT | Mesh versus OCCT |
| --- | ---: | ---: |
| Relative volume | 4.60e−9 | 6.43e−5 |
| Relative area | 4.80e−9 | 4.04e−5 |
| Centroid, mm | 1.17e−8 | 4.16e−5 |
| Covariance, mm² | 4.52e−8 | 0.000672 |

With 320 requested angular segments, all meshes have positive triangle areas and paired directed edges. Across the 20 solids the maximum sampled STEP boundary distance is below 6.17e−8 mm, using vertices and quarter stations on edges in each direction. The [normal check](../../../../validation/occt_inner/transverse_normals.py) classifies triangles from their positions alone. It compares the reported split normals against signed plane normals and gradients of the implicit tube equation. All [115,368 wedge triangle corners](transverse_normals122.json) agree within 1.65e−14. Every oriented triangle normal has a dot product above 0.99994 with the corresponding outward normals.

## Derivatives

[Integral probes](transverse_grad122.json) measure volume, area and centroid. The 15 wedges contribute 210 probes and the five rotated solids add 70. All 280 pass the native comparisons. Errors divide by the larger of the recorded output scale and the absolute reference derivative. Worst errors are 5.40e−8 against fresh and frozen mesh differences, 0.000325 against the smooth formula and 0.000325 against direct OCCT Boolean differences. The limits are 1e−6 for mesh comparisons and 0.002 for smooth ones. On [position and normal fields](transverse_fields122.json) and the rotated controls, maximum projected pullback error is 1.29e−9.

The two mesh steps are 1e−5 and 5e−6 in parameter units. OCCT differences use 0.01 and 0.005 mm, 0.0005 and 0.00025 in slope, or 0.06 and 0.03 degrees. The [refined OCCT measurements](occt_accuracy.md) resolve the following misses in the original reference-only comparison. **181 of 280** direct OCCT difference probes miss 1e−7 against the smooth formula, with a worst scaled error of 0.000182. The JSON records these separately as `reference_ok`. Analytic central differences at the local steps agree with the differentiated formula within 1.15e−8. The [previous step sweep](prism.md) illustrates the sensitivity to differences of near-equal Boolean volumes.

A second full wedge gradient run [differed in 72 JSON numbers](transverse_repeat122.json). All were OCCT observations, their central differences or errors computed from them. Largest absolute differences were respectively 1.82e−12, 1.82e−9 and 6.27e−12. Native results and pass/fail decisions were identical. The hash check intentionally reports any byte difference. Run the numerical comparison afterwards.

### At zero slope

The [limit test](../../../../validation/occt_inner/slope_limit.py) perturbs either face independently, both together, and the two in opposite directions. It checks the full 5 × 7 Jacobian on both sides. Across those four directions, the [largest scaled change](slope_limit122.json) from the level Jacobian falls from 0.07651 at a tilt of 0.01 to 0.00007630 at 0.00001, with stable vertex and triangle counts. These are sampled limits.

## Seven-parameter recovery

The [solver](../../../../validation/occt_inner/transverse_fit.py) receives eleven measurements from a direct OCCT Boolean. Radius, horizontal shear, tool height, lower elevation, stock depth and the two slopes are unknown. Bounds define a through-bore family and are identical across both targets and starts. Withheld parameters are used to generate observations and score predictions. A level target and a wedge each use two imperfect starts. Direct OCCT controls use three-point Jacobians.

All [eight runs](transverse_fit122.json) converge. At 384 segments the four native fits take 10–12 objective evaluations and recover lengths within 0.000131 mm and slopes within 9.25e−9. All fitted native solids pass STEP and boundary checks. OCCT controls take 11–18 evaluations, with length error below 2.18e−8 mm and slope error below 1.82e−11.

[Parallel cuts](prism_cut_cross122.json), [section derivatives](prism_cut_composite122.json), [parallel fields](prism_cut_fields122.json), [copied panels](panel_array_solid122.json) and [helical arrays](panel_incident122.json) all pass. The 27-operation survey, 28 selected Python tests and 1,037 Rust tests passed with five ignored Rust tests.
