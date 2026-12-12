# Trimmed cylinder samples follow moving intersections

The [previous pointwise failure](crossing_field.md) came from a difference between sampling rules. Fresh tessellation subdivides a short arc into equal angles. Frozen replay translated the circle center but kept the old angle. The fix records a fraction only when a sample matches a uniform subdivision of an actual shared plane-cylinder edge and both endpoint vertices survive welding. It computes the signed angle from both endpoint rays. Replay, dual and nested-dual derivatives, and the transposed local Jacobian use that same calculation. A complete circle with a single seam keeps its original convention.

## Unchanged cutter-radius check

The [test](../../../../validation/occt_inner/crossing_field.py) checks all 27,635 vertices of the same 21 geometries at each of two step sizes. Autograd checks all three coordinates of the vertex with the largest fresh versus replay discrepancy in each stencil. The maximum in each column is taken over the 42 stencils.

| Build | Mismatches at 1e−4 / 5e−5 mm | Worst fresh vs replay (mm/mm) | Worst sampled reverse vs fresh (mm/mm) | Largest position drift (mm) |
|---|---:|---:|---:|---:|
| [Before](crossing_field76.json) | 108 / 108 | 0.262744 | 0.262744 | 2.628e−5 |
| [After](crossing_field77.json) | 0 / 0 | 2.001e−9 | 2.053e−9 | 2.729e−13 |

The [Rust regression](../../../../crates/vcad-kernel-diff/tests/trimmed_rim.rs) independently differentiates the cosine law for the moving intersection on the outer 90° through cut. It checks the cutter samples' first and second derivatives within 1e−9 and contracts a position gradient against the radius seed. The second position difference is sensitive to rounding. The initial 0.0002 mm step missed a 1e−5 acceleration limit. The [step sweep](trim_summary77.json) records the following maxima for four samples with acceleration norm above 0.01. Both wider steps are regression tests with the original limit. The analytic check avoids dividing small position differences by the step squared.

| Step (mm) | Fresh acceleration error (1/mm) | Replay acceleration error (1/mm) |
|---:|---:|---:|
| 0.0001 | 2.09e−6 | 5.09e−7 |
| 0.0002 | 1.05e−5 | 1.31e−6 |
| 0.0004 | 2.05e−6 | 2.90e−7 |
| 0.0006 | 4.90e−7 | 1.05e−7 |
| 0.0008 | 4.69e−7 | 1.35e−7 |

## Independent geometry and recovery

All [seven 90° cases](sector_crossing77.json) and [fourteen wider cases](crossing_wide77.json) returned one valid STEP solid and one shell. Maximum relative STEP volume error was 1.11e−15 and maximum sampled bidirectional boundary distance was 2.28e−14 mm against independently constructed CadQuery solids. All meshes passed directed edge checks. Maximum relative mesh volume error was 7.13e−5. All 294 integrated stencils passed with worst scaled discrepancy 3.87e−4 against OpenCASCADE and 1.32e−8 against fresh meshes. [Methods and tolerances](sector_crossing.md) remain the same.

The [seven-parameter fit](crossing_fit77.json) again used independent mass properties and area, with no reference-parameter penalty. Both starts passed for both solvers. The largest native deviations were 0.000676 mm in cutter radius, 0.000968 in normalized inset and 0.00151° in bearing. OCCT recovery was more precise. Both recovered native parts and their edits passed STEP, mesh and boundary checks.

[PowerShell commands and diagnostic snapshot](trim_commands77.json) · [Verifier](../../../../validation/occt_inner/trim_summary.py) · [Machine-readable summary and native digest](trim_summary77.json). The tests here concern stable vertex correspondences on short perpendicular circular trims. They do not establish differentiability across changes of topology or sampling count.
