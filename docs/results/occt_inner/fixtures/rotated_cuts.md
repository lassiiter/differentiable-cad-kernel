# Rotated rectangular cuts, triangulation and motion at the coordinate planes

[Commands and trial patches](rotated_commands57.json) reproduce rounds 55–57 from [round 54](opening_repair.md). The [machine-checked comparison](rotated_summary57.json) records CPU binary hashes, matched inputs, raw timing failure, release tests and 27-operation survey. All geometry uses millimetres and rotations in degrees about (1, −2, 3). Each shape comparison uses a separate CadQuery cut followed by rotation. Both rotation orders are evaluated in the kernel.

## Topology

[Round 54](opening_turn54.json) found a straight run of boundary vertices triangulated into a near-zero area face on eight of 44 sharp Boolean parts. At 144.3 degrees an interior bridge skipped a point on a hole edge and three directed edge checks failed. The first trial applied interior Lawson flips when the projected area of a triangle was within 1e−12 of zero relative to squared edge scale. The [Rust failure](rotated_commands57.json) still reports three open edges. Round 56 also splits an unmatched edge at an existing collinear vertex when both missing subedges agree with the ring and triangle edge counts. It preserves correctly paired diagonals and the original ring vertices.

| Sweep of eleven angles × one or two tools × two operation orders | 54 | [56](opening_turn56.json) | [57](opening_turn57.json) |
|---|---:|---:|---:|
| Passed shapes | 36/44 | 44/44 | 44/44 |
| Bad directed edges | 3 | 0 | 0 |
| Smallest triangle, mm² | 8.88e−16 | 8 | 8 |
| Largest sampled two-way STEP distance, mm | 9.33e−7 | 9.33e−7 | 1.95e−14 |
| Largest mesh volume relative error | 1.45e−8 | 1.45e−8 | 4.17e−16 |

The [31-degree intermediate](opening_sharp56.json) and [final](opening_sharp57.json) checks also differentiate volume, area and centroid in all six parameters against the rotated analytic calculation and three central differences. The 44-case sweep checks geometry only. Boundary distances are sampled estimates.

## Motion across zero

The old split stage snapped coordinates within 1e−6 of zero. Real motion in a small rigid tilt was lost. Round 57 uses the same 1e−9 tolerance as intersection evaluation. The [baseline](opening_small_angle54.json) failed seven of 18 cases, including the derivative at zero even though the positions there were exact. The [new run](opening_small_angle57.json) passes all 18. Each checks all 16 matched vertices against independent rigid rotation and OCCT. Steps were 4e−7 and 2e−7 degrees. Maximum native position error dropped from 9.33e−7 to 6.47e−15 mm or less. The largest discrepancy between the native angle derivative and either fresh or frozen differences dropped from 0.1213 to below 1.72e−8 mm per degree. The discrepancy against OCCT differences is below 1.89e−8. Still smaller displacements can encounter the remaining snap tolerance.

## Varied dimensions and directions

The [off-grid baseline](opening_varied54.json) and [retest](opening_varied57.json) use seed 73129 for 16 independent parameter vectors, each with one and two tools. Both operands rotate before the cut. Volume was accurate to 4.75e−16 relative on the old mesh despite twelve sliver cases, three cases with open edges and ten failed Jacobians. After repair all 32 pass. The maximum scaled error across the full 5 × 6 Jacobians is 2.95e−15 or less. For two central steps along each recorded unit direction the largest scaled error is below 2.28e−9 against OCCT, 1.46e−9 fresh and 1.03e−9 frozen. Each component is scaled by the larger of the reference magnitude and its floor, respectively 100, 10, 0.1, 0.1 and 0.1.

## Regression checks

[Opening routes](openings57.json), [clearance](opening_limits57.json), [six independent fits](opening_fit57.json), [rounded gradients](opening_grad57.json), [rectangular](opening_fields57.json) and [polygonal](polygon_fields57.json) material checks all pass. The [resolution sweep](opening_resolution57.json) still misses the analytic threshold at 128 segments and below. The [stencil](opening_stencil57.json) still rejects the out-of-range 0.001 mm radius perturbation for frozen replay. The release suite passed 1,008 with four ignored. The first Python run under concurrent CPU work recorded 18.5835 ms against a 15 ms synthesis limit and passed 27 of 28 tests. After the other validation jobs finished, the identical command passed all 28 in 26.30 seconds. This rerun does not establish a timing guarantee under load.
