# Preserving a full circular seam on STEP reimport

The [assembly round](assembly_placement.md) found eight OCCT exports where each nominally circular through-hole had a seam vertex off the specified radius by up to 0.000633 mm. Their paired parameter-space lines explicitly specify the same cylinder generator at u = 0 and u = 2π. Reconstructing the two endpoints from this information keeps both rims circular.

The reader limits the adjustment to the smaller of 0.001 mm, 0.1% of the radius and 1e−12 times the distance of the circle centre from the origin. The last term is a heuristic for coordinates stored to 13 significant digits. The correction requires two full circles matching the cylinder, the same straight seam used in opposite directions, both parameter lines on this cylinder, and six endpoint uses per vertex. It skips adjustments within the existing fit tolerance. Each applied correction is recorded in the solid import notes. Maximum observed displacement was 0.000839 mm or less. This is a narrowly scoped repair of inconsistent input.

The reader also accounts for projection roundoff in the arc subdivision count without changing the sweep or the general fitting tolerance. [Native results](assembly_audit171.json) and the [OCCT cycle](assembly_cycle171.json) cover 120 inputs and 100 flat re-exports at 96, 192 and 384 requested mesh segments. The eight repaired files kept two STEP circles each through export. The previous run emitted 124 per file.

| Input group | Changes in vertex, edge or face counts before → after | Maximum absolute mesh volume drift before → after (mm³) |
|---|---:|---:|
| 50 fit files | 25 → 0 | 0.001699 → 0.000283 |
| 10 OCCT files | 8 → 0 | 0.008182 → 0.00000199 |
| 30 translated controls | 14 → 0 | 0.001124 → 0.000282 |
| 10 recentered controls | 3 → 3 | 0.001432 → 0.001432 |

Drift compares initial native import with reimport of its re-export at the same resolution. Count agreement alone cannot establish geometric equivalence. The recentered controls still show instability. OCCT signed-volume failures at large placements also remain. All ten OCCT-source files were valid on OCCT reimport but only two had positive volume, matching the baseline count.

The [audit](seam_report171.json) records all eight corrections, the paired positive control and seven negative controls. The negative cases duplicate a trace, exceed the displacement limit, tilt the line, omit the seam designation, reference another surface, change the period or change the radius. None triggered the repair. The focused Rust runs passed 89 tests with one ignored. Use the [PowerShell commands](seam_commands171.json) after the [assembly prerequisites](assembly_commands170.json).
