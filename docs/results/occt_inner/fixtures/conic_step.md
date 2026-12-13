# Exact axial conic edges in STEP

A hand-assembled six-face solid isolates exchange from Boolean construction. A cone meets a rectangular prism along circular cap arcs and two hyperbolas. All 36 parent exports imported as valid solids. Only four passed the shell and mass checks and none passed the direct conic edge checks. The revised writer passes both checks on all 36.

## Construction and comparison

The [Rust builder](../../../../validation/occt_inner/cone_wall.rs) creates paired loops on the actual conical and planar supports. It varies three tapers, two half-widths, three chain lengths and two face insertion orders. The independent [CadQuery solid](../../../../validation/occt_inner/cone_wall.py) is a frustum intersected with a box. Integration of the circular segment width over the retained height supplies a third volume measurement. These are six geometries with six encodings each.

The [STEP writer](../../../../crates/vcad-kernel-step/src/reconstruct.rs) now checks adjacent supports before the generic line and circle fits. An open chain between a cone and a plane parallel to its axis can represent an axial hyperbola. Every vertex must lie on the positive branch within 1e-7 mm, with a strictly monotone hyperbolic parameter. The middle pole is the intersection of the endpoint tangents and its weight is the hyperbolic cosine of half the parameter span. Endpoint weights are one. The result is a single rational quadratic B-spline for each branch. Failed recognition retains the existing chain classifier.

| Worst error | [Parent](wall232.json) | [Repaired](wall233.json) |
| --- | ---: | ---: |
| Relative volume vs integral | 9.32e-6 | 1.06e-12 |
| Relative area vs OCCT | 7.71e-6 | 6.58e-13 |
| Sampled shell distance (mm) | 1.09e-5 | 1.11e-13 |
| Edge radial residual (mm) | 3.68e-4 | 7.11e-15 |
| OCCT hyperbola to imported edges (mm) | 3.55e-4 | 5.70e-14 |

The [direct edge test](../../../../validation/occt_inner/conic_edges.py) samples 33 points per edge against both supports and 33 per OCCT hyperbola against the imported edge set. This catches errors hidden by measuring distances to the adjoining faces. The [parent](conic_edges232.json) used 52 lines and 40 circular arcs across the two traces per case. The [new files](conic_edges233.json) contain 72 spline traces. No exactness claim is based on the sampled distances alone. A Rust test also checks forward and reverse traversal, a chain spanning the minimum radius, a short arc, out-of-plane perturbation and backtracking.

## Separate tessellation and gradient diagnostics

The [mesh probe](../../../../validation/occt_inner/cone_mesh.rs) varies the half-width by moving the two opposing side planes at unit speed. It checks signed volume against independent integration and compares the derivative against integration of twice the available width from the back plane to the cone at each height. Central differences use steps of 1e-4 and 5e-5 mm. The replay retains the captured tessellation plan. A fresh evaluation recaptures the plan after each edit.

- [Original sampling](wall_mesh233.json) uses equal angular steps around the circular trims and equal height steps along the hyperbolas. All 72 meshes have zero open edges. All volume and gradient comparisons to the integral are within 0.001 relative error. At 1e-5 relative tolerance only 62 volume gradients match replay and four match fresh builds.
- [Material coordinates](wall_smesh233.json) use equal transverse steps around the circular trims and equal height steps along the hyperbolas. The builder records these fractions between their opposing planes with the existing trim station API. All 72 match replay to 1.39e-10 relative error or better. The mesh diagnostic retains the same thresholds and reports the four fresh passes. This is a separate construction experiment. The writer patch leaves differentiation unchanged.
- The [per-node checks](../../../../validation/occt_inner/cone_rates.rs) show the worst replay velocity error falling from [0.898](cone_rates233.json) to [3.34e-11](cone_srates233.json) mm/mm on two selected encodings. In the eight-interval encoding 110 interior surface samples still change under recapture with unchanged triangle indices. The worst fresh volume gradient discrepancy in the original set was 17.06% where a +0.00005 mm edit changed the vertex count from 1,043 to 1,092. Even among the 24 cases with identical triangle arrays throughout, the worst original discrepancy was 0.0450%.

## Scope

No Boolean splitter is involved in building the exchange fixtures. The production [36 tab operations](tabs233.json) and [32 tapered handle attempts](join233.json) remain explicit refusals. The new writer requires an already sewn boundary and does not construct the missing faces. See [finite sections](cone_sections.md) for upstream intersection checks.

The [post](crest_fixed233.json), [jar](jar233.json) and [spin controls](spin233.json) passed. [Release regressions](wall_regression233.json) include 1,102 passing Rust tests, four ignored tests, 34 passing CPU Python tests and 27 passing operation checks. See [summary](wall_summary233.json) and [exact commands](wall_commands233.json).
