# Differentiating a moving arc endpoint

The [post export repair](crest.md) left derivative errors in the changing shoulder height. On five post variations and three circular segment prisms, 16 of 78 mass-property probes failed on build 106. All 78 pass on build 108. The [report](arc_report108.json) ties each result to its extension hash. [PowerShell commands](arc_commands108.json) run from the CAD root. Use build 106 from commit 64182698 for the earlier extension and this revision for the new one.

## What changes

A cylindrical sketch wall carries evenly spaced points between two trimmed endpoints. The previous derivative held their frame angles fixed while the endpoint moved. This disagreed with both frozen replay and rebuilt meshes. Extrusion now records the arc interval count on the face, and sewing copies it. Capture verifies the rail lengths, distinct vertices and original angular spacing on both rails. Each intermediate point follows its fraction of the signed sweep. The two rails can run in opposite directions. Moving the angular branch cut away from a half turn keeps the derivative continuous there. In reverse mode, edge samples send their weights back to the rail before the rail sends weights to the endpoints.

This applies to intact marked rails. Clipped or unmarked walls that fail the checks retain their existing rules. Rust callers using struct literals for `Face` or `RimSample` need the new fields `sketch_arc_steps` or `sweep_sign` respectively. The Python call signatures are unchanged.

The first candidate failed a two-hole rounded plate test at 16 segments. The report preserves the failure. Frozen replay tried to resolve the cylinder by surface samples even when the wall had only topology vertices. It now keeps the independently rebuilt sketch vertices and recomputes only their subdivisions. The commands file identifies the one change between this candidate and build 108.

## Evidence

The [prisms](../../../../validation/occt_inner/arc_span.py) use 110.5°, 180° and 241.3° sweeps. OCCT constructs each reference from three points. Closed forms independently give volume, surface area and centroid. Gradients use 191 circle segments to keep subdivision counts fixed across 180°. The [post tests](../../../../validation/occt_inner/crest_fields.py) use 192. Central steps are 0.0001 and 0.00005 in each parameter's native units. Each probe projects the vertex and split-normal derivatives onto three seeded directions per field. Correspondence requires reciprocal matching with a separation margin and preserved multiplicity. Groups allow up to 2e−13 normal roundoff at identical positions.

| Maximum error | Build 106 | Build 108 |
| --- | ---: | ---: |
| Post vertex velocity against frozen FD, Euclidean | 0.875 | 1.04e−9 |
| Projected position pullback against fresh and frozen FD | 0.1241 | 7.52e−10 |
| Projected corner normal pullback against fresh and frozen FD | 0.00799 | 9.35e−11 |
| Scaled mass derivatives against fresh and frozen FD | 4.23e−4 | 6.82e−9 |

The final scaled discrepancy against analytic and OCCT derivatives is at most 2.95e−4, including tessellation error. Both builds pass STEP, mesh and sampled boundary checks on the eight cases. The final maximum relative STEP volume error is under 7.1e−16. See the [earlier prisms](arc_span106.json), [updated prisms](arc_span108.json), [earlier post fields](crest_fields106.json), [updated post fields](crest_fields108.json), [post metrics](crest108.json) and [literal renderer repro](crest_fixed108.json).

## Recovery from imperfect starts

The [solver](../../../../validation/occt_inner/arc_fit_sweep.py) receives only a start and five measurements. It uses fixed scales and bounds. The withheld CAD parameters are used for generating the observations and scoring. Starts were (7.3 mm, 131°, 15.3 mm) and (12.1 mm, 266°, 9.7 mm). Both the 512-segment native Jacobian fit and the OCCT three-point finite-difference control converged from both starts. All four predictions produced valid STEP geometry checked against OCCT rebuilt at the predicted dimensions.

| Parameter | Withheld | Largest absolute native error | Largest absolute OCCT error |
| --- | ---: | ---: | ---: |
| Radius (mm) | 9.6 | 1.07e−4 | 0 |
| Sweep (°) | 204.7 | 2.55e−4 | 8.53e−14 |
| Height (mm) | 12.7 | 1.51e−6 | 5.33e−15 |

The [traces](arc_fit_sweep108.json) contain all model calls, the native Jacobians, residuals and final singular values. This experiment uses noise-free measurements with a known feature family.

The accompanying controls cover [jars](jar108.json), [ports](ports108.json), [filleted bores](bores108.json), [rim density](rim_density108.json), [mixed profiles](mixed108.json) and 27 survey operations. The release run passed 1,028 Rust tests with five ignored and 28 selected Python tests.
