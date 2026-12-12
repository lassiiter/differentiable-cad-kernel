# Finite cylinder limits, hollow jars and chained floors

The renderer reported an invalid STEP for a 90 × 86 mm base with a 37 mm radius neck, a 34 mm radius cavity and 5 mm of material beneath it. [The pinned extension](jar5.json) at 6097cc97 (SHA-256 `51a2a057ee1934145657af1fa9751dbbd33bd39f19c7210c4b14e91e9c6d9fc9`) reproduced the error. [Build 64](jar64.json) and [build 66](jar66.json) also failed all four hollow exports. All three passed the four uncut controls.

At 105 mm, the rectangular case returned a shell with zero solids. The API reported 72,209.623 mm³ for this invalid object. OCCT found two bottom faces with vertices at the bore radius even though the cutter stopped 5 mm short. The STEP inspection counted 64 edges used once. The broad-phase bounds can include a planar cap beyond a cylinder's trimmed ends. Intersecting the infinite surfaces then added a spurious circle to the planar split list. The repair checks the axial interval of a cylindrical band before issuing either split. The exclusion requires two distinct levels, an outer ring confined to those levels and separation beyond 1e−7 mm.

## Final jar results

[All eight exports](jar68.json) were valid single solids with one shell, one underside and two uses per referenced edge. The uncut controls and hollow parts use the same compiled graph for both heights within each case. CadQuery builds the references with independent solid operations, including vertical edge fillets for the rounded bases. The analytic volume is base area times (height − 14), plus the 14 mm neck extension, minus the cavity from 5 mm to the rim.

| Hollow jar | 105 mm | 115.5 mm |
|---|---:|---:|
| Rectangular base, volume in mm³ | 401383.654044 | 444521.002414 |
| 7 mm corner radii, volume in mm³ | 397556.015686 | 440251.713477 |

Maximum relative volume error against OCCT was 7.33e−16 for STEP and 3.05e−5 for the 128-segment mesh. Bidirectional samples were within 2.47e−14 mm. The 192-segment height derivatives of volume, area and centroid were checked at central steps 1e−4 and 5e−5 mm with [the same scaling](sectors.md). Maximum scaled errors were 3.55e−8 against fresh rebuilds, 4.60e−8 against frozen replay and 3.47e−5 against analytic or OCCT derivatives. The mesh derivative for rectangular hollow volume is 4108.46104 mm² compared with the analytic 4108.31889 mm².

A separate [18-case control](axial_floor68.json) rotates both the stock and an offset cutter about Y before subtraction. The OCCT reference rotates the finished cut. The openings come from either end at 0°, 30° and 90° with 0.5, 5 and 12 mm remaining. [Before the axial check](axial_floor66.json), 14 exports failed although all mesh and gradient comparisons passed. All 18 now pass with maximum relative STEP volume error 2.80e−16. A Rust regression also checks a genuine through cut.

## Recovering the jar

The [solver traces](jar_fit68.json) use the independent OCCT volume, centroid, covariance and area for the sharp rectangular jar. The held-out vector (height, inner radius, radial wall, floor) is (105, 34, 3, 5) mm. It supplies the target and scores only. Starts are (86, 29, 5, 10) and (132, 35.2, 2.5, 1). Both bounded least-squares solvers use the same constant scales and bounds without a parameter penalty. The native solver uses autograd on the mesh. The OCCT control uses three-point differences of new solids.

Both native starts converged to approximately (104.999522, 34.000630, 3.000535, 4.999880) mm. Maximum absolute error was 0.000631 mm. Both OCCT fits stayed within 1.35e−13 mm. Each recovered native program passed geometry checks at its estimate and after scaling its own coordinates by (1.1, 0.97, 1.25, 0.6). This is a noiseless bulk-property experiment, with a known model family.

## Chained-cut regression

[The intermediate jar fix](jar67.json) passed [both recoveries](jar_fit67.json) but the workspace suite caught a separate regression in the blind-floor repair from c0419300. After sewing, the disk could already be wound outward. Adding a second cut sent the same outer ring through a different triangulator which flipped the floor again. Both paths now use the outer ring's area normal in the cutter frame.

The reproducer subtracts a recess, pilot and wider counterbore from a cylinder, comparing the mesh, STEP, boundary and four radius derivatives after each operation.

| Build | Second cut, mesh mm³ | Third cut, mesh mm³ | Bad directed edges after third cut |
|---|---:|---:|---:|
| [64](chained_floor64.json) | 77697.15 | 70353.90 | 0 |
| [66](chained_floor66.json) | 72623.71 | 65280.47 | 526 |
| [67](chained_floor67.json) | 72623.71 | 65280.47 | 526 |
| [68](chained_floor68.json) | 77697.15 | 70353.90 | 0 |
| OCCT solid | 77699.44 | 70355.97 | — |

All STEP checks passed across these builds. The final 24 central probes had maximum scaled gradient error 3.06e−8 versus fresh or frozen differences and 2.32e−4 versus OCCT or formulas. This winding fix does not resolve the separate [raw annular floor edge pairing issue](sector_bores.md).

## Reproduction

[PowerShell commands and the trial patch](jar_commands68.json) cover the pinned CPU builds, scripts and release tests. Final extension SHA-256 is `ab35821216473210513e3cd0ca26ba96ec28683d276c8ae9792227bf33f82dbf`. The [verified summary](jar_summary68.json) preserves the trial counterbore failure and four doc-test groups interrupted when a concurrent rebuild removed their dependencies. The final run used sequential builds. Cargo release reported 1,014 passes and four ignored. All 28 Python regressions and the 27-operation survey passed.

Control evidence includes [drilled sectors](sector_bores68.json), [angle limits](sector_limits68.json), [sharp and filleted cuts](bore_scope68.json), [taper gradients](taper_motion68.json) and [32 repeated STEP digests](step_repeat68.json).
