# Recovering off-center attachments on tapered vessels

**All 64 fits passed, including 32 on new shapes.** The largest dimension error was 0.00335 mm. [Build 250](bracket_bias.md) passed 18 of the same 32 development fits. The [new triangulation](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) bounds the opening separately on the left and right. This shortens the triangles on the narrow side of an offset bracket.

For connectivity, round the trim endpoint angles to the nearest quarter of a cap interval. Interpolate between their transverse coordinates and convert each midpoint back to an angle. Merge adjacent chains by midpoint angle, breaking ties in opposite directions on opposite sides. The actual coordinates stay on the analytic surfaces. This preserves symmetry and reduces diagonal changes during small edits. [Ten repeat probes](bracket_flip253.json) at the previous failure found no changed triangles after vertex matching and a maximum scaled derivative error below 1.41e-9. Crossing a rounding threshold can still change the mesh.

## Four dimensions from solid moments

The [solver](../../../../validation/occt_inner/bracket_fit.py) receives fixed stock and profile specifications, an imperfect start and four observations from an independent OCCT union. These are the integrals of x, x² − y², x(z − 60) and xy over the solid. The optimizer has no access to the target dimensions. It fits extent, lower stem elevation, extrusion depth and lateral offset using signed mesh tetrahedra, reverse-mode differentiation, least squares and backtracking. Divide residuals by (1, 45, 12, 3). Require a final norm below 0.001, each dimension error below 0.01 mm and bidirectional sampled distances between the fitted and target OCCT boundaries below 0.02 mm.

| Shapes | Starts per shape | Fits at each resolution | Max dimension error at 320 / 512 (mm) | Max sampled distance at 320 / 512 (mm) |
| --- | ---: | ---: | ---: | ---: |
| [Two original](bracket_fit253.json) | 2 | 4/4 | 0.002898 / 0.000994 | 0.003063 / 0.001046 |
| [12 development, seed 741902](bracket_fit253_more.json) | 1 | 12/12 | 0.003348 / 0.001156 | 0.003401 / 0.001189 |
| [16 held out, seed 205470](bracket_fit253_test.json) | 1 | 16/16 | 0.003181 / 0.001076 | 0.003260 / 0.001159 |

The seeded sets use the same start (58, 30, 8, 0) mm. The [summary](bracket_metrics253.json) records unrounded maxima. [Development](bracket_jac253.json) and [held-out](bracket_jac253_test.json) moment Jacobians passed 60/60 shape and resolution pairs. The [comparison](../../../../validation/occt_inner/bracket_jac.py) uses central steps of 0.0001 and 0.00005 mm for all four parameters. Divide each scaled column error norm by the larger of one and the scaled reference column norm. Worst errors were 3.76e-9 against fresh meshes (limit 1e-6) and 0.000749 against OCCT (limit 0.001).

## Renderer cases and controls

The [reported curved grip](grip_recheck.md) imported as one valid solid with one shell at 299816.323363 mm³, versus 299816.323368 mm³ from OCCT. Both [grip profiles and height edits](handles253.json) passed. All [46 transfers](join253.json) succeeded. [Metrics](grip_metrics253.json) cover [56 parameter checks](grip_grad253.json), [48 pose checks](grip_pose253.json) and [32 resolution checks](grip_density253.json), all passing. The [integration summary](integration_report253.json) covers the cone, short tangent segment, post, hollow jars, ruled loft and 32 byte-identical taper exports. See the [original test descriptions](integration210.md).

[Regression log](grip_regression253.json) includes 1,108 passed and four ignored Rust tests, 34 selected Python tests and the 27-operation survey. These samples cover the [specified stock and attachment family](grip_union.md). They do not establish differentiability at tangencies or topology changes.

## Reproduce on CPU

Use the [PowerShell commands](attachment_commands253.json) from the CAD root in file order, each in a separate process. The Cargo commands inherit a historical PYTHONPATH pointing at pkg189. On a fresh checkout create empty target/occt_inner/pkg189 first. Build b253 puts the new extension in target/occt_inner/pkg253. All Python checks use that package. The short tangent probe also requires the read-only renderer fixture at target/layer/benchmarks/photo_geometry.py with the digest checked by stub253. The diagonal test selects the failure recorded in [build 251](bracket_jac251.json). Tested on Python 3.12.11 with extension SHA-256 `00fe42e73385f33c2ec2e7af46dcff426f1cbbd01f40723b563594374e9dd606`.
