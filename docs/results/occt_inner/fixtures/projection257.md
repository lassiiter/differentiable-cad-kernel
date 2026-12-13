# One pair of prism edges for all attachment rows

**The [16-triangle jump](renderer255.md) is resolved at the original steps.** The [repeated edit sweep](bracket_flip257.json) finds no changed triangles after matching vertices. Its largest scaled derivative discrepancy is 4.55e-10 across depth and lateral edits at five steps from 0.0001 to 0.00000625 mm. The [Rust regression](../../../../crates/vcad-kernel-booleans/src/cone_prism.rs) also straddles six former rounding thresholds.

A straight prism has the same two transverse locations at every height. Previously the tessellator rounded the angle of each trim endpoint independently. A small edit could change many diagonals in a single band. The [revised tessellator](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) estimates transverse locations only on the smallest cut circle, using centers of half cap intervals. It projects that pair onto all other rows. This calculation chooses triangles. All vertices stay at their original analytic coordinates. The [first trial](bracket_span.md) used full intervals and missed one OCCT derivative limit.

## Independent measurements

All [140 development checks](bracket_prior257.json) passed against both fresh meshes and OCCT. Maximum scaled errors were 3.67e-9 and 0.000776 respectively. The [moment protocol](attachment_moments.md) uses all four columns at two central steps for each shape and resolution. The commands reuse the previously stored OCCT stencils for [14 original](bracket_jac253.json), [16 additional](bracket_jac253_test.json), [16 recent](bracket_jac256_test.json) and [24 further](bracket_jac256_new.json) shapes. Frozen replay is unnecessary for these fresh-mesh comparisons.

The [16 recent](bracket_fit257_test.json) and [24 further](bracket_fit257_new.json) shapes also passed all 80 fits at 320 and 512 segments. Each fit starts from (58, 30, 8, 0) mm. The four target dimensions are used only for OCCT measurement and scoring. Maximum dimension error was 0.003294 mm and maximum sampled distance between target and recovered OCCT boundaries was 0.003681 mm.

A [held-out set](projection_hold257.json) uses seed 180401 and 16 shapes disjoint from all 70 development shapes. All 32 [fits](bracket_fit257_hold.json) and [derivative comparisons](bracket_jac257_hold.json) passed. At 320 segments the maximum dimension error was 0.003263 mm and maximum sampled boundary discrepancy was 0.003389 mm. At 512 segments these fell to 0.001193 and 0.001215 mm. Peak scaled derivative errors were 3.03e-9 against fresh meshes and 0.000895 against OCCT. The limits are 1e-6 and 0.001, respectively.

The evidence applies to regular stacked openings made by a single prism. Arbitrary changes in cap intervals, sample counts, contact and topology can still change triangulation. No test here certifies a derivative at a discontinuity.

## Integration and reproduction

Use the CPU package at `target/occt_inner/pkg257` with Python 3.12.11 and extension SHA-256 `3cad2a8e2116c9cff2cc63578bb20379ea335adb4efdc4a8c57a6889e474163e`. Run the [PowerShell commands](projection_commands257.json) from the CAD root in separate processes, followed by the [held-out commands](projection_hold_commands257.json). The local package and fixture setup is described in the [build notes](attachment_moments.md). The commands regenerate the extension and record the full steps for every fit.

The [renderer comparisons](integration_report257.json) pass the [cone and bindings](bindings257.json), [loft objective](loft_objective257.json), [five material rings](loft_points257.json), [hollow jars](jar257.json), [post](crest_fixed257.json), [short tangent edge](stub_native257.json) and [32 repeat exports](step_repeat257.json). The [curved grip](handles257.json) measures 299816.323363 mm³ against 299816.323368 mm³ for OCCT. [Grip gradients](grip_grad257.json) and [pose changes](grip_pose257.json) pass on both profiles. The [regression report](projection257.json) includes all 27 operation controls, 34 selected Python tests and 1,110 passed Rust tests with four ignored.

```powershell
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg257).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
Get-FileHash .\target\occt_inner\pkg257\dcad\_dcad.pyd -Algorithm SHA256
& ..\inverse-differentiable-renderer\.venv\Scripts\python.exe -B -c "import dcad; print(dcad.__file__)"
```
