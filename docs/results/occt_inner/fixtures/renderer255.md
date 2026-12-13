# CPU package for renderer rechecks

**Kernel c315c31b94c276dcef0f499ec27e653eeb9e5a6a** includes the [handle union](grip_union.md), [attachment triangulation](attachment_moments.md), [adaptive conical cuts](adaptive_cone.md) and [primitive sampling changes](adaptive_primitives.md). The Windows Python 3.12.11 package used here is in `target/occt_inner/pkg255` with extension SHA-256 `f899dc4eb9d2c64c8a5caf720b95c5aeca45f2a64939ade52b83913caf468682`. The package lives in local build output. The [build and validation commands](renderer_commands255.json) reproduce it from source.

```powershell
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg255).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
Get-FileHash .\target\occt_inner\pkg255\dcad\_dcad.pyd -Algorithm SHA256
& ..\inverse-differentiable-renderer\.venv\Scripts\python.exe -B -c "import dcad; print(dcad.__file__)"
```

## Integration results

The [checked summary](integration_report255.json) and [survey](renderer_regression255.json) pin the same extension. This is a CPU geometry check. It does not score photo reconstruction or exercise a GPU.

| Reproducer | Result |
| --- | --- |
| [Curved and straight grips](handles255.json) | Both heights passed for both designs. The original curved handle now imports as one valid solid and one shell. Its volume is 299816.323363 mm³ versus 299816.323368 mm³ for OCCT. The [old result](grip_recheck.md) was 299465.634721 mm³. |
| [Cone](bindings255.json) | Mean vertex radius derivative agrees with (96/194, 96/194, 0) within 1.51e-13. The binding signature check also passed. |
| [Ruled loft](loft_objective255.json) | Both dtypes and resolutions passed. The [original five profiles](loft_points255.json) matched rebuilt differences and the analytic sum of squared positions within 1.06e-8 relative error. |
| [Repeated STEP](step_repeat255.json) | One digest in 32 taper exports. |
| [Hollow jar](jar255.json) | Eight geometry cases and 16 gradient probes passed. The original square jar measured 401383.654044 mm³. |
| [Post on arc-sided stock](crest_fixed255.json) | One valid solid. The maximum sampled distance was below 4.50e-14 mm. |
| [Short tangent segment](stub_native255.json) | Five parameters at two steps agreed within 3.96e-8 absolute error. |

The regression includes 1,109 passed and four ignored Rust tests, 34 selected Python tests and one control for every public NodeOp variant. All 27 controls passed STEP and mesh comparisons and derivatives against fresh, frozen and OCCT differences. The [two-start recovery survey](operation_repeat253.md) used the earlier package.

## New bracket shapes and a remaining remeshing discrepancy

Seed 731995 gives 16 more brackets under the [same protocol](attachment_moments.md). Every solve starts at (58, 30, 8, 0) mm. The true dimensions enter the OCCT measurements and scoring only. All [32 fits](bracket_fit255_test.json) pass. Worst dimension errors are 0.003333 mm at 320 and 0.001201 mm at 512. Maximum sampled fitted boundary errors are 0.003707 and 0.001238 mm respectively.

* [Fresh mesh and OCCT differences](bracket_jac255_test.json) passed 31/32 and 32/32 respectively. The peak scaled column error against OCCT was 0.000606. Each comparison checks four parameters at steps 0.0001 and 0.00005 mm.
* [One 320-segment case](bracket_flip255.json) at (66.42372502224683, 24.83635358211439, 10.057670604965502, −0.4009359661801626) mm replaced 16 triangles on the wall between the upper attachment and rim. A lateral step of 0.00005 mm produced a scaled error of 0.038581. Across both depth and lateral steps of 0.000025, 0.0000125 and 0.00000625 mm there were no triangle replacements after vertex matching and the worst error fell below 6.49e-10.
* [Replaying the captured triangles](bracket_replay255.json) passed all 32 cases at both original steps with peak scaled error below 2.32e-9. The local derivative of the captured mesh agrees with its replay. A fresh mesh can still change connectivity inside the central difference interval.

Run each command in a separate PowerShell process from the CAD root. The Cargo and cached fixture prerequisites are listed in the [build instructions](attachment_moments.md). Run rust255 from [the Rust commands](adaptive_commands255.json) before pin255. extraJac255 and pin255 exit 1 after recording the remeshing discrepancy. The [diagnostic commands](renderer_diagnostic255.json) use the failing row to repeat the steps and compare all 32 frozen captures.
