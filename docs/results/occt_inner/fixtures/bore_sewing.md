# Boolean through-hole fillets, CPU round 47

A plate cut with a cylinder now accepts the same all-edge fillet as a plate extruded with a circular sketch hole. The raw cut, the rounded part and the fit checks below use independent CadQuery constructions. No kernel export supplies any target.

## What changed

The cutter was reversed relative to its surface, yet the two loops around the stock holes and their wall traversed the same directed edges. In the 48 × 32 × 12 mm plate, each cap has 141 rim edges. Counting both sides gives 564 unpaired half-edges. They prevented the blend recognizer from following the cap-to-wall twins. The repair checks edge multiplicity by vertex identity, a paired self-seam, both complete inner loops on transverse planar caps and traversal on both sides. Only then does it reverse the wall walk and assign reciprocal twins. The surface orientation stays intact. A full cylindrical bore wall uses its own reference direction for the blend grid. A shared STEP circle at its axial seam remains one closed edge.

| Raw B-rep probe | Open half-edges before | Open half-edges now | Whole-body 1 mm fillet now |
|---|---:|---:|---|
| One through hole | 564 | 0 | Applied |
| Two through holes | 1,092 | 0 | Applied |
| Top blind | 282 | 282 | Refused |
| Bottom blind | 282 | 282 | Refused |
| Counterbore | 680 | 680 | Refused |

Counts are from [the Rust probe](../../../../validation/occt_inner/bore_topology.rs) in [the validation summary](bore_sewing47.json). They describe the internal topology before filleting. A valid imported STEP and a closed triangle mesh alone did not reveal these missing twins. The two-hole probe checks native topology and dispatch. The independent Boolean fillet recovery below uses one hole.

## Independent geometry and derivatives

[The scope matrix](bore_scope47.json) compares a radius-4 cut centered at (−7, 2) with an equivalent sketch hole and tests adjacent cases. Five sharp controls pass. Both through-hole constructions pass the 1 mm roundover through `fillet`, `fillet_edges` and `edge_blend`. All nine radius-1 calls on the blind, counterbored or rectangular controls still refuse explicitly in both export and mesh generation, although CadQuery succeeds. These are open discrepancies. Chamfers on circular through holes also remain guarded.

[Dispatch](bore_boolean_dispatch47.json) repeats the three API calls at radius 1.65 mm. All three return identical measured values and Jacobians. Across the 11 successful scope comparisons, three dispatch cases, two fits and two subsequent edits, maximum sampled STEP distance was 8.15e-15 mm or less. Relative volume errors stayed below 9.26e-16 for STEP and 4.89e-5 for meshes. The STEP gate requires one valid solid, one shell, mass properties, sampled boundary distances in both directions and checks on imported tolerances. The mesh gate separately checks directed edge pairing, area and signed moments. Sample maxima do not bound the continuous Hausdorff distance.

[Integral derivatives](bore_grad47.json) use five parameters and five outputs at 128 segments, with central differences at 1e-4 and 5e-5. The largest scaled error on the Boolean fillet was 5.33e-9 against frozen replay, 5.07e-9 against fresh rebuilds and 0.001440 against both OCCT and the analytic rounded-section integral. The denominator is the larger of the reference derivative magnitude and the output floor (100, 10, 0.1, 0.1, 0.1). OCCT differences agree with the formula within 7.28e-10 scaled. The sketch plate and two-sketch-hole controls pass the same gates.

[Rotation before](bore_boolean_before47.json) and [rotation after](bore_boolean_after47.json) blending both match all 7,294 modeled hole vertices one-to-one at 29° about (1, −2, 3). Maximum nominal position error is below 1.1e-14 mm. The test compares random weighted sums of positions and corner normals against analytic, frozen and rebuilt stencils for all six parameters at steps 1e-5 and 5e-6. Worst absolute discrepancies across the three oracles were 8.71e-10 for projected positions and 1.54e-10 for projected normals. These projections cover a subset of possible Jacobian tests.

## Inverse fit

[Fit traces](bore_boolean_fit47.json) contain the starts, bounds, observations, scaling, every call, solver status, spectra and edited-part checks. The withheld tuple is (height, blend, bore radius, center x, center y) = (13.6, 2.15, 4.4, −6.3, 3.15) mm. CadQuery generates volume, area and three centroid coordinates. The bounded least-squares solver sees only those five measurements, fixed output scales and the same broad bounds from both starts. Each native graph is compiled at the start. Parameters have no target penalty or prior. A second solver uses independent OCCT rebuilds and three-point finite differences.

| Start in mm | Native maximum error in mm | OCCT solver maximum error in mm |
|---|---:|---:|
| (10, 1, 2.8, 5, −3) | 0.00166130 | 2.80e-10 |
| (16.2, 2.65, 4.9, −10, 4.6) | 0.00166130 | 2.15e-10 |

Both native fits reached (13.6, 2.14914989, 4.39938506, −6.30166130, 3.15083065) at the shown precision. Both also passed the independent STEP, mesh and boundary checks after editing the same compiled graph. The OCCT solver evaluates the exact reference geometry during fitting. The native solver evaluates the tessellation. These results apply to this noiseless five-measurement setup.

## Why earlier variants were rejected

[Diagnostic logs](bore_trials47.json) and [commands with intermediate kernel patches](bore_commands47.json) preserve the failures. Files ending in 42–46 describe trials. Only 47 is the accepted build.

* [42](bore_scope42.json) reversed connected cutter floors with the walls. STEP remained valid, but the blind and counterbored meshes had 141 and 340 bad directed edges. Two old Rust assertions also required the through-hole to decline. Their replacements verify retained inner loops, signed volume against independent OCCT values and continued refusal on unsupported shapes.
* [43](bore_scope43.json) reversed the plane frames too. Sharp meshes recovered, yet the arbitrary first trim vertex shifted the [sample grid](bore_boolean_before43.json) by up to 0.04735 mm. The [integral gradients](bore_grad43.json) missed this sampling discrepancy.
* [44](bore_scope44.json) anchored the seam, but extra plane storage changed the mug census. A separate timing gate also failed under load. Four Rust tests exposed intersecting-cut and closed-circle regressions. [45](bore_trials47.json) reused plane slots and still broke the mug's fast derivative path.
* 46 stopped rewriting floors and intersecting walls. The Python and targeted Boolean suites recovered. 47 preserves the single shared STEP edge at a paired bore seam and reruns the full release suite.

## Reproduction and regression results

The release workspace passed 1,003 tests with four ignored and no failures. All 28 Python regression tests and the 27-operation survey passed. Python 3.12.11, CadQuery 2.8.0, OCP 7.9.3.1 and Torch 2.15.0+cu132 ran with CUDA hidden. Native SHA-256 `17C1E0EE8EC0538EBC21A246CD5DD6C0B578F67BBC90CDC2F5D87C91526F1E52`. The parent revision is `64cf80eab9f8330ec44550f7819aa9da0ef84014`. Use the tree containing this report for the final build. All files use millimetres unless indicated.

[PowerShell blocks](bore_commands47.json) are recorded from the CAD root. Use a scratch checkout with the adjacent Python environment and Cargo cache available. Each block runs in its own process because the test blocks propagate their exit codes. The standalone scope comparison exits 1 to keep the nine discrepancies visible. The summary checks their specific errors and rejects unexpected failures.

```powershell
New-Item -ItemType Directory -Force target/occt_inner | Out-Null
$cmd = Get-Content docs/results/occt_inner/fixtures/bore_commands47.json -Raw | ConvertFrom-Json
# Display the individual commands for review.
$cmd.final47.PSObject.Properties | ForEach-Object { $_.Name; $_.Value }
```

Run `baseline41` with the parent kernel and this validation harness, keeping its `topo41.log` under the scratch path. On the final tree run `stepcmd47`, `build47`, `pytest47`, `reg47`, `rust47` and `summ47`. The baseline OCCT script `legacy_occt` gives 22,484.900894 and 14,776.326249 mm³ for the two legacy Rust plates. To regenerate diagnostics after replaying the trials in the command file, use the following block with the scratch files collected in the same target directory.

```powershell
$env:RAYON_NUM_THREADS = '2'
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg47).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B validation/occt_inner/bore_sewing_trials.py docs/results/occt_inner/fixtures/bore_trials47.json
```
