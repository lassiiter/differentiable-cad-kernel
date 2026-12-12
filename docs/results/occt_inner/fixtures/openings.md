# Polygonal openings, CPU rounds 51 and 52

The [previous scope matrix](bore_scope50.json) reported three failed fillet calls on a rectangular opening. [Six sharp controls](openings50.json) all passed, yet every whole-part roundover was refused. Build 52 now reproduces the OCCT results on the same plate with sketch or Boolean rectangles, a pair of rectangles, a pentagon, a triangle and a skewed quadrilateral.

## Geometry and topology

The new path infers an extrusion axis from two opposite planar caps. It verifies matching vertex pairs, transverse wall quads, effective normals, layer height and complete coverage of the shell. Each convex hole is rounded as a void in the opposite frame. At the mouth the corner radius grows to twice the fillet radius. Clearance uses the distance between the inward-offset polygon cores. This admits diagonal corners that clear even when their original tips are less than two radii apart. This implementation does not cover blind prismatic cuts, mixed curved and polygonal holes, nonconvex holes or chamfers.

[Geometry results](openings52.json) include 24 successful comparisons on a 48 × 32 × 12 mm plate. Each family has a sharp control and 1 mm roundovers through `fillet`, `fillet_edges` and `edge_blend`. Independent CadQuery cutters extend beyond both faces. The STEP gate checks OCCT validity, single solid and shell, mass properties, tolerances and distances sampled in both directions. The mesh check separately uses directed edges and signed moments. Across those 24 cases, four positive clearance cases and eight fit or edit checks, maximum sampled distance is below 9.06e-15 mm and maximum imported tolerance is 1e-7 mm. Relative volume errors stay below 1.45e-15 for STEP and 4.13e-5 for 128-segment meshes. These distances are sampled, not continuous bounds.

[Clearance results](opening_limits52.json) test the height, outer wall, two straight edges and diagonal corner proximity at remaining gaps of +0.1, 0 and −0.1 mm. Both kernels accepted the four positive cases and declined the other eight. The [original assertion](opening_clearance52.json) missed two paired refusals because the height limit fires before the opening check. The corrected test requires the specific diagnostic for each case. The legacy Rust assertion that required a through-cut refusal now checks OCCT volume 14,472.199362 mm³ and retained holes. It retains explicit refusals for chamfer and blind rectangular controls.

The [Rust probe](../../../../validation/occt_inner/opening_topology.rs) checks reciprocal twins and Euler characteristic with inner loops counted. Its results and all aggregate measurements are in [the summary](opening_summary52.json).

| Construction | Raw open half-edges | Reported applied | Rounded unmatched | Rounded Euler characteristic |
|---|---:|---:|---:|---:|
| One sketch hole | 0 | 24 | 0 | 0 |
| One Boolean hole | 16 | 16 | 0 | 0 |
| Two sketch holes | 0 | 36 | 0 | −2 |
| Two Boolean holes | 32 | 20 | 0 | −2 |

The sharp Boolean still has missing twins and the report undercounts blended edges. The new path checks the matching wall vertices directly. The rounded result has the correct topology. This raw input discrepancy is open in build 52.

## Material derivatives

[Build 51](openings51.json) passed the shape checks but [all six rotated rectangular derivative comparisons](opening_fields51.json) failed. A straight interior wall references its tangent cylinder in the direction opposite the corner's radial ray. Frozen replay now uses the signed offset from the torus center to the cylinder and follows the two contact rays when both neighboring faces are cylindrical.

[Rectangles](opening_fields52.json) and [moving polygon corners](polygon_fields52.json) use independently constructed grids at 32 segments and rotations before and after blending. The angular limits come from the incident edge normals. Across 12 runs, the test matches 104,070 vertices and 128,078 corner normals. Seeded projections of both fields are differentiated with respect to height, width, length, two offsets, fillet radius and angle, with central steps 1e-5 and 5e-6. The worst discrepancy against fresh position and normal projections on the rectangular cases fell from 0.03333 and 0.02092 to 2.66e-9 and 3.70e-10 or less. Across all 12 cases, maximum absolute error versus analytic grids, frozen replay or fresh samples stayed below 3.59e-9 and 4.22e-10 respectively. These are projected tests. They do not enumerate the whole field Jacobian.

[Integral checks](opening_grad52.json) compare volume, area and centroid derivatives against fresh and frozen meshes and OCCT stencils at 1e-4 and 5e-5 mm. Independent offset formulas use polygon area, perimeter, exterior half-angle tangents and 32-point quadrature across the rim. The asymmetric triangle and pentagon use OCCT alone for the reference centroid. At 192 segments all 72 probes pass. Maximum scaled discrepancy is below 2e-8 for native differences and 0.000883 against OCCT and the integral. Denominators use reference magnitude floored by (100, 10, 0.1, 0.1, 0.1).

### Resolution exception

The [128-segment comparison](opening_grad51.json) missed the unchanged 0.002 volume-gradient limit on the triangle. [The final sweep](opening_resolution52.json) measures the same blend-radius derivative at seven resolutions. Scaled discrepancy against the analytic value decreases from 0.03278 at 32 to 0.002024 at 128, 0.000883 at 192 and 0.000483 at 256. Only 160 and 192 pass both the analytic and fresh checks.

[Additional stencils](opening_stencil52.json) show a second issue. At 256 segments and step 5e-5, frozen error is 1.88e-8 or less, yet the rebuilt result differs by 1.53e-5 scaled. Three samples move off the replay grid on the positive side. The worst displacement is 0.000603 mm or less near the outer spherical corner at (23, 15, 12). The same rebuild comparison at 192 has zero unmatched samples at that step. A deliberately large 1e-3 step exceeds frozen correspondence tolerance at both resolutions. Both limitations are recorded. The [earlier sweep](opening_resolution51.json) shows the 256-segment issue predates the contact-frame correction.

## Recovery from imperfect starts

[Solver records](opening_fit52.json) use volume, area, centroid and the upper triangle of the central second-moment matrix divided by volume. OCCT supplies the observations. The program starts with its initial dimensions, receives no target penalty, and is reused at the fitted and edited values. The two native constructions use the same 192-segment autograd method. The independent solver uses OCCT and three-point differences. Bounds and output scales are fixed across methods. The withheld dimensions (height, width, length, x, y, fillet) are (13.5, 11, 7.5, −4.3, 1.2, 1.2) mm.

| Initial dimensions in mm | Sketch max error | Boolean max error | OCCT max error |
|---|---:|---:|---:|
| (10, 8, 10, 5, −3, 0.7) | 0.001628 | 0.001628 | 3.28e-12 |
| (16, 14, 6.5, −9, 4.5, 2.1) | 0.001628 | 0.001628 | 1.56e-12 |

Values are upper bounds in mm. All four native predictions and their edits passed STEP, boundary and mesh validation. This is a noiseless known-family test of the inner loop.

## Reproduction

The workspace passed 1,006 release tests with four ignored and zero failures. The 28 Python regressions, 27-operation survey and 17 existing field cases passed. CPU only with Python 3.12.11, CadQuery 2.8.0, OCP 7.9.3.1 and Torch 2.15.0+cu132. Build 52 loaded SHA-256 `933597EAE1F904B6B094FE750B87F5DB927D681D8D41722499D86E4C3E7D6D9D`.

[Exact PowerShell commands and the intermediate patch](opening_commands52.json) use parent `a28c1349d7a5ca766dff7dd9c9ceccceaa2d6630`. The final revision is the commit containing this report. Use separate clean base extractions for 50 and 51 with the current validation harness, preserving the numbered outputs. The tests need the adjacent Python environment and cached Cargo dependencies. In the final tree run the 52 blocks in order, using separate PowerShell processes. The diagnostic `cl52` can be replayed with `--old-check` for the superseded assertion. For the topology probe use the release library built from this source in a clean cargo target. Collect the baseline and intermediate JSON, packages and window51.log before running the summary.

```powershell
New-Item -ItemType Directory -Force target/occt_inner | Out-Null
$record = Get-Content docs/results/occt_inner/fixtures/opening_commands52.json -Raw | ConvertFrom-Json
$record.'52'.PSObject.Properties | ForEach-Object { $_.Name; $_.Value }
```

For the additional stencil investigation use the following command. It exits 1 to report the discrepancies above.

```powershell
$env:RAYON_NUM_THREADS = '2'
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg52).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/opening_stencil.py docs/results/occt_inner/fixtures/opening_stencil52.json
```
