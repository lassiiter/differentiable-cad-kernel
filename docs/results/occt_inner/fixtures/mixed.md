# Convex line and arc fillets, rounds 32–36

The whole-solid fillet now handles the tested straight, hole-free convex extrusions of lines and circular arcs, including tangent junctions, sharp line-line and line-arc corners and a two-arc lens. All dimensions are in millimeters. This work leaves the separate [reentrant circular profile path](arc_blends.md) in place. Selective edge blends, arbitrary mixed concavities, collapsing offsets, holes and skew extrusions are outside these comparisons.

## Construction and failed trials

The builder recognizes two parallel planar caps with the same axial interval across the walls. It intersects inward offsets in the sketch plane. The contact normals at successive intersections give each wall's trimmed interval. A tangent seam needs no corner surface. A convex turn uses a vertical cylinder and two spherical end patches. Cylinders along straight rims meet quarter tori along the curved rims. Shared vertex indices and analytic arcs close these seams in STEP. The public blend validity gate remains in force.

- [Baseline](mixed31.json) at `a84cf4fc188d1917c4cc914c0ebbf85e2e8474a3` rejected all four valid profiles. The original unfilleted sketches are authored directly in [the harness](../../../../validation/occt_inner/mixed.py).
- [32](mixed32.json) restored the stadium and rounded rectangle. The arch and half-disk still failed. The internal 32-segment tessellations had 144 and 36 boundary edges respectively. See `rust32` in [the trial history](mixed_development.json).
- [33](mixed33.json) used a uniform great-circle schedule on triangular sphere contacts, including torus meridians. All shells closed. On the half-disk, the area derivative with respect to fillet radius still differed by about 8.71e−4 relative to a fresh build at h = 1e−4.
- [34](mixed34.json) moved the angular coordinate between contact meridians. The straight rim's nodes could all be owned by adjacent sectors or interpolated rows, leaving the [frozen face lookup](mixed_fields34.json) without a cylinder. The independent grid also initially expected an extra row between the end meridians of the flat rim. The retained grid uses only those meridians.
- [35](mixed35.json) restored cylinder correspondence using split corner records. [Field comparisons](mixed_fields35.json), [independent integrals](mixed_integrals35.json), [recovery](mixed_fit35.json) and the earlier [arc](arc35.json) and [pose](fields35.json) checks passed. The full suite exposed missing per-edge outcomes. See `trial35` in [the suite](suite36.json).
- [36](mixed36.json) reports every targeted edge with its endpoints and excludes smooth seams from the target count. The original reporting test remains unchanged. The new regression checks 24 targets for the arch and 20 for the half-disk, including the sketch's subdivided rim edges.

## Geometry and derivatives

The base tests use 15 mm height, 2.5 mm fillet and a 12 mm half-width. CadQuery creates a slot, a block with 6 mm vertical edge fillets, and two three-point semicircle profiles, then fillets all edges using OCCT. The kernel uses lines and center-defined arcs. Each STEP result must reimport as a valid single solid and shell. Project all vertices plus the quarter, middle and three-quarter points of every edge onto the opposite shell in each direction. These trim samples give no global distance bound.

| Profile | Both directions | Max distance (mm) | STEP relative volume error | Mesh relative volume error at 128 |
|---|---:|---:|---:|---:|
| Stadium | 200 | 7.17e−15 | 1.88e−16 | 4.41e−5 |
| Rounded rectangle | 400 | 5.96e−15 | 2.98e−16 | 3.95e−5 |
| Arch | 268 | 6.77e−15 | 1.90e−16 | 6.30e−5 |
| Half-disk | 168 | 6.41e−15 | 4.29e−16 | 1.23e−4 |

Relative STEP area errors were at most 2.23e−16. Native meshes had positive signed volume, positive triangle area and zero bad directed edge keys. For volume and surface area, differentiate height, fillet radius and half-width at fixed plan. Compare with centered differences of frozen evaluations, fully rebuilt meshes and OCCT solids at 1e−4 and 5e−5. The worst relative discrepancies across the four base profiles were 8.29e−9, 5.90e−6 and 1.64e−3 respectively. The arch has the largest fresh-build discrepancy. Native versus solid comparisons include mesh discretization.

### Independent parallel-body integrals

[The analytic comparison](mixed_integrals36.json) covers all four base profiles plus (height, fillet radius, half-width) = (21, 3.6, 15) and (11, 1.6, 9) at 192 segments. The fillet is the dilation by a ball of radius r of an eroded prism with planar area A, perimeter L and axial length H = h − 2r. At distance z beyond the core's end, the dilating disk has radius √(r²−z²). Integrating the parallel cross section gives

- V = (A + Lr + πr²)H + 2Ar + πLr²/2 + 4πr³/3
- S = (L + 2πr)H + 2A + πLr + 4πr²

[The code](../../../../validation/occt_inner/mixed_integrals.py) differentiates the formulas including A, L and H as functions of the three inputs. Maximum relative differences between these formulas and OCCT were 5.56e−16 for values and 1.95e−10 for central differences. The worst mesh gradient error against the formulas was 1.64e−3, below the 0.002 limit.

### Positions and split normals

[Independent half-disk grids](mixed_fields36.json) use three sets of dimensions and rotations of 0°, 37° and −64° about (1, −2, 3). For disk radius a, the eroded circular boundary meets the flat offset at angle acos(r/(a−r)). Use this angle to sample the curved wall, torus patches, two vertical corner cylinders and spherical sectors. The formulas use the same sampling density as the builder. Match coordinates one-to-one before comparing split normals.

At 32 circle segments, all 10,398 positions agreed within 2.74e−14 mm and 12,738 corner normals within 4.81e−15. Random linear projections (seed 922) check the three dimensional parameters and the rotation. Central stencils of 1e−5 and 5e−6 in millimeters or degrees compare against the formulas, spatially rematched fresh builds and frozen samples. Maximum absolute derivative discrepancies were 1.34e−9 for position projections and 2.60e−10 for normal projections. These are local first-order tests away from changes in sample counts.

### Two sharp circular walls

The [lens](lens36.json) has two equal disks of radius a centered at (±0.4a, 0). Each side of their common region is a circular arc. At the base dimensions and 192 segments the STEP relative volume error is 2.78e−16, with a maximum distance below 4e−15 mm across 168 samples. The mesh volume error is 9.00e−5 relative. The largest relative derivative differences versus fresh, frozen and OCCT stencils are 7.59e−9, 7.72e−9 and 3.75e−4 respectively. The [three-size independent check](lens_integrals36.json) also passes. It computes the eroded lens area using two circular segments of radius a−r.

## Recovering dimensions without a target prior

[Fit traces](mixed_fit36.json) use a fixed half-disk family. The observations are OCCT volume, surface area and centroid z. By symmetry the third observable directly constrains height. This is recovery from synthetic integral measurements. It does not measure image reconstruction performance.

The target dimensions (17.2, 2.1, 13.5) mm for height, fillet and disk radius generate those observations and score the frozen predictions. The solver only receives the three measurements. Both methods use the same broad bounds ([10, 28], [0.8, 3.8], [8, 20] mm), fixed residual scales (5000 mm³, 2000 mm², 10 mm), Jacobian scaling and stopping tolerances. The native run rebuilds a 128-segment mesh and uses reverse derivatives. The OCCT run uses three-point numerical differences, including all perturbations in the counts.

| Start (mm) | Native solution (mm) | Native calls | OCCT calls | CPU seconds, native / OCCT |
|---|---|---:|---:|---:|
| 12, 1.4, 9.5 | 17.200000, 2.099966, 13.500563 | 8 | 56 | 2.52 / 1.58 |
| 22, 3.6, 16.8 | 17.200000, 2.099966, 13.500563 | 10 | 70 | 2.98 / 2.33 |

OCCT recovered the synthetic dimensions within 3e−12 mm. The native maximum absolute error was 0.000564 mm or less. Rebuilding the native predictions in OCCT left relative volume and area errors below 8.65e−5. Each prediction and an edit (height ×0.85, fillet ×1.2, radius ×1.15) passed STEP comparisons at the corresponding dimensions. These shared-CPU runs show fewer evaluations with native derivatives and longer elapsed time.

## Regression coverage

The release workspace run passed 998 Rust tests with four ignored by default. All 28 selected Python tests and the 27-operation survey passed.

The [suite](suite36.json) checks that the expected rows are present and that each trial loaded the same binary within its round. The final release extension SHA-256 is `db7b700491b8f73a65a2e569d0cd49a1f47bff1d550ae263a9ce0a57a62d9bd5`. The earlier [six-arc geometry](arc36.json) and [rotated field checks](fields36.json) exercise the reentrant branch with the new contact logic. See also the [earlier profile report](arc_blends.md) for its remaining coarse-mesh limit.

## Reproduce on CPU

Run at the CAD repository root in PowerShell with the adjacent Python environment and cached Cargo dependencies. The extension is local and untracked. The first PYTHONPATH setting reflects the build environment and can be omitted if that older package is absent. All probes explicitly load their own build. Use a fresh disposable copy per kernel trial and retain the validation scripts and JSON from this report.

```powershell
New-Item -ItemType Directory -Force target/occt_inner | Out-Null
$env:PYTHONPATH = (Resolve-Path .\target\layer\pkg).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
$env:PYO3_PYTHON=(Resolve-Path $python).Path
$env:CARGO_TARGET_DIR=(Resolve-Path target/occt_inner).Path + '\cargo'
$env:CARGO_BUILD_JOBS='4'
$out = 'docs/results/occt_inner/fixtures'
$logs = 'target/occt_inner'
```

### Current source, round 36

```powershell
$env:PYTHONPATH = (Resolve-Path .\target\layer\pkg).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
$env:PYO3_PYTHON=(Resolve-Path $python).Path
$env:CARGO_TARGET_DIR=(Resolve-Path target/occt_inner).Path + '\cargo'
$env:CARGO_BUILD_JOBS='4'
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg36/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg36/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg36/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg36).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/mixed.py docs/results/occt_inner/fixtures/mixed36.json
& $python -B -u validation/occt_inner/mixed_fields.py docs/results/occt_inner/fixtures/mixed_fields36.json
& $python -B -u validation/occt_inner/mixed_integrals.py docs/results/occt_inner/fixtures/mixed_integrals36.json
& $python -B -u validation/occt_inner/mixed.py docs/results/occt_inner/fixtures/lens36.json 192 lens
& $python -B -u validation/occt_inner/mixed_integrals.py docs/results/occt_inner/fixtures/lens_integrals36.json lens
& $python -B -u validation/occt_inner/mixed_fit.py docs/results/occt_inner/fixtures/mixed_fit36.json 128
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc36.json
& $python -B -u validation/occt_inner/arc_material.py docs/results/occt_inner/fixtures/fields36.json
cargo test --locked --offline --release -p vcad-kernel --lib mixed_arc -- --nocapture *> target/occt_inner/mix36.log
if ($LASTEXITCODE -ne 0) {Get-Content target/occt_inner/mix36.log -Tail 22; exit 1}
cargo test --locked --offline --release -p vcad-kernel --test blend_failure_is_reported *>> target/occt_inner/mix36.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust36.log
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest36.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix36.json --frozen-steps 1e-5 5e-6
```

### Historical controls

Each trial uses source `a84cf4fc188d1917c4cc914c0ebbf85e2e8474a3` and the scripts committed with this report. Set `$n` to 31, 32, 33, 34 or 35 on separate clean copies. The [development file](mixed_development.json) contains patches against that base and both low-level diagnostic logs. Failed comparisons intentionally return nonzero. Execute the following blocks in order and keep the raw results even on failure.

```powershell
$n = 31
if ($n -ne 31) {
    $history = Get-Content "$out/mixed_development.json" -Raw | ConvertFrom-Json
    $key = "round$n"
    [IO.File]::WriteAllText("$pwd/$logs/$key.patch",$history.$key)
    git apply "$logs/$key.patch"
    if ($LASTEXITCODE -ne 0) {exit 1}
}
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg$n/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg$n/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg$n/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path "$logs/pkg$n").Path
& $python -B -u validation/occt_inner/mixed.py "$out/mixed$n.json"
if ($n -in 32,33,35) {
    cargo test --locked --offline --release -p vcad-kernel --lib mixed_arc_corners -- --nocapture *> "$logs/mix$n.log"
}
if ($n -in 34,35) {
    & $python -B -u validation/occt_inner/mixed_fields.py "$out/mixed_fields$n.json"
}
```

For round 35 only, also run these commands. The workspace test fails its per-edge report assertion.

```powershell
& $python -B -u validation/occt_inner/mixed_integrals.py docs/results/occt_inner/fixtures/mixed_integrals35.json
& $python -B -u validation/occt_inner/mixed_fit.py docs/results/occt_inner/fixtures/mixed_fit35.json 128
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc35.json
& $python -B -u validation/occt_inner/arc_material.py docs/results/occt_inner/fixtures/fields35.json
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust35.log
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest35.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix35.json --frozen-steps 1e-5 5e-6
```

Finally, in the current copy with `$trial35` set to the root of the historical round 35 copy, collect both suites. Use the same output JSON files as the corresponding binaries.

```powershell
foreach ($name in 'rust35.log','pytest35.log','mix35.log','matrix35.json') {
    Copy-Item "$trial35/$logs/$name" "$logs/"
}
foreach ($label in 'mixed','mixed_fit','mixed_fields','mixed_integrals','fields','arc') {
    Copy-Item "$trial35/$out/$($label)35.json" "$out/"
}
& $python -B validation/occt_inner/fixture_summary.py 36 docs/results/occt_inner/fixtures/suite36.json
```
