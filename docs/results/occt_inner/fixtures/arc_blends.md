# Reentrant arc fillets, rounds 26–29

The public whole-solid fillet now constructs the [corrected six-arc extrusion](README.md#six-arc-profile-and-inward-corners) with all twelve rounded rim sections and six rounded vertical corners. OCCT imports one valid solid with one shell. The original inconsistent arc centers still fail at sketch construction. The correction is confined to the test inputs.

## Geometry and gradients

[Geometry and volume probes](arc29.json) use the 18 mm high extrusion with a 4 mm fillet. CadQuery builds circular arcs from three points, extrudes the wire, then fillets all edges in OCCT. The native path intersects adjacent outward offsets, trims the cylindrical walls and inserts clockwise arcs. Each arc contributes a cylindrical strip and two quarter torus patches sharing vertices with their neighbors. STEP preserves circular meridians.

[Transformed cases and field probes](fields29.json) also use 14 and 26 mm heights, 2 and 5 mm radii, and rotations after filleting about (1, −2, 3). Each STEP has 24 torus faces, 12 cylinders, two planes, 72 circular edges and 12 lines. In each direction, measure distance to the opposite shell at every vertex and at 25%, 50% and 75% along each edge. These 1,800 samples check the trims without claiming a global distance bound.

| Height, radius (mm) | Angle (°) | Max bidirectional sample distance (mm) | STEP relative volume error | Mesh relative volume error at 128 |
|---|---:|---:|---:|---:|
| 18, 4 | 0 | 3.04e−14 | 2.39e−16 | 4.88e−5 |
| 14, 2 | 29 | 3.14e−14 | 6.09e−16 | 3.32e−5 |
| 26, 5 | −51 | 2.94e−14 | 3.32e−16 | 5.00e−5 |

Maximum STEP relative area error was 3.34e−16, center error 8.38e−15 mm and covariance error 4.55e−13 mm², rounded up. The rounded meshes passed the directed-edge, degeneracy and integral checks. The separate **unfilleted** control at 128 segments still misses the covariance limit (0.11218 vs 0.05 mm²). It passes at 384. The profile script uses the 384 mesh for its gradient gate.

The analytic [section model](arc_sections25.json) supplies positions and normals at the native sampling density. With 32 circle segments and two height segments, all 54,646 vertices matched one-to-one within 6.44e−14 mm across the three cases. The 66,878 split normal entries agreed within 1.57e−14 in Euclidean norm. The differential check uses independent random linear projections of positions and normals (seed 922). Each compares the three native derivatives with centered differences at 1e−5 and 5e−6 mm or degrees. The controls are the section model, a spatially rematched fresh build and frozen reevaluation. We check the fresh split normals before mapping them by position. Worst absolute discrepancies were 4.90e−9 for positions and 5.29e−10 for normals. This tests selected projections of the Jacobian.

At 384 segments and steps 1e−4 and 5e−5 mm, the height and radius derivatives of mesh volume agreed within 1.16e−8 relative to both fresh and frozen differences. The worst discrepancy against OCCT solid volume differences was 1.794e−4. Mesh discretization remains measurable.

The [Rust test](../../../../crates/vcad-kernel-diff/tests/arc_band.rs) separately exercises a five-lobe profile with analytic radius seeds, 15,900 nodes and step 1e−4. Maximum velocity and acceleration errors versus frozen central differences were 8.30e−11 and 3.16e−6. The reverse contraction differed from the projected difference by 1.68e−9. It also tests rejection when opposite rims overlap. The [suite](suite29.json) records 993 Rust passes, four ignored by default, 28 selected Python passes and 27 passing operation examples.

## Recovery from two starts

[Fit traces](arc_fit29.json) use a fixed known sketch. Only OCCT volume and surface area enter the objective. The two variables have bounds [11.5, 30] and [0.9, 5.5] mm. Residuals use fixed scales 100,000 mm³ and 20,000 mm². The held-out pair (18.6, 3.4) mm generates the observations and scores the completed fit. It never enters the solver, initial model, Jacobian or stopping criteria.

| Start (mm) | Native solution (mm) | Native evaluations | OCCT three-point evaluations |
|---|---|---:|---:|
| 12, 1.5 | 18.600506, 3.397889 | 8 | 40 |
| 26, 5.3 | 18.600506, 3.397889 | 9 | 45 |

SciPy bounded least squares uses fresh native 128-segment meshes and reverse-mode derivatives at each iterate. The OCCT comparison uses identical bounds, scaling and tolerances with numerical derivatives. Call counts include all perturbations. OCCT recovered both dimensions within 1.3e−11 mm. Native errors were 0.000506 and 0.002112 mm or less. Rebuilding the native predictions in OCCT left relative volume and area residuals below 4.18e−5. Native solves took 4.94 and 5.51 s versus 3.65 and 3.64 s for OCCT on this shared CPU run. Both native predictions and subsequent edits (height ×1.12, radius ×0.8) passed STEP comparisons against OCCT at the corresponding dimensions.

## Changes isolated during validation

- [26](arc26.json) closed the nominal shell, but a perturbation triggered the invalid geometry guard. The STEP volume error was 2.55e−7 relative.
- [27](arc27.json) preserved shared quarter circles and stabilized grid sampling across angular wrap and near-integer counts. STEP volume error dropped to 2.39e−16. The radius derivative of volume still missed fresh and frozen differences by 7.72e−5 and 4.46e−5 relative.
- [28](arc28.json) captured angular position between moving meridians and propagated motion through neighboring surface centers and paired strip rows. The [fields](fields28.json) and [fits](arc_fit28.json) passed. The workspace run and three replays exposed a forward/reverse normal discrepancy of 3.97e−8 on a sphere-ended bracket. See `trial28` in the suite.
- [29](arc29.json) limits that extra strip interpolation to cylinders adjoining tori. The same bracket discrepancy fell to 3.34e−14 with unchanged tolerances.

The dedicated construction assumes straight, hole-free extrusions with short forward circular arcs meeting at inward turns. It does not cover mixed lines and arcs, arbitrary intersecting offsets or individual edge selection. The low-level generic patch diagnostics still expose the legacy candidate. Each angular rail uses max(4, ceil(384 × |sweep| / 2π)) intervals. A changed count may require recapture. The checks cover local derivatives away from such changes. Second derivatives here cover radius only.

## PowerShell reproduction

Use the CAD root with the adjacent Python environment and cached Cargo dependencies. The [suite](suite29.json) and per-case JSON record the binaries and package versions. Set up each copy as follows. All runs use CPU. Each Python invocation loads the indicated local package.

```powershell
New-Item -ItemType Directory -Force target/occt_inner | Out-Null
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
$env:PYO3_PYTHON=(Resolve-Path $python).Path
$env:CARGO_TARGET_DIR=(Resolve-Path target/occt_inner).Path + '\cargo'
$env:CARGO_BUILD_JOBS='4'
$history = Get-Content -Raw docs/results/occt_inner/fixtures/arc_development.json | ConvertFrom-Json
function Apply-ArcTrial([string]$trial) {
    [IO.File]::WriteAllText("$pwd/target/occt_inner/$trial.patch", $history.$trial)
    git apply "target/occt_inner/$trial.patch"
    if ($LASTEXITCODE -ne 0) { throw "Patch failed" }
}
```

### Current code

Run this block on the kernel committed with this report. The suite summary command at the end of the page additionally reads the round 28 logs.

```powershell
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg29/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg29/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg29/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg29).Path
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc29.json
cargo test --locked --offline --release -p vcad-kernel-diff --test arc_band --test m14_analytical_normals -- --nocapture *> target/occt_inner/band29.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust29.log
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest29.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix29.json --frozen-steps 1e-5 5e-6
& $python -B -u validation/occt_inner/arc_material.py docs/results/occt_inner/fixtures/fields29.json
& $python -B -u validation/occt_inner/arc_fit.py docs/results/occt_inner/fixtures/arc_fit29.json
```

### Historical controls

Use disposable copies for the following blocks. Keep this report's validation scripts and the [trial patches](arc_development.json). For 26 and 27 start with source `403cf6e787ae85c6e6fc98e20e1bbca200e46db3` and run both blocks in order. Inspect each case's `ok` and `gradient` fields as the arc survey records expected failures without raising.

```powershell
Apply-ArcTrial round26
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg26/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg26/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg26/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg26).Path
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc26.json
Apply-ArcTrial add27
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg27/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg27/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg27/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg27).Path
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc27.json
```

For round 28 use a clean copy of the kernel committed with this report. Expect the full workspace test and the three bracket replays to fail. Keep the logs.

```powershell
Apply-ArcTrial round29_to_28
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg28/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg28/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg28/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg28).Path
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc28.json
cargo test --locked --offline --release -p vcad-kernel-diff --test arc_band -- --nocapture *> target/occt_inner/band28.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust28.log
$env:CUDA_VISIBLE_DEVICES='-1'
$bin=(Select-String -Path target/occt_inner/rust28.log -Pattern 'Running tests\\m14_analytical_normals.rs' | Select-Object -First 1).Line.Split('(')[1].TrimEnd(')')
foreach ($i in 1..3) {
    & $bin --nocapture *> "target/occt_inner/m14old$i.log"
    Get-Content "target/occt_inner/m14old$i.log" | Select-String 'filleted_bracket\[1\]|test result'
}
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest28.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix28.json --frozen-steps 1e-5 5e-6
& $python -B -u validation/occt_inner/arc_material.py docs/results/occt_inner/fixtures/fields28.json
& $python -B -u validation/occt_inner/arc_fit.py docs/results/occt_inner/fixtures/arc_fit28.json
```

Copy the historical logs to the current copy and summarize. Here `$trial28` points at the root of the round 28 copy.

```powershell
foreach ($file in 'rust28.log','pytest28.log','band28.log','m14old1.log','m14old2.log','m14old3.log','matrix28.json') {
    Copy-Item "$trial28/target/occt_inner/$file" target/occt_inner/
}
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg29).Path
& $python -B validation/occt_inner/fixture_summary.py 29 docs/results/occt_inner/fixtures/suite29.json
```
