# Explicit circle resolution and cracked cylinders

[Round 31](probe_and_caps.md) addresses both failures carried forward below. It also rechecks the cone and loft reproducers and the two-start inverse fit.

Round 30 raises the ceiling for explicitly requested circular subdivisions to 512, matching the canonical grid. Tolerance-driven refinement alone retains its 256 limit. [Round 29](resolution29.json) uses kernel `c73850372e92db3c8583362dfce806574ad5decd`. [Round 30](resolution30.json) uses the source committed with this file. The JSON records the imported extension hashes and compares the native mesh with OCCT solids and independent inscribed polygons.

## Cylinder of radius 6 mm and height 15 mm

The planar caps honored the requested count while the wall stopped at 256. At requests of 320, 384 and 512 the assembled mesh contained overlapping sets of rim points. Counts below are directed edge keys without exactly one occurrence in each direction. On an open mesh the computed signed integral has no guarantee of representing solid volume. That made the derivative error easy to miss if checking volume alone.

| Requested | Bad keys before | Bad keys after | Relative derivative error before | Relative derivative error after |
|---:|---:|---:|---:|---:|
| 320 | 1,152 | 0 | 26.67% | 0.00643% |
| 384 | 1,280 | 0 | 22.23% | 0.00446% |
| 512 | 1,536 | 0 | 16.67% | 0.00251% |

The solid reference for ∂V/∂r is 2πrh. For a closed regular n-gonal prism of circumradius r, it is nrh sin(2π/n). Over the seven tested resolutions from 64 to 512, the new cylinder gradients agree with the latter within 4.89e−12 mm². The earlier `ideal_grad` uses the total distinct bottom rim points, which form a regular polygon only for the correctly paired meshes. The comparison against the true solid is independent of that assumption.

## Six-arc extrusion

The sketch stores eight edges per arc. The frozen sampler divides each into equal angular spans at the requested density. [The independent polygon calculation](../../../../validation/occt_inner/resolution.py) integrates area, centroid and second moments from oriented edges, then extends these along the extrusion axis. It uses no mesh coordinates as input. The compiled model uses signed tetrahedra. All 7 new rim point sets matched the planar construction one-to-one within 5.74e−14 mm. The largest absolute error over the ten integrated quantities was 2.92e−11 in their respective units.

| Requested | Bottom vertices before | After | Max covariance error vs OCCT after (mm²) |
|---:|---:|---:|---:|
| 128 | 264 | 264 | 0.112180 |
| 192 | 376 | 376 | 0.052976 |
| 256 | 504 | 504 | 0.028474 |
| 320 | 504 | 624 | 0.018891 |
| 384 | 504 | 728 | 0.014239 |
| 512 | 504 | 968 | 0.007805 |

The earlier 128-segment covariance miss is the discretization error of the inscribed polygon. The 0.05 mm² target first passes at 256 among these requests. We keep that miss visible and preserve the lower-resolution mesh. The [rounded variant](arc30.json) at 384 improved from 1.794e−4 to 2.546e−5 worst relative error against OCCT volume differences, including discretization.

## Two failures carried forward

1. [Probe spacing](span30.json) explains why the unrounded profile still fails the strict 1e−7 mm² derivative check despite matching the polygon moments. The derivative with respect to height should equal polygon area. In floating point, the actual spacing divided by 2h is 1.0000000010279564 at 18 mm and h = 1e−6. Multiplying the analytic area by this ratio predicts the observed gradient within 4.55e−12 mm² across both test heights and all six step sizes using their corresponding ratios. At h = 1e−20 the probe points coincide and the returned gradient is zero.
2. [Above-limit requests](caps30.json) still split the caps from the walls on all three solids at 513 and 768. The controls at 384 and 512 all passed. The cone varies the upper radius of a 7 to 6 mm frustum. The annulus varies its 6 mm bore, with fixed 10 mm outer radius. Both are 15 mm high. Each analytic gradient uses the exact axisymmetric volume derivative times sin(2π/n)/(2π/n) for aligned regular n-gons.

[Regression summary](suite30.json) records the workspace, Python and 27-operation runs. The operation survey uses 128 segments. These additional tests deliberately probe beyond its coverage.

## PowerShell reproduction

Run from the CAD root with the adjacent Python environment and cached dependencies. The baseline uses the same scripts in a disposable copy with kernel source at `c7385037`. Build the old package and run the resolution script there. A nonzero exit is expected on the historical control.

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
New-Item -ItemType Directory -Force target/occt_inner/pkg29/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg29/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg29/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg29).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/resolution.py docs/results/occt_inner/fixtures/resolution29.json
```

Use the following commands with round 30. Resolution, span and caps intentionally return nonzero for the remaining failures. Run the commands individually to retain all results.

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
New-Item -ItemType Directory -Force target/occt_inner/pkg30/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg30/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg30/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg30).Path
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc30.json
& $python -B -u validation/occt_inner/resolution.py docs/results/occt_inner/fixtures/resolution30.json
& $python -B -u validation/occt_inner/probe_span.py docs/results/occt_inner/fixtures/span30.json
& $python -B -u validation/occt_inner/dense_caps.py docs/results/occt_inner/fixtures/caps30.json
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust30.log
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest30.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix30.json --frozen-steps 1e-5 5e-6
& $python -B validation/occt_inner/fixture_summary.py 30 docs/results/occt_inner/fixtures/suite30.json
```
