# Interior rows on cones and cylinders

The 32 → 33 mm radius, 97 mm tall cone reproduces the large renderer discrepancy on `dec370a5`. The correction is in `6b4edfc4`. The independent result for the mean distance to the z axis is easy to derive. A 64-sided, two-interval frustum has three rings and two cap centers. A ring at fraction t has radius (1−t)a + tb. The centers contribute zero. Both radius derivatives are 96/194. Changing height leaves the radii fixed.

| Mean radius gradient | Bottom | Top | Height |
|---|---:|---:|---:|
| [Earlier autograd](rulingpre.json) | −10.39061319 | 11.05040700 | −0.11052072 |
| [Corrected autograd](fixed.json) | 0.494845360825 | 0.494845360825 | −1.50e−15 |
| Fresh centered FD, h = 0.001 | 0.494845360823 | 0.494845360812 | 0 |
| Exact | 0.494845360825 | 0.494845360825 | 0 |

The old grid froze samples at a slant distance from the apex. In this example the apex moves −3201 mm per mm of bottom-radius change. A middle ring instead needs equal contributions from its two moving ends. The new Ruling recipe applies this interpolation in the frozen evaluator, forward and second derivatives, and distributes reverse weights to both ends. It keeps f64 cone samples and matches trimmed conical surfaces at the anchor's axial station before checking the final trim displacement. The existing correspondence tolerance remains unchanged.

## Regression checks

* [Cone and cylinder](fixed.json) passed 12 of 12 cases, up from 1 of 12. The [equivalent revolutions](revolved.json) passed 9 of 9. Each test uses height segment counts 1, 2 or 5. The largest pointwise absolute FD error across these reruns was 3.29e−8 or less. We compared every position derivative with the linear radius and height formulas, and autograd with two fresh and two frozen stencils for mean radius and separately weighted positions and normals. The raw results include full Jacobians, probe steps, seeds and rejected probes.
* The [sphere and ring fields](normals.json) passed analytic point and unit-normal checks, directional products and per-coordinate frozen differences on three spheres and three posed analytic rings. All errors are below 1e−7. No gauge spin around the symmetry axis is assumed.
* [Sphere, cone, cylinder and revolution](spheres.json) passed all survey gates. At 128 longitude segments the final sphere volume deficit was 0.08285%. The initial balanced grid in `dec370a5` used 20 latitude bands at 32 longitudes. This exceeded the existing coarse hull triangle budget. An intermediate 18-band grid failed the compound Boolean check. Rounding down in groups of four gives the original 16 bands at 32 longitudes, and 76 at 128. The focused Rust run passed all 12 tests, including both hull regressions.
* [Smaller frozen probes](smaller.json) on the earlier sweep build isolated matching failures on Cone, Scale and Revolve. Their original wider probes remain in [round two](../rims/round2.json). The reduced probe sizes changed no acceptance thresholds.

## CPU reproduction

Use the validation scripts in this tree. Run the baseline commands in a separate checkout of the indicated kernel source with the same scripts. The evidence records the actual loaded binding hashes and package versions. All paths below are relative to the CAD root. The two original Python reproducer objectives use 64 circle segments. The separate survey uses 128.

```powershell
New-Item -ItemType Directory -Force target/occt_inner | Out-Null
# Earlier build at dec370a5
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
New-Item -ItemType Directory -Force target/occt_inner/pkg7/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg7/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg7/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg7).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/rulings.py target/occt_inner/rulingpre.json
# Current fix at 6b4edfc4
$env:PYTHONPATH = (Resolve-Path .\target\layer\pkg).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
$env:PYO3_PYTHON=(Resolve-Path $python).Path
$env:CARGO_TARGET_DIR=(Resolve-Path target/occt_inner).Path + '\verify'
$env:CARGO_BUILD_JOBS='4'
cargo test --locked --offline --release -p vcad-kernel-diff --test m1_frozen_lift --test m3_boundary_trim -p vcad-kernel --test fusor_cathode_grid --no-fail-fast *> target/occt_inner/focused9.log
Get-Content target/occt_inner/focused9.log -Tail 4
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg9/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg9/dcad
Copy-Item target/occt_inner/verify/release/_dcad.dll target/occt_inner/pkg9/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg9).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/rulings.py target/occt_inner/fixed.json
& $python -B -u validation/occt_inner/rulings.py target/occt_inner/revolved.json --revolve
& $python -B -u validation/occt_inner/normals.py
& $python -B -u validation/occt_inner/operations.py target/occt_inner/spheres.json Sphere Cone Cylinder Revolve --frozen-steps 1e-5 5e-6
```

Earlier runs return a failing status after recording all cases. To repeat the smaller frozen-step diagnostic use the same Python environment and the following command. Its archived binary was built from the bilinear tessellation changes in `71602739` before the generic periodic sweep edits.

```powershell
& $python -B -u validation/occt_inner/operations.py target/occt_inner/smaller.json Cone Revolve Scale --frozen-steps 1e-5 5e-6
```

The cone regression also has a direct Rust forward and reverse test in `m3_boundary_trim.rs`. The Python tests cover axis-aligned frusta with two nonzero unequal radii, and one cylinder. No conclusion about apex singularities, equal-radius topology transitions or all Boolean trims follows from these cases.
