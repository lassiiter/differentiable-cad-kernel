# Circular helical sweeps and OCCT recovery

**All 27 example programs passed the existing geometry and gradient checks.** The [previous run](../ruled/matrix14.json) had one failure, SweepHelix. The [new matrix](matrix16.json) uses the same geometry, 128 circle segments, comparison limits and finite difference steps. It covers one program and one varied parameter per public DAG operation. Arbitrary combinations, invalid inputs, second derivatives and topology changes require additional tests.

## What changed

On kernel `966f39b30f96d7666df471019312f4d41f4db983`, the public circular helix uses a degree-nine polynomial approximation to the swept disk boundary. Each clamped tensor product patch spans at most 45° per axis. The construction matches trigonometric values and the first four derivatives at both ends. STEP uses the same boundary control rows and columns. Native meshes sample these panels and share rim points with the cap faces. The general Rust path sweep retains its previous representation.

The kernel differentiates the panel control nets and cap frames using dual numbers. Positions and split normals use captured material coordinates, including both sides of smooth seams. Explicit height and signed turn count determine the pitch, so the separate pitch input has zero derivative. The number of longitudinal panels is one plus the nearest integer to eight times absolute turns. Within a fixed partition the formulas are smooth for the tested regular tubes. A change in panel count requires a fresh capture. These tests do not establish global self-intersection detection or correctness for arbitrarily trimmed spline faces.

## Independent geometry and derivatives

The survey case has a 1 mm section radius, an 8 mm path radius, 12 mm rise and two turns. CadQuery builds a circular wire sweep on a helix with a 6 mm pitch. The native program requests 12 profile and 64 path segments. Both the old and new STEP files imported into OCCT as a valid solid with one shell. Validity alone missed the earlier geometric error.

| Relative error against CadQuery | Previous | New |
| --- | ---: | ---: |
| Mesh volume | 0.70325% | 0.07125% |
| STEP volume | 0.70325% | 0.00002104% |
| Mesh area | 0.40961% | 0.03204% |
| STEP area | 0.40961% | 0.00001335% |

The mesh had 34,944 vertices, 69,884 triangles, positive signed volume and no unmatched or multiply used directed edges. The [four segment hint pairs](helix.json) all yielded that same mesh density because the 128-segment circle setting met or exceeded the other minima. All five volume derivatives passed the existing analytic check. The smooth disk integral gives 318.0693827651 mm³, the imported STEP gives 318.0693827565 mm³ and the independent CadQuery sweep gives 318.0694496788 mm³. The modest difference between references matters when interpreting very small errors.

The [boundary probes](helix_samples.json) also include −1.25 turns, a descending 0.72-turn path and a descending straight limit. OCCT imported four valid single solids. Each case measured 275 analytic points against the imported shell. The reverse check used 21,480 total points from STEP vertices, edges and trimmed face interiors. Each reverse distance is an upper bound from a feasible point on a section circle or end disk. The largest sampled distance in either direction was 1.32e−10 mm or less. This is a sampling test without a global Hausdorff guarantee.

At 32 circle segments the largest vertex error was below 1.39e−10 mm and the largest Euclidean unit-normal error below 1.10e−10. The point test matches the analytic lattice bijectively and identifies cap normals by triangle membership. Separate seeded random projections of all positions and all split normals matched central differences of both the analytic samples and frozen evaluations at 5e−6 and 1e−6. Each projection uses absolute tolerance 1e−7 and relative tolerance 1e−5. Fresh mesh derivatives are checked independently using integral observables.

## Resolution and derivative accuracy

Each row tests 50 partial derivatives of volume, centroid and the upper triangle of covariance with respect to both radii, pitch, height and turns. The smooth reference integrates each disk exactly and uses Gauss–Legendre quadrature along the curve. Central steps were 1e−5 and 2e−6. All fresh and frozen mesh comparisons passed at both steps. The stricter smooth comparison below uses 0.001 relative tolerance plus 1e−6 times the observable unit scale. A ratio above one fails. The 27-operation survey uses 0.002 relative tolerance for OCCT derivatives.

| Circle segments | Smooth misses per step | Worst ratio |
| --- | ---: | ---: |
| [32](tube.json) | 16 | 21.411 |
| [48](tube48.json) | 15 | 9.553 |
| [96](tube96.json) | 6 | 2.394 |
| [192](tube192.json) | 0 | 0.599 |
| [48 and 96 combined](tests16.json) | 0 | 0.00746 |

The combined measurement uses (4 × fine − coarse) / 3 to cancel the leading quadratic chord error. Both meshes are regenerated and differentiated at the same parameters. This is an optional estimator in the validation fit. It assumes comparable refinement on the same smooth feature. The raw mesh and its derivatives remain resolution dependent.

## Recovery and edits

The [nine traces](helix_fit.json) use the same four observations from the independent CadQuery sweep, namely volume, x and z centroid, and xx + yy covariance. The model family, units and orientation are known. Bounds in the order section radius, path radius, rise and turns are [0.4, 1.5], [4, 13], [8, 18] and [1.75, 2.25]. That local interval limits turn ambiguity. Pitch is redundant and fixed at zero in the dcad fits. Target dimensions generate the reference and score completed fits only. No target dimensions enter the initialization, objective, penalty, Jacobian or stopping rule.

The starts are (0.7, 10, 9, 1.84), (1.35, 6.5, 15, 2.16) and (1.25, 9.5, 17, 1.92). SciPy bounded least squares took 6, 6 and 7 function evaluations respectively per method, excluding extra calls for numerical differentiation. All native trials crossed a discrete panel-count boundary and recaptured at each trial. The control uses central differences of the smooth integral. Times cover the solver on a shared CPU and exclude STEP verification.

| Method | Largest length error | Largest turn error | STEP volume error vs target | Solver time |
| --- | ---: | ---: | ---: | ---: |
| Smooth integral with finite differences | 9.62e−7 mm | 6.62e−7 | No export | 0.07–0.17 s |
| Native autograd at 96 | 0.002546 mm | 6.62e−7 | 0.12677% | 3.40–3.81 s |
| Native autograd at 48 and 96 combined | 4.06e−6 mm | 6.62e−7 | 0.000264% | 4.28–4.83 s |

All six native predictions were exported and reimported in OCCT. A second export from each accepted prediction multiplied the section radius by 1.2, the path radius by 0.9, height by 1.1 and turns by 0.875. All twelve were valid single solids with one shell. Largest absolute bounding-coordinate error versus the corresponding analytic shape was below 1.01e−7 mm. Maximum absolute error in the ten mass properties after dividing by their survey scales was below 3.18e−12. This checks that the exported solid tracks the accepted dimensions. The residual relative to the original target in the table also includes the error of the fit.

## CPU reproduction

The [regression summary](tests16.json) records 980 passed and 8 ignored in the default Rust workspace members, and 28 passed in the selected Python files. The three worst survey derivative ratios were all on Fillet, reaching 0.9062 of the OCCT tolerance. Ignored tests are listed in the summary. This run used Python 3.12.11, CadQuery 2.8.0, OCP 7.9.3.1 and torch 2.15.0+cu132 on CPU. SHA-256 of the tested native extension was `40a06c0b27429530fb6d1e464aee03b2b92c275a614c25846f4d978e1ca6892b`. The validation scripts accompanying this report run against the kernel commit above. Use PowerShell from the repository root with cached Cargo dependencies and the adjacent Python environment. The initial PYTHONPATH setting reflects the build shell. All comparisons import the isolated pkg16 build. The commands below run the independent jobs sequentially. The JSON outputs are under `target/occt_inner` with the filenames linked above.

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
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg16/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg16/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg16/dcad/_dcad.pyd
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust16.log
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg16).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix16.json --frozen-steps 1e-5 5e-6
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/helix.py
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/tube.py
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/tube.py --segments 192 --output target/occt_inner/tube192.json
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest16.log
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/tube.py --segments 48 --output target/occt_inner/tube48.json
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/tube.py --segments 96 --output target/occt_inner/tube96.json
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/helix_samples.py
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/helix_fit.py
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $python -B -u validation/occt_inner/check_helix.py
```
