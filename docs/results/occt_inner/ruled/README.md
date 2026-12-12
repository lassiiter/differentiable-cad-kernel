# Ruled lofts, sweep derivatives and the public operation survey

[Survey of all 27 public DAG variants](matrix14.json) passed every check for 26 programs on `e7fcada3`. The 64-interval helical sweep still differs from a smooth OCCT sweep in both mesh and STEP properties and in profile-radius derivatives. All 27 compared successfully with fresh and frozen finite differences of their own discretizations. One program and one varied scalar per variant is limited coverage. In particular the simple loft in this survey did not expose the twisted-panel defect below. The survey uses 128 circle segments, independent and rebuilt steps 1e−4 and 5e−5, and frozen steps 1e−5 and 5e−6. Limits and observable scales are in the JSON.

The [final test summary](tests.json) records 978 Rust tests passed, zero failed and eight ignored by the existing suite. The 130 focused passes overlap the full suite. All 28 selected Python tests passed. [Earlier runs](history.json) retain the failed attempts. The first run encountered a shared build artifact collision during documentation tests. The next two sphere grids failed the coarse triangle budget and the compound Boolean test respectively. One timing assertion missed its threshold under concurrent load and passed on rerun. The first twisted-rectangle volume check failed before diagonal balancing. These are development runs on intermediate sources. The final run used the same thresholds.

## Elliptical shoulder

An elliptical section transitioning to a circular one generally has skew corresponding edges. The previous builder assigned one plane to all four panel corners. Its implicit vertex constraints disagreed and the reverse pass correctly rejected them. [Earlier reproducer](loft-before.json) records all four failures on 6b4edfc4. Planar panels still use planes. A skew panel now uses the exact bilinear interpolation of its two section edges. The STEP writer represents this as a degree-one tensor-product spline.

[Renderer probe](loft-final.json) uses the original squared-vertex-sum objective, with the fresh central stencil evaluated in double precision. Both output dtypes now differentiate for both profiles. The mesh changed. At 96 circle segments, 32 profile points now produce 20,160 vertices and 40,316 triangles, up from 160 and 316. The extra vertices are samples inside the twisted panels. Full-mesh sums change because they weight each sample equally. Rebuild any cached connectivity or vertex-based weights. The [separate comparison](loft.json) explicitly measures the original 160 landmarks and the solid volume.

| 32-point profile objective | Height | Radius | Depth ratio |
|---|---:|---:|---:|
| Exact landmark sum gradient | 27018.24000 | 7190.175744 | 125915.62752 |
| Measured landmark sum gradient | 27018.23992 | 7190.175722 | 125915.62752 |
| Exact volume gradient | 3262.693892 | 27189.115763 | 925029.732873 |

Each section is an affine image of a regular polygon. Between successive rings its semiaxes interpolate linearly. Integrating their product gives an independent quadratic formula for the volume. The same test constructs CadQuery polygon wires and an OCCT ruled loft. STEP checks include validity, counts, volume, area, centroid and all six independent covariance entries. The Python probe checks reconstructed and frozen central differences at two scales each. Fresh triangulation changed in four of the 32-point perturbed builds, so each build uses its own triangles and rematches every landmark spatially. The raw report records the count. No equality of triangle indices across builds is assumed.

A rotated-rectangle Rust test checks a separate case. For rotation angle θ, integrating the determinant of the linear interpolation between identity and rotation gives (2 + cos θ)/3 times the untwisted prism volume. The first panel tessellator biased this integral by using a single diagonal direction. Alternating diagonals on an even grid cancels the signed bias without changing any boundary edge.

The [split-normal test](loft_normals.json) uses a separate mean squared projection of the unit normals onto a fixed direction, independent of vertex order. Both shoulder sizes pass fresh steps 1e−4 and 1e−5 and frozen steps 5e−6 and 1e−6. Maximum absolute derivative error was below 6e−10. The test uses 32 circle segments and checks only this scalar normal loss.

## Recovering three dimensions

[Inner-loop traces](loft_fit.json) contain every trial and the accepted predictions. The target is a single synthetic five-section family with 32 polygon vertices per section. Both solvers receive the OCCT volume, z centroid, and xx and yy covariance. The program structure, ring proportions, absolute units, parameter bounds and starts are supplied. Known dimensions generate the target and score the frozen predictions. They never enter the residual, the stopping rule or a parameter prior. This measures recovery from mass properties with known structure. It does not measure reconstruction from a photograph.

Both runs use SciPy bounded least squares with Jacobian scaling. One path evaluates dcad at 32 circle segments, differentiates by autograd and recaptures each trial. The other rebuilds CadQuery solids and uses three-point numerical differences. The residual scales are 10⁶ mm³, 100 mm, 1000 mm² and 1000 mm². The error gates are 0.1 mm on both lengths and 0.002 on the ratio.

| Initial height, radius, aspect | dcad calls | OCCT calls including FD | dcad STEP against predicted OCCT |
|---|---:|---:|---|
| 135, 32, 0.85 | 8 | 56 | Pass |
| 265, 54, 0.40 | 6 | 42 | Pass |
| 162, 57, 0.75 | 7 | 49 | Pass |

Both paths recovered all three starts. Maximum absolute errors were 3.41e−7 mm and 6.15e−9 in aspect for dcad, and 1.32e−10 mm and 4.02e−13 in aspect for OCCT. Calls count objective evaluations. A dcad call includes several backward computations, and the kernel can use local numerical surface probes. Wall times in the JSON are from a shared CPU and should not be interpreted as a speed comparison.

## Helical sweep

[Original survey](../rims/initial-operations.json), [conforming patch rerun](patches.json), [gradient failure](helix-before.json) and [refinement series](helix.json) distinguish three defects. The original tessellation split edges at planar caps, leaving 12,480 bad directed edges. Keeping all four boundaries intact eliminates them. At high resolution the vertex solver also used almost parallel surface normals and inferred spurious constraints from adjacent infinite planes. The correction transports a shared bilinear corner directly and checks all incident constraints, while keeping a complete patch's straight boundaries from enlarging a neighboring plane's footprint. Candidate searches use padded spatial intervals and ordered corner coordinates before the original residual and ambiguity checks. No consistency tolerance changed.

For a tube of profile radius r around a two-turn helix of path radius R and height H, length L = hypot(4πR, H). Volume is πr²L. The input turns and height override pitch, so the pitch derivative is zero. [Smooth tube](tube.json) also integrates the normal disk's moments exactly and applies 64- and 128-point quadrature along the centerline. The deliberately coarse test checks all five parameter columns against both frozen and fresh finite differences, and records the disagreement with the smooth integral.

| Profile setting | Path intervals | Relative volume error vs OCCT | Bad directed edges | All five volume derivatives vs analytic |
|---:|---:|---:|---:|---|
| 6 | 32 | 2.79281% | 0 | Fail |
| 12 | 64 | 0.70325% | 0 | Fail |
| 24 | 128 | 0.17615% | 0 | Fail |
| 24 | 256 | 0.05745% | 0 | Pass |

The last row only certifies the measured mesh and volume derivatives at that resolution. The public operation still builds a discretized sweep. Its 12/64 STEP passes validity and disagrees with the smooth OCCT reference in size. The high-resolution comparison does not include STEP. No smooth-helix exactness claim follows.

## Commands and interpretation

Use PowerShell from the CAD root. The tested kernel is `e7fcada3fd1f29e2c1f112e5214bfb6a613cb2fc`. The CPU package in `target/occt_inner/pkg14` loaded `_dcad.pyd` with SHA-256 `f2db3519c7616f1c60e42fd23c9fd69ce3bb84a9a1e2270fa11d0f675cb81a1f`. The machine used Python 3.12.11, CadQuery 2.8.0, OCP 7.9.3.1 and CPU torch 2.15.0+cu132. Each independent script records the environment and binding hashes. The Rust tests use the default workspace members. The Python suite comprises the three files listed below.

The optional renderer command reads the supplied `target/layer/benchmarks/photo_loft_probe.py`, SHA-256 `fd3e2083b5db94c79aec07ffd11724d00e625572ec38c3cbdf438283a569d80f`. [Standalone replay](standalone.json) repeats that objective with a checked-in script so no renderer checkout or renderer imports are required for the geometry comparison. The [initial helix results](helix-before.json) and [patch-only comparison](patches.json) were from an intermediate binary built with the conforming tessellation part of `71602739`, before the low-level closed-path edits. The same inputs are available through the commands below. The 27-program survey deliberately returns a nonzero exit when any comparison fails. Its JSON is written incrementally. Run the subsequent commands separately.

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
cargo test --locked --offline --release -p vcad-kernel-sweep -p vcad-kernel-tessellate --no-fail-fast *> target/occt_inner/focused14.log
Get-Content target/occt_inner/focused14.log -Tail 6
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg14/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg14/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg14/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg14).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/loft.py
& $python -B -u validation/occt_inner/loft_normals.py
& $python -B -u validation/occt_inner/loft_objective.py target/occt_inner/standalone.json
& $python -B -u validation/occt_inner/loft_fit.py
& $python -B -u validation/occt_inner/helix.py
& $python -B -u validation/occt_inner/tube.py
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix14.json --frozen-steps 1e-5 5e-6
# Optional original renderer probe. Repeat on 6b4edfc4 for loft-before.
$env:PYTHONPATH="$pwd\target\layer;$env:PYTHONPATH"
& $python -B -u -m benchmarks.photo_loft_probe target/occt_inner/loft-final
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg14).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest14.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust14.log
& $python -B -u validation/occt_inner/summarize.py
```

The historical conforming-patch command on the earlier binary was `& $python -B -u validation/occt_inner/operations.py target/occt_inner/patches.json SweepHelix`. The historical refinement command was `& $python -B -u validation/occt_inner/helix.py`. Save the earlier result as `helix-before.json` before running the new build. The earlier renderer probe used the [ruling build](../rulings/README.md) and the same optional command with destination `target/occt_inner/loft-before`. Nothing in this round writes to the original renderer package or uses CUDA.
