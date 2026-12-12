# Transforming curved parts

**All eight composed programs passed the geometry, frozen and fresh gradient checks on `25ccc5827fde3151e25942ab56be554f4ef66409`.** The [baseline](pose16.json) passed three. The [new run](pose18.json) uses the same five free parameters and comparison gates. These tests use CPU float64 and measure local derivatives on regular shapes.

Each program scales the part, translates it, rotates it around three coordinate axes, rotates around an offset oblique axis, then reflects through an oblique plane. A single angle drives both the middle Euler rotation and the axis rotation. The other parameters are a shape radius, x shift, scale and mirror-plane tilt. The two stretch programs use the parameter for x scale and fixed y and z scales of 0.91 and 1.15. Independent CadQuery builds use ordered axis rotations, a separate reflection and, for unequal scale, an OCCT geometry transform.

| Program | Baseline discrepancy | New result |
| --- | --- | --- |
| Cylinder and cone | Each had 20 incorrect frozen derivatives per step | Pass |
| Sphere | 13 fresh and 11 frozen mismatches per step | Pass |
| Ring torus, ruled loft, circular helix | Passed | Pass |
| Stretched ruled loft and helix | Rejected during construction | Pass |

## Kernel changes

A seam splitting a full circular rim used to move with the rebuilt reference direction while the remaining samples followed the captured directions. The kernel now treats the seam of a one-edge circle as another boundary sample. Topological vertices on split rims keep their constraints. A complete sphere uses a world-aligned sampling grid because it has no intrinsic pole. The inverse latitude uses atan2 to preserve accuracy near the poles. This choice keeps the sampled sphere stable under rotations about its center.

The disk fan exposed a separate bug. The [earlier translation probe](disk16.json) measured mean x derivatives of 0.975098 and 0.986591 for a unit translation of tilted cones and cylinders at 17 and 32 segments. The two center points lost their in-plane velocity, which volume measurements can miss entirely. The [new probe](disk18.json) checks every vertex against the known vector (1, 0, 0). Maximum vector error was below 1.41e−9 at both fresh and frozen steps of 5e−6 and 1e−6. Disk samples now retain f64 coordinates through capture. Centers use the mean of their welded rim in frozen, forward, reverse and second-order evaluation. The translation test covers first derivatives.

The affine chain maps bilinear and spline control points directly with dual numbers. A Rust regression checks zero local numerical probes for a translated, stretched, rotated and reflected helical sweep and verifies a weighted position derivative against the frozen evaluation. Loft construction still uses local probes. Nonuniform scale now accepts ordinary bilinear loft panels and complete spline panels with known boundaries. It continues to reject circular quadrics and unconstrained spline trims.

## Independent measurements

At 128 circle segments, all eight meshes had positive volume, no unmatched or multiply used directed edges and no triangle areas below the 1e−12 mm² test floor. Each STEP file reimported as a valid single OCCT solid with one shell. Maximum STEP errors against CadQuery were below 2.11e−7 relative in volume, 1.34e−7 relative in area, 2.93e−6 mm in centroid distance and 1.11e−5 mm² in any covariance component.

The 32-segment local check covered ten integrated observables and a squared normal projection, each against five parameters. Both fresh steps (1e−4 and 1e−5) and both frozen steps (5e−6 and 1e−6) passed. Worst absolute error divided by its allowed error was below 0.009. The allowance is 1e−7 times the recorded observable scale plus 1e−5 times the absolute finite difference.

The [position and normal test](pose_normals18.json) independently constructs normal disks, composes a SciPy rotation and reflection, and applies the inverse transpose to unit normals before renormalizing. It matches each of 2,208 positions per helical part bijectively, assigning the 3,464 split normals by face and station. Maximum point and normal differences were below 1.53e−10 mm and 1.21e−10 respectively. Seeded random position and normal projections each passed analytic and frozen central differences at 5e−6 and 1e−6 with absolute and relative tolerances of 1e−7 and 1e−5.

[OCCT central differences](pose_occt18.json) use steps 1e−4 and 5e−5. Each step covers 400 partials across the eight programs, ten mass properties and five parameters. The allowance is 1e−6 times the recorded observable scale plus 0.002 times the absolute OCCT derivative. A ratio over one fails. Both steps gave these counts.

| Circle segments | Failed partials per step | Worst ratio |
| --- | ---: | ---: |
| 48 | 90 | 17.8074 |
| 96 | 6 | 4.4636 |
| 256 | 0 | 0.6339 |
| 48 and 96 combined | 0 | 0.1965 |

The six misses at 96 were covariance derivatives on the torus and two helical parts. The combined estimate is (4 × fine − coarse) / 3, as in the [helical recovery study](../helix/README.md). This is optional postprocessing of two independent meshes. The single 256-segment comparison also passed. The results do not guarantee similar convergence for topology changes, sharp trim transitions or self-intersections.

## Regression checks

The [27-operation survey](matrix18.json), [12 primitive ruling cases](ruling18.json) and [nine revolution cases](revolve18.json) passed. The latter two cover weighted positions, split normals and a mean-radius objective at one, two and five height intervals.

The [test summary](tests18.json) has 981 passes and 8 ignored tests across 112 Rust test groups in the default workspace members. It also records two Python timing failures during a concurrent Rust build and the subsequent unchanged 28-test pass after Rust finished. The circular pattern and mug tests measured 21.5122 and 31.087 ms against 15 and 25 ms thresholds on the first run. Concurrent load is a plausible factor. These runs alone cannot establish the cause or guarantee timing.

## CPU reproduction

The earlier binary was [the helical sweep build](../helix/README.md) at `966f39b3`, SHA-256 `40a06c0b27429530fb6d1e464aee03b2b92c275a614c25846f4d978e1ca6892b`. Run the following baseline commands with that package and the current validation scripts from the CAD root in PowerShell. Both deliberately exit nonzero on the recorded discrepancies. They write results before exiting.

```powershell
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg16).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/pose.py target/occt_inner/pose16.json
& $python -B -u validation/occt_inner/disk_motion.py target/occt_inner/disk16.json
```

The tested native extension for this round has SHA-256 `731893231a9a844753c854689b7920a710e8d116a1df3a448f672667c4aa50c5`. The interpreter is Python 3.12.11 with CadQuery 2.8.0, OCP 7.9.3.1 and torch 2.15.0+cu132 on CPU. Reproduce from the CAD root with cached Cargo dependencies. The initial import path matches the build shell. All validation commands below use the isolated pkg18 package. Scripts write the raw files linked above under `target/occt_inner`.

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
New-Item -ItemType Directory -Force target/occt_inner/pkg18/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg18/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg18/dcad/_dcad.pyd
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust18.log
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg18).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/disk_motion.py target/occt_inner/disk18.json
& $python -B -u validation/occt_inner/pose.py target/occt_inner/pose18.json
& $python -B -u validation/occt_inner/pose_occt.py target/occt_inner/pose_occt18.json
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix18.json --frozen-steps 1e-5 5e-6
& $python -B -u validation/occt_inner/pose_normals.py target/occt_inner/pose_normals18.json
& $python -B -u validation/occt_inner/rulings.py target/occt_inner/ruling18.json
& $python -B -u validation/occt_inner/rulings.py target/occt_inner/revolve18.json --revolve
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest18solo.log
& $python -B -u validation/occt_inner/check_pose.py
```

The initial concurrent pytest invocation used the same environment and command as the sequential rerun, with output redirected to `target/occt_inner/pytest18.log`. The summary script includes that log if present. The independent comparison scripts can also run while Rust tests execute, as they did in this round. All clock times are observations on this shared machine.
