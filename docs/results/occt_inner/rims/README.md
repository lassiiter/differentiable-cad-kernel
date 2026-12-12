# Periodic STEP, moving rims and circular sweeps

The [earlier extrusion results](../geometry.md) and [revolution failures](../../revolved-solids.md) describe kernel `89313c1d`. This rerun uses the native code in `6097cc97`, including the STEP changes in `3987b59d` and the rim changes in `095c8d27`. A test and Python docstring changed after compiling. The reports record the actual extension SHA-256 `51a2a057ee1934145657af1fa9751dbbd33bd39f19c7210c4b14e91e9c6d9fc9`. CPU only, Python 3.12.11, CadQuery 2.8.0, OCP 7.9.3.1, torch 2.15.0+cu132.

## Independent checks

* [Revolutions](revol.json) passed all 30 solid cases and six derivative groups, including translation and tilt. The writer now exports closed analytic circles where a half-edge starts and ends on the same seam vertex. The sphere uses a vertex loop.
* [Extrusions](geometry.json) passed all eight STEP comparisons. The two rounded specimens failed the native shape check at 24 segments and passed at 96 and 384. All 1,500 scalar derivatives agreed with rebuilt meshes and all 1,500 agreed with frozen perturbations. Against OCCT, failures on the two rounded specimens were 36 + 36 at 24 segments, 9 + 6 at 96, and zero at 384. Each step counts separately. The other specimens passed. [Rim probe](probe.json) isolates the cross-covariance derivative. The coarse mesh still incurs discretization error.
* [Original binary](baseline.json) produced two imported shells and 506 bad directed mesh edges for the circular sweep. Its sphere and torus STEP checks also failed. [Rerun](round2.json) produced one valid ring solid with one shell and zero bad directed edges. At 128 segments the ring volume error was 0.0803% and area error 0.0351%. The public circular sweep now builds an analytic torus. It rejects zero normals and radii outside 0 < profile radius < path radius. Profile and path segment inputs remain accepted. Capture resolution controls meshing.
* [Posed rings](sweep_ring.json) checked eight parameters, three axes, ten moment outputs, three frozen steps and two steps each for rebuild and OCCT. All 720 frozen, 480 rebuilt and 480 OCCT comparisons passed, as did STEP and four rejection checks. The periodic seam sample follows the other surface samples. Frozen steps are smaller because 12 mm times 0.0001 exceeds the 0.001 mm vertex matching radius. The comparisons cover integral observables. They do not prove pointwise equality of every normal or vertex under a free rotation around the ring axis.

## Coverage and outstanding failures

[Initial survey](initial-operations.json) exercised one program per DAG variant in an exploratory intermediate build, hash recorded in JSON. That intermediate source was not committed. Treat it as a diagnostic. The command below reproduces the same inputs on the recorded revision. [Round two](round2.json) repeated 26 programs, excluding the expensive helix. All 26 STEP comparisons passed. 22 programs passed every gate. The 128-segment sphere missed the 0.1% mesh volume threshold at 0.10036%. Cone, Revolve and Scale lost frozen correspondence at the larger probe. Their fresh and OCCT comparisons passed. The initial helix had 12,480 bad directed edges and a 0.703% volume deficit against the smooth OCCT sweep. This remains a separate issue.

The survey measures volume, area, centroid and central second moments, checks validity and shell and solid counts after STEP import, and requires each directed mesh edge and its reverse exactly once. It varies one parameter per program. The JSON lists the exact thresholds, observable scales, steps, exceptions and failing indices. A passing row cannot establish correctness for all sketches, intersections, parameter combinations or topology changes.

## Reproduce in PowerShell from the CAD root

Use the supplied `89313c1d` package for the baseline. The checks return nonzero on known failures and save JSON before exiting. Run commands individually. The two geometry modules redirect output to scratch to preserve the original evidence.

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
& $python -B -u validation/occt_inner/operations.py target/occt_inner/baseline.json Sphere Torus SweepCircle
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg5/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg5/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg5/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg5).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/sweep_ring.py
@'
import sys
sys.path.insert(0,'validation/occt_inner')
from models import SCRATCH
import geometry, probe
geometry.OUT = probe.OUT = SCRATCH
geometry.main()
probe.main()
'@ | & $python -B -u -
& $python -B -u scripts/validate_revolved_solids.py target/occt_inner/revol.json
& $python -B -u validation/occt_inner/operations.py target/occt_inner/round2.json Cube Cylinder Sphere Cone Torus Wedge Prism Extrude Revolve Loft SweepCircle Union Difference Intersection Fillet Chamfer Shell ShellOpen Translate Rotate Scale Mirror EdgeBlend LinearPattern CircularPattern RotateAxis
cargo test --locked --offline --release -p vcad-kernel-tessellate full_torus_has_no_pinned_seam_sample
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py
# All 27 inputs, including the original helix settings
& $python -B -u validation/occt_inner/operations.py target/occt_inner/survey-replay.json
```

The focused Rust seam test and 28 Python regression tests passed. The initial survey and the rerun use separate output files.
