# OpenCASCADE validation and inverse recovery

Start with the [current CPU checks](../kernel-status.md), then see [moving revolutions and shallow cones](fixtures/turn264.md) and [mesh closure in moving frames](fixtures/seam262.md). The studies below use different pinned builds.

The [CPU package and bracket checks](fixtures/projection257.md) cover STEP imports, 172 derivative comparisons and 112 recovery fits. The shared projection resolves the [earlier remeshing discrepancy](fixtures/renderer255.md) at all recorded steps. Other reports cover [all 27 public operations from two starts](fixtures/operation_repeat253.md), [four-parameter attachment recovery](fixtures/attachment_moments.md), [conical cuts under adaptive tolerances](fixtures/adaptive_cone.md) and [adaptive primitives](fixtures/adaptive_primitives.md).

## Recovering extrusion dimensions from OCCT measurements

[Composed pose checks](pose/README.md) cover moving seams, cap centers, transformed lofts and helices, and 400 mass-property derivatives against OCCT.

The results below are the original extrusion baseline. Later rounds cover [periodic STEP and rim derivatives](rims/README.md), [moving cone and cylinder rows](rulings/README.md), [loft recovery and the initial 27-operation survey](ruled/README.md), and [helical spline sweeps, recovery and the passing 27-operation survey](helix/README.md).

**Both bounded least-squares methods recovered all 24 starts.** The dcad fit had a maximum parameter error of 0.0018513 mm at 96 segments. The non-differentiable CadQuery baseline stayed below 2e−9 mm or degrees. Native TrustRegionAdam passed 15 of 24 starts at 600 steps. All nine misses passed when rerun from the original starts with a 4,000-step cap.

[Geometry and derivative report](geometry.md) covers the independent construction paths, STEP imports, two-way boundary samples and a rounded-corner derivative discrepancy. All tests used CPU float64 and the supplied dcad build for `89313c1d`. The scope is noiseless mass properties with a known feature family and fixed topology. Photographic recovery, global uniqueness, timing and cross-topology optimization are outside this experiment.

## Reproduce

From the CAD checkout in PowerShell, using the installed package and interpreter described in [the environment notes](geometry.md#reproduce-on-cpu), run the following commands. They regenerate all four JSON files here. STEP and progress files stay in `target/occt_inner`. To repeat only the fits, leave the geometry and probe files in place and run the last three Python commands with the same environment.

```powershell
$env:PYTHONPATH = (Resolve-Path .\target\layer\pkg).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/geometry.py
& $python -B -u validation/occt_inner/probe.py
& $python -B -u validation/occt_inner/recovery.py
& $python -B -u validation/occt_inner/longer.py
& $python -B -u validation/occt_inner/verify.py
```

[Verification](../../../validation/occt_inner/verify.py) checks report consistency and coverage, recomputes pass counts and fit errors, and cross-checks OCCT volumes and finite differences against analytic volumes and derivatives. A zero exit confirms consistency. The printed scientific misses are part of the result. Each JSON file includes dependency versions and dcad file hashes.

The two CPU runs produced byte-identical fit reports. To check repeatability locally, run this block after the first pass. Compare the printed SHA-256 hashes in pairs. Git checkout line-ending conversion can affect hashes, so compare freshly generated files.

```powershell
$files = 'docs/results/occt_inner/recovery.json','docs/results/occt_inner/longer.json'
Get-FileHash -LiteralPath $files
& $python -B -u validation/occt_inner/recovery.py
& $python -B -u validation/occt_inner/longer.py
Get-FileHash -LiteralPath $files
```

## What the optimizer sees

[The fixtures](../../../validation/occt_inner/models.py) define four domains, two targets per domain and fixed feature dimensions. The target solid is generated independently in CadQuery. OCCT provides ten observations at unit density. These are volume, centroid XYZ, and covariance XX, XY, XZ, YY, YZ and ZZ derived from central inertia. dcad predictions integrate the equivalent quantities on the signed mesh. Residuals use one fixed scale per quantity across all families and runs, namely 10,000 mm³, 10 mm and 100 mm².

[The solver](../../../validation/occt_inner/recovery.py) receives a case, program, start, observation vector, method and budget. It has no target parameter input, reference geometry handle, target-based normalization or prior loss. The program defaults use domain midpoints. Every start is the lower bound plus a fixed fraction of the full interval. The same three fraction vectors apply to every target, omitting the final component for four-parameter models.

| Start | Fractions in parameter order |
|---|---|
| 0 | 0.18, 0.75, 0.30, 0.80, 0.20 |
| 1 | 0.84, 0.26, 0.78, 0.15, 0.70 |
| 2 | 0.55, 0.55, 0.55, 0.55, 0.55 |

For example, `window_1` start 0 begins at (38.84, 16.75, 8.1, 24°, −9) with a target of (43, 9, 14, −17°, 8). The Y rotation starts 41° away. Its fitted slot width still overshoots by 4.115 mm after the short Adam run. The longer run finishes with a maximum parameter error below 1e−5.

Both least-squares fits use SciPy trust-region reflective optimization with the same bounds, tolerances of 1e−12 and a cap of 100 function evaluations as counted by SciPy. `occt` uses the three-point numerical Jacobian on fresh OCCT solids. `dcad96` and `dcad384` use reverse-mode autograd for all ten rows, with the requested circle segment count. `adam96` uses dcad TrustRegionAdam at learning rate 0.25 with topology changes disabled, minimizing summed squared scaled residuals with a loss threshold of 1e−14. It returns the best evaluated state. The solver stopping rules and iteration costs differ.

## Independent scoring

We compare the fitted parameters with the withheld dimensions and rebuild each estimate in OCCT to score physical error. All four limits must pass. The parameter limit applies separately to each length in mm and angle in degrees. Center error uses Euclidean distance, covariance uses maximum component error. The table gives maxima over each row, which can come from different runs.

| Method | Pass | Parameter mm or ° | Volume relative | Center mm | Covariance mm² |
|---|---:|---:|---:|---:|---:|
| OCCT finite differences | 24/24 | 1.84e−9 | 6.80e−13 | 8.35e−11 | 8.26e−10 |
| dcad 96 least squares | 24/24 | 0.0018513 | 3.74e−5 | 0.0009734 | 0.01582 |
| dcad 384 least squares, round only | 6/6 | 0.0002604 | 5.26e−6 | 0.0001369 | 0.002225 |
| Adam 96, 600 steps | 15/24 | 4.115 | 0.001484 | 0.1034 | 3.240 |
| Adam 96, 4,000 steps, previous misses only | 9/9 | 0.001198 | 3.74e−5 | 0.0007663 | 0.007750 |
| Limit | | 0.01 | 1e−4 | 0.005 | 0.05 |

The largest dcad least-squares errors were on rounded plates. At 96 segments all three starts for `round_0` overshoot width by about 0.001851 mm. At 384 the overshoot falls to 0.0002604 mm. For the other three families, the worst dcad least-squares parameter error was below 2e−9. This pattern is consistent with a tessellation-dependent bias. The experiment does not separate the contributions of forward approximation and derivative error.

## Every short Adam miss

[The follow-up](../../../validation/occt_inner/longer.py) reruns all failures from scratch with only the step cap changed. Selection uses the original score. The longer group is conditional and must be read separately. Steps are total iterations executed, not the first iteration at which the external score passed.

| Target | Start | Worst parameter error at 600 | Longer run steps | Worst error after rerun |
|---|---:|---:|---:|---:|
| window_0 | 0 | 0.0730 | 1,129 | 1.13e−5 |
| window_0 | 1 | 3.5881 | 2,217 | 1.09e−5 |
| window_0 | 2 | 0.0131 | 889 | 1.09e−5 |
| window_1 | 0 | 4.1150 | 1,856 | 9.57e−6 |
| window_1 | 1 | 0.6258 | 1,676 | 9.59e−6 |
| window_1 | 2 | 0.0678 | 1,046 | 9.52e−6 |
| triangle_0 | 1 | 0.2032 | 1,290 | 1.34e−5 |
| triangle_1 | 1 | 0.1016 | 1,717 | 1.40e−5 |
| round_1 | 1 | 0.1048 | 4,000 | 0.001198 |

[recovery.json](recovery.json) contains all 78 initial fits, including starts, observations, bounds, signed parameter errors and OCCT estimates. [longer.json](longer.json) contains the nine follow-ups keyed by target and start. Least-squares traces store callback parameter vectors. Adam traces store step, loss, gradient norm, backtracks and parameters every 50 iterations and at the last recorded step.
