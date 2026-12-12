# Round 31 · Closing dense caps and correcting numerical seed spacing

[Round 30](resolution.md) fixed explicit requests through 512 on the tested profiles. Two problems remained on kernel `a98a4ba3997d7877d49d9c07deeff39e07aadeb2`. Over-budget requests could separate circular caps from the walls, and floating-point rounding of a numerical probe could produce incorrect gradients. Both now pass the same tests on the kernel committed here.

## Circular caps

The degenerate planar cap builder now uses the same circular resolution policy as curved walls for the outer rim and each circular hole. For requests above 512, the tested cylinders, frusta and annuli all use 512 on both sides. The [before](caps30.json) and [after](caps31.json) tests measure signed volume, surface area, center, covariance, minimum triangle area, directed-edge pairing and the derivative of volume. The analytic gradient includes the regular polygon area factor for the effective count.

| Solid | Bad directed edge keys at 513 before | At 768 before | After, both | Worst absolute derivative error vs polygon after (mm²) |
|---|---:|---:|---:|---:|
| Cylinder | 2,002 | 2,560 | 0 | 4.89e−12 |
| Frustum | 2,006 | 2,560 | 0 | 7.40e−11 |
| Revolved annulus | 4,020 | 5,120 | 0 | 5.23e−12 |

All twelve cases including 384 and 512 controls passed. Relative volume error versus OCCT stayed below 4.47e−5.

[Separate derivative checks](dense_fd31.json) exercise 384, 513 and 768. The two observables are volume and the integral of n_z² over the surface. The latter uses mesh triangle area and the mean squared axial component of the three split normals. For a cone the carrier normals change with the radius and contribute to the derivative. The polygon reference uses polygonal frustum slant height, regular cap areas and the analytic carrier normals. In OCCT, n_z is constant on each tested face, so one evaluation per face suffices. Fresh differences rebuild both topology and mesh, and recompute each integral using the new faces. Twelve of 36 perturbed meshes changed face indices. Frozen differences use captured connectivity. At the base point, polygon and native integrals agree to 4.55e−13 mm³ and 5.69e−14 mm².

Maximum relative derivative errors over the nine cases and steps 1e−4 and 5e−5 mm follow.

| Central differences | Volume | Normal-weighted area |
|---|---:|---:|
| Rebuilt | 3.63e−11 | 4.12e−11 |
| Frozen | 1.34e−11 | 6.75e−11 |
| Polygon formula | 1.34e−11 | 7.62e−11 |
| OCCT solid | 4.47e−5 | 5.00e−5 |

## Numerical probes

The parameter sampler now computes the two actual floating-point endpoints first. It divides surface changes by the represented span hi − lo. The standalone synthesis path, local feature probes and whole-program fallback all use this rule. A nonfinite span or a missing side raises `DiffError::InvalidProbe`. Downstream Rust exhaustive matches on the public error enum may need a case for this variant. Callers supplying prebuilt solids to `synthesize_from_builds` still supply their own half-width.

The [earlier](span30.json) and [new](span31.json) runs use independent planar integrals for the exact height derivative of the same inscribed mesh. At heights of 18 and 32 mm, all ten representable stencils (1e−4 through 1e−12 mm) now agree within 4.55e−12 mm² absolute. Both collapsed stencils (1e−20 mm) now report the bad step. The [resolution sweep](resolution31.json) also passes the original 1e−7 mm² threshold on all 14 rows. This removes one source of error. Numerical synthesis is still subject to cancellation in downstream geometry, matching tolerances and changes of topology.

## Recovery, transforms and integration

The full release run passed 996 Rust tests with four ignored by default. All 28 selected Python tests and 27 operation examples passed.

- [Six-arc cases](arc31.json) and [pose and normal probes](fields31.json) repeat [round 29](arc_blends.md). The three filleted STEP imports have maximum sampled shell distance 3.14e−14 mm. Maximum projected derivative differences are 4.87e−9 for positions and 5.29e−10 for normals. The unrounded control still requires finer tessellation than 128 for its 0.05 mm² covariance target.
- [Fit traces](arc_fit31.json) repeat the two-start volume and area experiment. Both independent starts reach (18.600506, 3.397889) mm. The 128-segment fit retains mesh bias. Both predictions and edits pass STEP validation. The withheld dimensions only generate measurements and score the completed fits.
- [Ruling probes](cone31.json) repeat all twelve cone and cylinder checks. For radii 32 and 33 and height 97, the 64-segment, two-layer mean-radius gradient is (0.49484536082459, 0.49484536082489, −1.50e−15) versus (96/194, 96/194, 0).
- [Loft replay](loft31.json) passes the squared-position objective at 16 and 32 profile vertices in both float32 and float64. The updated ruled representation has 20,160 mesh vertices for 32-point profiles, so this sum differs from the historical 160-landmark sum.
- [Original landmarks](landmark31.json) repeat the [independent analytic and OCCT comparison](../ruled/README.md) on this build. At the 160 authored vertices the sum-of-squares gradient is (27018.23999131, 7190.17574024, 125915.62751949), versus (27018.24, 7190.175744, 125915.62752) analytically. Both loft sizes passed volume, STEP and finite difference checks.
- The [suite](suite31.json) checks the binary hash and expected row count for every new JSON file, plus the 27-operation survey. The tested CPU extension SHA-256 is `58e94172e231b9f14e437acb58615d38efea09a6277aa1a4899f63811b3ed438`. The survey is one example per public DAG operation and leaves many combinations untested.

## Reproduction

Run at the CAD root in PowerShell with the adjacent Python environment and cached Rust dependencies. The first PYTHONPATH line reflects the local build environment and may be omitted when no previous package exists. All Python tests explicitly load pkg31. The compiled extension is local and excluded from version control. [The previous report](resolution.md) includes the baseline commands.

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
New-Item -ItemType Directory -Force target/occt_inner/pkg31/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg31/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg31/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg31).Path
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc31.json
& $python -B -u validation/occt_inner/resolution.py docs/results/occt_inner/fixtures/resolution31.json
& $python -B -u validation/occt_inner/probe_span.py docs/results/occt_inner/fixtures/span31.json
& $python -B -u validation/occt_inner/dense_caps.py docs/results/occt_inner/fixtures/caps31.json
& $python -B -u validation/occt_inner/dense_fd.py docs/results/occt_inner/fixtures/dense_fd31.json
& $python -B -u validation/occt_inner/loft_objective.py docs/results/occt_inner/fixtures/loft31.json
& $python -B -u -c "import sys; sys.path.insert(0,'validation/occt_inner'); import loft; loft.SCRATCH=loft.SCRATCH/'landmark31'; loft.main()"
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
Copy-Item target/occt_inner/landmark31/loft.json docs/results/occt_inner/fixtures/landmark31.json
& $python -B -u validation/occt_inner/rulings.py docs/results/occt_inner/fixtures/cone31.json
& $python -B -u validation/occt_inner/arc_fit.py docs/results/occt_inner/fixtures/arc_fit31.json
& $python -B -u validation/occt_inner/arc_material.py docs/results/occt_inner/fixtures/fields31.json
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust31.log
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest31.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix31.json --frozen-steps 1e-5 5e-6
& $python -B validation/occt_inner/fixture_summary.py 31 docs/results/occt_inner/fixtures/suite31.json
```
