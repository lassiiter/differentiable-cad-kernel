# All-edge fillet API agreement, round 41

On the [previous plate](bore_dispatch40.json) only `.fillet(r)` succeeded. Both selector-free equivalents reached the old inner-loop guard before the through-hole builder. A single constant circular section with an all-edge query now delegates to the whole-solid fillet checks. Other section types retain their previous restrictions. The new Rust test compares reported counts, volume and refusal diagnostics and checks that a chamfer and intermediate section still decline on this plate.

The [plate replay](bore_dispatch41.json) and [five-family comparison](bore_all41.json) cover `.fillet(r)`, `.fillet_edges(r)` and `.edge_blend(r)` without an edge selector. At 128 segments all 15 combinations passed native mesh and independent OCCT comparisons, including STEP import, bidirectional boundary samples and entity tolerances. Maximum relative STEP volume error was 4.26e−16. For each family the three evaluations produced identical volume, area and center coordinates and identical 5 × 5 Jacobians with respect to height, blend radius, bore radius, x and y.

[Clearance checks](bore_clearance41.json) compare straight and circular outer walls, two adjacent bores and the two caps. A 1.5 mm blend requires a gap above 3.000001 mm including the 1e−6 mm construction margin. All four cases succeeded at 3.1 mm. Both mesh and STEP paths rejected the eight contact and overlap cases at 3.0 or 2.9 mm and named the limiting gap. OCCT produced no valid single-shell reference in those eight cases. Unrecognized holes retain a generic refusal that makes no assumption about whether the hole came from a sketch or boolean.

The [regression suite](suite41.json) used CPU extension SHA-256 `feee46d499e2808a56257cdf8524272f288d461f96160ddd4f8145b03a50b6c1`. Rust release tests passed 1,002 with four ignored by default. All 28 selected Python tests and the 27-operation survey passed. Replays of the [integral derivatives](bore_grad41.json), [bore fields](bore_fields41.json), [corner directions](bore_corners41.json) and [recovery from two starts](bore_fit41.json) also passed. The maximum scaled discrepancy against OCCT finite differences was 0.001454 and the maximum absolute parameter recovery error was 0.001662 mm. See [the original measurements and scales](bores.md).

## Outstanding cases

A separate [scope probe](bore_scope41.json) uses a 48 × 32 × 12 mm plate and compares raw stock and three routes to a 1 mm fillet. All five unfilleted controls pass. OCCT made valid filleted references for each case. The native sketch circle passes all three routes. The through-hole formed by subtracting an overshooting cylinder, blind hole, counterbore and rectangular sketch hole all return inner-loop errors for mesh and STEP through all three routes. In particular the first two routes to the same input solid, a sketch circle and a subtracted cylinder, have identical OCCT reference volume 17828.81421 mm³ before blending and 17739.79053 mm³ after. The native discrepancy remains open on this revision.

## Replay on CPU

Use PowerShell at the CAD root with the adjacent Python environment and cached Rust dependencies. The first PYTHONPATH is the existing build environment and can be omitted if absent. The scripts load the new package explicitly. For the [previous API failure](bore_dispatch40.json) use the round 40 commands in [the through-hole report](bores.md#replay-from-powershell) on `db0c096e437a3e08013ccdce5b4c8d28f7f190cc`.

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
New-Item -ItemType Directory -Force target/occt_inner/pkg41/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg41/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg41/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg41).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust41.log
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
$env:RAYON_NUM_THREADS = '2'
& $python -B -u validation/occt_inner/bore_dispatch.py docs/results/occt_inner/fixtures/bore_dispatch41.json
& $python -B -u validation/occt_inner/bore_dispatch.py docs/results/occt_inner/fixtures/bore_all41.json --all
& $python -B -u validation/occt_inner/bore_clearance.py docs/results/occt_inner/fixtures/bore_clearance41.json
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest41.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix41.json --frozen-steps 1e-5 5e-6
& $python -B -u validation/occt_inner/bore_grad.py docs/results/occt_inner/fixtures/bore_grad41.json 128
& $python -B -u validation/occt_inner/bore_fields.py docs/results/occt_inner/fixtures/bore_fields41.json
& $python -B -u validation/occt_inner/bore_corners.py docs/results/occt_inner/fixtures/bore_corners41.json
& $python -B -u validation/occt_inner/bore_fit.py docs/results/occt_inner/fixtures/bore_fit41.json 128
& $python -B validation/occt_inner/bore_routes_summary.py docs/results/occt_inner/fixtures/suite41.json
```

Run the scope probe separately. A nonzero exit preserves the named unsupported cases.

```powershell
& $python -B -u validation/occt_inner/bore_scope.py docs/results/occt_inner/fixtures/bore_scope41.json
```
