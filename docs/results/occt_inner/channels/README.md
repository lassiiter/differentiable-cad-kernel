# Fifteen sequential channel cuts against Manifold

The ignored actuator-shell support check reproduced a 0.0126 mm crack after six cuts. The full shell had a detached 0.922 mm³ component. This is the triangle-mesh CSG entry point, separate from differentiable B-rep booleans. It has no derivative claim.

## Where the error appeared

The [baseline](diag.json) uses `418b2195`. For each cut the harness saves the raw CSG result, the output of membrane stripping and watertightness repair, a local weld alone and the production result. Only the production result goes into the next cut. On cut three the raw mesh had 66 bad directed edges but matched all sampled columns. After global repair it had zero bad directed edges, a sampled discrepancy far from the cut and 1.238 mm³ of missing volume. A manifold check alone missed that loss.

[Welding alone](local.json) left 8 branching edges after 15 cuts. [Welding before the membrane pass](first.json) left 9. [Logs](runs.json) include the original failure. The local diagnostic paths deliberately run through defects. A volume computed on an open surface is diagnostic only. Manifold's component volumes in the JSON are a separate readback and can differ from direct signed tetrahedral integration on defective input.

## Round 21

A bounded repair retriangulated three-triangle fans sharing an overused edge after welding. The restored test requires a single manifold shell at every step and a final volume within ten parts per million of the independent reference. The [15-step replay](fixed.json) passed all original rays, including the support check. A [denser probe](dense.json) found two residual errors above 0.001 mm. The [regression suite](suite21.json) covers Rust, the rebuilt Python extension and 27 operation examples.

| Final result | Baseline | Round 21 |
|---|---:|---:|
| Connected components | 2 | 1 |
| Absolute volume difference from 13183.749285 mm³ | 19.95949 | 0.02291 |
| Dense rays with wrong crossing count | 322 | 0 |
| Rays with count mismatch or height error above 0.001 mm | 848 | 2 |
| Largest sampled distance to reference (mm) | 0.72353 | 0.0014053 |
| Largest sampled distance from reference (mm) | 2.67094 | 0.0012455 |

Manifold receives exactly the triangle vertices and indices of the 16 input operands promoted from f32 to f64. It independently computes every subtraction in order. No Rust intermediate feeds the reference. The original 396 columns include 375 distinct locations. The second pass uses 10,080 distinct vertical rays. VTK projects vertices, edge midpoints and triangle centroids onto the opposite triangle surface in both directions. These are samples, not a continuous error bound. Vertex links must form one oriented cycle per used vertex.

## Commands

Use the harness from the commit introducing this report with the baseline production code first, then with the same commit's kernel for round 21. Run from the CAD root in PowerShell. The first command for the ignored case uses the local binary name from a baseline release workspace test build. Keep the scratch directories from the preceding runs. Hashes refer to local builds before the commit, so the recorded HEAD is the parent. All operations are CPU only.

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
& .\target\occt_inner\cargo\release\deps\rana_60c_shell-bfb8d197c4d153cf.exe --ignored support_check_is_clean --nocapture *> target/occt_inner/rana20.log
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/channels.ps1 diag *> target/occt_inner/channelsdiag.log
$env:CHANNELS_LOCAL_ONLY='1'
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/channels.ps1 local *> target/occt_inner/channelslocal.log
$env:CHANNELS_LOCAL_ONLY=$null
$env:CHANNELS_LOCAL_FIRST='1'
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/channels.ps1 first *> target/occt_inner/channelsfirst.log
$env:CHANNELS_LOCAL_FIRST=$null
New-Item -ItemType Directory -Path docs/results/occt_inner/channels -Force | Out-Null
& $python -B -u validation/occt_inner/channels.py diag docs/results/occt_inner/channels/diag.json
& $python -B -u validation/occt_inner/channels.py local docs/results/occt_inner/channels/local.json
& $python -B -u validation/occt_inner/channels.py first docs/results/occt_inner/channels/first.json
# Round 21
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/channels.ps1 fixed *> target/occt_inner/channelsfixed.log
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg21/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg21/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg21/dcad/_dcad.pyd

$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg21).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest21.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust21.log
& $python -B -u validation/occt_inner/channels.py fixed docs/results/occt_inner/channels/fixed.json
& $python -B validation/occt_inner/channel_dense.py docs/results/occt_inner/channels/dense.json
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix21.json --frozen-steps 1e-5 5e-6
& $python -B validation/occt_inner/fixture_summary.py 21 docs/results/occt_inner/channels/suite21.json
$runs = foreach ($name in 'rana20','channelsdiag','channelslocal','channelsfirst','channelsfixed') { [PSCustomObject]@{ name=$name; log=(Get-Content "target/occt_inner/$name.log" -Raw) } }
$runs | ConvertTo-Json -Depth 4 | Set-Content -Encoding utf8 docs/results/occt_inner/channels/runs.json
```

## Round 22

The [stitching control](stitch.json) swept the distance for inserting a point on an edge and merging boundary endpoints on the original 360-facet tube. A local weld alone closed every stage at 0.0001, 0.0002 and 0.0005 mm. Both 0.00002 and 0.00005 mm left one intermediate defective. The smallest passing value is also the kernel's existing weld tolerance. The production implementation now tries that distance first. It checks the welded result, then retries on the original classified fragments at the wider tolerance if needed. This removes the custom fan replacement. The raw projection path keeps its original tolerance.

On the [360-facet baseline](weld.json) the final volume is 13183.749200 mm³, an absolute difference of 0.000085 mm³. All 15 stages remained single shells. [Dense validation](dense22.json) showed zero mismatched columns, 1.85e-6 mm maximum height error, no broken vertex links and a worst sampled surface distance of 4.87e-5 mm. The Rust volume gate tightens to one ppm. [Suite results](suite22.json) include overlapping, coplanar and empty box checks.

The resolution sweep changes only the facet count of the stock. It repeats every cut, tests the 396 columns, one connected shell, directed edges, vertex links and one ppm volume per stage, then checks the dense rays and surface distance at 0.001 mm on the final part.

| Tube facets | Stages passing | Dense ray mismatches | Max sampled surface distance (mm) |
|---|---:|---:|---:|
| [240](tube240.json) | 15 / 15 | 0 | 0.0000144 |
| [400](tube400.json) | 7 / 15 | 71 | 0.526051 |
| [720](tube720.json) | 15 / 15 | 0 | 0.0000485 |

The 400-facet run first deviates at the eighth tool, top-leg@60. The result is still topologically closed. Its sampled roof at 52.7 degrees and radius 34.5 mm is 0.272 mm too low. This is an open failure in this round.

Use the commit introducing round 22 (parent `f1b758ae`). Retain the baseline scratch files for the dense comparison. The diagnostic sweep uses a scratch copy of the CSG implementation at `418b2195` and should run separately after the fixture manifest exists.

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
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/channels.ps1 weld *> target/occt_inner/channelsweld.log
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg22/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg22/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg22/dcad/_dcad.pyd

$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg22).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest22.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust22.log
& $python -B -u validation/occt_inner/channels.py weld docs/results/occt_inner/channels/weld.json
& $python -B validation/occt_inner/channel_dense.py docs/results/occt_inner/channels/dense22.json weld
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix22.json --frozen-steps 1e-5 5e-6
foreach ($n in 400,240,720) {
    powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/channels.ps1 "tube$n" -TubeSegments $n *> "target/occt_inner/tube$n.log"
    if ($LASTEXITCODE -ne 0) { Get-Content "target/occt_inner/tube$n.log" -Tail 10; exit 1 }
    & $python -B validation/occt_inner/channel_sweep.py $n "docs/results/occt_inner/channels/tube$n.json"
    if ($LASTEXITCODE -ne 0) { exit 1 }
}
& $python -B validation/occt_inner/fixture_summary.py 22 docs/results/occt_inner/channels/suite22.json
pwsh -NoProfile -File validation/occt_inner/stitch_control.ps1
```
