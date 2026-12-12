# Replaying ignored Rust cases against OpenCASCADE

[Baseline measurements](before.json) and [Rust test logs](tests.json) use the production code at `0fee84aee81622b553854889b65d7464aeff9349`. The replay and restored tests are in the commit introducing this report. No production code changed in this first round.

| Fixture | Bad directed mesh edges | Triangles below 1e-10 mm² | STEP loop gaps | STEP edges used other than twice | Imported / expected solids |
|---|---:|---:|---:|---:|---:|
| Plate | 0 | 0 | 0 | 0 | 1 / 1 |
| Flush gear | 0 | 0 | 4 | 4 | 0 / 1 |
| Overhanging gear | 0 | 0 | 64 | 62 | 0 / 1 |
| Separated flange | 0 | 1 | 0 | 0 | 2 / 2 |
| Joined flange | 0 | 0 | 0 | 0 | 1 / 1 |

The plate test counted at least eight arcs. The writer now shares two closed edges between the cylindrical wall and the two planar holes. OCCT measured radius 8 mm on both rims, at (20,20,0) and (20,20,10) mm. All seven faces survived. Volume and area matched the independent cut at reported precision. The restored test checks closed edges, sharing, separate caps and the repeated seam.

The ignored flush gear mesh test passed 16 consecutive process runs and now runs by default. Neither gear imported as a solid, even though OCCT considered each shell valid. Mesh incidence cannot diagnose this loss. The original hub has its flange at z = −15 to −9 mm and hub at 0 to 30 mm. One cap triangle collapses after f32 rounding. The largest triangle is 373.53 mm² against the existing 100 mm² limit. Moving the flange to 0 to 6 mm and extending cutters through it gives a connected control with a 127.90 mm² maximum.

The replay uses ordinary Rust tessellation and STEP export. It bypasses Python dcad and exercises no gradients. CadQuery builds fresh CSG references independently. The STEP gate requires matching solid and shell counts, validity, no discontinuous loops or misused edges, relative volume and area errors below 1e-7, and box and sampled boundary errors below 1e-5 mm. Distance probes use vertices and edge midpoints, uniformly strided to at most 96 per direction, projected onto opposite shells. They cannot bound unsampled regions. Invalid counts skip the geometric gate. Mesh incidence uses actual indices and requires one traversal each way. Mesh errors include polygonal approximation.

## PowerShell reproduction from the CAD root

The original ignored binaries came from the release workspace test build with this environment. Use the original source for the ignored commands and the restored tests for the final command. Binary suffixes are local to this build. Use the verification scripts from this round for the baseline. Cargo uses an isolated scratch manifest copied from the workspace lock. Use a fresh round directory for each run.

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
cargo test --locked --offline --release --no-fail-fast
& .\target\occt_inner\cargo\release\deps\circle_reconstruction-26f200d5132a48ca.exe --ignored through_hole_reconstructs_full_circles --nocapture *> target/occt_inner/circle18.log
& .\target\occt_inner\cargo\release\deps\vcad_kernel-29f372cfa213fade.exe --ignored test_flanged_hub_mesh_validation --nocapture *> target/occt_inner/hub18.log
& .\target\occt_inner\cargo\release\deps\coplanar_boss_straddling_a_split-0b5a87870264a2d9.exe --ignored gear_teeth_are_manifold --nocapture *> target/occt_inner/gear18.log
$out = foreach ($i in 1..16) {
  $log = & .\target\occt_inner\cargo\release\deps\coplanar_boss_straddling_a_split-0b5a87870264a2d9.exe --ignored gear_teeth_are_manifold --nocapture 2>&1
  [PSCustomObject]@{run=$i; exit=$LASTEXITCODE; log=($log -join "`n")}
}
$out | ConvertTo-Json | Set-Content -Encoding utf8 target/occt_inner/gearrepeat18.json
$out | Group-Object exit | Select-Object Count,Name
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/fixtures.ps1 before *> target/occt_inner/fixture18.log; Get-Content target/occt_inner/fixture18.log -Tail 20
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg18).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
New-Item -ItemType Directory -Path docs/results/occt_inner/fixtures -Force | Out-Null
& $python -B validation/occt_inner/fixtures.py before docs/results/occt_inner/fixtures/before.json
cargo test --locked --offline --release -p vcad-kernel-step --test circle_reconstruction -p vcad-kernel-booleans --test coplanar_boss_straddling_a_split *> target/occt_inner/target19.log
$files = 'circle18','gear18','hub18','target19'
$runs = foreach ($name in $files) { [PSCustomObject]@{ case=$name; log=(Get-Content "target/occt_inner/$name.log" -Raw) } }
[PSCustomObject]@{ tests=$runs; repeats=(Get-Content target/occt_inner/gearrepeat18.json -Raw | ConvertFrom-Json) } | ConvertTo-Json -Depth 5 | Set-Content -Encoding utf8 docs/results/occt_inner/fixtures/tests.json
```

## Two gear fixes

The arc splitter used to link the first edge of the first polygon to the last edge of the second, bypassing the actual shared arc. Matching reversed vertex pairs across the split repaired every loop gap and all edge counts. [With that fix alone](twins.json), both imports became valid single solids, yet the flush gear still lost 0.01866 mm³. Boundary sampling alone missed this error.

At a cap junction, one rim segment may have no intermediate samples to fit a circle through. The writer now uses the actual plane and cylinder to reconstruct short arcs when the endpoints lie on their intersection. It leaves axial lines, ambiguous diameters and oblique cuts alone. [With both fixes](rims.json), all five STEP checks pass. The hub mesh defect remains visible in the separated case.

| Gear | Relative volume error after pairing | With rim fix | Relative area error with rim fix | Largest sampled boundary error (mm) |
|---|---:|---:|---:|---:|
| Flush | 2.43e-6 | 1.20e-14 | 2.33e-14 | 5.10e-13 |
| Overhanging | 2.43e-6 | 8.88e-16 | 2.55e-15 | 1.93e-14 |

The fixture hashes identify local builds on parent `6f925f0f` with the split change first, then the writer change. To reproduce the intermediate result use this commit's `split.rs` with the parent writer. For the remaining commands use both fixes. The [regression data](suite19.json) includes version and binary hashes, limits, raw observations and both step sizes for frozen, rebuilt and OCCT differences. The 27 single-operation probes cover one example per public node. They do not establish derivatives of the full gear.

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
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/fixtures.ps1 twins *> target/occt_inner/fixture19.log; Get-Content target/occt_inner/fixture19.log -Tail 20
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg18).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
New-Item -ItemType Directory -Path docs/results/occt_inner/fixtures -Force | Out-Null
& $python -B validation/occt_inner/fixtures.py twins docs/results/occt_inner/fixtures/twins.json
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/fixtures.ps1 rims *> target/occt_inner/fixture20.log; Get-Content target/occt_inner/fixture20.log -Tail 20
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg18).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
New-Item -ItemType Directory -Path docs/results/occt_inner/fixtures -Force | Out-Null
& $python -B validation/occt_inner/fixtures.py rims docs/results/occt_inner/fixtures/rims.json
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg19/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg19/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg19/dcad/_dcad.pyd

$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg19).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest19.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust19.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix19.json --frozen-steps 1e-5 5e-6
& $python -B validation/occt_inner/fixture_summary.py 19 docs/results/occt_inner/fixtures/suite19.json
```

## Multi-hole caps and the flanged hub

The original triangle has three identical x coordinates in f32. Removing it would leave an open seam. Both mesh paths now use interior Delaunay flips after ear clipping multiply perforated caps. The primary solid tessellator additionally subdivides large triangles at their centroids before welding and assigning face tags. This refinement uses a per-face area budget and up to three passes. It leaves shared edges untouched. Frozen capture keeps its original material nodes without those display centroids.

| Mesh at requested 32 segments | Triangles | Smallest (mm²) | Largest (mm²) | Bad directed edges | Relative volume error |
|---|---:|---:|---:|---:|---:|
| Separated, ordinary Rust | 6976 | 0.001371 | 58.44 | 0 | 3.59e-5 |
| Joined, ordinary Rust | 7450 | 0.001371 | 58.44 | 0 | 2.96e-5 |
| Joined, differentiable | 10818 | 0.001371 | 105.18 | 0 | 2.96e-5 |

The restored Rust test keeps its 100 mm² bound on the original stock mesh. It also checks boundary and overused edges, normals and tag counts. All 196 rays passed. The bound is specific to that fixture. [Stock results](caps.json) include all five successful STEP checks. [Test results](suite20.json) include the focused log, default workspace, Python tests and operation survey.

The [joined-hub probe](hub20.json) differentiates total signed volume and area with respect to six tied bolt radii and the flange height. Both sides of each 1e-4 and 5e-5 mm central difference had the same indices. Relative errors against fresh rebuilds stayed below 3.0e-10 and against reused captures below 1.9e-10. The smooth-solid gate uses 0.2% relative error. Each new OCCT reference is checked for validity and one solid.

| Derivative | Autograd | Analytic smooth solid | Relative error vs OCCT, worst of two steps |
|---|---:|---:|---:|
| Volume / bolt radius | −904.479272 | −904.778684 | 3.31e-4 |
| Volume / flange height | 2840.015646 | 2839.999759 | 5.60e-6 |
| Area / bolt radius | −75.317134 | −75.398224 | 1.08e-3 |
| Area / flange height | 276.447667 | 276.460154 | 4.52e-5 |

An additional [polygon calculation](hub_rings20.json) explains the residual. With fixed angular samples each ring area scales as radius squared and perimeter scales as radius. Each bolt removes a prism and two cap disks while adding its wall. Increasing flange height adds the perforated annular section and replaces shaft wall with outer and bolt walls. Summing those derivatives over the measured rings (141 vertices per bolt) predicts autograd within 2.1e-14 relative. This check uses captured sample angles and establishes consistency with the mesh. The analytic and OCCT references are independent.

Use the commit introducing this section (parent `989bc3a4`). Commands ran on CPU. The Rust workspace run and Python geometry probes overlapped.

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
cargo test --locked --offline --release -p vcad-kernel --lib test_flanged_hub_mesh_validation -- --nocapture *> target/occt_inner/hub20.log
powershell -NoProfile -ExecutionPolicy Bypass -File validation/occt_inner/fixtures.ps1 caps *> target/occt_inner/fixture21.log; Get-Content target/occt_inner/fixture21.log -Tail 20
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg18).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
New-Item -ItemType Directory -Path docs/results/occt_inner/fixtures -Force | Out-Null
& $python -B validation/occt_inner/fixtures.py caps docs/results/occt_inner/fixtures/caps.json
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg20/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg20/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg20/dcad/_dcad.pyd

$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg20).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest20.log
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust20.log
& $python -B -u validation/occt_inner/hub.py docs/results/occt_inner/fixtures/hub20.json
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix20.json --frozen-steps 1e-5 5e-6
& $python -B validation/occt_inner/hub_rings.py docs/results/occt_inner/fixtures/hub20.json docs/results/occt_inner/fixtures/hub_rings20.json
& $python -B validation/occt_inner/fixture_summary.py 20 docs/results/occt_inner/fixtures/suite20.json
```
