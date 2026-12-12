# Replaying ignored Rust cases against OpenCASCADE

[Distant mass properties](far_mass.md) checks volume, inertia and derivatives under large translations, plus the four excluded Rust tests.

[Opening recovery from mass properties](bore_fit.md) compares mesh derivatives, direct surface integration, OCCT and a single STEP correction across clean and noisy fits.

[STEP trim curves](bore_step.md) fixes the large opening volume miss and checks both parameter curves after OCCT readback.

[Planar cap connectivity](bore_cap.md) checks eight corner transitions, normal motion and the earlier build's regression suite.

[Moving roof grids](bore_motion.md) resolves the three roof transitions and isolates a separate flat-cap transition near a corner.

[Round through cuts](bore.md) compares polynomial roof intersections with OCCT and disk integrals, including three changes in mesh connectivity.

[Matched extrusion profiles](paired.md) checks shared rim refinement, sliding inside fixed planes and six rerun inverse fits.

[Elliptical extrusion recovery](periodic_fit.md) fits six dimensions and placement parameters, checks recovered STEP shells and compares three OCCT integration methods.

[Periodic rims](periodic.md) checks eight STEP imports, mesh convergence and two orders of affine motion against OpenCASCADE.

[Mesh stability and recovery](opening.md) tests fresh rebuilds across moving openings, locates grid changes and fits five dimensions from clean and noisy OCCT mass properties.

[Rectangular through-cuts](roof.md) compares native spline intersections with OpenCASCADE and checks first and second derivatives for moving openings.

[Shared spline trims](trim.md) checks STEP edge and volume preservation after cuts, repeated exports, pose changes and metre scaling.

[Local spline refinement](local.md) revisits the two 0.0001 mm misses, compares remeshing with frozen derivatives and tests recovery from volume and height.

[Adaptive spline meshes](adaptive.md) checks edge deviations, seam closure, motion and the automatic refinement limit against OCCT.

[Rational patch derivatives](rational_motion.md) covers weight motion, volume and area derivatives, and noisy recovery with independent OCCT fits.

[Rational evaluation](rational.md) compares curve tangents, knot insertion, surface partials and weight scaling with OCCT.

[Moving knots](knot.md) covers automatic knot derivatives and recovery of three parameters from OCCT ray measurements.

[Moving spline intersections](patch.md) checks acceleration against OCCT and recovers two hidden control heights from volume and first moment.

[Angular acceleration](angular.md) covers moving trims, rotating fillets, sweep and orientation recovery, and OCCT comparisons on eight solids.

[Rim motion and inverse fits](rim_motion.md) check moving seam derivatives, OCCT edge integrals and recovery of height and fillet radius.

[Rim-only fillets](rim.md) preserve sharp vertical edges and compare three STEP solids with OCCT and independent section integrals.

[Supplemental Rust checks](supplement.md) distinguish the original rim-only fillet defect from the whole-solid result and replay the flywheel and external STEP tests.

[Repeated cuts](recut.md) verify trimmed tools, normal and position derivatives, and recovery of seven dimensions from OCCT measurements.

[OCCT derivative accuracy](occt_accuracy.md) resolves the 181 reference misses and checks 36 shapes at four step pairs.

[Transverse cuts](transverse.md) extend the section tests to tilted stock, two independent slopes and the zero-tilt derivative limit.

[Parallel cuts through ruled spline walls](prism.md) cover bores, bosses, disconnected results, island winding and finite-difference accuracy.

[Renderer integration checks](integration119.md) put six reported failures on a single pinned CPU build and recover the original loft objective.

The [oblique extrusion study](oblique.md) covers [ruled circular walls](oblique_fix.md), [stationary shear and moving sketch frames](stationary.md), and [copied panels in arrays and cavities](panel_array.md).

The [boss array study](raised.md) covers hollow rings, the [trimmed sketch derivative fix](raised_fix.md) and [annular cap recovery](annulus_fix.md) from independent OCCT measurements.

The [post on an arc-sided extrusion](crest.md) and [variable arc sweep](arc_span.md) reports cover STEP validity, vertex and normal derivatives and recovery from independent measurements. The [annular sector cuts](sector_bridge.md) compare through and blind bores that cross both rims.

[Circular through-hole fillets](bores.md) cover clearance, material motion and recovery from five measurements.

See [major circular segments and split seams](chord.md) for moving angular limits, STEP tolerances and a sampling transition.

Later rounds cover [reentrant arc fillets](arc_blends.md), [dense cap and gradient fixes](probe_and_caps.md), and [convex profiles with mixed lines and arcs](mixed.md).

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

## Flywheel design check

[Measurements, printed history and binary hashes](flywheel22.json) for kernel 1bcd71fd. The ignored M3 L-BFGS integration test ran explicitly on CPU. It stopped at iteration 75 (StepConverged) in 174.17 s. Starting from radii (3, 2.5) mm, it printed (12, 4.9586) mm. The objective uses a scalar target inertia from (8, 5) and a mass reference from the start. This tests design optimization. The solver does not fit those two target radii.

For a unit density radius 40 mm disc of thickness 10 mm, write x = bore radius squared, y = satellite radius squared. Four satellite holes sit on pitch radius 25 mm. The smooth independent model gives

- m = 10π (1600 − x − 4y)
- I = 5π (40⁴ − x² − 4y² − 8·625y)
- J = m/m_start + 100 (I/I_target − 1)²

At fixed I, dy/dx = −x/[4(y+625)], hence dm/dx = −10π[1−x/(y+625)] < 0 throughout x ∈ [4,144], y ∈ [4,64]. Increasing x lowers J until x = 144 or y = 4. Along y = 4, I remains above target even at x = 144, so increasing x still lowers J. At x = 144, J decreases until I reaches target and is strictly convex in y thereafter with positive derivative at y = 64. The unique minimum has radii (12, 4.95852288) mm. The printed mesh solution differs by 0.00007712 mm in satellite radius including rounding, with smooth mass down 13.305% and inertia 0.597% below target. Mesh and smooth references use their own respective mass and inertia evaluations.

A separate double precision dcad program at both printed endpoints produced valid single-solid STEP imports. Relative volume and area errors against CadQuery stayed below 3e-16. For both radii and both mass properties, maximum relative autograd differences were 9e-9 vs fresh central differences, 3.1e-8 vs frozen differences and 8.84e-4 vs OCCT differences (upper bounds, h = 1e-4 and 5e-5 mm). The latter comparison includes tessellation error. Only the printed trajectory and endpoints are available from the Rust test.

Run each PowerShell block from the root in a fresh shell. Use the test executable named by Cargo if its suffix differs.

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
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg22/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg22/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg22/dcad/_dcad.pyd
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust22.log
$env:CUDA_VISIBLE_DEVICES='-1'
$env:RAYON_NUM_THREADS='2'
$fly = '.\target\occt_inner\cargo\release\deps\m3_flywheel_optimize-f827453993639544.exe'
Get-FileHash $fly -Algorithm SHA256 | Select-Object Hash | ConvertTo-Json | Set-Content -Encoding utf8 target/occt_inner/fly22hash.json
& $fly --ignored flywheel_hits_target_inertia_with_less_mass --nocapture *> target/occt_inner/fly22.log
$code=$LASTEXITCODE
Get-Content target/occt_inner/fly22.log -Tail 15
exit $code
```

```powershell
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg22).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/flywheel.py docs/results/occt_inner/fixtures/flywheel22.json
```

## Six-arc profile and inward corners

**Update** — [Rounds 26–29](arc_blends.md) restore the all-edge fillet for the corrected profile and validate its gradients and parameter recovery. The findings below describe the earlier kernels through 403cf6e7.

[Before](arc24.json) uses kernel 018be8f5. [After](arc25.json) uses the kernel introduced with this report. The historical test uses six circular arcs with endpoint radii differing by 0.87 to 11.15 mm. No circle about each specified center can satisfy those endpoints. Both ignored diagnostics exited successfully on the earlier source despite 265 boundary edges and 15 non-manifold edges. The raw Rust diagnostic and Python measurements have different tessellations. Triangle counts in the curved builder also vary across runs.

The sketch constructor now checks the difference against its 1e−6 mm linear tolerance. Both mesh and STEP requests for the original profile report the first offending arc and its radii. The corrected **test fixture** projects each center onto the chord's perpendicular bisector. Production leaves user-supplied centers unchanged. The original malformed rows use the corrected reference only for context. Their success criterion is rejection.

The corrected 18 mm extrusion passed OCCT STEP and mesh checks at 384 segments and passed both finite difference scales for the height derivative of volume. The 128-segment mesh exceeded the covariance tolerance. The [suite](suite25.json) includes the raw candidate diagnostic, the separate public API test, 991 Rust tests passed with four ignored by default, 28 Python passes and the 27-operation survey. The survey's fillet program is a box, a different case.

**Round 25 still declined the 4 mm fillet on the corrected sketch.** Previously, OCCT read 13 shells from the STEP result. Both native meshes had over 1,000 bad directed edges and zero-area triangles. Signed integration on this open mesh does not measure solid volume. The public builder declined the cracked curved blend. Lenient mode explicitly reported the decline and returned the input. The raw patch test and diagnostic inspect the attempted geometry directly to keep this failure visible. Public rejection protected downstream users and was scored as a failed geometry comparison.

### Independent reference for a repair

[Section integrals and OCCT results](arc_sections25.json) cover (height, radius) = (18, 4), (14, 2), (26, 5) mm. The turns at all six original junctions are negative. A circle of radius r tangent externally to two neighboring circular walls has its center at the nearby intersection of their radius-plus-r offsets. The middle section alternates trimmed original arcs and short clockwise connecting arcs. Let A and L be its area from Green's theorem and perimeter. At inward offset t, the rounded section has area A − Lt + πt² and perimeter L − 2πt while the same arc order holds. End blends use t = r − √(r² − (r−z)²) for 0 ≤ z ≤ r, with z measured from the nearer cap. Integration gives

- V = hA − 2Lr²(1−π/4) + 2πr³(5/3−π/2)
- S = 2(A−Lr+πr²) + (h−2r)L + 2r[πL/2 − 2πr(π/2−1)]

Central values agree with OCCT to relative error below 5e−16 and the two numerical derivative stencils agree within 9e−11 (h and r, steps 0.001 and 0.0005 mm). These are two independent reference calculations. They establish no native fillet accuracy. At (18, 4) OCCT reports 24 torus, six cylindrical, six spline and two planar faces.

### Commands

Use the round 24 package from the [channel runs](../channels/README.md) and the validation scripts here with kernel 018be8f5 first. Then run the second block with the kernel from this commit. Use the CAD root in PowerShell.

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
cargo test --locked --offline --release -p vcad-kernel --lib diag_porkchop -- --ignored --nocapture --test-threads=1 *> target/occt_inner/pork24.log
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg24).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc24.json pork24.log
```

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
cargo test --locked --offline --release -p vcad-kernel --lib diag_porkchop -- --ignored --nocapture --test-threads=1 *> target/occt_inner/pork25.log
cargo build --locked --offline --release -p dcad-py --features extension-module
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
New-Item -ItemType Directory -Force target/occt_inner/pkg25/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg25/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg25/dcad/_dcad.pyd
cargo test --locked --offline --release --no-fail-fast *> target/occt_inner/rust25.log
cargo test --locked --offline --release -p vcad-kernel --lib arc_profile -- --nocapture *> target/occt_inner/arctest25.log
if ($LASTEXITCODE -ne 0) { Get-Content target/occt_inner/arctest25.log -Tail 20; exit 1 }
cargo run --locked --offline --release -p vcad-kernel --example porkchop_diag -- target/occt_inner/arc25 *> target/occt_inner/arcexample25.log
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg25).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc25.json pork25.log
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest25.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix25.json --frozen-steps 1e-5 5e-6
& $python -B -u validation/occt_inner/arc_sections.py docs/results/occt_inner/fixtures/arc_sections25.json
& $python -B validation/occt_inner/fixture_summary.py 25 docs/results/occt_inner/fixtures/suite25.json
```
