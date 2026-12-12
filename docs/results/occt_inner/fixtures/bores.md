# Blending and fitting plates with circular through-holes

[Round 41](bore_routes.md) resolves the all-edge API discrepancy recorded below and adds clearance diagnostics.

## Construction

[Round 38](bores38.json) rejected five valid CadQuery controls. The general blend rebuild loses inner loops. Round 39 adds a separate recognition path for straight, convex sketch extrusions with circular through-holes. It verifies the reversed cylindrical walls on both caps, checks axial side edges, counts the full angular turn and accounts for all wall faces. Each bore flares outward by the blend radius at each cap. Supporting lines and circular arcs of the outside profile must leave room for both offsets, and expanded circles must stay disjoint. Each wall and torus is built in half turns. The two cap faces share their inner loops with these rims.

The [12 clearance cases](bore_clearance40.json) exercise a flat side, curved side, another bore and the opposite axial fillet. Both systems made valid blends with 0.1 mm remaining. At contact and at 0.1 mm interference, dcad rejected all eight. OCCT failed to construct seven and the eighth failed the reference's valid single-solid check. The error in this trial still describes the generic inner-loop guard. Rust also covers reversed extrusion, two retained holes, paired edges, frozen closure and rejection of skew stock.

## Shape comparisons

[Round 39](bores39.json) and [round 40](bores40.json) use a 12 mm extrusion, 1.65 mm constant fillet and radius 4 mm bore centered at (−7, 2) mm. The second bore uses (11, −4) mm and radius 3.5 mm. The 48 × 32 mm plates have either sharp or 6 mm rounded sketch corners. The two disks have radius 20 mm, with the left half-disk cut at x = 3 mm and centered at (3, 0). CadQuery subtracts overshooting cylinders and fillets the resulting edges. Native inputs are direct sketch holes. Each STEP reimport had one valid solid and shell, with maximum entity tolerance 1e−7 mm.

| Round 40 | Bidirectional samples | Max distance (mm) |
|---|---:|---:|
| Rectangular plate | 411 | 4.53e−15 |
| Rounded plate | 475 | 5.03e−15 |
| Two bores | 486 | 4.53e−15 |
| Disk | 150 | 2.03e−14 |
| Half-disk | 243 | 1.14e−14 |

These 1,765 vertex and edge samples give no global distance bound. Maximum STEP errors were 4.26e−16 relative for volume, 4.45e−16 relative for surface area and 8.20e−15 mm for centroid distance. Native 128-segment meshes had paired directed edges, positive triangle areas and positive signed volume. Their corresponding maxima were 7.72e−5, 5.24e−5 and 0.000207 mm.

## Derivatives and failed probes

For bore radius b, fillet radius r and height h, set R = b+r and H = h−2r. The axial core removes a cylinder. Each flare has radius R−√(r²−z²) for 0 ≤ z ≤ r measured from the core end. Subtract πb²H + 2πR²r − π²Rr² + 4πr³/3 from the [outer volume](mixed.md#independent-parallel-body-integrals). The change in surface area is −2πR² + 2πbH + 2π²Rr − 4πr². The [first probe](bore_grad_initial39.json) missed a factor of two in the torus area. After correction the formulas agree with OCCT to 1.06e−14 scaled for values and 7.28e−10 for derivatives. Centroids of the symmetric outer shapes follow from the removed volumes. Only OCCT checks the half-disk centroid.

- [Round 39 integrals](bore_grad39.json) had two failures against fresh area derivatives. [Corner directions](bore_corners39.json) could not be matched one-to-one after changing radius. The corner mesher now samples trihedral spherical contacts on a common angular grid even when all three neighbors are cylinders. [Round 40](bore_corners40.json) matched every sampled direction at 32 and 128 segments within 3.10e−15.
- [Round 39 bore fields](bore_fields39.json) matched in position and normal values, but rotations had projected derivative discrepancies up to 0.129 for positions and 0.00932 for normals. A complete torus can change its angular reference independently of the shape. Two half-turn patches sharing two opposite meridians carry an observable seam. Round 40 recognizes this configuration, keeps material UV coordinates through welding and retains axial spin in the analytical and locally probed seeds.
- [Round 40 integrals](bore_grad40.json) check all five parameters and five outputs. Centered steps are 1e−4 and 5e−5 mm. Divide absolute discrepancies by the larger of the reference magnitude and the fixed floor (100 for volume, 10 for area, 0.1 for each centroid component). Maximum scaled differences were 1.08e−8 for fresh meshes, 9.81e−9 for the frozen plan and 0.001454 for both OCCT and the analytic formula. In 27 of 100 perturbations triangle indices changed. Integral comparisons do not require common indexing.
- For each of [rotation after blending](bore_fields40.json) and [rotation before blending](bore_before40.json), match 43,764 bore vertices and 53,220 split normals against a trigonometric grid, including both flares and the vertical walls. Rotations are 0°, 37°, −64°, 13° and −22° respectively about (1, −2, 3). Steps are 1e−5 and 5e−6 mm or degrees. Fresh evaluations rematch points one-to-one and check every incident normal. Maximum absolute derivative errors of random projections (seed 248) against analytic, fresh and frozen differences were 1.78e−9 for position and 3.40e−10 for normals. This probe covers only the bore.

## Recovery from integral measurements

[Recovery traces](bore_fit40.json) use a known rectangular family and fixed stock width and length. Generate OCCT volume, area and centroid xyz at the withheld (height, blend radius, bore radius, x, y) = (13.6, 2.15, 4.4, −6.3, 3.15) mm. Only measurements reach the solver. Centroid z directly constrains height by symmetry. This is a synthetic identifiability test. No photos are involved.

Both solvers use the same fixed scales, broad bounds and least-squares settings. Each native evaluation rebuilds at 128 segments and differentiates the five measurements. The OCCT comparator uses three-point differences. Counts include every probe. Times are observations on a shared CPU.

| Start (mm) | Native calls | OCCT calls | Seconds native / OCCT |
|---|---:|---:|---:|
| 10, 1, 2.8, 5, −3 | 12 | 132 | 10.87 / 10.03 |
| 16.2, 2.65, 4.9, −10, 4.6 | 8 | 88 | 6.57 / 5.74 |

Both native starts reached (13.600000, 2.149150, 4.399385, −6.301661, 3.150831) mm. The largest error was 0.001662 mm or less. OCCT recovered all parameters within 2.81e−10 mm. Both fitted native solids and both edits, multiplying the five dimensions by (0.85, 1.2, 0.9, −0.8, −1.1), passed mesh, STEP and boundary comparisons.

## Regression scope

The [suite](suite40.json) covers 1,001 passing Rust release tests with four ignored by default, 28 selected Python tests, the 27-operation survey and prior arc, lens, pose and sampling-transition checks. The primary route in this round is `.fillet(r)`. The [API comparison](bore_dispatch40.json) still shows rejection through `.fillet_edges(r)` and `.edge_blend(r)` with no selector. No claim here covers arbitrary boolean holes, noncircular holes, selective edges, general concavities, skew prisms or higher derivatives.

## Replay from PowerShell

Use the CAD root with cached Cargo dependencies, a separate disposable copy per trial and the validation scripts from this report. All tests use CPU. Set `$n` to 38 or 39 on `67f5af8800da77afcb6808b766eb5b6dd94dcbdf`, or 40 on this report's commit. The package on the initial build PYTHONPATH can be omitted if absent. The tests explicitly load their own package. The [history](bore_development.json) stores the intermediate patch and original formula. Retain failed trials even when a script returns nonzero.

```powershell
$n = 40
$dir = 'docs/results/occt_inner/fixtures'
$logs = 'target/occt_inner'
New-Item -ItemType Directory -Force $logs | Out-Null
if ($n -eq 39) {
    $history = Get-Content -Raw "$dir/bore_development.json" | ConvertFrom-Json
    [IO.File]::WriteAllText("$pwd/$logs/round39.patch",$history.round39)
    git apply "$logs/round39.patch"
    if ($LASTEXITCODE -ne 0) {exit 1}
}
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
New-Item -ItemType Directory -Force target/occt_inner/pkg$n/dcad | Out-Null
Copy-Item python/dcad/*.py target/occt_inner/pkg$n/dcad
Copy-Item target/occt_inner/cargo/release/_dcad.dll target/occt_inner/pkg$n/dcad/_dcad.pyd
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg$n).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/bores.py "$dir/bores$n.json" 128
if ($n -eq 39) {
    cargo test --locked --offline --release -p vcad-kernel --lib circular_bores -- --nocapture *> "$logs/bore39.log"
    [IO.File]::WriteAllText("$pwd/$logs/first_formula.py",$history.first_formula)
    $env:PYTHONPATH = "$pwd/$logs/pkg39;$pwd/validation/occt_inner"
    & $python -B -u "$logs/first_formula.py" "$dir/bore_grad_initial39.json" 128
    $env:PYTHONPATH = "$pwd/$logs/pkg39"
}
if ($n -ge 39) {
    & $python -B -u validation/occt_inner/bore_grad.py "$dir/bore_grad$n.json" 128
    & $python -B -u validation/occt_inner/bore_fields.py "$dir/bore_fields$n.json"
    & $python -B -u validation/occt_inner/bore_corners.py "$dir/bore_corners$n.json"
    cargo test --locked --offline --release --no-fail-fast *> "$logs/rust$n.log"
}
```

For round 40 run the remaining probes. The last API comparison intentionally fails at this revision.

```powershell
& $python -B -u validation/occt_inner/mixed.py docs/results/occt_inner/fixtures/mixed40.json
& $python -B -u validation/occt_inner/mixed_fields.py docs/results/occt_inner/fixtures/mixed_fields40.json
& $python -B -u validation/occt_inner/mixed_integrals.py docs/results/occt_inner/fixtures/mixed_integrals40.json
& $python -B -u validation/occt_inner/mixed_fit.py docs/results/occt_inner/fixtures/mixed_fit40.json 128
& $python -B -u validation/occt_inner/arc_blend.py docs/results/occt_inner/fixtures/arc40.json
& $python -B -u validation/occt_inner/arc_material.py docs/results/occt_inner/fixtures/fields40.json
& $python -B -u validation/occt_inner/mixed.py docs/results/occt_inner/fixtures/lens40.json 192 lens
& $python -B -u validation/occt_inner/mixed_integrals.py docs/results/occt_inner/fixtures/lens_integrals40.json lens
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> target/occt_inner/pytest40.log
& $python -B -u validation/occt_inner/operations.py target/occt_inner/matrix40.json --frozen-steps 1e-5 5e-6
& $python -B -u validation/occt_inner/chord_fields.py docs/results/occt_inner/fixtures/chord_fields40.json
& $python -B -u validation/occt_inner/chord_seams.py docs/results/occt_inner/fixtures/seams40.json --merged
& $python -B -u validation/occt_inner/chord.py docs/results/occt_inner/fixtures/chord40.json 192
& $python -B -u validation/occt_inner/chord_transition.py docs/results/occt_inner/fixtures/chord_transition40.json
& $python -B -u validation/occt_inner/tolerances.py docs/results/occt_inner/fixtures/tolerances40.json
& $python -B -u validation/occt_inner/pose.py docs/results/occt_inner/fixtures/pose40.json
& $python -B -u validation/occt_inner/pose_occt.py docs/results/occt_inner/fixtures/pose_occt40.json
& $python -B -u validation/occt_inner/pose_normals.py docs/results/occt_inner/fixtures/pose_normals40.json
$env:RAYON_NUM_THREADS = '2'
& $python -B -u validation/occt_inner/bore_fields.py docs/results/occt_inner/fixtures/bore_before40.json --rotate-first
& $python -B -u validation/occt_inner/bore_fit.py docs/results/occt_inner/fixtures/bore_fit40.json 128
& $python -B -u validation/occt_inner/bore_clearance.py docs/results/occt_inner/fixtures/bore_clearance40.json
& $python -B -u validation/occt_inner/bore_dispatch.py docs/results/occt_inner/fixtures/bore_dispatch40.json
```

To regenerate the aggregate, use the previous runs' two package directories, JSON and Cargo logs. Set `$base` and `$trial` to the roots of the copies for rounds 38 and 39.

```powershell
foreach ($k in 38,39) {
    $copy = if ($k -eq 38) { $base } else { $trial }
    New-Item -ItemType Directory -Force "$logs/pkg$k/dcad" | Out-Null
    Copy-Item "$copy/$logs/pkg$k/dcad/_dcad.pyd" "$logs/pkg$k/dcad/"
    Copy-Item "$copy/$dir/bores$k.json" "$dir/"
}
foreach ($name in 'bore_grad_initial','bore_grad','bore_fields','bore_corners') {
    Copy-Item "$trial/$dir/$($name)39.json" "$dir/"
}
foreach ($name in 'rust39.log','bore39.log') {
    Copy-Item "$trial/$logs/$name" "$logs/"
}
& $python -B validation/occt_inner/bore_summary.py docs/results/occt_inner/fixtures/suite40.json
```
