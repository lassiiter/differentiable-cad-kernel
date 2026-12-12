# Filleting major circular segments and tracking their moving contacts

Rounds 37 and 38 extend the [mixed extrusion checks](mixed.md). The test stock is a disk of radius a = 12 mm trimmed to x ≥ c, extruded by h = 15 mm and filleted by r = 2.5 mm. Controls use c = 3.5, −4.5 and −9.5 mm. For each shape dcad receives either one center-defined arc or two arcs meeting at (a, 0). CadQuery constructs a three-point arc and a chord, extrudes and fillets with OCCT. The four parameters vary independently.

## What failed

- [Round 36](chord36.json) rejected the two single major arcs. All three split versions reimported as valid solids with matching integral measurements. At the split, two 90° meridians per solid exported as straight lines. Their midpoint error is r(1 − 1/√2), about 0.732233 mm. [OCCT inspection](seams36.json) found maximum edge and vertex tolerances of about 0.732240 mm after import.
- [Round 37](chord37.json) let the convex path accumulate positive rim steps past π, while retaining the old sweep bound for reentrant trimming. STEP now checks the two contact centers and both endpoints even for tori with identical centers. [All six edges](seams37.json) returned as circles with maximum radial error below 2.23e−15 mm across 33 samples per edge. Imported tolerances fell to 1e−7 mm. Despite correct shape and integral derivatives, [five of six field probes](chord_fields37.json) failed. For c = −4.5 and a single arc, the projected position derivative with respect to c was −0.272629, compared with −1.199061 on the analytic grid and fresh builds, and −0.484523 on frozen rebuilds. The [patch](chord_development.json) reproduces this intermediate build.
- Round 38 uses a rim vertex between the contact rays to distinguish the major and minor angular intervals. Point coordinates are unwrapped around the interval midpoint. Frozen evaluations retain the captured branch. Adjacent arcs of the same circle are combined before convex trimming, removing the arbitrary split. [Each split case](seams38.json) now has two torus faces and no extra meridian. The public Rust `TangentBand` record gains a signed `sweep` field. External Rust struct literals need to provide it.

## Accuracy at stable dimensions

[All six comparisons](chord38.json) pass. STEP reimports have one valid solid and shell. The maximum distance among 1,008 bidirectional vertex and trim samples was 1.07e−14 mm or less. These samples give no global bound. Maximum relative volume errors were 2.40e−16 for STEP and 9.93e−5 for 192-segment meshes. Every mesh had positive volume, positive triangle areas and paired directed edges.

For an independent integral check the eroded core has radius w = a − r and cut coordinate b = c + r. With θ = acos(b/w) and d = √(w²−b²), its area is w²θ − bd and perimeter is 2(wθ + d). Use these in the [parallel-body formulas](mixed.md#independent-parallel-body-integrals). Central differences use 1e−4 and 5e−5 mm. The largest relative discrepancy between OCCT differences and analytic derivatives of volume and area was 7.26e−10. Native gradients differed from fresh and frozen mesh differences by at most 7.68e−9 and 7.80e−9 relative, respectively. The largest differences from OCCT and analytic derivatives were both below 5.66e−4 including discretization.

[Position and normal probes](chord_fields38.json) use 32 segments and a separate trigonometric grid. The curved wall spans [−θ, θ]. Each corner turns from its contact ray toward the chord normal. The initial split-grid calculation included one extra mid-height node on the shared seam. The retained round 37 comparison omits it and matches all positions before testing derivatives. The round 38 grid uses one continuous arc. Across the six cases 25,252 positions and 30,908 split normals agreed within 2.89e−14 mm and 3.54e−15, respectively. In 76 of 96 fresh perturbations triangle index arrays changed. Fresh fields are rematched one-to-one by position, with all incident normals checked. Random projections use seed 922 and centered steps of 1e−5 and 5e−6 mm.

| Maximum absolute derivative discrepancy | Position projection | Normal projection |
|---|---:|---:|
| Analytic grid | 1.38e−9 | 7.87e−11 |
| Fresh builds | 2.45e−9 | 1.46e−10 |
| Frozen plan | 1.03e−9 | 1.41e−10 |

## A sampling transition

At c = −r the eroded arc spans exactly π. The [initial test](chord_transition_initial38.json) required identical fresh and frozen counts after a positive change. That assumption fails because fresh corner tessellation adds a sample per sector. [The corrected test](chord_transition38.json) verifies both grids independently for 1e−5 and 1e−4 mm offsets in both directions and for both authoring forms. The fresh vertex count is 3,935 at the center, 3,969 above it and 3,954 below. The frozen plan retains 192 curved intervals and eight per corner above it. Below it the B-rep vertex count changes from 776 to 780 and the plan returns `TopologyChangedError`. Fresh and accepted frozen positions match their own grids within 2e−14 mm. At +1e−5 mm fresh volume increases from 4084.24052 to 4084.41247 mm³ while frozen volume decreases to 4084.23697 and the OCCT volume decreases from 4088.92911 to 4088.92557. A fresh mesh finite difference through this sampling change is unsuitable as a smooth derivative reference.

## Regression coverage

The final release suite passed 999 Rust tests with four ignored by default. All 28 selected Python tests and the 27-operation survey passed. The CPU extension SHA-256 is `e54bd95ab1573868a34313b29615e6096f75f8fe4e3dc02907570eae2ab86e1c`.

[Round 37](suite37.json) records the five field failures separately. [Round 38](suite38.json) checks package digests across the survey, mixed fillet, recovery, lens, prior reentrant and new chord results. [STEP tolerances](tolerances38.json) for the 27 survey cases cover 440 vertices, 751 edges and 372 faces on the native exports. After import the maximum was 1e−7 mm for both native and CadQuery exports. The [intermediate survey](tolerances37.json) also passed. Entity tolerances describe the importer's representation and do not measure geometric error directly. These tests cover local first derivatives and specific convex profiles. They leave arbitrary concavities, holes in filleted stock, skew stock and higher derivatives open.

## CPU replay

Use PowerShell at the CAD root with Cargo dependencies cached and the adjacent Python environment listed in each JSON. Use a disposable checkout per trial. Use this report's scripts in all three copies. Set `$n` to 36 or 37 on base `cce7e1d65404e13356c17ffda49540042e0cb1c0`, or 38 on the commit containing this report. The initial PYTHONPATH points to the prior package used in the build environment and may be omitted if absent. All imports for the tests explicitly use the freshly built package.

```powershell
$n = 38
$dir = 'docs/results/occt_inner/fixtures'
New-Item -ItemType Directory -Force target/occt_inner | Out-Null
if ($n -eq 37) {
    $history = Get-Content -Raw "$dir/chord_development.json" | ConvertFrom-Json
    [IO.File]::WriteAllText("$pwd/target/occt_inner/round37.patch",$history.round37)
    git apply target/occt_inner/round37.patch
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
& $python -B -u validation/occt_inner/chord.py "$dir/chord$n.json" 192
if ($n -eq 38) {
    & $python -B -u validation/occt_inner/chord_seams.py docs/results/occt_inner/fixtures/seams38.json --merged
    & $python -B -u validation/occt_inner/chord_fields.py docs/results/occt_inner/fixtures/chord_fields38.json
    & $python -B -u validation/occt_inner/chord_transition.py "$dir/chord_transition38.json"
} else {
    & $python -B -u validation/occt_inner/chord_seams.py "$dir/seams$n.json"
    if ($n -eq 37) {
        & $python -B -u validation/occt_inner/chord_fields.py docs/results/occt_inner/fixtures/chord_fields37.json --keep-split
    }
}
```

Round 36 intentionally fails both probes. Round 37 intentionally fails the field probe. For rounds 37 and 38 also run the following in the same shell.

```powershell
& $python -B -u validation/occt_inner/tolerances.py "$dir/tolerances$n.json"
cargo test --locked --offline --release --no-fail-fast *> "target/occt_inner/rust$n.log"
& $python -B -u validation/occt_inner/mixed.py "docs/results/occt_inner/fixtures/mixed$n.json"
& $python -B -u validation/occt_inner/mixed_fields.py "docs/results/occt_inner/fixtures/mixed_fields$n.json"
& $python -B -u validation/occt_inner/mixed_integrals.py "docs/results/occt_inner/fixtures/mixed_integrals$n.json"
& $python -B -u validation/occt_inner/mixed_fit.py "docs/results/occt_inner/fixtures/mixed_fit$n.json" 128
& $python -B -u validation/occt_inner/arc_blend.py "docs/results/occt_inner/fixtures/arc$n.json"
& $python -B -u validation/occt_inner/arc_material.py "docs/results/occt_inner/fixtures/fields$n.json"
& $python -B -u validation/occt_inner/mixed.py "docs/results/occt_inner/fixtures/lens$n.json" 192 lens
& $python -B -u validation/occt_inner/mixed_integrals.py "docs/results/occt_inner/fixtures/lens_integrals$n.json" lens
& $python -B -m pytest -q -p no:cacheprovider tests/test_gradcheck.py tests/test_boolean_intersections.py tests/test_sim_export.py *> "target/occt_inner/pytest$n.log"
& $python -B -u validation/occt_inner/operations.py "target/occt_inner/matrix$n.json" --frozen-steps 1e-5 5e-6
& $python -B validation/occt_inner/fixture_summary.py $n "$dir/suite$n.json"
```

To reproduce the discarded count assumption on package 38, run this after its current tests. It intentionally exits nonzero.

```powershell
$history = Get-Content -Raw "$dir/chord_development.json" | ConvertFrom-Json
$env:PYTHONPATH = "$pwd/target/occt_inner/pkg38;$pwd/validation/occt_inner"
[IO.File]::WriteAllText("$pwd/target/occt_inner/initial_transition.py",$history.initial_transition)
& $python -B -u target/occt_inner/initial_transition.py "$dir/chord_transition_initial38.json"
```
