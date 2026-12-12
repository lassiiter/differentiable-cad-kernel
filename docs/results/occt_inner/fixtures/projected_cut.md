# Motion below a blind cut at a sector end

The [moving arc fix](trimmed_rim.md) corrected velocity between trim endpoints. A separate error remained below a blind opening in the radial wall. The floor intersection extends to the opposite cap by a straight split of the stock. Its endpoint sees only two independent constraints. The earlier implementation carried the cutter constraint across split cylindrical walls alone.

The fix follows a paired axial edge on a sector meridian to the floor and checks the transverse cutter intersection. For a radius of 0.9 mm and center (9.5, 0.3) mm, the projected x coordinates are 9.5 ± √0.72. Their derivatives with respect to radius are ±1.06066017, with respect to center x are both 1, and with respect to center y are ∓0.35355339. [Both vertices returned zero for all three derivatives](trim_local77.json). The [analytic regression](../../../../crates/vcad-kernel-diff/tests/projected_cut.rs) checks both endpoints at 90°, 180° and 227.5°, including reverse, forward and second derivatives.

## Seven-parameter field checks

The [field test](../../../../validation/occt_inner/trim_fields.py) checks 21 geometries, three angular resolutions (96, 192 and 256), seven dimensions and two step sizes. Each perturbation matches fresh positions and split normals to the capture, then compares all samples to frozen central differences. Three seeded unit-length projections per field compare reverse mode with both differences. The absolute threshold is 1e−6. Counts below refer to 882 parameter and step combinations. A comparison lacking unique correspondence is reported separately.

| Trial | Passed | Unmatched | Failed derivatives |
|---|---:|---:|---:|
| [Original nearest matching](trim_fields77.json) | 240 | 642 | 0 |
| [Require exact duplicate groups and equal multiplicities](trim_corners77.json) | 816 | 12 | 54 |
| [Add triangle incidence at the axis and fix the kernel](trim_incident78.json) | 882 | 0 | 0 |

All 54 failures involved the blind radial opening and cutter radius or center. The remaining 12 unmatched comparisons involved the disk at 180°. Its two end faces share the same outward normal at the axis to machine precision. For these four axial wall corners the test identifies each side from its incident triangles. Every fresh value is used once. No geometric acceptance threshold changed.

The 63 base meshes contain 82,887 positions and 143,958 corner normals. Worst pointwise fresh versus frozen errors were 2.28e−9 and 2.52e−9 respectively. Worst projected reverse-mode discrepancies were 6.74e−10 and 3.89e−10. These projections test the complete arrays without claiming an exhaustive reverse Jacobian.

## Controls and new failure

The original [radius stencils](crossing_field78.json), [90° cases](sector_crossing78.json), [wide cases](crossing_wide78.json), [two-start fits](crossing_fit78.json) and [triangle checks](crossing_flips78.json) pass. The [verifier](../../../../validation/occt_inner/trim_report.py) checks the 27-operation matrix, 12 internal sector bores, eight jar variants and four stepped bores on both builds. Rust reported 1,017 passes and four ignored tests after the change.

The [new opposite-end control](last_meridian78.json) keeps the cutter fixed while changing the end angle. All six cases passed STEP, mesh and boundary checks against OpenCASCADE. The 90° through case lost vertex correspondence during a sweep perturbation. The [script](../../../../validation/occt_inner/last_meridian.py) records the failure alongside the five successes.

[PowerShell commands](projected_commands78.json) · [Summary, digests, regression counts and Rust repro logs](trim_report78.json) · [Internal bores](sector_bores78.json) · [Jars](jar78.json) · [Stepped bores](stepped_bore78.json)
