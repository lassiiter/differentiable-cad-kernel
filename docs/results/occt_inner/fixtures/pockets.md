# Cylindrical pockets, CPU rounds 48–50

All-edge fillets now round the exposed lip and concave floor of a blind cylindrical pocket. A coaxial counterbore can also continue through the part. This extends [the through-hole check](bore_sewing.md). The sharp Boolean geometry is unchanged.

## Recognition and limits

The profile reader accepts a single reversed planar floor with up to one inner circle. It follows twins to each cylindrical wall, verifies the radius, revolution, axial seam and matching vertex pairs on both ends, then requires a common axis and center. A top cut and a bottom cut use opposite axial signs. The output uses two half-turn patches per circular rail. The mouth expands from radius *a* to *a + r*. The concave floor contracts to *a − r* with reversed torus orientation. An optional smaller bore starts on the remaining annular floor.

These changes leave raw Boolean pocket edges as recorded in [the topology probe](bore_sewing47.json). In particular, a sharp top blind hole still has 282 unpaired half-edges internally. The fillet rebuild proves the missing correspondences locally. The focused Rust test requires reciprocal edges, correct signed volumes, manifold tessellation and closed frozen plans on the **rounded** parts. It also checks a refusal for an offset pilot. Multiple floors, eccentric steps and rectangular openings are outside this recognizer.

[Scope results](bore_scope50.json) cover five controls on a 48 × 32 × 12 mm plate. The three whole-part APIs now accept both the top blind hole and the counterbore at r = 1 mm. The three remaining refusals on a rectangular opening are discrepancies against successful CadQuery fillets.

| Case | OCCT volume at 1 mm in mm³ | Expected floor |
|---|---:|---|
| Top and bottom blind, opening radius 4, depth 7 | 18,001.905010 | Disk of radius 3 |
| Top counterbore, opening radius 8, depth 5, pilot radius 4 | 16,985.205925 | Annulus from radius 5 to 7 |

[Clearance sweep](pocket_limits50.json) checks axial length, remaining disk diameter, shoulder width, pilot length and the regular outer patch of a horn or spindle torus. For a nondegenerate blend, wall length, shoulder width and disk diameter must each exceed 2r by more than 1e-6 mm. The separate OCCT construction uses a cutter starting on the stock face. It cuts the wide part before the pilot. The native program overcuts from outside and uses the opposite operation order for the counterbore.

**Open boundary case.** At opening radius 2 mm, depth 7 mm and blend 2 mm, the flat floor shrinks to zero. OCCT returns a valid solid of volume 18,034.036408 mm³. The native build refuses at its clearance check. The sweep reports this failure explicitly. The other 14 checks agree, including paired refusals when geometry is invalid or OCCT cannot finish the blend.

## Differentiation

[Sharp controls](pocket_sharp50.json) and [rounded checks](pocket_grad50.json) differentiate volume, area and centroid with respect to height, opening radius, depth, center x and y, pilot radius when present and the blend on rounded parts. For the independent formula the stock is a rectangular core offset by a ball. The cavity is integrated as disks along the axis, with 32-point Gauss–Legendre quadrature on each quarter-circle parameter. An independent surface-of-revolution integral includes both planar openings and the remaining floor. Torch differentiates these formulas separately from the kernel.

[The summary](pocket_summary50.json) reports central differences at 1e-4 and 5e-5 in mm for each coordinate, including fresh and frozen native samples and OCCT rebuilds. Scaled errors use the larger of the absolute reference partial and an output floor of 100, 10, 0.1, 0.1 or 0.1, respectively. At a 1 mm blend the worst scaled errors over 38 central probes are 9.26e-9 against fresh samples, 1.12e-8 against frozen samples and below 0.001459 against both OCCT and the integral. The largest scaled difference between the integral and OCCT stencil is below 1.10e-9.

[Material samples](pocket_fields50.json) compare all 29,176 modeled pocket vertices and 35,480 mapped normals across the three unrotated fixtures. The position grids are generated independently from heights, radii and angles. The nominal maximum position error is below 1.14e-14 mm and the maximum normal-vector error is below 5.18e-15. The derivative checks use seeded projections at steps 1e-5 and 5e-6. They do not test every entry of the field Jacobian.

### A false topology change at equal torus radii

A 4 mm pocket with a 2 mm blend still has a 2 mm flat floor radius. The supporting torus has equal major and minor radii. The trimmed outer quarter stays away from the axis. [Build 49](pocket_floor49.json) returned identical expected and actual topology signatures but lost the split patch frame during the local derivative probe. Build 50 preserves that frame for a reversed outer patch with both matching seam rays. This is distinct from the zero-floor case above.

[Build 50](pocket_floor50.json) checks the transition at r = 1.9, 2.0 and 2.1 mm. [The rotated controls](pocket_pose50.json) use 32° about (1, −2, 3) and differentiate the angle too. All three normal projections have a nonzero angle derivative of about 0.00384989 per degree. Maximum absolute projected discrepancies against independent material grids, fresh builds and frozen replay are below 1.27e-9 for position and 1.49e-10 for normals.

## Inner-loop recovery

[Full fit traces](pocket_fit50.json) use an independently constructed OCCT blind recess and eleven scalar measurements. They comprise volume, centroid, the upper triangle of the central second moment matrix divided by volume, and area. Both solvers use the same fixed bounds, scales and starts. The native residual uses a 128-segment mesh and its autograd Jacobian. The baseline uses OCCT with three-point differences. Native programs are constructed at the start. Only the measurements enter the residual. The withheld vector is used to generate observations and score the result. The final geometric checks recompile at each prediction.

| Start (height, radius, depth, x, y, blend) in mm | Native maximum error in mm | OCCT maximum error in mm |
|---|---:|---:|
| (11.5, 4.3, 4, 4, −2, 0.65) | 0.0004351574 | 1.89e-13 |
| (15, 7.5, 7.4, −9, 3.8, 1.45) | 0.0004351554 | 1.52e-13 |

The withheld dimensions are (13.2, 5.65, 5.8, −5.25, 2.15, 1.2) mm. This tests local recovery from noiseless mass properties for a known feature family. It does not establish uniqueness or recovery from an image.

## Evidence and reproduction

Across 35 successful geometry comparisons the maximum sampled boundary distance is below 7.56e-15 mm. The largest imported STEP tolerance is 1e-7 mm. The relative volume discrepancies stay below 6.14e-16 for STEP and 2.70e-5 for the mesh. The tests check one valid imported solid and shell, mass properties, STEP tolerances, sampled boundary distances both ways, mesh directed edges and signed volume. A sampled distance is not a continuous boundary bound.

The release workspace passed 1,004 tests with four ignored and zero failures. All 28 Python regressions and the 27-operation survey passed. The native SHA-256 is `8BA0FB5AE60B04ECBC3C38F21ECCD4A99ECBF36457B1BFEBEF6BFF53210E3CA9`. The parent commit is `90b96026effd827e8dd32556158a229121d0e777`. CPU only, Python 3.12.11, Torch 2.15.0+cu132, CadQuery 2.8.0 and OCP 7.9.3.1.

[Exact commands and trial patches](pocket_commands50.json) include the [sharp baseline](pocket_grad47.json), [first roundover](pocket_grad48.json), [intermediate regression results](pocket_summary49.json) and final run. Round 48 used radius instead of diameter in the bottom clearance check. Round 49 changed that and exposed the missing derivative frame. Trial patches apply separately to the parent revision with this report's harness. Use the committed tree for round 50.

```powershell
New-Item -ItemType Directory -Force target/occt_inner | Out-Null
$record = Get-Content docs/results/occt_inner/fixtures/pocket_commands50.json -Raw | ConvertFrom-Json
$record.'50'.powershell.PSObject.Properties | ForEach-Object { $_.Name; $_.Value }
```

Run the displayed blocks from the CAD root in separate PowerShell processes with the adjacent virtual environment and cached Cargo dependencies available. Run `b50`, `r50`, `pytest50`, `floor50`, `pose50`, `batch50`, `field50`, `lim50`, `fit50`, `rust50`, then `sm50`. The clearance and scope scripts intentionally exit 1 while the identified discrepancies remain. The summary checks their exact cases separately from passing measurements and verifies matching native digests.
