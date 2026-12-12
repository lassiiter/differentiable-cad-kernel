# STEP parameter curves for round roof openings

The radius 3.9 mm cut at (4, 4) failed the [earlier volume test](bore_cap.md) despite a valid shell. The absolute error on readback fell from 2.80043e−5 to 1.25e−10 mm³ using the same OCCT Gauss–Kronrod check. All 16 exports across eight shapes and two mesh settings now pass the original geometry thresholds.

## Isolating the error

The 3D rim alone left importers to reconstruct its paths on the two faces. Tightening integration did little to change the error. Two scratch edits supplied first one and then both surface paths without changing the 3D curve. These edits assume the fixture's entity numbers and placement.

| Radius 3.9 experiment | Absolute volume error in mm³, adaptive OCCT integration |
|---|---:|
| Original native export | 2.80023e−5 |
| Scratch file with roof parameter curve | 2.28438e−5 |
| Scratch file with roof and cylinder parameter curves | 4.66e−8 |
| Native writer with both curves | 9.78e−12 |

The [original integration sweep](corner_integrals159.json), [roof-only](corner_pcurve159.json) and [two-curve controls](corner_both159.json) use the same three cuts. The [new sweep](corner_integrals161.json) includes default volume, adaptive integration and Gauss–Kronrod with and without span splitting at four tolerances. Tighter requested tolerances need not reduce every error monotonically.

## Native path

The [writer](../../../../crates/vcad-kernel-step/src/writer/bore.rs) retains the rational 3D master curve. Projection of its homogeneous control points gives the roof parameter curve when the clamped single-span polynomial has affine planar coordinates and the edge matches the product degree. The cylinder angle is unwrapped about the middle of each quarter. Piecewise quintics interpolate angle and height at both endpoints, their derivatives and two interior values. The writer doubles the interval count until sampled model-space error is below 1e−10 mm or declines the pair after 256 intervals. The generic export path remains available.

The [OCCT readback check](bore_curves161.json) evaluates 1,010 parameters on each of four spline edges on both incident faces per file. The largest distance between evaluated face paths and 3D edges was 1.058e−10 mm. This exceeds the writer's internal sampling target slightly on an independent grid. The 3D edges satisfy the analytic height and radius equations within 1.33e−13 mm at sampled points. These are finite samples, without an interval bound.

All 16 files gave one valid solid with seven faces. Maximum sampled bidirectional boundary error versus independent cuts was 6.41e−8 mm. Maximum volume error versus disk integrals was 2.24e−9 mm³. Native exports still have 18 edges versus 16 in the independent cuts. The 128 mesh derivative rows and base mesh measurements stayed identical to the cap round.

Use the [PowerShell commands](bore_commands161.json) for the [five original shapes](bore161.json), [three corner placements](corner161.json) and [audit](bore_report161.json). A Rust unit test independently samples positive and negative arcs at the seam and rejects an inconsistent cylinder radius.
