# Local STEP validation for distant parts

A flat STEP body can pass OpenCASCADE validity and still give contradictory inside/outside answers at extreme coordinates. For the [50 native exports](far_step167.json), **all 100 local imports passed** using two distinct origins per file. Those checks require one valid solid, positive signed volume, a point inside the material, and points outside the body, in the hole and at infinity classified outside. The original world-space failures remain reproducible.

## Why reorienting after import was insufficient

Fit 23 from [the circular-hole study](far_holes.md) has a reference volume of 487.500155 mm³ at its recovered dimensions. The earlier frame study classified the translated-back solid. The [new data](far_local168.json) also check the actual imported world geometry before any transform. These are different tests.

| Fit 23 at t = 10⁹ mm | Valid | Volume (mm³) | Material | Hole | Exterior | Infinity |
|---|---|---:|---|---|---|---|
| As imported | yes | −487.491087 | on | on | in | out |
| Translated back after import | no | −487.500145 | out | in | in | in |
| After OCCT OrientClosedSolid | no | 487.500145 | in | out | out | out |
| Restored to world coordinates | yes | 487.491087 | on | on | out | in |
| Recentered before import | yes | 487.500148 | in | out | out | out |

At this placement all eight round-hole cases in the direct import test classified both the material point and the hole centre as lying on the boundary. The two rectangular-hole controls passed. All ten direct imports at t = 10⁷ mm passed. Local classification uses the same 1e−6 mm tolerance throughout.

## Scope and reproduction

The [fixture reader](../../../../validation/occt_inner/far_local.py) subtracts either the first or last 3D Cartesian point from every Cartesian point in a temporary copy before OCCT reads it. It stores the origin separately. Decimal arithmetic checks exact reversibility of the serialized coordinates and verifies that every other entity remains unchanged. It receives no target dimensions or placement. A placed assembly is a negative control and must be rejected.

The two origins gave volumes within 2.28e−13 mm³ of one another. With the first origin the largest absolute difference from the independent OCCT rebuild at the recovered dimensions was 2.54e−5 mm³ or less. Maximum vertex-to-opposite-face distance over both directions was below 3.99e−7 mm. The distance check is finite sampling. Recentring cannot recover precision already lost when writing the file.

This is a reference workflow for these flat, single-body millimetre fixtures only. It preserves the original STEP files and does not modify the production writer or turn the world-coordinate tests into passes. Run the [PowerShell commands](far_commands168.json) after the listed [package 167 prerequisites](far_commands167.json).
