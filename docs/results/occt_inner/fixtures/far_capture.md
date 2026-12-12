# Planar capture at large placements

The [mass integration fix](far_mass.md) recovered accurate properties on closed f64 meshes. Eight of the 16 native box captures still lost corners, triangles or edge balance. In package 166 all 16 have eight shared vertices, twelve triangles and directed edge balance. The largest volume error was 1.34e−7 mm³ or less, and the largest absolute error in a central tensor component was 2.09e−6 or less at density 2.5.

Planar faces now pass their original positions to frozen capture alongside the f32 display mesh. Both buffers follow the same fan rotation, duplicate removal, clipping and hole winding. Planar area tests use the original ring, with cross products relative to a local vertex. A [Rust test](../../../../crates/vcad-kernel-diff/tests/far_capture.rs) goes through the actual solid and capture APIs. Consumers reading f32 world coordinates still face the normal f32 resolution limit.

## Independent profile checks

The [driver](../../../../validation/occt_inner/far_profiles.py) rotates a concave L extrusion by 31° then places it at t × (1, −2, 3) mm with t equal to 0, 10⁵, 10⁷ or 10⁹. CadQuery independently fuses two boxes and optionally cuts a through hole. The OCCT solids are checked locally for validity and single-solid count. Local-frame queries avoid loss of precision from large placements. The distance test checks every captured vertex against the reference faces. It does not bound the deviation between vertices.

| Profile | Nonempty meshes with paired edges and expected Euler characteristic, before → after | Max vertex distance (mm) | Max volume error (mm³) | Max volume slope error vs local OCCT (mm²) |
|---|---:|---:|---:|---:|
| L | 1/4 → 4/4 | 6.16e−8 | 7.49e−7 | 1.67e−7 |
| L with rectangular hole | 1/4 → 4/4 | 6.16e−8 | 6.23e−7 | 6.93e−7 |

Values are rounded up. A Torch volume adjoint on the translated-back mesh feeds native reverse mode for width, height and hole half-width or radius. Both OCCT and fresh captures use central steps of 0.002 and 0.001 mm. The table uses OCCT at 0.001 mm. Worst disagreement with fresh world-space slopes over both steps was 0.00821 mm² on these two profiles. At the largest placement a 0.001 mm height increment is only about 2,097 representable steps along Z.

The circular control still fails. Three of four meshes passed the topology checks. Rim counts rose from 96 at zero to 111 at 10⁹, where both half-walls reversed and 222 directed edges failed the pairing check. The two caps retained the expected orientation. Even among the closed meshes the largest difference from fresh volume slopes was 0.109 mm² or less. These cases remain in the [before](far_profiles165.json) and [after](far_profiles166.json) records, with nonfinite outputs encoded as null. The [summary](far_capture166.json) limits numerical maxima to cases passing its topology checks.

## Reproduction and regression

Run the [PowerShell commands](far_commands166.json) from the CAD root. The [box data](far_mass166.json) repeat the same meshes and analytic checks as [package 165](far_mass165.json). Package 166 has extension SHA-256 `2a7615f8e53f9e2604a2ed0f04c7a53ac4ac5cbcc67e6130b472a5a5a66e8704`.

The [regression run](far_regression166.json) passed 1,077 Rust tests with four ignored, 28 Python cases and all 27 surveyed operations. The [previous round](far_mass.md) records separate baseline runs of the ignored tests. The [integration checks](integration_report166.json) include eight jar cases, the post, the short tangent segment, the cone, a loft and 32 identical taper STEP hashes. This is finite regression coverage.
