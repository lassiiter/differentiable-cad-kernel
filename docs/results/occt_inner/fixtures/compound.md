# Compound rotations and straight edges at extreme coordinates

This round exercises cylinder, bored block and tube exports at 30 new compound rotations, offsets, radii and heights. [CadQuery controls](../../../../validation/occt_inner/compound_axes.py) use local solids. Each has a positive reference volume that agrees with the analytical volume and signs checked independently at 84 stations. The transformed world points are generated with SciPy intrinsic XYZ rotations, independently of the CAD builder. The random seed is 502730.

The direct exports from the [seam and sampling fixes](tilt_mesh.md) eliminated a direct validity failure and 23 negative volumes from the older build. However, two bored blocks became invalid on re-export. Correcting straight edge directions removed both failures. This is a test of the original fixtures after diagnosis. The two repaired examples are no longer unseen validation cases.

| Package and stage | Invalid out of 90 | Negative volumes | Wrong labels out of 7,560 | Worst relative volume error |
|---|---:|---:|---:|---:|
| [189 direct](compound_direct201.json) | 1 | 23 | 3459 | 2.003 |
| [198 direct](compound_direct200.json) | 0 | 0 | 177 | 0.000561 |
| [198 re-export](compound_repeat200.json) | 2 | 0 | 281 | 0.244650 |
| [206 direct](compound_direct206.json) | 0 | 0 | 174 | 0.000561 |
| [206 re-export](compound_repeat206.json) | 0 | 0 | 189 | 0.001909 |

The worst relative errors are rounded up. All remaining bad labels are in the 54 extreme placements. One direct and two rewritten files gained up to two incorrect states each relative to 198. The other 36 placements include the origin and random offsets of up to 3 × 10⁷ mm per axis. See the [per-group summary](compound_summary206.json).

## Isolating the discrepancy

Both failing re-exports had unorientable faces. [Replacing rim radii, references or centers](pilot203.json) did not restore validity. In [eight substitutions](subset204.json) per file we took the planar normals (bit 1), straight non-seam directions (bit 2) and seam direction (bit 4) from the direct file. The rewrites were valid precisely when bit 2 was set. This test matched the 3D lines by unordered endpoint midpoint. The [direction trials](cross205.json) then derived the directions directly from the supporting planes.

The [writer](../../../../crates/vcad-kernel-step/src/writer/planar.rs) now uses the signed cross product of adjacent plane normals for a straight edge at extreme coordinates. The normals must have cross product length of at least 10⁻⁶. Both endpoints must lie on both planes within eight times epsilon times the maximum absolute start coordinate, capped at 10⁻⁵ mm and one millionth of the edge length. The transverse disagreement of the endpoint difference with the intersection direction must also be below this tolerance. The line origin, magnitude and topological endpoints are unchanged.

The relative volume errors on 09_bore and 19_bore fell from about 24.46% to 2.02 × 10⁻⁶ and 3.29 × 10⁻⁸ respectively. The [144 earlier tilted shapes](tilt_audit206.json) remained valid and positive both [directly](tilt_direct206.json) and [after re-export](tilt_repeat206.json), with unchanged label totals. The [native mesh counts](tilt_native206.json) also remained stable.

## Native distance checks

The [native STEP probe](../../../../validation/occt_inner/compound_query.rs) checks winding, parity and the sign of the closest triangle distance against analytical labels. Each method agreed for all 45,360 probes across the direct and rewritten files at three densities. The nearest smooth control boundary was over 0.1138 mm from any station. The largest absolute signed distance discrepancy at 384 segments was below 0.000192 mm. The smooth distances are computed from local planar and radial clearances at the recorded stations. They are not gradients of an imported STEP file.

[Native topology and mesh records](compound_native206.json) matched [the preceding run](compound_native200.json) exactly. So did the [direct](compound_query_direct206.json) and [rewritten](compound_query_repeat206.json) query records compared with the [earlier direct](compound_query_direct202.json) and [earlier rewritten](compound_query_repeat202.json) results. See the [distance summary](compound_distances206.json).

## Noncircular controls

The [plane-only controls](../../../../validation/occt_inner/plane_controls.py) use triangular and concave prisms plus an obliquely extruded quadrilateral at 24 seeded poses. All 72 cases were valid, positive and matched face, edge and vertex counts on both [198](plane_controls207.json) and [206](plane_controls208.json). The maximum bidirectional corner distance was below 8.68 × 10⁻⁷ mm. The worst relative volume error on the concave controls rose from 8.99 × 10⁻⁸ to 9.56 × 10⁻⁸. All 72 byte hashes changed, including the 36 closer placements. The [summary](plane_summary208.json) records this separately from geometric agreement.

[Baseline commands](compound_commands205.json) and [writer commands](compound_commands206.json) include the probe inputs and edits. CPU package `target/occt_inner/pkg206` has native SHA-256 `e41ee1278a54f82904329e7fc6d1f8aae8e37e67198368a40cccda6258a08da0`. The [regression](compound_regression206.json) passed 1,093 Rust tests with four ignored, 34 Python tests and 27 operation controls.
