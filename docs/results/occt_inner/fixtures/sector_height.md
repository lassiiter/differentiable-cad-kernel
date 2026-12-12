# Height subdivisions on partial turns

The [angular fix](sector_mesh.md) still returned the same mesh when height_segments changed. On the [79-interval baseline](sector_height63.json), the hollow tube stayed at 320 vertices for one, two and five levels. The [83-interval control](sector_tall63.json) stayed at 336.

The repaired tessellator splits the interior straight lines joining the two rims on cylinders and cones. Each new sample follows both endpoints through the existing interpolation rule and its transpose. The two planar cuts keep their single boundary edges. Adjacent triangles form a fan against each cut, rooted away from a collapsed tip. The cap surfaces remain unchanged.

## Topology, geometry and sensitivity

Five reversed profiles at 0.1°, 180°, 227.5°, 348° and 359.999° are each rotated 31° about (1, −2, 3). Each wall adds (N − 1) × (height_segments − 1) interior points. Every mesh must have unique directed edges with opposite mates, positive triangle areas, the predicted vertex count and exactly 2V − 4 triangles.

| Angular intervals | Before, correct counts | After, correct counts | After, all checks |
|---|---:|---:|---:|
| [79](sector_height64.json) | 25/75 | 75/75 | 60/75 |
| [83](sector_tall64.json) | 25/75 | 75/75 | 75/75 |

All 150 repaired meshes passed the topology checks and the smallest triangle area exceeded 6.30e−5 mm². The five profiles at 359.999° missed the unchanged 0.001 relative volume tolerance at all three heights with 79 intervals. For a straight radial profile, integrating the inscribed polygon gives relative loss 1 − sin(u)/u where u is the sweep in radians divided by N. The maximum measured loss was 0.00105394 at 79 intervals and 0.00095483 at 83. Across both grids, prediction and measured loss differed by at most 2.67e−13. OCCT validated the STEP file once per profile, angle and grid. These measurements separate height refinement from the angular discretization error.

Compared with one level, the largest absolute change among volume, area and centroid entries was 1.82e−12, with 9.71e−12 across their Jacobian entries in native units. [Five levels at 79 intervals](sector_sparse64.json) and [two at 257](sector_fields64.json) matched independent samples for 19,260 positions and 29,584 corner normals. Maximum absolute errors on seeded projections were 2.93e−9 for position derivatives and 1.92e−10 for normal derivatives across analytic, fresh and frozen central differences. The Rust motion test also checks individual velocities, reverse contractions, the number of interpolated samples and volume derivatives.

## Transformed parts and replay limits

The [combined transform test](sector_pose_fine64.json) composes rotation, uniform scaling, reflection across a moving YZ plane and Z translation after a partial revolution. It varies the sweep, rotation, scale, mirror offset and translation. All 15 STEP comparisons passed with maximum relative volume error 4.19e−15 and sampled bidirectional distance 1.37e−14 mm. The [coarse stencil](sector_pose64.json) failed frozen correspondence on every case. A scale change of 1e−4 can move a point at radius 12 mm by 0.0012 mm, beyond the 0.001 mm match guard. These runs stop on the first rejection.

Both smaller steps (1e−5 and 5e−6) passed all 150 derivative probes. Using the [same relative error floors](sectors.md) as the original sector suite, the largest discrepancies were 5.37e−8 against fresh or frozen differences and 4.29e−4 against either OCCT or closed-form derivatives. The replay guard remains in force. These checks concern first derivatives within the same topology.

## Reproduction

[PowerShell commands](sector_height_commands64.json) include the expected nonzero exits. CPU extension SHA-256 is `88ea29ab0176653bae010a483421522e9a1778e6d9c3860e5c60c75ec1656f31`. The [verified summary](sector_height_summary64.json) also covers [25 regular cases](sectors64.json), [12 limiting angles](sector_limits64.json), [eight angular resolutions](sector_resolution64.json) and [two recovery starts plus OCCT controls](sector_fit64.json). Recovery errors stayed below 0.000376 mm and 0.000102°. The survey passed 27 operations. The release suite passed 1,010 tests with four ignored. The first Python run passed 27 tests and failed the patterned-box synthesis time assertion at tests/test_gradcheck.py line 828 (10.6623 ms against a 10 ms limit). All 28 passed on the unchanged rerun. The first log is retained in the summary. The timing result remains variable.
