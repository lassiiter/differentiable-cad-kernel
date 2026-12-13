# Sew exposed bores before tessellation

The parent kernel left open half-edges on 63 of 72 box cuts even though every STEP import was valid. An unpaired trim also skipped edge refinement. The updated Boolean sewing pass accepts a cylindrical cutter at a planar opening under the existing pairing checks. Each boundary edge must have a unique same-direction mate on the stock. The boundary must close without branches. The pass walks paired patches before reversing traversal on the cutter, including a blind floor. It preserves surface normals.

## Native shells and OCCT

[Before](corner_sets226.json) and [after](corner_sets227.json) cover three dimension sets, eight cutter locations and three depths. They include both corners, partial overlap, a center hole and flush starts. The [Rust probe](../../../../validation/occt_inner/corner_stars.rs) inspects the B-rep before welding and STEP reconstruction. The [Python tests](../../../../validation/occt_inner/corner_sets.py) reconstruct the same solids. The OCCT cutters extend beyond the top and through cutters also start below the stock, avoiding dependence on coincident end faces.

| Check | Parent | Repaired |
| --- | ---: | ---: |
| Reciprocal edges, closed vertex fans and Euler check | 9/72 | 72/72 |
| Most unpaired half-edges in one solid | 444 | 0 |
| Increased vertex count from 96 to 384 | 30/72 | 72/72 |
| Valid one-shell, one-solid STEP imports | 72/72 | 72/72 |
| Worst relative mesh volume error at 384 | 4.09e-5 | 7.16e-6 |
| Worst relative volume gradient error vs OCCT at 384 | 4.77e-4 | 5.36e-5 |

For six enclosed through-holes the expected Euler characteristic is zero. It is two for the other 66 boundaries. The initial harness used two throughout. Both runs above use the corrected geometry-based expectation. For the first corner, 90 vertices and 7 faces had only 11 paired edges and 168 unpaired half-edges. All 95 edges now have reciprocal twins.

Both builds agree with OCCT within 7e-16 relative volume and area error on the imported solids. The sampled two-way shell gap was below 1.5e-14 mm using all vertices and three interior points per edge. These samples do not bound the gap over entire faces. All [16 STEP orientation controls](effective227.json) also gave zero measured symmetric difference. The writer used zero reversed bounds compared with [16 previously](effective223.json). A Rust test recreates the legacy disconnected wall to keep testing the writer repair.

At 96 and 384 segments the meshes have nonzero triangle areas and every mesh edge occurs exactly twice with opposite direction. Height and radius gradients of signed mesh volume agreed with fresh central differences to 1.2e-8 relative across both builds and step sizes 1e-4 and 5e-5 mm. OCCT comparisons include polygon approximation error.

## Inverse fit

The [same two starts and observations](corner_fit.md) were used without a target parameter prior. The [density sweep](corner_density227.json) shows the 41 quarter-circle intervals increase to 82 at 192 and 123 at 384. Maximum absolute disagreement between the volume gradient and the corresponding polygon formula was below 4e-13 mm squared. Refinement is discrete. Requests through 164 still use 41 intervals.

The largest dimension error over both starts at 384 fell from [0.00066001 mm](corner224.json) to [0.00007333 mm](corner227.json). Both recovered designs and their edited STEP exports passed OCCT checks.

## Separate pose failure

[Posed tests](../../../../validation/occt_inner/posed_cut.py) rotate in Z, Y, X order and translate after the cut. All 16 imported solids matched OCCT within 2.5e-14 mm at the sampled boundary. The test also checks three seeded projections per field and every pointwise fresh versus frozen central derivative. Position and split-normal correspondences require reciprocal bijections after grouping coincident corners within floating-point roundoff.

[Parent](posed_cut226.json) and [repaired](posed_cut227.json) both fail autograd projections for yaw in all 16 cases. Height and X translation also fail on seven repaired blind cuts. Fresh versus frozen agreement improved to 2.5e-10 for positions and 3.1e-11 for normals. The latter agreement isolates a remaining backward error. Both commands deliberately return failure until those derivatives match.

## Reproduction

[PowerShell commands](corner_commands227.json) include both builds, topology probes and raw measurements. See [summary](corner_summary227.json) and [regressions](corner_regression227.json). The release run passed 1,097 Rust tests with four ignored. All 34 selected CPU Python tests and 27 operation checks passed. The [post](crest_fixed227.json) and [eight jar cases](jar227.json) passed. [Handle export](join227.json) accepted 14 controls and safely refused all 32 tapered joins. Native intersections for those joins remain unresolved.
