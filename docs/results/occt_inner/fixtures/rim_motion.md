# Differentiating rim intersections and recovering two dimensions

All 18 motion probes that failed in the [geometry round](rim.md) now pass. This covers complete top and bottom rim selections on the supported circular-arc extrusions with transverse junctions. The test keeps the sharp vertical edges. It does not establish derivatives across topology changes.

## Why the seam moved

At each tube angle the two adjoining tori intersect in a horizontal section. Holding the original longitude fixed lost motion as the fillet radius changed. [Frozen capture](../../../../crates/vcad-kernel-tessellate/src/rim.rs) now stores the fraction along the signed sector and which circle intersection supplies each end. The [derivative code](../../../../crates/vcad-kernel-diff/src/band.rs) differentiates both ends using d^2 + a^2 - 2da cos(beta) = b^2. Here d is the center separation, a and b are section radii, and beta is measured from the moving center line. The [public TangentBand struct](../../../../crates/vcad-kernel-tessellate/src/frozen.rs) gained a required branches field. Existing Rust literals for the tangency case need `branches: [0, 0]`.

The [three six-arc cases](rim125.json) contain 153,648 vertices in total. We compared frozen and fresh central differences of all positions for height, radius and x rotation at steps 1e-5 and 5e-6 in mm or degrees. Maximum velocity error fell from 1.407 (rounded) to 9.73e-9. All three exported solids retained the validity and boundary checks from the geometry round.

The [asymmetric five-arc regression](../../../../crates/vcad-kernel-diff/tests/rim_band.rs) also moves a single arc center. At steps 2e-4 and 1e-4, the largest errors against rebuilds over 13,910 vertices and 17,470 split normals were 7.79e-10 for position derivatives, 3.25e-11 for normal derivatives and 1.90e-11 for reverse contractions. Maximum position acceleration error was 6.99e-6 for height, radius and center motion. Rotation was checked at first order only in this build. The [angular follow-up](angular.md) checks acceleration during simultaneous rotation and shape changes.

## Recovery from independent observations

The [native evaluator](../../../../validation/occt_inner/rim_objective.rs) differentiates signed volume and triangle area by reverse mode. The [solver](../../../../validation/occt_inner/rim_fit.py) receives only those two scalar targets, with fixed scales 120000 mm^3 and 18000 mm^2. Height bounds were 12 to 28 mm and radius bounds 1 to 5.5 mm. Each target used both starts (13, 1.4) and (26, 5.3). The generating dimensions (18.6, 3.4) and (20.3, 2.75) served only for reference construction and scoring.

| Target source | Segments | Fits within 0.01 mm | Max height error (mm) | Max radius error (mm) |
| --- | ---: | ---: | ---: | ---: |
| OCCT | 128 | 4/4 | 0.000493 | 0.001916 |
| OCCT | 256 | 4/4 | 0.000406 | 0.001208 |
| Section integral | 256 | 4/4 | 0.000406 | 0.001273 |

The [fit records](rim_fit125.json) include STEP checks at predictions and fresh mesh differences at both starts. Relative derivative error there stayed below 2.35e-8. These noiseless, known-family fits took 7 to 9 objective evaluations each.

The original OCCT-only three-point control passed 3/4. From (26, 5.3) toward (20.3, 2.75) it stopped on step tolerance with 2.352 mm radius error. The command retains its failure exit. The [wider-step control](../../../../validation/occt_inner/rim_wide.py) used central differences at 0.02 mm and reduced the step when a perturbed build failed. [All four repeats](rim_wide125.json) passed with worst error below 3.31e-8 mm.

## Sensitivity to OCCT measurement

For each of three shapes and both dimensions we used (4D(h) - D(2h))/3 with central differences at h = 0.02 and 0.01 mm. Against 128-segment reverse derivatives, [ordinary and adaptive OCCT properties](rim_occt125.json) each missed the 0.002 relative limit in 5/12 comparisons. Worst discrepancies were 0.01416 and 0.01618 respectively.

The [alternate integration](../../../../validation/occt_inner/rim_edges.py) uses upright OCCT shapes because rigid rotation preserves area and volume. It integrates the longitude span between bounding splines for torus area and the flux of (0, 0, z - z_min) for volume. Across 39 OCCT builds some 3D spline ends differed from assigned vertices by up to 0.001441 mm. The uncorrected edge integrals missed 5/12 with worst discrepancy 0.01817.

For missing angular intervals we interpolated longitude linearly to the projected OCCT vertex at the limiting tube angle, requiring the gap to fit the stored vertex tolerance plus 1e-7 mm. This estimates missing contributions for these quarter tori without modifying either kernel. [Raw and corrected integrals](rim_edges125.json) are separate. The corrected comparison passed 12/12 with peak discrepancy 0.001453. Against independent section differences the corrected OCCT derivatives agreed within 3.97e-9 relative. Changing Gauss order from 8 to 16 per knot span changed volume by at most 5.83e-11 mm^3 and area by 3.65e-12 mm^2.

## Reproduction and regression

Run the [PowerShell commands](rim_commands125.json) at the CAD root in the recorded environment. The [audit and test output](rim_report125.json) records 1,041 Rust passes, four ignored tests, 28 Python passes and a 27-operation CPU survey. Two ignored rim diagnostics were also run explicitly. The mesh had zero boundary and non-manifold edges. Controls cover repeated cuts ([solids](recut_solid125.json), [gradients](recut_grad125.json), [normals](recut_normals125.json), [fields](recut_fields125.json)) and [six-arc construction](six_arc125.json) with [rotated fields](six_fields125.json).
