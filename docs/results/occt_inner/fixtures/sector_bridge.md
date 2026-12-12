# A bore through both rims of an annular sector

The [driver](../../../../validation/occt_inner/sector_bridge.py) revolves a rectangle with inner radius 7 mm, outer radius 12 mm and height 14 mm. It cuts with a radius 3.1 mm cylinder at (7.2, 6.1) mm. A through-cut leaves two components. A blind cut leaves a 5 mm floor joining the two sides. The test covers 90°, 180°, 227.5° and 320° and reverses the sketch winding for the two larger angles.

## Independent checks

CadQuery constructs the sector and subtracts a separate OpenCASCADE solid. Circle lens areas, arc lengths and first moments give an independent closed form for volume, surface area and centroid. Each STEP component is matched by volume and checked for validity, shell count, mass properties including covariance, bidirectional boundary samples and imported tolerances. The mesh checks include connected components and Euler characteristic. Seven parameters vary independently at two central steps (1e−4 and 5e−5 mm or degrees). The native Jacobian of the mesh metrics is compared with fresh and frozen differences, the closed form and OCCT differences.

## Why validity alone missed a defect

[The original 90° through-cut](sector_bridge104.json) produced two valid solids. The maximum imported tolerance was 0.0009971 mm and relative volume error was 3.50e−6. In the [sewing trace](bridge_report110.json) an exact intersection and a nearby rim station are about 0.0013985 mm apart. A 0.0015 mm weld joined them. Disabling the coarse pass [kept the through-cuts intact but opened all four blind cuts](bridge_fine107.json). A seam in the wall below the floor terminates inside a cap chord.

The repair uses the stock's partial-turn flag before contour splits invalidate its chart. It tries fine pairing first. Two adjacent wall edges on the same cylinder must identify a unique point in the cap plane near the interior of its chord. The cap edge splits there. The kernel accepts the candidate only if all loop half-edges pair. Other cases retain the existing repair path.

## Derivatives and connectivity

The [earlier field comparison](bridge_fields107.json) found a narrow cutter strip with a moving center sample. At 192 segments a single chord already meets the requested spacing. The strip can use both rails directly. [The intermediate fields](bridge_fields109.json) show the impact before the sewing fix. The [intermediate geometry](sector_bridge109.json) still has errors at 90° and in the sweep derivative at 180° and 320°.

Two different angular grids meet on the 5 mm band. Comparing only the next angles can switch a diagonal in a nonplanar quadrilateral at a shared angular station. [Original connectivity](bridge_faces108.json) and [a roundoff tie-break](bridge_faces109.json) show why changing the tie tolerance alone was insufficient. For partial turns, the tessellator now compares interval midpoints in angular coordinates to favor the shorter diagonal on an unrolled constant-height band. [Rebuilt triangles](bridge_faces110.json) record changes after reciprocal vertex matching. Matching uses unordered triangle keys for connectivity only.

## Results

[All eight cases](sector_bridge110.json) passed. The [two-way OCCT differences](bridge_overlap110.json) had zero remaining faces and solids, and the common volumes matched within 9.10e−13 mm³. Boolean tests share OCCT tolerances. The independent lens calculations and boundary probes help check smaller differences.

| Measurement | Original | Repaired |
| --- | ---: | ---: |
| Relative STEP volume error | 3.51e−6 | 1.01e−15 |
| Imported tolerance (mm) | 9.98e−4 | 1e−7 |
| Sampled distance to opposite boundary (mm) | 1.40e−3 | 1.46e−14 |
| Scaled derivative error against fresh mesh | 2.76e−2 | 1.47e−8 |
| Completed metric probes | 84/112 | 112/112 |

The original 90° metric checks stopped on a topology change. The largest scaled error against exact mass derivatives after repair was 0.001406, including mesh error. The limit is 0.002. The OCCT central differences agreed with closed-form derivatives within 5.35e−9 on the same scale.

At 192 segments, [the repaired fields](bridge_fields110.json) pass 112 of 112 probes, up from 28 of 112. All 112 [additional probes](bridge_density110.json) at 64 and 384 segments pass on the through and blind 90° and 320° parts. The maximum absolute error across both sets of projected position and corner-normal pullbacks was below 8.51e−10. The two central differences use rebuilt and frozen meshes, with three fixed random projections per field. Some sweep perturbations still switch the diagonal on the planar end face. All changed triangle vertices in the final 16 blind-cut comparisons lie on that plane within 1e−8 mm.

[Exact commands](bridge_commands110.json) run from the CAD root with CPU execution. The intermediate release run had two documentation targets lose their library files while the next build compiled. The report records those errors separately. The final release run passed 1,028 Rust tests with five ignored and 28 selected Python tests. The 27-operation survey, [28 controls](sector_crossing110.json) and [original renderer post](crest_fixed110.json) also passed.
