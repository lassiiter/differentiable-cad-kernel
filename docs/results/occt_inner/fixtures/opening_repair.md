# Through-cut edge pairing and dense corner derivatives

Rounds 53 and 54 follow [the polygonal opening study](openings.md). The [PowerShell commands](opening_repair_commands54.json) include the base commit, intermediate patch, failure repro and package builds. Run individual commands in order from the CAD root with release dependencies cached. The [checked summary](opening_repair54.json) contains binary hashes, Rust results, Python results and the 27-operation CPU survey. Reconcile the raw JSON with `validation/occt_inner/opening_repair.py` as in the final command.

## Two repaired defects

* **Raw Boolean topology.** The [old counts](opening_summary52.json) showed 16 unpaired half-edges per rectangular through cut. The new sewing pass checks both cap holes and the full ring of cutter quads, reverses the wall loops together and preserves the cutter surface frames. Planar tessellation respects the resulting outward traversal. The [topology probe](opening_repair54.json) now finds zero open half-edges on both the raw and rounded parts. Boolean subtraction and sketch extrusion each report 24 of 24 edges blended for one opening and 36 of 36 for two. The rounded Euler characteristics are 0 and −2.
* **Dense corner samples.** The first latitude at a 1 mm spherical fillet and 256 segments has adjacent points about 0.00060 mm apart. Reusing a 0.001 mm weld collapsed distinct samples. The precise three-sided spherical grid now uses 1e−8 mm for sample and topology matches. The Rust test counts 65 samples in the first quarter ring. The triangular opening grew from 84,615 to 84,871 vertices. At a radius step of 5e−5 mm the scaled volume derivative error against a fresh build fell from 1.53e−5 to 1.76e−8 or less. Compare [52](opening_resolution52.json), [53](opening_resolution53.json) and [54](opening_resolution54.json).

The [intermediate stencil](opening_stencil53.json) and [final stencil](opening_stencil54.json) test 192 and 256 segments. At 1e−4, 5e−5 and 1e−5 mm every frozen point matched a distinct fresh point within 8.94e−15 mm. Between 298 and 536 triangles changed after remapping. Scaled derivative discrepancies stayed below 4.39e−8 fresh and 2.05e−8 frozen. Scaling divides by the larger of 100 and the absolute reference derivative. At 1e−3 mm the fresh checks still pass but the frozen plan rejects movement beyond its 0.001 mm correspondence limit. The scripts preserve these failures. The analytic 0.002 error gate still fails for 32 through 128 segments and passes at 160, 192 and 256. The 256 error against OCCT is 0.000484 or less.

## Independent comparisons

| Check | Result on 54 |
|---|---|
| [24 geometry cases](openings54.json), [12 clearance cases](opening_limits54.json), [fits and edits](opening_fit54.json) | 36 valid shape comparisons and eight expected refusals. Worst sampled two-way STEP distance 1.07e−14 mm. Relative volume error ≤1.26e−15 STEP and ≤4.13e−5 mesh. |
| [Two imperfect starts](opening_fit54.json) | Each of sketch, Boolean and OCCT solved for six dimensions from volume, moments and area. The target dimensions only generate observations and score predictions. Largest native error 0.001628 mm or less, OCCT below 3.28e−12 mm. |
| [192-segment gradients](opening_grad54.json) | 72 probes across six openings. Maximum scaled discrepancy below 0.000883 against OCCT and analytic derivatives, below 2e−8 against both native finite differences. |
| [Rectangular](opening_fields54.json) and [polygonal](polygon_fields54.json) material grids | 104,070 positions and 128,078 corner normals across twelve cases. Projected derivative errors below 3.59e−9 and 4.22e−10 respectively. |
| [Mixed](mixed_fields54.json), [chord](chord_fields54.json), [pocket](pocket_fields54.json) and [bore](bore_fields54.json) controls | All 17 pass. Release suite 1,007 passed and four ignored. Python selection 28 passed. |

## Additional failure found by rotating sharp cuts

The [52](opening_sharp52.json) and [54](opening_sharp54.json) sharp cases rotate around (1, −2, 3) by 31 degrees before or after cutting one or two rectangular openings. All four area, centroid and volume Jacobians agree with the rotated analytic calculation and OCCT differences within 1.72e−9 scaled on 54. The single hole cut after rotation has a triangle of area 3.48e−14 mm² on both builds. In local coordinates its three points share y = −16 and z = 0.

In the [44-case sweep](opening_turn54.json), all STEP checks pass but eight meshes fail the minimum area test. At 144.3 degrees three directed edges also fail. The largest sampled boundary error of 9.33e−7 mm occurs at 0.0001 degrees, close to the 1e−6 mm gate. These sampled checks do not establish a continuous distance bound.
