# Hollow mugs with two curved handle attachments

Three mugs now survive paired radius edits and pass all 42 derivative probes. The 128-segment meshes still miss the 0.05 mm² covariance threshold in two cases. The [resolution sweep](mug_resolution101.json) shows all three passing at 384 and 512 segments. No kernel sampling defaults or acceptance thresholds changed.

## Independent references

The [program](../../../../validation/occt_inner/mug.py) varies outer radius, height, radial wall, floor, handle radius, band thickness and width in mm. It rotates a cylinder, joins a sketched extrusion with concentric arcs, then bores the cup. CadQuery bores first, clips a transverse annulus in half, adds two separate rectangular arms and fuses the parts. A closed form integrates the area of the pads outside the cylinder, the semicircular band and the hollow cup. It supplies volume, area, centroid and independent derivatives.

| Dimensions in program order | 128 segments | 192 | 256 | 384 | 512 |
|---|---:|---:|---:|---:|---:|
| 40, 90, 5, 6, 22, 8, 12 | 0.07823 | 0.04413 | 0.03220 | 0.02367 | 0.00831 |
| 33, 75, 3.2, 4, 17, 5, 9 | 0.04842 | 0.02971 | 0.02316 | 0.01848 | 0.00563 |
| 48, 106, 3.8, 7.5, 29, 9, 17 | 0.15348 | 0.07736 | 0.05072 | 0.03169 | 0.01293 |

Entries are maximum absolute covariance errors in mm² against OCCT. Every mesh in the 18-row sweep, including the coarse 20-segment controls, has opposing directed edges and positive triangle areas. All three [final STEP exports](mug101.json) reimport as valid solids with maximum relative volume error 2.35e−15 and bidirectional sampled boundary distance below 3e−14 mm. Sampling does not bound the distance everywhere.

## What failed

* [Before](mug98.json), all three gradient trials stopped on a union fallback. [Instrumented runs](mug_trace101.json) show eight open edges and six overused edges after subtracting 0.00005 mm from the base radius. A previous cut left a collinear edge. One extra crossing made the splitter select the gap before the upper arm. When the crossing count is odd the splitter now uses adjacent hits if both match the recorded trim within 2e−6 mm in either direction. All 15 nominal and perturbed radius builds now return meshes.
* Intersecting an infinite handle end plane with the cup generated points outside the finite arm. The one-sided exclusion now includes planar faces bounded by planar neighbours in a curved solid. The [forward velocity check](mug_velocity101.json) compares the base model against frozen central differences at 1e−4 mm. Twelve vertices had incorrect outer-radius and wall derivatives.
* [Fresh and frozen fields](mug_fields98.json) disagreed for 1,212 vertices under a height change and 788 under a handle-radius change on the base mug. A strip between two cuts may touch only pieces of its own cylinder. The tessellator now records the moving end rings for those strips too.

## Derivative checks

At 192 segments with two height subdivisions we differentiate volume, area and centroid with respect to all seven coordinates. Central steps are 1e−4 and 5e−5 mm. Errors divide by the larger of the reference magnitude and (100, 10, 0.1, 0.1, 0.1) in output order. Maximum scaled errors are 8.26e−8 against fresh rebuilds, 8.41e−8 against frozen replay and 0.001124 against either the formula or fresh OCCT differences. The latter two controls agree within 7.02e−9.

[Exact duplicate matching](mug_fields101.json) could not assign 14 of 42 probes. Split corners at the same vertex can separate at floating point precision. The [second check](mug_motion101.json) uses exact common positions and groups normals within 2e−13 for matching only. It requires equal multiplicity and reciprocal nearest neighbours with a factor of two separation. Every slot keeps its original values for differencing. Across 6,716, 6,166 and 7,322 vertices and 10,720, 9,854 and 11,682 normal slots respectively, maximum fresh versus frozen velocity discrepancies were 8.29e−10 and 2.45e−11. Three seeded random projections per field gave maximum autograd discrepancies of 2.72e−9 and 1.68e−12.

## Recovery

The [two starts](mug_fit101.json) were (35, 83, 6, 4, 18, 10, 9) and (45, 98, 4, 8, 25, 6, 15). The base mug supplies noiseless OCCT volume, centroid, covariance, area and bounding box lengths. The [solver](../../../../validation/occt_inner/mug_fit.py) receives the observations, fixed scales, bounds and a start. The hidden vector supplies no parameter penalty. Both native fits at 384 segments recovered every coordinate within 0.00138 mm. The three-point OCCT controls stayed within 1.55e−10 mm. Fit and subsequent additive edit (−3, 5, 0.5, 1, −2, 1, 2) both passed geometry checks. This covers two starts within one known family.

## Reproduction

[PowerShell commands and diagnostic patches](mug_commands101.json) include the parent revision, isolated CPU packages, all controls and the [report check](mug_report101.json). Use separate processes for each command. The original and final 128-segment trials and the exact-duplicate trials exit nonzero by design when a row fails. The final native SHA-256 is `710b59061dc5026da623125c400f0055118e5ab58927aebe9f2992730194effe`.

The release suite passed 1,027 Rust tests with five ignored and 28 selected Python tests. The 27-operation survey and [eight jars](jar101.json), [20 ports](ports101.json), [four rotated windows](window_pose101.json), [six depth fields](depth_fields101.json) and [six notch fields](notch_fields101.json) passed.
