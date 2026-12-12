# Partial revolutions against OpenCASCADE

The baseline exported a faceted sector. In the [four-profile repeat test](step_profiles58.json) all eight partial cases missed the property limits despite valid STEP imports. Maximum relative volume error was 0.00641315. The [separate five-profile baseline](sectors58.json) failed all ten STEP property checks and all ten derivative checks.

## Geometry and material motion

The new construction sweeps each straight generator onto its plane, cylinder or cone. Segments on the axis have no swept area. Two meridian faces close the shell. An annular quarter-turn has six faces, including two cylinders. The old 34-face assertion failed on the first trial. Its replacement also checks closed edge pairing and Euler characteristic. Both logs are in the [summary](sector_summary62.json).

- [Trial 60](sectors60.json) passed 10/10 STEP comparisons. Two tip meshes and all derivative checks still failed. [Eight repeated writes per profile](step_profiles60.json) exposed unstable merged edge ordering on all eight partial cases.
- [Trial 61](sectors61.json) paired adjacent angular rails directly, used a fan at an axis endpoint and preserved the two distinct trim planes during surface matching. Sorted edge reconstruction restored [repeatable bytes](step_profiles61.json). All 25 regular cases passed, including the [field probes](sector_fields61.json) on a ten-case subset and [recovery](sector_fit61.json) on the cup. The [limit sweep](sector_limits61.json) still found five failures at 0.01°, 0.1°, 1°, 359.999° and 359.9999°.
- Build 62 uses the ordered rail topology for frozen correspondence, with a signature and distance check, tighter welding and explicit start and end roles. The rim's tangential velocity follows the axis and the interpolated angular motion of both meridians. The reverse pass distributes that constraint back to both planes. The Rust motion test exercises individual velocities and weighted pullbacks.

## Final evidence

The [25 cases](sectors62.json) cover a tube, frustum, hollow taper, shoulder and pointed cone at 32.3°, 90°, 180°, 227.5° and 348°. The suite includes reversed outlines and rotations around (1, −2, 3). CadQuery revolves each outline independently in the XZ plane. Every STEP import was a valid single solid with one shell. Each mesh passed the directed-edge and triangle checks. The largest distance sampled in either boundary direction was 1.435e−14 mm, with maximum imported tolerance 1e−7 mm. These samples do not bound the continuous Hausdorff distance.

| Maximum error vs OCCT | STEP | Triangle mesh |
|---|---:|---:|
| Relative volume | 4.27e−15 | 1.668e−4 |
| Relative area | 1.00e−15 | 1.070e−4 |
| Centroid (mm) | 1.82e−14 | 1.598e−4 |
| Covariance (mm²) | 2.71e−13 | 8.141e−3 |

For volume, area and three centroid coordinates, compare all five parameter columns at central steps 1e−4 and 5e−5 in mm or degrees. The second radius is inactive on the tip. Divide the absolute derivative error by the larger of reference magnitude and the respective floor (100, 10, 0.1, 0.1, 0.1). The maximum scaled native error was 1.186e−8 against either fresh or frozen mesh differences and 3.799e−4 against either OCCT differences or signed polygon integrals. OCCT differences agreed with the integrals to 1.129e−9. The mesh discretization matters even when its derivative is accurate.

[Field checks](sector_fields62.json) matched 5,806 positions and 11,688 position/normal pairs one to one on ten cases. A singular tip uses the kernel's axial normal convention. Seeded random projections at steps 1e−5 and 5e−6 gave maximum absolute gradient discrepancies below 1.62e−9 for positions and 1.05e−10 for normals across fresh, frozen and independent analytic samples. The projections test selected combinations of Jacobian rows.

[All 12 tube angles](sector_limits62.json) from 0.01° through 359.9999° passed geometry and inscribed-volume derivative checks. The largest absolute difference from fresh or frozen angle differences was 4.45e−7 mm³/degree.

## Inner loop

[Two fits and their OCCT controls](sector_fit62.json) use bounded least squares on volume, centroid, the six independent covariance entries and area. The native solver receives an autograd Jacobian. The control uses three-point differences of rebuilt OCCT models. The withheld vector (8.7, 13.3, 17.6, 213.5, 18.2) supplies the observations and scoring only. Starts are (6, 10, 13, 139, −11) and (12, 16, 23, 289, 40), in mm for radii and height, then degrees for sweep and pose. Both use the same fixed scales and bounds without a parameter penalty.

Largest recovered native errors across starts were 0.000376 mm and 0.000102°. The OCCT controls stayed within 1e−12 in each coordinate. Both native fits also passed property and sampled boundary checks after multiplying their own estimates by (0.9, 1.05, 0.85, 0.67, −1) on the same graph. This is recovery from exact synthetic mass properties.

## Reproduction and limits

[Commands and historical patches](sector_commands62.json) give PowerShell blocks from the CAD root. The final CPU extension SHA-256 is `108e8ec74b341e9e84a0b11878dbb8c21fbee482903bbd5799c613814fad20a9`. Run the final blocks in order, with pytest isolated from concurrent benchmarks. The summary additionally checks historical packages and evidence. [Repeat exports](step_profiles62.json) gave one digest per profile and angle over eight writes each. The first file per case was checked against OCCT. [32 hollow-taper exports](step_repeat62.json) also repeated the earlier digest. See [revolutions](revolved62.json), [rulings](rulings62.json), [taper motion](taper_motion62.json) and [dense probes](dense_fd62.json) for full-turn controls.

The [summary](sector_summary62.json) records the 27-operation survey, 1,010 passing Rust release tests with four ignored, and 28 passing Python tests across gradcheck, boolean intersections and simulation export.

The partial strips currently use 192 angular intervals irrespective of circle_segments and do not subdivide by height_segments. This keeps correspondence stable across angle edits but limits mesh resolution control. These checks concern straight generators in a radial half-plane. They do not establish curved sketch support, differentiation through a topology change at 360°, general second-order rotation derivatives or coverage of every kernel operation.
