# Circular holes under large translations

[Earlier captures](far_capture.md) of a 31° rotated bracket gained samples as the part moved. At t = 10⁹ mm the two halves of its cylindrical bore faced the wrong way. The 96-segment case now has 298 vertices, 596 triangles and zero incorrectly paired directed edges at every tested offset. The large-placement STEP problem below is separate and remains open.

## Winding and sampling

A strip voted on its winding using f32 display positions. If the coordinates rounded to one point, the vote was zero. Cylindrical strips and rolling corners now use the original f64 positions for this decision. For shared arcs we use atan2 of cross magnitude and dot product, so each endpoint can have its own rounded radius. The integer subdivision test accounts for uncertainty from subtracting large centre coordinates, capped at 0.001 of a segment. See the [arc regression](../../../../crates/vcad-kernel-tessellate/src/edge_samples.rs) and [through-hole test](../../../../crates/vcad-kernel-diff/tests/far_capture.rs).

The [sweep](far_rings167.json) crosses four rotations about Z (0°, 31°, 90°, 177°), four placements t × (1, −2, 3) mm (t = 0, 10⁵, 10⁷, 10⁹), three radii (0.625, 1.25, 2.3 mm) and three resolution requests. All 144 meshes paired every directed edge once with its reverse, with the expected number of wall triangles, each pointing into the bore. Each rim used the same count across offsets. The request sets a lower bound. The 48-segment request gave 64 samples.

| Requested | Rim samples | Max radial error (mm) | Max polygon volume error (mm³) | Max polygon volume slope error (mm²) |
|---:|---:|---:|---:|---:|
| 48 | 64 | 1.93e−7 | 1.82e−6 | 4.20e−7 |
| 96 | 96 | 1.94e−7 | 1.40e−6 | 3.11e−7 |
| 192 | 192 | 1.99e−7 | 1.42e−6 | 3.14e−7 |

Bounds round up. The polygon comparison uses V = h (5w + 42 − k r²), k = m sin(2π/m)/2 for m observed rim samples. The slopes are with respect to width, height and radius. The [OCCT comparison](far_profiles167.json) uses a genuinely circular bore. At 96 samples the volume difference reaches 0.015768 mm³ and the slope difference reaches 0.025228 mm². The maximum absolute slope difference from fresh dcad central differences was below 0.00786 mm² at steps 0.002 and 0.001 mm. These bounds apply to the circular control. The data include the plain and rectangular controls too.

## Recovery without target parameters in the solver

The [30 fits](far_fit167.json) use the known L sketch family and pose. The only target observations are local width, thickness and volume measured on a valid CadQuery Boolean solid. The two starts (12, 6, 1.6) and (16, 3.5, 0.9) mm also set the program defaults. At t = 0, 10⁷ and 10⁹, [Newton updates](../../../../validation/occt_inner/far_fit.py) use native autograd Jacobians and limit each change to half the current dimension. The reference dimensions (14.25, 4.5, 1.25) mm were used to construct the target and score the recovered values. The solver receives no reference parameters. All runs reached a maximum relative observation residual below 2e−8 in at most six evaluations of the measurement vector.

| Six fits per group | Max cut half-width or radius error (mm) | Max OCCT volume error after rebuilding (mm³) |
|---|---:|---:|
| Rectangle | 8.36e−8 | 4.36e−6 |
| Round, 64 samples | 1.005e−3 | 0.035524 |
| Round, 96 | 4.464e−4 | 0.015791 |
| Round, 192 | 1.116e−4 | 0.003963 |
| Round, extrapolated | 2.44e−8 | 1.38e−6 |

The last row uses (4 V₁₉₂ − V₉₆)/3 inside the solver, differentiating both volumes. This cancels the leading inverse-square chord error for the tested uniformly subdivided circles. It is a validation experiment with known sampling ratios, independent of the default kernel volume API.

## STEP sign and placement remain separate checks

The [native export test](far_step167.json) rebuilds every fit locally and all 20 displaced fits in world coordinates. All 50 imports reported one valid solid. Maximum vertex-to-opposite-face distance in either direction was below 4.61e−7 mm against OCCT at the recovered parameters. This only samples vertices. **One import had negative signed volume.** For fit 23, OCCT classified a known material point outside and the infinite point inside. Its signed volume after translation back was −487.500145 mm³ versus expected +487.500155 mm³. The local export of that fit passed.

The [frame controls](far_frame167.json) at t = 10⁹ distinguish translating the file's points before import from moving the already imported shape. All ten native files with the placement subtracted from their 3D Cartesian points before import passed orientation and validity. Eight of ten equivalent CadQuery STEP exports at the same placement inverted on OCCT reimport. Moving local files out by editing points at 16, 17 or 18 significant digits gave six, eight and eight inversions respectively. Those coordinate edits are diagnostic only. They do not establish a unique cause.

A [single-instance STEP experiment](far_placement167.json) kept the local B-rep and stored its translation in the assembly. All 20 had correct placement and positive volume, with correct inside and infinite-point classifications. All ten at 10⁷ passed OCCT validity. All ten at 10⁹ failed validity with 40 unorientable faces between them. Detaching the placement gave 20 valid solids and maximum volume error below 4e−13 mm³. The geometry is precise locally. At this scale a single f64 increment at z = 3 × 10⁹ exceeds the recorded 1e−7 mm edge tolerance. This experimental representation is confined to validation. The production STEP writer is unchanged.

## Reproduce

Run the [PowerShell commands](far_commands167.json) in order from the CAD root. The [numerical audit](far_report167.json), [integration cases](integration_report167.json) and [regression log summary](far_regression167.json) identify package 167 by extension SHA-256 `aae6d3133912330fa8925b3e88d4949bdb743a9b36771b299dcb850c4dd05ef7`. The workspace run passed 1,079 Rust tests with four ignored. All 28 selected Python tests and the 27-operation survey passed. The ignored tests were [exercised separately on an earlier baseline](far_mass.md).
