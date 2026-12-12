# Closing side openings and retaining the cylinder rows

The [wall notch comparison](notches.md) found missing reciprocal half-edges on all six native models, even though the STEP files imported as valid solids. The same six programs now have **zero unpaired half-edges**, down from 144. The [native audit](../../../../validation/occt_inner/notch_stars.rs) checks that each vertex has a single cycle of outgoing half-edges, each edge has two opposite uses, all face loops own the expected half-edges and each part has Euler characteristic two. It also rejects reported degradation to a mesh. The [verified counts](notch_links97.json) total 4,756 vertices, 4,816 edges and 72 faces.

## Why matching the edge count was insufficient

The stock face and cutter face followed the opening in the same direction. The repair checks for unique endpoint pairs on planar tool walls crossing planar and cylindrical stock faces. It follows existing twins through the reversed wall patches and cavity. The entire set changes traversal together. This preserves the existing interior edge identities and surface orientations. The change skips configurations with missing or ambiguous mates on the reversed walls or unsupported adjacent surfaces.

| Trial | Result |
|---|---|
| [94](notch_report94.json) | Each solid notch had 16 unpaired half-edges. Each hollow notch had 32. |
| [95](notch_fields95.json) | Direct inspection counted zero missing links. Two hollow builds switched to a mesh fallback, and the third did so on perturbation. |
| [96](notch_links96.json) | Keeping the original first vertex passed exact topology and all field comparisons on the returned samples. It dropped 734 positions and 734 normal slots across the hollow parts. |
| [97](notch_fields97.json) | Reversing the full vertex sequence preserves the physical closing edge, including the generator linking the two cylinder rails. All 6,288 positions and 11,164 normal slots returned. All 48 field comparisons passed. |

The [Rust regression](../../../../crates/vcad-kernel/tests/closed_ports.rs) checks the mid-height row against the number of inner rim samples, excluding its two end generators. Comparing positions within a single build can miss a lost row. The [verifier](../../../../validation/occt_inner/notch_links.py) therefore also requires all six sets of counts to match trial 94. Maximum differences between fresh and frozen velocities were 1.30e−10 for positions and 9.56e−12 for normals. The maximum random projection errors against reverse mode were 5.67e−10 and 9.66e−13 respectively.

## Independent rotations

For [six more cases](notch_yaw97.json), the [native program](../../../../validation/occt_inner/notch_yaw.py) rotates only the cutting box by 29°, −74° or 150°. The OCCT control cuts along X and rotates the finished solid. The analytic control rotates the first moment while preserving volume and area. Stencils include yaw in degrees. The other [two](port_notch97.json) and [four](notch_sweep97.json) cases use the unrotated tool at three sets of dimensions.

| Largest observed error | Six unrotated | Six rotated |
|---|---:|---:|
| Relative STEP volume | 2.95e−16 | 8.85e−16 |
| Relative mesh volume | 8.37e−5 | 8.22e−5 |
| Sampled boundary, either direction (mm) | 8.19e−15 | 1.16e−14 |
| Scaled gradient vs fresh rebuild | 1.25e−8 | 1.03e−8 |
| Scaled gradient vs frozen replay | 1.39e−8 | 9.86e−9 |
| Scaled gradient vs OCCT | 5.58e−4 | 2.10e−4 |

All 108 integral stencils passed. The [common comparison](../../../../validation/occt_inner/bore_grad.py) uses two central steps for volume, area and three centroid coordinates. The [rotation data](notch_yaw97.json) records the scaling floors, tolerances and perturbed values. Boundary sampling does not bound the unsampled surface. The full vertex and native topology audits above cover the unrotated set.

## Five-parameter recovery

The [solver](../../../../validation/occt_inner/notch_fit.py) observes OCCT volume, centroid, covariance and area. The starts are (14, 2.9, 1.8, 7, 14°) and (23, 1.4, 3.7, 10.7, 66°) in order of height, wall, half-width, cutter start X and yaw. Lengths are in mm. The withheld vector (18.5, 2.15, 2.8, 9.4, 38°) supplies observations and scoring only. Both solvers share the bounds, scales and objective. The reference solver uses three-point differences of OCCT solids. The native solver uses mesh autograd.

Both [native fits](notch_fit97.json) converged within 0.000112 mm and 0.000214°. The OCCT fits stayed within 2.67e−13 mm and 5.33e−13°. The recorded final Jacobians had five positive singular values. Mesh, STEP and both boundary directions passed at each native estimate and after adding (1.5, −0.25, 0.5, −0.8, 25°). This checks a known family with noiseless observations, fixed stock radius and a fixed tool length.

## Reproduction

Use the [final PowerShell commands](notch_link_commands97.json) from the CAD root. The [previous manifest](notch_link_commands96.json) contains the rejected 95 trial and the commands for 96. Both historical patches apply independently to `6124d848`. Run the commands individually as the test blocks return their own exit codes. The pinned CPU extension SHA-256 is `d6e09d5324f89e5587390aaa760eda714756e24623a9c7f1884173cf50a6067b`.

The final run recorded 1025 passed Rust tests with 5 ignored in the default release run, and 28 passed Python tests. The [summary](notch_links97.json) includes the 27-operation survey. The [20 port checks](ports97.json), [two port recovery starts](port_fit97.json), [nine shell cases](offset_shells97.json) and [eight jar controls and hollow exports](jar97.json) passed. The sharp hollow jar at 105 mm imported as one valid solid at 401383.654044 mm³.
