# Mass properties far from the world origin

For a 4 × 3 × 2 mm box at (10⁶, −2 × 10⁶, 3 × 10⁶) mm and density 2.5, the centroidal Ixx must be 65. The baseline Python capture returned −41,723.375. The revised integration gives 65.00000000000001. Direct OCCT measurement at this placement gave 64.84375 and deteriorated further at larger offsets. We retain those readings and check translated values against the exact box formulas.

## Separating arithmetic from mesh capture

The [Rust probe](../../../../validation/occt_inner/far_mass.rs) supplies closed f64 meshes directly. There are eight placements (zero, then powers of ten from 10³ through 10⁹ along (1, −2, 3)), two rotations (0° and 37° about Z) and three motions. The motions are width growth, rigid translation, and coupled translation and dimension changes with nonzero acceleration. The [reference driver](../../../../validation/occt_inner/far_mass.py) uses closed-form mass properties, complex-step differentiation of those formulas, an independent Torch volume gradient and local-frame OCCT central differences at 0.001 and 0.0005. Maximum absolute local OCCT difference across volume, mass, centroid and central tensor rates was 6.05e−5 or less.

The integrators choose a referenced vertex as the tetrahedron apex before taking products. Dual values include the motion of that frame. Central moments use local coordinates, then the parallel-axis shift reconstructs origin inertia. Each vertex's volume gradient accumulates one third of each incident oriented triangle's area vector. This formula assumes a closed, consistently oriented mesh. No interpretation of open triangle soups as solid volumes is intended.

| Maximum absolute error on closed meshes | Baseline, 0° | Revised, 0° | Revised, 37° |
|---|---:|---:|---:|
| Volume | 1.74e11 | 0 | 1.34e−7 |
| Centroid component | 7.51e8 | 0 | 2.39e−7 |
| Central inertia component | 2.12e29 | 1.78e−14 | 2.09e−6 |
| Central inertia rate | 9.43e20 | 8.53e−14 | 2.27e−6 |
| Forward volume rate | 763 | 3.56e−15 | 3.18e−7 |
| Contracted volume rate | 1.02e3 | 7.11e−15 | 3.18e−7 |
| Volume second derivative | 80.67 | 0 | 2.48e−7 |

Rotated coordinates incur rounding when added to the large offset before integration. The [baseline](far_mass164.json) and [revised rows](far_mass165.json) include full tensors, individual gradient components and separate capture tests. Eight of 16 native box captures still had incorrect mesh counts or unmatched edges. Some captures had no triangles and nonfinite fields, recorded as null. Integration cannot recover geometry lost before this stage.

## Supplemental Rust checks

The four tests excluded from the baseline release suite were invoked explicitly. The two arc-fillet diagnostics reported a closed 28,112-triangle mesh with zero boundary and non-manifold edges. The trace counted zero generic junctions. Their exit status alone would not check these counts. The [six OCCT cavity imports](void_external164.json) passed the 0.001 relative volume limit. The [flywheel optimizer](flywheel164.json) passed in 186.54 s. At its printed endpoint (12, 4.9586) mm, smooth mass is down 13.305% with a 0.597% inertia shortfall under the penalized objective.

Use the [PowerShell commands](far_commands165.json) for the two builds and the [audit](far_report165.json) for the raw diagnostic logs, binary hashes, maxima and three focused mass tests.
