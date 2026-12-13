# Inverse fit of a quarter-circle cut

The [solver](../../../../validation/occt_inner/corner_fit.py) estimates width, depth, height and cut radius from OCCT volume, centroid, covariance and area. Both starting vectors, bounds and residual scales are fixed. The withheld dimensions enter observation generation and scoring only. The cutter overlaps the ends by 2 mm on the native side and 5 mm on the OCCT side.

| Method | Objective evaluations for the two starts | Largest absolute parameter error (mm) |
|---|---|---:|
| OCCT three-point differences | 6, 7 | 3.84 × 10⁻¹³ |
| Native autograd, request 192 | 6, 9 | 0.000661 |
| Native autograd, request 384 | 6, 9 | 0.000661 |

The [six fits](corner224.json) all passed. Values are upper bounds rounded up. At the recovered dimensions and again after adding (2, −1, 0.8, 0.6) mm, the eight native STEP exports each imported as one valid solid with one shell. The volume agreed with OCCT at recorded precision and two-way sampled edge-to-shell distance stayed below 8.92 × 10⁻¹⁵ mm. This compares shape implementations at matching dimensions, independently of fit error.

## Resolution discrepancy

At the withheld dimensions (26.3, 19.7, 17.2, 5.4) mm the corner lies on a quarter circle. The smooth volume is height times (width × depth − π radius²/4). Against that derivative the largest relative discrepancy of OCCT central differences was below 6.55 × 10⁻¹¹. Both 0.0001 and 0.00005 mm steps were used. Autograd agreed with fresh captures within 2.67 × 10⁻¹⁰ relative but differed from OCCT by up to 0.000245 relative.

The [density sweep](corner_density225.json) requested ten segment counts between 16 and 512. Every mesh had 130 vertices and 41 angular intervals at the lower cut rim. Replacing π/2 in the radius derivative by the sum of the sines of the measured intervals gives the polygon derivative for fixed angles. It matched autograd within 1.14 × 10⁻¹³ mm² across all four columns. Increasing the segment request did not reduce this discretization error. This remains open.

The [summary](corner_summary225.json) and [PowerShell commands](corner_commands225.json) use [package 223](shell_check.md).
