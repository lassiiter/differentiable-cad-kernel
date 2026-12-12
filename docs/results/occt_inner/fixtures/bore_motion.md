# Mesh motion around a round roof opening

The [previous cut](bore.md) crossed three grid thresholds. Repeating all 80 central comparisons at 24 and 128 segments now preserves every triangle. Maximum disagreement between replayed and rebuilt positions was 1.29e−14 mm. The maximum fresh volume-gradient error fell from 0.01083 to 2.03e−7. All ten STEP files again passed the geometry checks. The 18 versus 16 edge split remains.

## Replacing the snapped guide

A normalized ellipse determines the angular ordering. Each interior ray interpolates between two actual trim vertices in the spline chart. Along each inset side, points slide toward the projected rim, with zero weight at corners and full weight at mid-side. Capture stores the two rim anchors, interpolation fraction and sliding weights. Nonpositive triangle areas still reject the grid.

For a rim position `x = S(q, θ)`, the tangent matrix maps chart velocity to `x′ − Sθ`. The second solve removes the surface acceleration, mixed partials and chart curvature before recovering chart acceleration. Reverse mode sends the transposed solve to the anchor and subtracts the fixed-chart surface contribution. Split normals use the moving position. A Rust test compares simultaneous control, centre and radius motion near a corner on unequal non-unit parameter domains.

| Maximum absolute difference | 24 | 128 |
|---|---:|---:|
| Vertex velocity vs frozen central | 1.51e−9 | 1.51e−9 |
| Vertex acceleration vs frozen central | 4.32e−7 | 4.97e−7 |
| Reverse vs forward position projection | 9.33e−15 | 5.07e−14 |
| Reverse vs central position projection | 1.04e−9 | 1.59e−9 |
| Mesh volume derivative vs fresh central | 2.02e−7 | 2.03e−7 |
| Mesh second derivative vs frozen central | 0.000131 | 0.000448 |
| Mesh volume vs exact integral, mm³ | 0.12790 | 0.00865 |
| Mesh gradient vs exact integral gradient | 0.11328 | 0.00638 |
| Mesh diagonal curvature vs exact integral | 0.02922 | 0.00262 |

The discretization error remains measurable. At 24 segments the previous maximum gradient error was 0.09317. At 128 it was 0.00662. The fixed 384-station circle also limits convergence.

## Extra stress tests

Three radii (0.5, 2 and 3.9 mm), nine placements (centred or 0.1 mm from each wall on either axis) and two resolutions yield 54 captures. With fixed outer points, 24 near-corner placements missed the ray grid. All 54 used it after adding sliding sides. These are capture checks only.

The [normal probe](../../../../validation/occt_inner/bore_motion.rs) at 24 segments checks individual directions and a combined direction with nonzero rise and radius acceleration at both step sizes. Seven of eight shapes completed, yielding 70 pairs. The maximum corner-normal derivative error was 4.60e−8 and the projected reverse error against fresh central differences was 1.18e−6. Forward and reverse projections agreed within 1.74e−14. Maximum position acceleration error was 5.42e−7.

**One additional shape failed the correspondence assertion.** For radius 0.5 at (0.6, 9.4), rise 2 and rotation 23°, the first X perturbation changed corner order. The independent position probe found changes only on the flat bottom (face mask 1), for both steps in X and radius. The entire shape is excluded from the normal maxima. See the failed process and the eight separate position rows below.

## Evidence

Use the [PowerShell commands](bore_commands159.json) and the [original Rust probe](../../../../validation/occt_inner/roof_bore.rs) with the [OCCT comparison](../../../../validation/occt_inner/roof_bore.py). The [fixed outer grid](bore158.json) and its [stress control](bore_motion158.json) precede the [sliding grid](bore159.json) and [expanded stress checks](bore_motion159.json). The [audit](bore_report159.json) includes the isolated flat-cap changes and focused test results.
