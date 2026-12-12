# Circular through cuts in polynomial roofs

On baseline `c20eb774`, the cut at (5.5, 5) with radius 2 and rise 2 fell back to 10,206 faces. The new path returns seven faces. The exact integral gives 942.855336636 mm³.

## Geometry

The cutter must be a canonical three-face cylinder passing completely through one affine planar grid with a clamped, single-span polynomial height field. We check clearance from all sides and both ends, accept either direction normal to the base and cap the sum of surface degrees at ten. Other cases, including blind and oblique cuts, retain the existing paths.

Each rational quadratic quarter-circle is substituted into the tensor Bernstein basis in homogeneous coordinates, giving a rational spline of degree twice the sum of the surface degrees. Four such curves trim the roof. The bottom circle, seam and reversed cylindrical wall close the shell. The native mesh samples 96 intervals per quarter. Tests include points between stored vertices.

The independent CadQuery model cuts a 12 × 10 solid with height `8 + 16 z u(1-u)v(1-v)`, where `u = X/12` and `v = Y/10`. The analytic reference subtracts the disk integral using its second and fourth central moments. Parameters below precede rotation about X and translation by (2, −3, 1).

| Angle in degrees | Rise | Centre X | Centre Y | Radius |
|---:|---:|---:|---:|---:|
| 0 | 2 | 5.5 | 5 | 2 |
| 23 | 2 | 5.5 | 5 | 2 |
| −31 | 1.15 | 3.1 | 6.7 | 1.45 |
| 57 | −1.3 | 7.1 | 4.2 | 2.65 |
| 0 | 0 | 6 | 5 | 2 |

All ten STEP reads returned one valid solid with one shell, seven faces, four spline edges and a circle. OCCT splits the intersection differently. The native files have 18 edges versus 16 on the reference, so strict edge counts disagree. The largest sampled boundary distance in either direction was 5.58e−8 mm. This is a sampled check. Maximum volume differences from the integral were 6.67e−8 mm³ on independent cuts and 1.67e−6 mm³ on STEP readback with Gauss–Kronrod integration. Independent OCCT central differences at 0.01 and 0.005 differed from the analytic first and diagonal second derivatives by up to 8.00e−5 and 0.00179.

## Differentiation

With only the geometry change, forward and reverse agreed while vertex velocities missed finite differences by over 0.08. Two incident surface equations leave motion along the intersection undetermined. The new angular constraint preserves the cylinder generator at the rim. The mesh uses consistent angular ties and a quantized interior guide. The actual rim remains on the cut.

Absolute maxima over four parameters and two central steps (0.0005 and 0.00025) per shape follow. Frozen checks evaluate the captured plan at edited parameters. Fresh checks rebuild it.

| Quantity | 24 | 128 |
|---|---:|---:|
| Frozen vertex velocity error | 1.51e−9 | 1.51e−9 |
| Frozen vertex acceleration error | 2.01e−7 | 2.01e−7 |
| Forward vs reverse projection | 1.07e−14 | 7.67e−15 |
| Reverse vs frozen projected difference | 1.13e−9 | 7.62e−10 |
| Frozen volume derivative error | 2.31e−7 | 2.35e−7 |
| Frozen volume second derivative error | 0.000117 | 0.000372 |
| Fresh volume derivative error | 2.31e−7 | 0.01084 |
| Mesh volume vs integral, mm³ | 0.10477 | 0.00847 |
| Mesh gradient vs analytic | 0.09317 | 0.00662 |
| Mesh diagonal curvature vs analytic | 0.19315 | 0.03939 |

**Three of 80 fresh pairs changed connectivity.** At −31° and resolution 128, the X step of 0.0005 and both radius steps crossed a guide threshold. The largest fresh derivative discrepancy was 0.0108315. The other 77 pairs agreed within 2.35e−7. The frozen derivatives do not account for remeshing.

## Reproduction

Use the [PowerShell commands and control reconstruction instructions](bore_commands157.json) with the [Rust probe](../../../../validation/occt_inner/roof_bore.rs) and [CadQuery comparison](../../../../validation/occt_inner/roof_bore.py). Controls 154, 155 and 156 isolate fallback, geometry alone and the angular constraint. See [individual rows, file hashes and reference measurements](bore157.json) and [audit and five focused Rust tests](bore_report157.json).
