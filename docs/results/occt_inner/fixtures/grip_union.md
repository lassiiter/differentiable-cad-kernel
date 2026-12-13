# Native handle unions on tapered vessels

The [reported curved grip](grip_recheck.md) now imports as **one valid solid in one shell, 299816.323363 mm³**. Its independent OpenCASCADE union measures 299816.323368 mm³. The original error was 0.11697% with the grip detached. Both grips and their 10% height edits now pass the [public Python export](handles250.json). Use CPU build 250 at `target/occt_inner/pkg250`, Python 3.12.11, extension SHA-256 `8e4eb3f59aceb80dc2f90491e85850bde8baf477543c63d76b57d4a177dffc22`. Run the [build and test commands](grip_commands250.json) from the CAD root to reproduce.

| Model | Native STEP mm³ | OCCT union mm³ |
| --- | ---: | ---: |
| Curved | 299816.323363 | 299816.323368 |
| Curved taller | 324806.688855 | 324806.688858 |
| Straight | 177633.380019 | 177633.380020 |
| Straight taller | 191862.657654 | 191862.657655 |

Across these four, maximum relative volume errors are 1.84e-11 against OCCT and 4.22e-15 against the independent chord integral. Maximum relative area error is 1.47e-12. The worst sampled distance in either direction is 5.14e-13 mm. The [46 transfer checks](join250.json) all produced accepted files without fallback. Those checks include 32 curved grip unions across two heights, two operand orders, four stock rotations and two APIs, plus 14 component and cylindrical controls. This is stronger than the test's historical allowance for explicit refusal. The [metrics collector](grip_metrics250.json) checks every result.

## Domain

The [Boolean implementation](../../../../crates/vcad-kernel-booleans/src/cone_prism.rs) recognizes an intact cup with coaxial conical walls expanding toward the rim. A polygonal extrusion straddles a radial plane. At least two separated horizontal stems terminate strictly inside the material and clear the cavity. The other panels stay outside the cone. The operation is union in either order. Inclined crossings, tangent contacts, cavity breaches, other stock profiles and other Boolean operations remain on existing paths.

The original support surfaces are retained. Every opening has circular top and bottom edges and hyperbolic sides. Each circle of the stock has a paired edge shared by the plane and cone. The [wall mesh](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) connects successive openings in angular order. All four rims on this stock use at least 320 samples, bounding the unit-radius sag by 5e-5. This increases the curved example at 192 requested segments from 1,350 to 1,990 vertices. The [32 resolution checks](grip_density250.json) span requests from 64 through 768 with the existing 512 upper limit. All have paired edges. The largest relative mesh volume and scaled OCCT gradient errors are 4.98e-5 and 0.000325.

## Differentiation

The [seven-parameter test](../../../../validation/occt_inner/grip_gradient.py) varies both cup radii, height, three grip translations and assembly yaw. The grip outline stays fixed. The [56 probes](grip_grad250.json) use two grips, two operand order and resolution combinations and central steps of 0.0001 and 0.00005. All four meshes have paired, oppositely directed edges and Euler characteristic zero, as expected for one through opening. Signed-volume derivatives differ from fresh meshes by at most 6.12e-6, frozen replay by 9.32e-6 and OCCT by 0.000314 after division by max(1, absolute native derivative). The fixed thresholds are 1e-5 for mesh differences and 0.001 for the solid comparison.

The [48 pose probes](grip_pose250.json) vary stock spin, grip spin and assembly tilt separately, including odd resolution. All 104 probes compare reverse-mode positions and split normals against fresh central differences with reciprocal correspondence. The maximum absolute errors in the seeded projections are 6.06e-9 for positions and 3.76e-11 for normals. [Replay](../../../../crates/vcad-kernel-tessellate/src/frozen.rs) follows the grip planes on the outer cone and the stock seam on the inner cone. The [seed conversion](../../../../crates/dcad-core/src/seed.rs) preserves axial rotation on that inner cone.

## Additional recovery test

The [bracket experiment](../../../../validation/occt_inner/bracket_fit.py) fits an eight-vertex prism on a fixed tapered stock. OpenCASCADE supplies four moments of the full union, integrating x, x² − y², x(z − 60) and xy. Each vanishes for the bare rotationally symmetric stock. The solver receives those measurements, a fixed manufacturing profile and an imperfect start. It differentiates signed tetrahedron sums with Torch and takes least-squares steps with backtracking. Extent, lower stem elevation, extrusion depth and lateral offset are all unknown. True dimensions are reserved for measurement and scoring.

**Four of eight fits fail the 0.01 mm dimension or 0.02 mm sampled boundary limits.** The [raw traces](bracket_fit250.json) cover two shapes, two starts and 320 or 512 segments. The two starts agree within 4e-10 mm for each shape and count. For the bracket at −1.2 mm offset, the largest dimension error is 0.02392 mm at 320 and 0.01702 mm at 512. The largest boundary sample discrepancy is 0.02811 mm. All scaled moment residual norms are below 8e-6. Better convergence of the optimizer alone cannot certify accurate geometry. The [bracket commands](bracket_commands250.json) include the failing run.

## Failures retained for reproduction

1. The [standalone construction](grip_shell.md) initially left 320 unpaired edges. The [first stacked mesh run](grip_shell245.json) still missed the openings because adding a loop clears prior trim stations. [Registering stations last](grip_shell245b.json) closed all four meshes on that binary.
2. The first Boolean recognizer used the wrong normal for the interior floor and [rejected all four](handles246.json). The [parameter tests](grip_grad246.json) record the corresponding rejections. After correcting the normal, [all exports](handles247.json) passed. [Replay](grip_grad247.json) still produced a false yaw derivative as large as 17.005 mm³ per degree. Only [24/32 density checks](grip_density247.json) passed.
3. The [next build](grip_grad248.json) fixed replay and raised sampling density. [Keeping the inner spin](grip_grad249.json) reduced the remaining projection errors. [Separate rotations](grip_pose249.json) exposed a floor center that stayed fixed under tilt. The revolution's original annular cap used a polygon of unpaired points. The paired circles now classify the sampling seams as regular rim nodes and both fan centers as disk centers.

[Intermediate sources](grip_sources250.json) start from the listed base. Write each source array as lines with a trailing newline. For 245 use strip245_247 for cone_strip.rs. For 245b apply fixture245b. For 246 also use module246 for cone_prism.rs and the new module declaration and dispatch from this commit. For 247 apply edits247. The source file lists the remaining changes for 248 and 249. Use this commit's Python harnesses throughout. Commands with failing checks return 1. The diagnostic Rust probes require the Cargo library suffixes for that build.

[Regression log](grip_regression250.json) covers 1,108 passed and four ignored Rust tests, 34 selected Python tests and a 27-operation CPU survey. Other controls include [cone cuts](comb250.json), [STEP transfers](tabs250.json), [intersection recovery](block_fit250.json), [spin](spin250.json), [jar](jar250.json) and [post](crest_fixed250.json). The evidence does not cover topology transitions, arbitrary multi-body assemblies, other CAD importers, or second derivatives of handle unions.
