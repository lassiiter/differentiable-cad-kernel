# Adaptive primitive meshes and their derivatives

The [11-shape survey](../../../../validation/occt_inner/adaptive_solids.rs) improved from **32/44 to 44/44**. Four frozen frustums had unbalanced edges and 12 settings missed the requested midpoint tolerance in at least one path. All baseline volumes already passed a 0.2% comparison with independent CadQuery solids. [Raw rows, references and checks](solid_metrics255.json) include both runs. The 11 fixed-resolution rows are unchanged.

## What changed

* A circular seam may have a single vertex. Estimating a radius from just the vertex bounds produced only 576 welded vertices on a torus even with a tight chord request. [The welded path](../../../../crates/vcad-kernel-tessellate/src/lib.rs) now also considers analytic radii.
* On a three-face frustum, [the cap and wall](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) share the larger rim count. Both taper directions previously showed 159 unbalanced edges at 0.01 mm and 433 at 0.002 mm in frozen plans.
* On a full sphere the angle along a diagonal is bounded by the norm of the two angle increments. On a full ring torus the outer circle and tube contribute to diagonal deviation. The closed grids account for both directions. The 256-segment limit still applies to the base adaptive circle. A full grid can now exceed 256 samples per direction after diagonal refinement, up to the 512 limit. This costs memory. The 20 × 5 mm torus at the combined setting grew from 576 to 99,856 welded vertices and from 65,536 to 99,856 frozen vertices. The worst welded edge midpoint discrepancy fell from 0.254019 to below 0.001484 mm.

The survey covers a box, seven-sided prism, cylinder, two frustums, pointed cone, sphere, torus, drilled plate and two bored cylinders. All settings check welded boundary and non-manifold edge counts, frozen oriented edge balance and frozen signed volume against OCCT. The six curved primitives also check midpoint deviation for curved edges and, on the corrected build, angle between analytic normals at edge endpoints away from the apex. For frustums and cylinders the midpoint measure uses radius at the measured height. Cap spokes are excluded. The original run did not measure endpoint normals.

| Request | Worst midpoint error in either mesh | Largest angle between normals |
| --- | ---: | ---: |
| Chord 0.01 mm | 0.009870 mm | No angle limit |
| Angle 0.05 rad | No chord limit | 0.049867 rad |
| Chord 0.002 mm and angle 0.03 rad | 0.001986 mm | 0.028176 rad |

## Derivatives and additional shapes

[Scale the six curved primitives](../../../../validation/occt_inner/adaptive_scale.rs) about the origin at unit scale. Give each plane origin and cone apex its own translation velocity, and each radius its own radius rate. The exact point velocity is the position and point acceleration is zero. The first two derivatives of volume are 3V and 6V. All [36 comparisons](scale255.json) passed at central steps 0.0005 and 0.00025 with unchanged sample counts. Worst vector errors were 1.82e-14 and 3.42e-14. Relative first and second errors were below 8.35e-8 and 1.86e-6 against fresh captures, below 2.68e-13 against the mesh dilation identities and below 0.000816 against the OCCT identities.

The [orientation sweep](../../../../validation/occt_inner/adaptive_tilt.rs) changes dimensions and applies two rotations and one translation. [All 40 meshes](tilt255.json) passed closure and frozen volume checks. **38/40 passed the radial test.** For radii 51.2 and 6.5 mm over an 8 mm height the welded midpoint residual reached 0.005002924 mm at the 0.005 mm request. Evaluating radius at the rounded height multiplies axial errors by the slope magnitude 5.5875.

For these two cases the [direct OCCT check](steep255.json) uses the inverse rigid transform and computes distance to the corresponding circle for each rim midpoint and to the conical face for all other lateral edge midpoints. Across both meshes and orientations this checks 3,600 midpoints. Peak physical distance was 0.004994275 mm. The radial failures remain recorded separately. Neither test bounds errors between samples or at arbitrary scales. Derivatives at sampling-count changes remain outside the evidence.

## Reproduce on CPU

Use the [PowerShell commands](adaptive_commands255.json) from the CAD root in separate processes. Run the first four entries on 50c95cf1 with the current validation scripts in a separate source copy. Keep sol254.log, adaptive254.log and motion254.log in target/occt_inner for comparison. Use this commit for the remaining entries. Cargo library suffixes depend on the toolchain. The scripts use the [pkg253 environment](attachment_moments.md) for Python dependencies. The tested meshes and derivatives come from Rust. The tc255 comparison exits 1 for the two radial misses. Continue with dump255 and st255 for the OCCT distance check.

[Regression summary](adaptive_regression255.json) covers 1,109 passed and four ignored Rust tests. All 48 [conical attachment cases](adaptive_cone.md) and all 48 translations produced identical normalized logs to the preceding commit.
