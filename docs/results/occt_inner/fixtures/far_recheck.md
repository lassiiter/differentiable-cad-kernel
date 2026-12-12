# CPU validation after the wall subdivision fix

Tested on kernel `c41956aa` using `target/occt_inner/pkg175`. The native extension SHA-256 is `ea436195a9417e5f8ae2e8672ca2161f0378829ef11fe67541838ab821ac93f2`. See the [PowerShell commands](far_commands175.json) and [native import results](assembly_rows.md).

## Geometry and gradients

The [regression report](far_regression175.json) includes 1,083 Rust passes with four ignored, 28 Python passes and one scalar control for each of 27 public operation variants. All controls passed the mesh, STEP and derivative checks. The maximum derivative errors as fractions of the configured absolute plus relative limits were 0.000796 for fresh builds, 0.00228 for frozen evaluations and 0.660 for OCCT, rounded up. The [survey](../../../../validation/occt_inner/operations.py) measures signed volume, centroid and six independent covariance entries at two step sizes per comparison.

All 144 [hole cases](far_rings175.json) kept the expected counts and passed winding, incidence and polygonal volume derivative checks. Maximum radial error stayed below 1.99e−7 mm. On the [96-sample round profile](far_profiles175.json) the worst absolute volume slope difference reached 0.025228 mm² against smooth OCCT geometry and 0.007853 mm² against fresh mesh differences, rounding up.

All 30 [three-parameter fits](far_fit175.json) started at the specified imperfect dimensions and reached relative observation residuals below 2.76e−9. As in the [original protocol](far_holes.md), the fit uses only OCCT width, thickness and volume. Maximum circular radius error was 0.000447 mm at 96 samples, 0.000112 mm at 192, and below 2.44e−8 mm when extrapolating the two resolutions. See the [numerical summary](far_report175.json).

## Renderer integration

The [six reports](integration_report175.json) were rechecked on that same extension.

- [Short tangent side](stub_native175.json) produced 55 vertices. The five gradients of mean squared coordinates differed from fresh central differences at 1e−4 and 5e−5 by at most 3.96e−8.
- The [post](crest_fixed175.json) exported as one valid solid with sampled boundary gaps below 4.5e−14 mm. All eight [jar controls](jar175.json) passed, including the 105 mm hollow case at 401383.654044 mm³.
- The [cone](bindings175.json) mean radius gradient agreed with (96/194, 96/194, 0) within 1.51e−13. The [taper](step_repeat175.json) produced one hash in 32 repeated exports of an unchanged model.
- Both the [complete loft mesh objective](loft_objective175.json) and the [original profile objective](loft_points175.json) passed in both dtypes at 16 and 32 profile points. These objectives differ because surface sampling adds vertices.

The [three field checks](six_fields175.json) also passed. These tests cover specific inputs and leave the [large-coordinate OCCT classification failures](assembly_rows.md) open.
