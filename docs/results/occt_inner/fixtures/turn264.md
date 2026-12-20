# Moving revolutions and shallow cones

[Commands](turn_commands264.json) · [Regression summary](turn_checks264.json) · [Seed implementation and tests](../../../../crates/solidgrad-core/src/seed/revolve.rs)

The [ten programs](../../../../validation/occt_inner/turn_rates.py) use a base radius of 8 mm, height 18 mm, five rim radii from 3 to 11 mm, a tilted axis, a rotating sketch and a translated origin. Each has a full turn and a 227.5° version. The partial sweep adds a seventh parameter. At 64 angular and two height segments, compare every node velocity to rigid motion and radial or axial interpolation. Also compare three normalized random position pullbacks (seed 37091). Both errors must be below 1e−6. Exceptions count as failures.

| Build | Probe 1e−3 | Probe 1e−6 | Probe 1e−9 |
| --- | ---: | ---: | ---: |
| [262 baseline](turn_rates262.json) | 0/10 | 6/10 | 0/10 |
| [263 analytic seeds](turn_rates263.json) | 6/10 | 6/10 | 6/10 |
| [264 with compensated cone projection](turn_rates264.json) | 10/10 | 10/10 | 10/10 |

The worst baseline velocity error at 1e−6 exceeded 576 million. In build 264 the worst velocity and pullback errors are 5.12e−7 and 6.01e−7 respectively. A radius change of just 0.0005 mm over 18 mm puts the apex 288,000 mm from the base. A small axial error in the projected radius then multiplies an enormous apex velocity. The implicit equation and its derivative now use the same compensated cross products. Stable straight generators use dual coordinates for the meridian, apex, angle and caps. The focused Rust tests verify zero extra builds for the covered stable cases and retention of checked probes for changing surface classes or an opening seam.

## Independent geometry and differential checks

The workplane reference passes the STEP comparison in six cases. For the four shallowest tapers its wall type is CYLINDER and its volume differs from the frustum formula by up to 0.151 mm³. The [second reference](../../../../validation/occt_inner/turn_reference.py) builds the cone directly, compares its volume to πh(a² + ab + b²)/3 scaled by sweep fraction, and repeats the original geometry checks. All ten pass on [262](turn_reference262.json), [263](turn_reference263.json) and [264](turn_reference264.json). Maximum relative volume error on 264 was below 9.73e−13 and maximum bidirectional sampled boundary distance below 1.54e−10 mm. The original comparisons remain in the rates files.

The [independent chart](../../../../validation/occt_inner/turn_chart.py) identifies angular and axial sample indices and corner face classes once at capture. It differentiates elementary position and unit normal formulas by complex step. Across the [ten cases](turn_chart264.json) maximum primal errors are below 3.13e−10 mm and 1.42e−11. Three random projections per field (seed 19577) give maximum derivative errors below 2.93e−7 and 2.01e−8.

**Four small-step finite difference checks still fail.** Against the chart at 1e−5 and 5e−6, fresh position and normal derivatives differ by up to 2.65e−5 and 1.80e−6. Frozen replay reaches 4.82e−6 and 1.79e−6. The errors are concentrated at rim radii 7.9995 and 8.0005 mm. [Larger steps](turn_steps264.json) include perturbations that exceed the replay correspondence limit. The original tolerances are unchanged.

## Regression and reproduction

The [seven frame cases](frame264.json) pass geometry and field checks. As in [the previous round](seam262.md), one cup moment fails at 128 segments and [all seven pass at 256 and 512](frame_resolution264.json). Also covered are [scaled walls](axial_scale264.json), [tilts](tilt264.json), [multiple walls](multi264.json), [their transforms](multi_pose264.json), [partial sweeps](sector264.json), [18 single-wall fits](scale_fit264.json), [10 multi-wall fits](multi_fit264.json) and [raw and corrected volume objectives](volume_fit264.json). The Rust run passed 1,117 tests with four ignored. The [six external cavity inputs](voidref264.json) passed when run separately. All 34 selected Python tests and 27 operation controls passed.

The [renderer handle recheck](handles264.json) passes both designs at both heights. The reported curved handle imports as one valid solid with one shell at 299816.323363 mm³ against 299816.323368 mm³ for the separate OCCT union. At 1.1 times the height those volumes are 324806.688855 and 324806.688858 mm³.

Run each JSON command in a separate PowerShell process from the CAD root with the adjacent venv. Create an empty target/occt_inner/pkg189 if needed. Use the validation files from this revision throughout. Build 262 uses 5f52d794. For the intermediate 263 use 5f52d794 with only the two dcad-core seed files from this revision, omitting the test module and retaining the unused D import from super. Build 264 uses this revision. Its extension was compiled before adding the two test functions and has SHA-256 `fccf8557b3a6c2164deab035366d0d5634ae0c4632b1c6f9500af78c6ec375e6`. The rates, chart and frame commands return 1 after saving the failures above.
