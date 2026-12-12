# Shear at stationary points and in moving sketch frames

The [original oblique fix](oblique_fix.md) still rejected backward at a = 0 for horizontal displacement a² and 1 − cos(a). The kernel chose the right cylinder on the strength of a zero local derivative. At a nearby input it used spline panels with a different topology. See the [two failures](oblique_stationary117.json) and the [eight passing reruns](oblique_stationary118.json).

The program now makes that choice from the expression trees. It recognizes a sketch normal scaled by a common depth and constant in-plane contributions, including zero factors. A potentially varying transverse term selects ruled panels even at a stationary point. The new Rust test exercises mean X and its reverse derivative on a disk at zero, both signs of a small perturbation and a larger displacement. The recognition is conservative. An equivalent explicit vector for a rotating normal can use panels while the scalar-depth expression retains a cylinder.

## Moving frames

The [driver](../../../../validation/occt_inner/oblique_frame.py) rotates the sketch basis and changes the extrusion vector in world coordinates. The reference extrudes an independent OCCT section in local coordinates and rotates the completed solid. Each of six laws has two starts. The [twelve cases](oblique_frame118.json) include scalar depth, explicit normal displacement and four transverse motions. Tilt is in degrees so that both central steps keep even the farthest corner inside the 0.001 mm replay radius.

| Maximum discrepancy | Moving frames | Original 13 cases |
| --- | ---: | ---: |
| STEP relative volume | 4.06e−16 | 1.51e−15 |
| Sampled boundary distance (mm) | 1.05e−14 | 1.31e−14 |
| Scaled derivative vs fresh and frozen differences | 1.59e−8 | 1.89e−9 |
| Scaled derivative vs OCCT | 0.001406 | 0.000931 |
| Projected position derivative | 6.94e−10 | 7.31e−10 |
| Projected normal derivative | 3.71e−10 | 1.32e−9 |

The 120 moving-frame probes and 182 original probes each cover integrated measures and both fields. The original [STEP and mesh](oblique_split118.json), [mass and area derivatives](oblique_grad118.json) and [field tests](oblique_fields118.json) all passed. Derivatives here are local first derivatives. This experiment does not remove the need for a new capture when the count of sketch panels or the solid topology changes.

## New targets after fixing the weights

The [held-out run](oblique_held118.json) draws four more seven-dimensional targets using seed 63051 in the interior 70% of each search interval. It keeps the previous two starts and the already chosen observation scales. Only the independently measured mass properties and area enter the residual. The target dimensions are used to construct the measurements and score the returned estimates. Both methods recovered all eight starts within 0.05 mm. The largest error was 0.001667 mm for the native 192-segment fit and 4.19e−10 mm for finite differences through OCCT. These are noiseless, known-family tests.

## Reproduction

See the [PowerShell commands](oblique_commands118.json) and [checked summary](oblique_report118.json). The local CPU package is `target/occt_inner/pkg118`, Python 3.12 extension SHA-256 `1c9238add362a87dfe00957a1b7fbea964af2a7464875d4d76bdbcbc1a80f86b`. The release suite passed 1,033 tests with five ignored. All 28 selected Python tests and the 27-operation survey passed.
