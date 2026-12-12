# Checking OCCT differences on 36 section cuts

[181 of 280 direct differences](transverse.md) missed the 1e−7 formula check. Repeating the same parameters and inner steps with scaled OCCT operands, adaptive integration and Richardson extrapolation brings the count to **0 of 280**, with maximum scaled error 9.32e−9 or less. The native derivatives and thresholds are unchanged. The [verification script in the command record](occt_commands122.json) recomputes each difference from the stored observations and checks package hashes and probe coverage. The [summary](occt_accuracy122.json) includes the controls that miss the limit.

## What changed

The [driver](../../../../validation/occt_inner/occt_accuracy.py) multiplies both operands by 100 before each OCCT Boolean, then divides volume, area and centroid by 100³, 100² and 100 respectively. The default CadQuery and adaptive BRepGProp measurements use the same geometry. Adaptive integration requests 1e−11. Across nominal shapes at this scale the worst volume error against the smooth formula falls from 5.96e−6 to 1.30e−9 mm³ or less. The [scale screen](occt_screen122.json) covers four scales on five perturbed parts. At one million units per mm a rotated part fails a construction check. The choice of 100 is empirical for these sizes.

Let D(h) be the central difference at step h. Combining (4D(h) − D(2h)) / 3 cancels the leading quadratic error. At the two original inner steps, adaptive integration at one unit per mm still misses 116 probes before this correction and 66 after it. With 100 units per mm, the corresponding counts are 72 and zero. The formula serves only for scoring. Each OCCT estimate comes entirely from independently constructed Boolean shapes.

## Extended checks

| Family | Cases | Original units | 100 units per mm |
| --- | ---: | --- | --- |
| Sloped stock | 15 | [Raw](occt_wedge_1_122.json) | [Scaled](occt_wedge_100_122.json) |
| Pitch and roll | 5 | [Raw](occt_pose_1_122.json) | [Scaled](occt_pose_100_122.json) |
| Parallel planes | 16 | [Raw](occt_parallel_1_122.json) | [Scaled](occt_parallel_100_122.json) |

Five central steps of 0.08 through 0.005 mm halve successively. For slopes multiply these values by 0.05, and for angles by 6 degrees per mm. Each of 220 parameter columns covers five outputs, normalized by the larger of absolute reference derivative and the corresponding scale (100, 10, 0.1, 0.1, 0.1). At 100 units per mm all 880 refined comparisons pass 1e−7 against the smooth derivative and 0.002 against the stored mesh Jacobian. The worst reference error across all four pairs is below 3.43e−8. Consecutive estimates share samples.

The individual driver flags check the first two pairs. The summary checks all four at 100 units per mm. Original native inputs are the [wedge](transverse_grad122.json), [pose](transverse_pose122.json) and [parallel](prism_cut_composite122.json) records from kernel `307963f1`. Reproduction with a different binary requires regenerating those records in the same environment. These results apply to fixed topology and the sampled geometries.
