# Stable samples on tilted circular rims

At extreme coordinates a STEP round trip could cause one or more short arcs to be treated as straight segments. [Endpoint diagnostics](tilt_rims197.json) identified discrepancies in distance to the cap plane and in axial height. Each missed arc removed one, two or five interior samples at 96, 192 or 384 requested segments. The previous [STEP comparison](tilt_writer.md) found 18 count changes across 432 pairs.

The [shared edge sampler](../../../../crates/vcad-kernel-tessellate/src/edge_samples.rs) now retries rejected plane and cylinder pairs only when the normal and axis are parallel within the existing angular test. It checks the plane, the axial height and the nominal radius of both endpoints, plus their height and radial differences. The allowance is four times f64 epsilon times the length of the circle center position vector, capped at 2 × 10⁻⁶ mm and 10⁻⁵ of the radius. If that is at or below 10⁻⁶ mm, only the original rule applies. The new samples use the section circle of the plane and cylinder.

## Native STEP results

All 144 original files and their re-exports were read at three densities. **All 432 pairs kept their topology and mesh counts**. Maximum absolute mesh volume drift fell from 0.04519 to 0.0000240 mm³. Each mesh had positive volume, no open or unpaired edges and no flat triangles. All 144 re-export hashes matched the last build. See the [native measurements](tilt_native198.json) and [volume comparison](tilt_volume198.json).

| Requested segments | Previous max absolute volume error (mm³) | Revised max (mm³) |
|---:|---:|---:|
| 96 | 0.234043 | 0.090961 |
| 192 | 0.221481 | 0.040503 |
| 384 | 0.224157 | 0.010225 |

The reference uses the analytical volume of the cylinder, bored block or tube. These results cover the tested placements. Identical counts do not ensure identical vertex positions. This change does not address the remaining raw OCCT point-label failures.

## Direct CAD gradients

The [gradient probe](../../../../validation/occt_inner/tilt_gradient.py) rebuilds the six affected programs at the source rotations, both with and without translation. It differentiates signed volume with respect to radius and height through the CAD program. The known translation is subtracted from the returned float64 vertices before the volume calculation. This measures direct CAD gradients separately from the imported mesh comparisons.

[All 36 runs](tilt_gradient199.json) used fresh central steps of 1/128 and 1/256 mm. All 288 perturbed builds kept their mesh counts. OCCT uses local solids for this rigid-motion invariant. Its central differences agreed with analytic derivatives within 3.46 × 10⁻¹³ relative error. Compared with the same analytic derivatives, worst autograd relative error fell from 0.000714 at 96 segments to 0.0000447 at 384. Compared with fresh CAD differences and normalized by the analytical derivative magnitude, the worst discrepancy was 5.31 × 10⁻¹³ locally and 1.85 × 10⁻⁵ at the distant placements. See the [grouped errors](tilt_gradstat199.json).

## Reproduction

The [release run](tilt_regression198.json) passed 1,092 Rust tests with four ignored, 34 selected Python tests and all 27 operation controls. The tested CPU package at `target/occt_inner/pkg198` has native SHA-256 `064edd6070089b63a85cd197f826cf5730d4f816b94a6ac885b92d6c36f6a321`. Run the [PowerShell commands](tilt_commands198.json) from the CAD root.
