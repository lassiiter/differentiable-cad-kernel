# Explicit seams on tilted STEP cylinders

The [writer](../../../../crates/vcad-kernel-step/src/writer.rs) now supplies both parameter-space traces of a periodic seam on eligible distant tilted cylinders. The 3D edge remains authoritative. At the placements in the [diagnostic sweep](tilt.md), OCCT had reported negative signed volumes for **61 of 144** valid direct imports. With the new writer all 144 direct exports and all 144 native re-exports gave one valid solid with positive signed volume and the infinite point outside.

## Where the rule applies

The previous threshold of one million radii measures distance from the world origin to the cylinder axis. The [seam code](../../../../crates/vcad-kernel-step/src/writer/seam.rs) targets tilted walls beyond the previous precision guard, where f64 epsilon times the largest absolute center coordinate exceeds 10⁻⁷ mm. Both half-edges must occur in the same loop and the edge must be outside reconstructed chains. Both endpoints must lie on the reference meridian within eight times epsilon times the coordinate scale, capped at 10⁻⁵ of the radius and 10⁻⁴ mm. The span must exceed 16 times this allowance. The circular sweep shares the original cylinder frame. The two seam lines run at angular coordinates 0 and 2π.

The first native trial still failed the 31° bore. Changing only the start height of those two infinite lines by 5.72 × 10⁻⁷ mm switched OCCT validity. [Exchanging the values](height194.json) reproduced the failure in the scratch representation and restored validity in the native representation. Build 194 therefore projects the difference of the two positions rounded exactly as the 3D STEP points are written.

After a native read and rewrite, build 194 still lost validity on tube 192_004. Its seam remained in place but its refitted rim normals changed. The [axis experiment](match195.json) restored validity on that case. Build 196 uses the signed cylinder axis for a rim only if one unambiguous seam support is identified at the endpoints and the radius, centerline distance and angular discrepancy times radius meet the same roundoff limit. The measured endpoints and circle radius stay unchanged.

## OCCT and native results

| Run | Invalid | Negative volumes | Wrong labels out of 12,096 | Largest absolute volume error (mm³) |
|---|---:|---:|---:|---:|
| [194 direct](tilt_direct194.json) | 0 | 0 | 185 | 1.19502 |
| [194 re-export](tilt_repeat194.json) | 1 | 0 | 175 | 0.57798 |
| [196 direct](tilt_direct196.json) | 0 | 0 | 180 | 0.62596 |
| [196 re-export](tilt_repeat196.json) | 0 | 0 | 157 | 0.98750 |

The largest re-export volume error increased. Each sample has 84 independent analytical labels. The 36 original cases and 108 seeded cases have the same poses as the diagnostic sweep. [OCCT tolerances](edges195.json) on the ten largest build 194 volume errors were largest on circular edges. On build 196 the largest OCCT edge tolerance across all re-exports was 0.004432 mm, rounded up. This remains a precision limitation.

The broader 158-placement survey, which overlaps the first 36, includes partial cylindrical fillets and smaller offsets. All solids in [194](far_axes194.json) and [196](far_axes196.json) were valid and positive. Build 196 reduced incorrect labels from 2,501 to 78 relative to [183](far_axes183.json) with no individual increase in error count.

[Native reads on 194](tilt_native194.json) and [196](tilt_native196.json) each examined every direct file and re-export at 96, 192 and 384 requested segments. No skipped faces, open shells, bad STEP edge counts, unpaired triangle edges, flat triangles or nonpositive mesh volumes were found. Topology counts were stable. Build 196 changed mesh counts in 18 of 432 pairs, down from 24. Its largest absolute native mesh volume drift was 0.04519 mm³, rounded up.

The [edge probe](../../../../validation/occt_inner/tilt_rims.rs) measures maximum endpoint distance to the plane, absolute axial height difference, radial mismatch and maximum deviation from nominal cylinder radius, in that order. The first three are the current sample rejection checks. The [measurements](tilt_rims197.json) include 111 plane and two axial threshold exceedances on the first read, 148 and four after rewriting. All six files with changed vertex counts changed the number of rejected edges. Each additional rejection removed one, two and five samples respectively at the three densities.

## Reproduction

See the [PowerShell commands and intermediate sources](tilt_commands196.json), [OCCT program](../../../../validation/occt_inner/tilt_roundtrip.py), [native reader](../../../../validation/occt_inner/far_import.rs) and [audit](tilt_summary196.json). CPU package `target/occt_inner/pkg196` uses SHA-256 `a440725d49faa8bc60a11c69d601e4d236cffdf06c2d22f77697e91815aff5af`. The final build passed 1,091 Rust tests with four ignored, 34 selected Python tests and all 27 operation controls.
