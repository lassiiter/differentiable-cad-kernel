# Stable wall subdivision over four STEP generations

The [baseline](assembly_subdivision.md) kept solid topology stable but sometimes lost the interior row of a cylinder wall during reimport. The [two alternatives](assembly_alternatives.md) each left discrepancies. The [tessellator](../../../../crates/vcad-kernel-tessellate/src/lib.rs) now tests corresponding longitudes on constant-height rims using a linear allowance divided by the radius. The allowance is 16 times f64 epsilon times the largest absolute center coordinate, clamped to 1–10 nm. The final angle is clamped to 0.1–10 microradians. The lower bound preserves the original angular tolerance. The upper bound matches the existing threshold for distinguishing angular travel from connector steps.

Only the decision to insert interior rows changes. Original rim points stay verbatim. Added points interpolate the two endpoints and keep their weights for differentiation. The new Rust test checks two accepted and two rejected offsets at local and distant placements, including the exact positions and weights.

## Native mesh

In the [repeat test](assembly_repeat175.json) all 100 files retained both topology counts and mesh counts over four writes at 96, 192 and 384 requested segments. Each read had one complete solid, no unpaired directed edges, no flat triangles and positive native mesh volume. Maximum absolute drift relative to the original read at matching density was below 1.28e−5 mm³. Matching counts alone cannot establish vertex correspondence.

The new rule changed at least one mesh count in 36 files compared with the previous build. All 400 STEP files matched the corresponding baseline hashes. Across successive generations of the same part, 86 of 100 inputs still changed bytes. The [assembly checks](assembly_audit175.json) also repeated 34 named placements and 20 distant occurrences.

## OCCT after four generations

The [fourth-generation probe](../../../../validation/occt_inner/assembly_fourth.py) requires a single valid positive-volume solid, material inside, and the hole, a distant point and infinity outside. It checks raw STEP files and a validation copy translated before OCCT import. This uses the [existing flat-file procedure](../../../../validation/occt_inner/far_local.py). Only scoring uses the intended transform. Each independent OCCT control uses Boolean primitives at the recovered dimensions. Distances are sampled in both directions using vertices and three points per edge against all opposite faces. No continuous Hausdorff bound is implied.

| Group | Raw passes | Local passes | Local max sampled gap (mm) | Local max absolute volume error (mm³) |
|---|---:|---:|---:|---:|
| Recovered | 42/50 | 50/50 | 1.44e−6 | 1.71e−5 |
| OCCT exports | 2/10 | 10/10 | 4.69e−4 | 1.65e−2 |
| Translated | 6/30 | 30/30 | 1.32e−6 | 2.13e−5 |
| Recentered | 10/10 | 10/10 | 5.84e−7 | 1.60e−5 |

See the [first import](assembly_cycle175.json) and [fourth import](assembly_fourth175.json). Raw signed volume alone can miss classification errors. The 40 raw failures remain open.

## Source precision and conversion

For the ten OCCT exports the [source probe](../../../../validation/occt_inner/assembly_source.py) translates the 3D geometry of the specific flat files using decimal arithmetic, preserving their world frame definition and 2D parameter curves. It scores the source, first native rewrite and fourth native rewrite locally.

- The original serialized vertices already reached 0.000469 mm from the independent control, rounding up. The imported source had up to 0.024231 mm³ of absolute volume error.
- Comparing imported source to first rewrite gave a sampled gap below 0.000633 mm and a maximum absolute volume change below 0.010394 mm³.
- From the first to the fourth rewrite the corresponding maxima were below 4.01e−7 mm and 1.70e−6 mm³.

The largest discrepancy therefore appears during initial conversion, with imprecise source geometry already present. The [measurements](assembly_source175.json) cannot apportion it between native reading, writing and OCCT interpretation of the two representations.

The release workspace passed 1,083 Rust tests with four ignored. See the [summary](assembly_summary175.json) and [PowerShell commands](assembly_commands175.json).
