# Off-center attachments and mesh moment errors

The [first handle union](grip_union.md) passed its STEP and local gradient tests. A wider [parameter recovery experiment](../../../../validation/occt_inner/bracket_fit.py) finds a persistent bias. This page records two experimental changes. Neither is recommended as a complete fix.

| CPU build | Original fits | Additional fits | Moment derivative vs fresh mesh | vs OCCT | Both |
| --- | ---: | ---: | ---: | ---: | ---: |
| 250, common angular span | [4/8](bracket_fit250.json) | [14/24](bracket_fit250_more.json) | 27/28 | 14/28 | [13/28](bracket_jac250.json) |
| 251, independent left and right spans | [8/8](bracket_fit251.json) | [24/24](bracket_fit251_more.json) | 27/28 | 28/28 | [27/28](bracket_jac251.json) |
| 252, independent spans with equal-fraction pairing | [8/8](bracket_fit252.json) | [24/24](bracket_fit252_more.json) | 28/28 | 26/28 | [26/28](bracket_jac252.json) |

The [additional shapes](../../../../validation/occt_inner/bracket_jac.py) use seed 741902 and a single fixed starting point (58, 30, 8, 0) mm. The two original shapes have two starts each. Each run uses either 320 or 512 segments. CadQuery and OCCT provide the four volume moments of the independent union. See the [original experiment](grip_union.md) for the optimizer, dimensions and thresholds. The additional shapes are now development cases.

The derivative comparison uses four parameters and two central steps (0.0001 and 0.00005 mm). Scale the four moment rows by dividing by (1, 45, 12, 3), as in the solver. For each column divide the norm of the difference by max(1, norm of the reference). Require errors below 1e-6 against freshly built mesh moments and 0.001 against OCCT. This assesses sensitivities of the moments actually fitted. [Computed maxima](bracket_metrics252.json) include all runs.

## Findings

* Forcing both spans to cover the wider side of the opening left a broad fan of triangles on its narrower side. The worst dimension error over all fits was 0.05562 mm. Sizing each side separately reduced this to 0.00336 mm. Maximum derivative discrepancy against OCCT fell from 0.00816 to 0.000506.
* [One remaining mismatch](bracket_flip251.json) involved a diagonal on the strip between the base and lower attachment. At a lateral step of 0.0001 mm, the negative edit replaced two triangles and the scaled derivative error was 5.34e-6. At 0.0000125 mm both sides preserved the triangulation and the error was below 6.46e-10.
* Pairing vertices by their fractions along the two chains [kept that diagonal stable](bracket_flip252.json) across the tested steps. This introduced a systematic orientation preference. [Grip gradients](grip_grad252.json) on a centered handle then reported a lateral volume derivative near −0.02995 mm² where symmetry requires zero. [Pose tests](grip_pose252.json) alone missed the problem.

[Exact PowerShell commands and trial edits](bracket_commands252.json) run from the CAD root. Use the listed baseline and the Python harnesses in this commit. Apply each substitution once, in order, to prepare each trial in a separate copy. Build 252 includes both sets of edits. Start with the [baseline build command](grip_commands250.json). The comparison scripts exit 1 when any threshold fails. Run the 251 moment comparison before the two diagonal probes, which select its failing row.
