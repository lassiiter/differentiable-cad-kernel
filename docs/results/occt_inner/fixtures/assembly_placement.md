# STEP assembly placement and repeated parts

The baseline native reader returned identity matrices for all three occurrences in a CadQuery assembly of one 7 × 5 × 3 mm box. OCCT placed the second copy at (10, 2, 3) mm with a 30° rotation about Z and the third at (20, 4, 6) mm with a 60° rotation. This ordinary-scale discrepancy was uncovered by checking the 20 [distant assemblies](far_placement167.json).

## Fix and limits

The reader now follows each CONTEXT_DEPENDENT_SHAPE_REPRESENTATION through its PRODUCT_DEFINITION_SHAPE to the individual NEXT_ASSEMBLY_USAGE_OCCURRENCE. The old representation-pair lookup could only keep one transform for every copy of a part. The reader accepts both directions of the relationship and both simple and complex entities. It expresses the destination axes and translation in the source frame, then converts lengths to millimetres once. Both placement APIs now use the same units. The child reference, previously ignored, can be displaced and rotated.

In legacy files without explicit context links, the reader pairs unassigned relationships and usages by ascending entity number within the two parts. This is a deterministic fallback. Without explicit links there may be no unambiguous correspondence. The controls cover uniform length units within each file. They do not establish support for mixed-unit subassemblies or arbitrary STEP schemas.

## Assembly controls

[Generate controls](../../../../validation/occt_inner/assembly_reference.py) with CadQuery on CPU and reimport them in OCCT. The three directly generated controls cover repeated parts, a nested assembly, and twelve seeded general rotations and translations. Five variants change the child frame, reverse the relationship, retain an additional frame, swap instance links, or use metres. The [reference](assembly_reference169.json) stores all eight corners and the centroid of each OCCT instance.

The [native probe](../../../../validation/occt_inner/far_import.rs) calls both read_step_from_buffer_with_report and read_step_assembly_from_buffer. The [comparison](../../../../validation/occt_inner/assembly_audit.py) identifies copies by occurrence name in the known reference order. Each reference corner is checked against the closest transformed corner of that copy, and vice versa. The nested case composes the parent matrix independently from the local API. No estimate of pose or fitted registration enters the comparison.

| Metric | [Baseline](assembly_audit169.json) | [Revised](assembly_audit170.json) |
|---|---:|---:|
| Named copies over 1e−7 mm corner error | 31/34 | 0/34 |
| Largest corner discrepancy (mm) | 18,272.26435 | 3.64e−12 or less |
| Largest centroid discrepancy (mm) | 18,114.80530 | 1.82e−12 or less |
| Incorrect matrices on distant assemblies | 20/20 | 0/20 |

The revised local and world APIs agreed within 1.12e−16 per matrix entry. The distant comparison checks the translation and identity rotation recorded by OpenCASCADE. It does not claim the placed solids pass OCCT geometric checks at those coordinates.

## Independent round-trip findings

Across the 120 STEP inputs, the Rust probe reported a single solid, no skipped faces and no unmatched STEP edges. All native meshes at 96, 192 and 384 requested segments had positive signed volume, balanced directed edge usage and no zero-area triangles. The same checks passed on reimport of the 100 flat native re-exports. The 20 assemblies are excluded from that cycle because a geometry-only write would discard their placements.

The [OCCT cycle](assembly_cycle170.json) records validity and signed volume separately. Of the 50 native fit files, all 50 imported as valid on either side of the cycle but only 49 had positive volume on each side. Among the ten extreme CadQuery exports only two had positive volume on each side. For cq22.step the native topological vertex count rose from 140 to 1,132 on reimport. The eight round-hole OCCT controls had seam points 0.000229 to 0.000633 mm off the declared radius. Circle fragmentation and volume drift remain separate from the placement fix.

## Reproduce

Use the [exact PowerShell commands](assembly_commands170.json) and [audit](assembly_report170.json) with the source revision from the command file for the baseline. The Python environment is used for OCCT and input generation. Rust probes linked directly against both native builds. The workspace run passed 1,080 Rust tests with four ignored. All 120 first-import mesh trial records were unchanged across the placement fix.
