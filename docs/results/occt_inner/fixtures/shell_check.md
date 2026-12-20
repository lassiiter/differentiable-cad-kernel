# Checking final STEP shell edges on both dcad export paths

CPU build `target/occt_inner/pkg223` fixes the [silent export failure](taper_handle.md) by **rejecting the unfinished union**. It does not construct the missing hyperbolic trims. Use native SHA-256 `d16703776736aae4cb53803ed474b332f3d84e755ef5598fe5402b66c39f55cf` to reproduce this behavior.

On the nominal vessel both the direct exporter and the capture report that 72 of 248 edges lack two uses. The output path remains unchanged. The [full comparison](join223.json) exercises both heights, four rotations of the axisymmetric body, both operand orders and both APIs. Compared with [package 210](join219.json), all 18 incomplete files now give explicit errors, the other 14 attempts still report Boolean fallback, and all 14 component and cylindrical mug controls still pass. No tapered-handle union in this set is ready for native STEP delivery. The sampled mesh volume on the nominal captured union remains 299860.106014 mm³ versus 299816.323368 mm³ from OCCT.

## Implementation and scope

The [checked STEP writer](../../../../crates/solidgrad-step/src/writer.rs) counts uses per edge in each final shell after reconstructing chains and seams. Mesh closure alone would miss an orphan edge in the exchange file. Where a pair runs in the same direction the writer propagates relative face reversals over the connected faces. It anchors each component on a forward surface when available and reverses the orientation flags of all bounds of a face together. This leaves the surfaces, curves and underlying native solid intact. It rejects missing or overused edges and orientation conflicts. This check does not certify surface accuracy, connectivity or absolute outward orientation.

Both [program](../../../../crates/solidgrad-core/src/program.rs) and [capture](../../../../crates/solidgrad-core/src/diff.rs) exports now use the checked entry point. The existing general Rust writer remains available for callers including single open surface fixtures. Those callers do not receive the new checks automatically.

## Controls and rejected changes

* A blanket incidence rule in 220 caught the [vessel](handle220.json) but also rejected five low-level single-surface tests and three Boolean tests. In 221, checking only the exact dcad path preserved the [positive controls](join221.json), [post](crest_fixed221.json), [jars](jar221.json), [taper](step_repeat221.json) and [sketches](replay221_1.json), but rejected 12 of 16 [cube cuts](quarter221.json) because their wall directions needed repair.
* The final [16 cuts](quarter223.json) cover two segment requests and both through and flush entries at a corner, two sides and the interior. They were [valid on the parent](quarter219.json). The [independent audit](effective223.json) resolves the oriented edge together with its face bound. After correcting 12 cases, all 276 edges have opposite uses. Each result imported as one valid solid with one shell. Maximum relative error in volume was below 2.23 × 10⁻¹⁶ and all OCCT symmetric differences measured zero.
* All [jar](jar223.json), [post](crest_fixed223.json), [taper](step_repeat223.json) and [extrusion](replay223_1.json) controls passed on 223. See the [summary](shell_summary223.json), [PowerShell commands and trial diffs](shell_commands223.json) and [intermediate failures](shell_trials221.json). One timing assertion on 221 exceeded 10 ms under load and two documentation test targets lost a compiled dependency during overlapping builds.

The [final release regression](shell_regression223.json) recorded 1,096 Rust passes with four ignored, 34 Python passes and 27 operation controls.
