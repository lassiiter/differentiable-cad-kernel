# Frustum unions and both subtraction orders

All 36 checked [production exports](tabs240.json) now pass. The [previous build](tabs235.json) accepted the 12 intersections and refused the 24 unions and cuts. The worst relative volume discrepancy across this sweep is 8.41e-13 against CadQuery, with sampled bidirectional distances below 1.11e-13 mm. This covers one rectangular block entering one side of an intact frustum under the strict [containment conditions](cone_block.md). The hollow cup and curved handle remain outside this domain.

**Eight of 24 volume-gradient cases still fail the combined test.** The current [mesh comparisons](comb240.json) pass all 480 position and split-normal checks. Mesh volume derivatives can still differ materially from derivatives of the continuous solid. The largest discrepancy in this sweep is the off-center stock cut at 96 segments.

## How the boundary is built

The [Boolean path](../../../../crates/vcad-kernel-booleans/src/cone_block.rs) uses the same four conic trims for all operations. Union retains the far end of the block. A pocket retains its near end with reversed plane orientations. Both retain the full stock wall with an inner loop. Block minus stock retains the far end and the reversed conical patch. The independent Rust test checks opposite subtraction orders, closure and volume identities with both tapers and three lateral placements.

The [manual wall fixture](../../../../validation/occt_inner/cone_exterior.rs) isolated the triangulation defect. All 12 STEP solids were already valid. The [original meshes](exterior236.json) left every opening edge unpaired. Connecting two angular chains to the cap rings [closed ten](exterior237.json). For a nearly axial edge the closest sample in angle can be on the inward side. Attaching each side to a bracketing exterior sample [closed all twelve](exterior238.json). The [triangulator](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) uses complete generators outside the cut sector and checks outward winding inside it. The [first integrated](exterior239.json) and [final](exterior240.json) runs have zero open edges with worst relative mesh volume error 6.99e-4. These results use default angular sampling at 96 segments. Explicit chord and angular tolerance paths were not validated here.

## Motion and correspondence

[Initial production STEP](tabs239.json) passed, but [24 spin probes](comb239.json) failed because the cap seam rotated with the original cone chart. It now faces away from the opening. [Replay](../../../../crates/vcad-kernel-tessellate/src/frozen.rs) transports rim samples with that direction. [First derivatives](../../../../crates/vcad-kernel-diff/src/seam.rs) and [second derivatives](../../../../crates/vcad-kernel-diff/src/second_order.rs) include rotation of the transverse support using the existing meridian constraint. This distinguishes a spinning axisymmetric stock from a turning cut.

- The [production test](../../../../validation/occt_inner/cone_complements.py) uses three shapes, four operations, two mesh settings, ten parameters and two central steps. All 480 field probes pass. Worst absolute projection errors are 2.40e-10 for positions and 4.66e-12 for split normals. Each field uses three seeded random projections and a direct matched fresh versus frozen comparison.
- The [angular test](../../../../validation/occt_inner/cone_angular.rs) turns just the block at one radian per unit parameter. The stock is axisymmetric. All mesh points must therefore rotate rigidly with the cut. Across [24 cases](angular240.json), maximum velocity and acceleration errors are 1.13e-14 and 2.67e-14 mm per radian and per radian squared. The absolute first and second volume derivatives are below 8.67e-11 in corresponding volume units.

## Remaining volume discrepancy

The volume test compares signed tetrahedron sums to fresh builds, replay, OCCT and an independent integral using inclusion-exclusion. Each derivative discrepancy is divided by max(1, absolute native derivative). The largest OCCT versus integral derivative discrepancy is 4.37e-7 with scaling by the integral derivative. All 24 meshes are closed and pass the relative volume threshold of 0.001. The combined test additionally requires scaled discrepancies below 1e-6 for mesh finite differences and 0.001 for solid references.

| Cap segments | Max relative volume error | Max gradient error vs fresh | vs replay | vs OCCT | Combined passes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 96 | 6.94e-4 | 3.08e-4 | 1.10e-7 | 0.0626 | 6/12 |
| 384 | 4.56e-5 | 2.19e-7 | 2.19e-7 | 0.0227 | 10/12 |

The [density experiment](../../../../validation/occt_inner/cone_resolution.py) changes the lateral position and width of the cut with steps from 1e-4 to 2.5e-5 mm. [Index matching](res_block240.json) failed on eight cases with reordered vertices. The [reciprocal comparison](res_block240_matched.json) remaps indices before comparing triangle sets. All 144 frozen differences agree with autograd to 2.92e-7. In the 93 probes with identical remapped triangle sets on both sides, the fresh error is at most 6.12e-8. Changing diagonals can also change the signed volume. A separate discrepancy against the solid persists even on a fixed triangulation. With radii 26 and 12 mm and 64 construction intervals, raising cap resolution from 96 to 512 reduces the worst solid error from 0.0626 to 0.0142. Raising construction resolution alone to 256 leaves 0.0146 at 512 cap segments. Only four of 24 density rows pass every threshold.

## Reproduction

[PowerShell commands](complement_commands240.json) are independent values run from the CAD root on CPU. Run build 240 for the final checks. Run the angular probe after the Rust suite to use its matching libraries. Cargo artifact suffixes depend on the toolchain. The combined and density probes return 1 for the failures above. [Computed metrics](complement_metrics240.json) include the earlier experimental builds. To reproduce each of those in a separate source copy, start from the base commit in [intermediate sources](exterior_sources240.json), apply the single replacement per path in `edits`, also apply `edits239` for round 239, then join the listed lines for that round with newlines and a final newline. Use the validation scripts in this commit. The first experimental wall check also returns 1.

Other checks include the [workspace regression](complement_regression240.json), [intersection](block240.json), [pose](pose_block240.json), [four-parameter recovery](block_fit240.json), [tool spin](spin240.json), [post](crest_fixed240.json), [jar](jar240.json) and [handle controls](join240.json). The handle safety check accepts explicit refusals and does not establish successful handle reconstruction.
