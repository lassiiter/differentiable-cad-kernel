# Conical wall gradients under edited cuts

**All 24 [combined cases](comb243.json) and 24 [resolution cases](res_block243_matched.json) pass on the same CPU build.** The previous mesh could be closed and differentiable while giving the wrong derivative of the solid volume. The largest scaled gradient difference against OCCT across the combined cases fell from [0.0626](cone_complements.md) to 0.0000629. These checks apply to a block entering one side of an intact frustum.

## What changed

The [wall diagnostic](wall_terms.md) located a large contribution in long triangles on the cone. The [new triangulator](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) projects each chain of the opening along straight generators onto its cap. Adjacent rays define planar strips. A triangle spanning just two generators has zero signed volume relative to the apex. The caps share the new rim points. Their centers use the midpoint of a fixed diameter, since the nonuniform point mean would move.

The mesher merges nearby projected directions to avoid point welding and interpolates angles to fixed transverse anchors outside the opening. The untouched back semicircle uses at least 192 intervals. The [construction mesh](../../../../crates/vcad-kernel-booleans/src/cone_block.rs) now uses at least 128 intervals across an opening on a retained stock wall. This costs vertices. Requests of 96 and 384 give identical errors on the combined cases.

[Replay](../../../../crates/vcad-kernel-tessellate/src/frozen.rs) reconstructs the azimuth from a trim station and the cap's diameter and seam. [Forward mode](../../../../crates/vcad-kernel-diff/src/seam.rs) and [second derivatives](../../../../crates/vcad-kernel-diff/src/second_order.rs) differentiate the same expression with dual numbers. [Reverse mode](../../../../crates/vcad-kernel-diff/src/rim.rs) sends each projected node's cotangent to all four anchors. Finite differences are reserved for tests.

## Comparisons

The [combined harness](../../../../validation/occt_inner/cone_complements.py) covers three frusta, four operations, two mesh settings and ten parameters. The operations are union, intersection and both orders of subtraction. The STEP checks compare validity, shell and solid counts, area, volume and bidirectional boundary samples. The [36 separate STEP cases](tabs243.json) have maximum relative volume error 8.41e-13 and maximum sampled distance 1.11e-13 mm.

For signed mesh volumes, scale derivative errors by max(1, absolute native derivative). Require 0.001 for relative volume and scaled solid derivative errors, and 1e-6 against fresh and replay mesh differences. Central steps are 0.0001 and 0.00005 in the relevant units. The combined maxima are 2.38e-5 relative volume, 4.37e-7 fresh and 3.64e-7 replay. All 480 position and corner-normal probes pass, with maximum absolute projection errors 2.40e-10 and 3.38e-12. The [resolution comparison](../../../../validation/occt_inner/cone_resolution.py) adds a 0.000025 mm step. In 48 of 144 comparisons at least one remapped triangle set changes. The largest scaled fresh error across all 144 is 5.83e-7. Identical connectivity is not guaranteed.

| Build | Combined | Resolution | Seed 93158 | Max scaled error vs analytic gradient on seed |
| --- | ---: | ---: | ---: | ---: |
| [Original](cone_sweep240.json) | 16/24 | 4/24 | 3/32 | 0.16016 |
| [Local angular refinement](cone_sweep242.json) | [23/24](comb242.json) | [24/24](res_block242_matched.json) | 19/32 | 0.001873 |
| [Projected trim](cone_sweep243.json) | 24/24 | 24/24 | 32/32 | 0.000356 |

The [seeded test](../../../../validation/occt_inner/cone_wall_sweep.py) integrates circular sections after differentiating the clipped width analytically. Floor and roof derivatives include moving integration limits. It checks all ten volume derivatives, signed mesh closure and STEP against CadQuery. The lateral offset and width also receive two fresh and frozen finite differences each. The first seed informed development. The [second seed](cone_sweep243_unseen.json) was run after the build was fixed. It passes 32/32 with maximum scaled analytic derivative error 0.000166. All 256 finite difference comparisons across both seeds pass. See the [computed metrics](projection_metrics243.json).

## Second derivatives

- [Rotating the tool](angular243.json) checks rigid motion of every vertex in 24 tests. Maximum velocity and acceleration errors are 1.13e-14 and 2.67e-14 mm per radian and per radian squared.
- [Sliding the tool](../../../../validation/occt_inner/cone_lateral.rs) changes the angular spacing. For a station at (x, y) on a fixed circle with x positive, azimuth has first and second derivatives 1/x and y/x³ under unit lateral translation. The [24 results](lateral243.json) have maximum cap velocity and acceleration errors 7.03e-16 and 7.57e-17 in mm per mm and mm per mm squared. Integrating the first and second changes in section width gives independent volume derivatives. Maximum scaled discrepancies are 4.59e-5 and 0.000225, scaled here by max(1, absolute reference).

## Reproduction and limits

Use the [PowerShell commands](projection_commands243.json) from the CAD root. Use this commit for build 243. For build 240 use `1503c68c`. For build 242 start with the [listed base and source changes](projection_sources242.json) in a separate source copy. Apply each replacement in edits once and write each source array joined by newlines with a final newline. Use this commit's validation scripts for all three builds. The failed comparison runs return 1. Run the combined probes before the resolution probes, the Rust suite before the angular and lateral tests, and the collectors last. Cargo library suffixes depend on the toolchain.

[Regression evidence](complement_regression243.json) covers 1,106 passed and four ignored Rust tests, 34 selected Python tests and a 27-operation survey. Other controls include the [manually constructed wall](exterior243.json), [intersection](block243.json), [pose](pose_block243.json), [moment recovery](block_fit243.json), [spin](spin243.json), [jar](jar243.json) and [post](crest_fixed243.json).

The tests do not establish derivatives at angular regrouping thresholds, tangencies, topology changes, or under explicit chord and angular tolerance requests. The [handle controls](join243.json) allow explicit refusals. The [two grip models](handles243.json) still fail native union at both heights, with the same refusals as the [prior build](grip_recheck.md).
