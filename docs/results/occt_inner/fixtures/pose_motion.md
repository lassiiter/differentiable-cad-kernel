# Motion of a cylindrical cut

On [the previous build](corner_links.md) a yaw change gave the correct volume but wrong vertex and normal gradients on 16 out of 16 posed solids. The new build passes those tests and 16 more that rotate a cutter separately from the finished part. It also recovers six parameters from noiseless OCCT wall measurements in seven or eight evaluations.

## Two independent causes

1. The cylinder can spin around its axis without changing its infinite support. Removing this spin everywhere also removed the motion of sampled vertices carried by a Boolean rim. The intersection grid follows transforms applied after the Boolean. A reference seam on that grid also follows the tool's earlier axial rotation. The kernel now records both angular rates, selects the rate at each free tangential constraint and applies the same rule in forward mode, the adjoint and the acceleration calculation. The implicit surface constraints retain their existing rotation convention.
2. A blind bore reaching a stock wall can split it at floor height. The distant end of the split touches two stock walls outside the floor's trimmed box. Its axial motion was unconstrained. For a straight split along the actual floor trace with a transverse second wall, the incidence calculation now adds the floor plane as a constraint.

[The Rust tests](../../../../crates/solidgrad-core/src/lib.rs) compare per-node velocities and a reverse contraction with replay on a blind and a through cut. A separate analytic test checks centripetal acceleration at the rotating reference seam of a centered bore and zero acceleration elsewhere.

## Validation

| Build | Posed cuts passing | Independent and coupled spins passing |
| --- | ---: | ---: |
| Parent | [0/16](posed_cut227.json) | [0/16](spin227.json) |
| Rejected trial preserving spin throughout sampled cylindrical walls | [16/16](posed_cut228.json) | [0/16](spin228.json) |
| Separate trim and seam motion | [16/16](posed_cut229.json) | [16/16](spin229.json) |

The [posed cuts](../../../../validation/occt_inner/posed_cut.py) vary height, radius, yaw and X translation. The [spin trials](../../../../validation/occt_inner/trim_spin.py) exercise two cutter angles, two resolutions, blind and through depths and two locations. A shared parameter rotates the cutter and output at rates +1 and -2. The fourth input changes the cutter's starting height. The two suites give 256 input and step combinations at steps 1e-4 and 5e-5 in mm or degrees.

- Each probe compares three normalized random projections per field to fresh and frozen central differences. The maximum absolute errors were 1.03e-10 for positions and 1.07e-11 for split normals. Each fresh sample also has a reciprocal correspondence check. Maximum pointwise fresh versus frozen derivative differences were 2.48e-10 and 4.20e-11 respectively.
- All 32 STEP reimports yielded one valid solid and shell. Maximum relative volume error was below 9e-16. Maximum two-way sampled gap to the independent OCCT construction was below 2.5e-14 mm using vertices and edge quartiles. These sampled checks do not establish a bound over entire faces.
- These are local checks with stable correspondence. A tool seam entering or leaving a rim can change sample counts.

## Six-parameter inverse problem

The [fit](../../../../validation/occt_inner/pose_fit.py) uses only the lower and upper chord midpoints, a chord length and the unit normal at the angular midpoint of the cylindrical wall. CadQuery supplies these observations from an independent Boolean. The native mesh locates the sole curved face by normal variation, finds its longest chord on each ring and normalizes the mean split normal. This uses the symmetry of a quarter circle. The stock footprint, tilt and Z offset are known. Neither the initial guesses nor the residuals use a prior on the withheld parameters.

The unknowns are height, radius, floor height, yaw, X and Y. Guesses were (14, 3, 4, -5, 1, -9) and (23, 7, 10, -64, 13, 1). The hidden values were (17.2, 5.4, 8.6, -37, 7, -5), in mm and degrees. Both [OCCT finite-difference controls](pose_fit229.json) converged.

[Before](pose_fit227.json), all four native fits reached the limit of 35 function evaluations. Some parameters were already close. The worst yaw error was 1.40e-5 degrees. [After](pose_fit229.json), all four terminated on the gradient tolerance in 7 or 8 evaluations with worst errors of 2.85e-14 mm and 4.34e-13 degrees. All four recovered STEP files passed checks against OCCT at the fitted values. This is an exact synthetic measurement experiment. It does not measure robustness to noise or partial observations.

## Limits and regression evidence

For a [standalone circular cylinder](gauge229.json), the frozen chart still removes pure axial spin by design, as in [the full-rim convention](angular.md). The frozen derivative and autograd are both zero. A fresh mesher instead rotates the sample grid, giving a maximum speed of 0.0698132 mm per degree for radius 4 mm, consistent with rigid material motion to 5.3e-11. OCCT symmetric differences are zero. A loss tied to individual regenerated vertices can distinguish those conventions even though the shape is unchanged.

The [72 bore controls](corner_sets229.json), [original four-dimensional fit](corner229.json), [crest post](crest_fixed229.json) and [eight jar cases](jar229.json) passed. [Tapered handle controls](join229.json) still show 32 safe refusals and 14 valid exports. Exact native joins in that family remain open.

[Regression results](corner_regression229.json) include 1,099 passing Rust tests, four ignored tests, 34 passing CPU Python tests and 27 passing operation checks. [Summary and extension hashes](pose_summary229.json) and [exact commands](pose_commands229.json) cover all three builds, including the rejected trial.
