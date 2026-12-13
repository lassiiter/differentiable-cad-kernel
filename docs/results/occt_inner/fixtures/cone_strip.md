# Moving conical intersections and inverse recovery

The [previous mesh](cone_block.md) passed 44 of 240 field checks. The [new mesh](block235.json) passes all 240, including the shallow taper that lost correspondence. [Twelve additional cases](pose_block235.json) pass all 168 checks after applying a shared rigid transformation to the inputs or to the result.

## What changed

The [Boolean builder](../../../../crates/vcad-kernel-booleans/src/cone_block.rs) samples each transverse trim at the construction resolution clamped to 64–256 intervals. Each axial trim uses a quarter as many. In the block frame a straight generator projects to a ray of constant transverse position divided by height from the apex. The [triangulator](../../../../crates/vcad-kernel-tessellate/src/cone_strip.rs) splits the rectangular perimeter at the extreme rays and connects the two monotone chains in angular order. Each triangle consumes a boundary edge. The implementation checks the surface, rectangular bounds, monotonicity and triangle orientation.

Each vertex therefore follows a corner or an explicit fraction between moving planes. The earlier interior samples could track a fixed cone parameter in replay while fresh captures moved the sample. The new path uses the same construction vertices for either capture density. Explicit chord or angular tolerance requests continue through the general mesher. This round covers gradients within the tested configurations. Triangulation changes, new intersections and contacts can introduce discontinuities.

## Accuracy

The [production probe](../../../../validation/occt_inner/cone_block.py) checks six shapes at two capture settings. At construction resolution 64 both use 164 vertices. Signed volume must come from a closed mesh with paired directed edges and Euler characteristic two. References are freshly rebuilt CadQuery solids and independent circular-section integrals. Central steps are 1e-4 and 5e-5 mm or degrees. Volume derivative errors use max(1, absolute native derivative) as denominator.

| Maximum error | [Before](block_metrics234.json) | [After](block_metrics235.json) |
| --- | ---: | ---: |
| Relative mesh volume | 2.66e-4 | 8.47e-6 |
| Gradient vs fresh build | 1.99 | 2.73e-8 |
| Gradient vs replay | 2.39e-8 | 2.73e-8 |
| Gradient vs OCCT | 7.53e-4 | 2.69e-5 |
| Gradient vs integral | 7.53e-4 | 2.69e-5 |

Only eight of twelve mesh rows completed before, so the earlier maxima exclude four correspondence failures. All twelve complete now. Each of the 408 field checks includes three random projections each for position and split normals against fresh and frozen central differences. Worst absolute projection errors are 2.85e-10 and 6.49e-12 respectively. The [pose check](../../../../validation/occt_inner/cone_block_pose.py) also requires one valid STEP solid, one shell, relative volume within 1e-7 and sampled two-way boundary distances below 1e-6 mm. Worst values are 8.91e-11 and 3.85e-14 mm.

## Recovering four unknowns

The [CPU solver](../../../../validation/occt_inner/cone_block_fit.py) receives four OCCT observations, a fixed starting vector and a construction resolution. The observations are volume, first moments in x and z about a fixed origin at (0, 0, 20) mm and the integral of y². Torch integrates signed tetrahedra and differentiates all four sums. Each step uses a full-rank least-squares solve with backtracking and feasibility checks. The unknowns are both end radii, radial entry and tab width. The stock height, tab length, axial interval and centering are given. Neither target dimensions nor a parameter penalty enter the solver.

[All 12 trials](block_fit235.json) converged in five or six iterations from two common starts on three targets. The worst parameter error decreases from 7.78e-5 mm at 64 intervals to 4.80e-6 mm at 256. Independently rebuilding the recovered geometry in OCCT gives maximum relative moment discrepancies of 1.76e-5 and 1.11e-6 respectively. These are synthetic noise-free measurements on one known feature family.

## Reproduction

Run the [PowerShell commands](block_commands235.json) separately from the CAD root. The [tab sweep](tabs235.json) intentionally returns 1 because all 24 unions and differences still refuse. All 12 intersections pass. The [regression report](block_regression235.json) includes focused and workspace Rust tests, selected CPU Python tests and the operation matrix. Integration controls cover the [post](crest_fixed235.json), [jar](jar235.json), [tool motion](spin235.json) and [handle](join235.json). A checked refusal is still required when the handle union cannot be exported correctly.

## Separate exterior-wall diagnostic

The [manual construction](../../../../validation/occt_inner/cone_exterior.rs) adds the two cap circles and a complete periodic wall around the rectangular cutout. It exercises union and subtraction geometry without enabling these Boolean operations. The [independent comparison](../../../../validation/occt_inner/cone_exterior.py) accepts all 12 STEP solids at two widths and three tapers. The largest relative volume error against inclusion-exclusion using the integrated intersection is 1.83e-14. Each 96-segment native mesh has 56 open edges. Volumes of these open meshes are diagnostics only. See [raw results](exterior236.json) and [commands](exterior_commands236.json). This probe uses the same build as the intersection checks and returns 1 for the open meshes.
