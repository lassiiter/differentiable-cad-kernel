# Closing side windows and measuring recovery bias

At `dacfcbe0`, the two side windows each had 68 unpaired native half-edges. One stock was solid and the other had a closed hollow interior. All six [original STEP, mesh and integral tests](notch_depth97.json) passed, including two blind notches on each stock. The independent [field tests](depth_fields97.json) exposed an error hidden by the integrals. On each window, 266 outer wall vertices stayed fixed during frozen replay while the fresh vertices moved by 0.5 mm per millimetre of height. The mid-height row can slide along a straight cylinder without changing its volume.

## Topology and motion

The previous sewing rule required contact with a planar end cap. A window is surrounded entirely by a cylinder. The new rule checks for a unique matching forward edge and exactly one incoming and one outgoing cutter edge at each vertex of the opening. It then reverses traversal through the connected cavity as in the [earlier through-slot repair](notch_links.md). The [native inspection](../../../../validation/occt_inner/depth_incidence.rs) found zero unpaired half-edges and unchanged face and half-edge counts on all six. The [Rust regression](../../../../crates/vcad-kernel/tests/closed_ports.rs) checks single vertex stars, Euler characteristic, reciprocal edge identities and no degradation events.

The [final field checks](depth_fields98.json) kept all 13,310 positions and 21,706 normal slots. All 60 stencils passed, including the four previously failing height probes at the two step sizes. Maximum fresh versus frozen velocity differences were 6.41e−11 for positions and 4.97e−12 for split normals. Maximum absolute projection errors against reverse mode were 4.81e−10 and 1.43e−12.

## Independent geometry and gradient controls

The [first six cases](notch_depth98.json) use a 16 mm radius and an 18 mm height with a 7 mm cut opening at either end or centered on the wall. The [closed forms](../../../../validation/occt_inner/notch_depth.py) integrate the material lost inside each circular section over the cutter's axial range. A window adds both horizontal cut faces. The angular side-wall area and the straight cutter walls are clipped at the inner cylinder. CadQuery builds each reference by subtracting solids. Four [placement cases](window_pose98.json) move the window vertically and rotate the native tool by 37° or −118°. The reference rotates the finished cut.

| Largest error | Six centered and end cuts | Four placed windows |
|---|---:|---:|
| STEP relative volume | 2.88e−16 | 5.68e−16 |
| Mesh relative volume | 8.29e−5 | 8.31e−5 |
| Two-way sampled boundary distance, mm | 8.89e−15 | 1.26e−14 |
| Scaled derivative vs fresh mesh | 2.51e−8 | 3.80e−8 |
| Scaled derivative vs frozen replay | 2.50e−8 | 4.01e−8 |
| Scaled derivative vs OCCT | 1.73e−3 | 5.30e−4 |

All 116 integral stencils passed the [common limits](../../../../validation/occt_inner/bore_grad.py). These are sampled comparisons at regular configurations. They do not prove behavior through a change in topology.

## Observable dimensions and mesh bias

A cutter starting inside the cavity and ending beyond the outer wall can move along its length without changing the solid. The native volume, area and centroid gradients in this direction were all zero for the centered and both placed hollow windows. Starting at 6, 8 and 11 mm also passed comparisons to a common OCCT model starting at 10 mm. The [fit](../../../../validation/occt_inner/window_fit.py) therefore fixes this redundant coordinate at 8 mm.

The two solver starts were (18, 2.6, 1.8, 7, −1.1, 25°) and (24, 1.3, 4, 4, 1.3, 62°). These represent height, wall, window half-width, axial opening, midplane offset and yaw. The held-out values (21.5, 2.15, 2.8, 5.8, 0.45, 43°) generate OCCT volume, centroid, covariance and area and score the results. No parameter penalty is used. The [original fits](window_fit98.json) reached maximum absolute errors of 0.031041 mm and 0.003139° for native mesh autograd, and 2.54e−10 mm and 6.95e−12° for the OCCT three-point control. The known model family, fixed radius and noiseless observations are assumptions.

A separate [post-fit diagnostic](window_bias98.json) solves the linearized least-squares problem at the held-out vector. The measured mesh residual predicts a 0.02993 mm shift of the axial opening at 192 requested segments. Raising the request to 384 predicts 0.00701 mm. This diagnostic supplies no values to the [refinement](../../../../validation/occt_inner/window_refine.py), which starts from the previous estimates using the same measurements. Each [refined fit and edit](window_refine98.json) passed native mesh, STEP reimport and bidirectional boundary checks against OCCT constructed at its own estimated or edited dimensions.

| Requested segments | Vertices at the fit | Maximum axial opening error, mm |
|---:|---:|---:|
| 192 | 3,778 at the held-out dimensions | 0.031041 |
| 384 | 7,533 | 0.007071 |
| 768 | 7,547 | 0.007477 |
| 1,536 | 7,547 | 0.007477 |

Accuracy is not monotonic. The [tessellator](../../../../crates/vcad-kernel-tessellate/src/lib.rs) limits explicit circular subdivisions to 512. A requested count is not a guarantee of that many distinct samples. The residual recovery error remains measurable.

## Reproduction

The [PowerShell manifest](window_commands98.json) records revisions, CPU commands, the original native log and hashes. The [verifier](../../../../validation/occt_inner/window_report.py) checks the baseline failures, current binary, [raw summary](window_report98.json) and regressions. The final run passed 1,026 Rust tests with five ignored, 28 Python tests, the 27-operation survey, [20 port cases](ports98.json), the earlier [through-notch fields](notch_fields98.json), [rotations](notch_yaw98.json) and [recovery](notch_fit98.json).
