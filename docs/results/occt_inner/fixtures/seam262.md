# Full revolutions in a moving sketch frame

A tilted cylinder exported as valid STEP on [e47f38a5](joint261.md) while its sampled mesh had two open rims. [Full-cylinder construction](../../../../crates/vcad-kernel-sketch/src/revolve.rs) previously chose a reference direction just from the axis. The caps and adjoining cones sample their first angle at the profile meridian. The cylinder now projects the starting profile vertex onto the plane perpendicular to the axis to obtain that same direction. The Rust test checks directed edge pairing and the seam at both ends and mid-height, at 31 and 128 segments.

[Commands](seam_commands262.json) · [Regression summary and operation survey](seam_checks262.json) · [Moving frames](../../../../validation/occt_inner/turn_frame.py) · [Before](frame261.json) · [After](frame262.json)

## Closure and derivative checks

| Profile | Unmatched directed edges before | After |
| --- | ---: | ---: |
| Tube | 1,024 | 0 |
| Stepped cylinder | 1,024 | 0 |
| Cylinder joined to cone | 512 | 0 |
| Cylinder | 512 | 0 |
| Cup, waist and frustum | 0 | 0 |

The sketch and axis depend directly on radius, height, yaw, tilt and X origin. CadQuery constructs an XZ revolution and then applies a rigid pose. All seven STEP reimports passed at the base values. The maximum two-way sampled boundary distance was 3.76e−14 mm or less. The maximum relative volume difference was below 6.31e−16. At 64 segments the 70 matched parameter and step probes had maximum fresh versus replay derivative differences below 8.21e−9 for positions and 6.26e−10 for split normals. The three normalized reverse projections per field agreed with central differences within 3.11e−9 and 1.24e−10 respectively.

## Angular resolution

The [resolution study](../../../../validation/occt_inner/frame_resolution.py) keeps the original thresholds fixed. All 28 [mesh Jacobians](frame_resolution262.json) pass fresh mesh differences. The comparison with smooth OCCT solids also requires enough angular samples. At 128 segments the cup misses the tolerance on the derivative of Z variance with respect to tilt. That failure remains in the raw data.

| Segments | OCCT Jacobians passing | Cup derivative in mm²/rad | Absolute error against the smooth formula |
| ---: | ---: | ---: | ---: |
| 64 | 2/7 | 1.30394315 | 0.0326750 |
| 128 | 6/7 | 1.27944185 | 0.0081737 |
| 256 | 7/7 | 1.27331192 | 0.0020437 |
| 512 | 7/7 | 1.27177914 | 0.0005110 |

For angular spacing φ = 2π/n, integration over the triangles of an inscribed regular polygon gives per-axis variance R²(2 + cos φ)/12. Each horizontal section in these profiles is a disk or the difference of concentric disks. The constant area ratio cancels in normalized axial moments. If A and B are the radial and axial variances from untilted OCCT, the derivative after a tilt t about X is sin(2t) × (A(2 + cos φ)/3 − B). The largest discrepancy against this polygon prediction was below 1.94e−9 across all 28 cases. The smooth cup value is 1.27126819 mm²/rad.

## Inverse fitting without labels

The [fit](../../../../validation/occt_inner/volume_fit.py) uses only volume and the three centroid coordinates from OCCT. It solves for radius, height, X translation and tilt. Yaw is fixed because it is unobservable from these measurements. The five multi-wall programs and scale factors are known. Two imperfect starts per program use identical bounds. The withheld dimensions enter target generation and scoring only.

[Commands](volume_commands262.json) · [Every fit and residual](volume_fit262.json) · [Summary](volume_summary262.json)

At 128 segments all ten raw mesh fits converged to small residuals, yet every corresponding STEP volume was about 0.04017% too large. The worst dimension error was 0.00288 mm. The optimizer compensated for the inscribed polygon's volume deficit. Multiplying mesh volume in this objective by φ/sin φ removes that bias. The same ten starts then recovered all four coordinates in 6–9 evaluations. Worst dimension error was below 4.02e−13 mm and maximum sampled STEP gap below 3.56e−13 mm. This correction is specific to aligned uniform rings and the noiseless test programs. It is confined to the validation objective. The kernel continues to report actual mesh quantities.

## Regression coverage and reproduction

The earlier [scaled cases](axial_scale262.json), [tilted stock](tilt262.json), [multi-wall cases](multi262.json), [multi-wall transforms](multi_pose262.json), [partial turns](sector262.json), [18 single-wall fits](scale_fit262.json) and [10 multi-wall fits](multi_fit262.json) passed. The workspace passed 1,115 Rust tests with four ignored. The ignored external test ran separately and passed against [six OCCT cavities and shells](voidref262.json). All 34 selected Python tests and 27 operation survey rows passed.

Run each command string separately in PowerShell from the CAD root using the adjacent Python environment. Create target/occt_inner/pkg189 as an empty directory if absent. Use e47f38a5 for b261 and frame261. Use the revision adding this report for the 262 commands. The two frame probes exit 1 after saving all cases. The resolution probe checks every native mesh derivative, the analytic polygon prediction and the complete OCCT Jacobian at 512. CPU extension SHA-256 is `b6a185b21342d3b800624acde25f9de6bbbdb2ffd71af8394deeca522fe4985c`.
