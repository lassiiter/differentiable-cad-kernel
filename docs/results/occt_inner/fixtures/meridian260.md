# Motion at a complete circular seam

[Round 258](stretch258.md) passed integral checks on axially stretched solids while losing the yaw derivative of the sampled mesh. Round 260 restores axial spin on a single cylinder or cone closed only by disks. A shared rim vertex fixes the meridian independently of the support's reference direction. A full revolution can encode its cap and wall with separate circular half-edges. Recognizing their common seam gives both cap centers the same motion as the corresponding primitive.

[The rejected trial](meridian259.md) imposed the new convention on raw B-reps, breaking two existing rotation tests. The [opt-in method](../../../../crates/solidgrad/src/lib.rs) now leaves the low-level default intact and is enabled on program-built cylinders, cones and revolutions. Topology edits that insert half-edges or inner loops invalidate the marker. Both the axial-rotation convention and the complete rim checks are required.

The [Rust tests](../../../../crates/solidgrad-core/src/lib.rs) compare replay and forward velocities with the exact rigid motion at every mesh vertex. A second test synthesizes the rotation rate from perturbed solids and checks centripetal acceleration.

## Local checks

| CPU comparison | Baseline 0bfc2937 | Round 260 |
| --- | ---: | ---: |
| [Scaled stock](../../../../validation/occt_inner/axial_scale.py) including a drilled control | [3/18](axial_scale258.json) | [18/18](axial_scale260.json) |
| [Tilt, off-center rotation and reflection](../../../../validation/occt_inner/tilted_stock.py) | [0/12](tilt258.json) | [12/12](tilt260.json) |
| [Recovery from labeled OCCT points](../../../../validation/occt_inner/scale_fit.py) | [0/18](scale_fit258.json) | [18/18](scale_fit260.json) |

For the first two rows, both builds passed all 30 STEP, mesh and mass property derivative comparisons. The counts in the table also require mesh field agreement. Each case uses six parameters, fresh native and OCCT mass property probes at two step sizes, and 128 angular samples. All six unsupported scale controls still report errors.

Across 360 parameter and step combinations the largest fresh versus frozen derivative differences were 1.72e−9 for positions and 2.89e−10 for split normals. Three random reverse projections per field differed from fresh or frozen central differences by at most 1.22e−9 and 9.83e−11 respectively. These tests check correspondence at steps of 1e−5 and 5e−6 and use a 1e−6 absolute limit.

## Recovery

The independent CadQuery solids supply four measured points in 3D, the center and labeled seam on each disk. Yaw is observable only with the labels. The axis placement, initial offsets along Y and Z before scaling, and fixed upper radius for frusta are known. The solver receives the observations and one of two fixed imperfect starts. Its six unknowns are radius, height, radial and axial scale, X offset and yaw. The program uses fixed mesh indices for the four labels at 32 angular segments and two height intervals. All residual derivatives come from native autograd. Reference parameter values are withheld until scoring.

The baseline Jacobian had rank five and yaw stayed at its start. The corrected fits had rank six and used 8–11 residual evaluations. The largest absolute landmark coordinate error was 4.45e−15 mm or less. The worst parameter error across all six coordinates was below 2.49e−14 in the respective input units. All fitted STEP models reimported as one valid solid and shell. Maximum sampled bidirectional distance was below 1.35e−14 mm. This experiment assumes noiseless landmarks, stable mesh ordering and a known program. The boundary samples do not establish a bound between samples.

## Limits and reproduction

[Five multi-wall profiles](../../../../validation/occt_inner/multi_revolve.py) are a distinct failure group in [the same build](multi260.json). All five passed geometry at the base parameters and failed local fields at both 64 and 128 angular segments. A cylinder joined directly to a cone and two cones joined at the waist also failed mass property derivatives on translation. The three annular cases passed those integral checks. These results are excluded from the single-wall claim.

[Exact PowerShell commands](meridian_commands260.json) · [Regression counts, raw operation survey and maxima](meridian_checks260.json)

Use the CAD root and the recorded adjacent Python environment. Run each command string in a separate process. Create target/occt_inner/pkg189 as an empty directory for the historical build environment if absent. Use [0bfc2937](stretch258.md) for b258 with the new scripts available. The 258 probes exit 1 after saving discrepancies. Use this report's revision for 260. The separate multitest260 probe also returns 1 by design on this revision.

The workspace passed 1,113 Rust tests with four ignored. All 34 selected Python tests and all 27 operation survey rows passed. CPU extension SHA-256 was `f9267411b651a3635299141ab45a6a71a792cb38dc6e522661c687efe977dc93`.
