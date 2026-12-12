# Cavity preservation across STEP and tessellation

The nine [closed offset solids](offset_shells86.json) now import into OCCT as one valid solid with two shells each. All nine passed STEP, mesh, sampled two-way boundary and derivative checks. This closes the spherical and toroidal cases left in the [perforated shell round](offset_shells.md).

## What changed

Closed offsets now own an exterior shell and a cavity shell. Open offsets still join the boundaries through side walls. Face traversal includes both shell types for ordinary tessellation and smooth face groups. STEP export uses `BREP_WITH_VOIDS` with outward underlying shells and reversed oriented voids. The sphere uses a vertex loop, and the torus uses two paired circular seams. The reader keeps shell ownership and orientation through all three face passes.

| Check | Earlier observation | Repaired observation |
|---|---|---|
| Hollow sphere in OCCT | Two solids, two zero-length STEP vectors | One solid, zero such vectors |
| Hollow torus in OCCT | Four zero-length STEP vectors | Zero such vectors |
| Native torus STEP readback at 192 requested segments | 1.66464 mm³ | 5458.03 mm³ against 5459.12 mm³ exact |
| Perforated OCCT block in native reader | 3642.33 mm³ | 3734.50 mm³ against 3734.49 mm³ exact |

See the [original exports](offset_shells82.json), [intermediate exports](offset_shells83.json) and [reader trial logs](void_report86.json). The torus reader had tessellated periodic seams as trim rails. It now recognizes the opposing uses of each complete circle at a shared vertex. The block reader had collapsed a full circle to its endpoint. It now follows the model-space curve of STEP surface and seam wrappers with a bounded nesting depth. General imported arcs can still become chord chains.

## Independent checks

The [CadQuery generator](../../../../validation/occt_inner/void_reference.py) constructs [six fixtures](void_reference86.json) including a block with two disjoint spherical cavities. The [Rust tests](../../../../crates/vcad-kernel/tests/void_roundtrip.rs) integrate signed triangle volumes for ordinary and frozen meshes at 192 requested segments. The largest relative error over the six external imports was 0.000362 against OCCT. All directed edges paired exactly once after rounding coordinates to a 0.00001 mm grid. Four native solids also passed before and after STEP readback. The external fixture test is opt-in and ran explicitly here.

For the nine exports the largest STEP relative volume error was 1.34e−15 and the largest sampled boundary distance was 1.11e−14 mm. The 128-segment mesh relative volume error reached 0.000829. The [gradient checks](../../../../validation/occt_inner/offset_shells.py) at 192 requested segments use three parameters, including zero controls for unused dimensions, and two central difference step sizes each. Across 54 stencils the maximum scaled difference was 1.48e−8 against fresh builds, 1.37e−8 against frozen replay and 5.58e−4 against OCCT. Analytic and OCCT derivatives agreed within 2.82e−9 scaled error.

[Both starts](offset_fit86.json) of the five-parameter perforated plate fit passed again. The largest parameter errors were 0.000316 mm with native reverse derivatives and 7.84e−12 mm with OCCT differences. The objective uses mass properties and area with no target parameter penalty. Native fitted shapes and edits passed their geometry checks.

## Full torus resolution

The signed volume of a regular full torus grid with n samples around both angles is the analytic volume times (sin(2π/n)/(2π/n))². The [resolution probe](../../../../validation/occt_inner/torus_resolution.py) verifies that identity to 1e−10 relative at five resolutions and compares the moments independently to OCCT. Scaling both counts by √2 matches the leading relative volume loss of a cylinder. The grid rounds up to a multiple of four and respects the refinement caps. This applies to full tori with a single seam vertex. Trimmed fillets keep their earlier grids.

| Requested | [Old grid](torus_resolution83.json) | [New grid](torus_resolution86.json) | Old max covariance error in mm² | New in mm² |
|---:|---:|---:|---:|---:|
| 64 | 64 | 92 | 0.31236 | 0.15125 |
| 96 | 96 | 136 | 0.13891 | 0.06923 |
| 128 | 128 | 184 | 0.07816 | 0.03783 |
| 192 | 192 | 256 | 0.03474 | 0.01954 |
| 256 | 256 | 256 | 0.01954 | 0.01954 |

The [first suite run](torus_test86.json) caught an assertion that expected 32 × 32 samples on the default full torus. The declared 32 segments are a minimum. The regression now requires 48 × 48 and exactly two triangles per grid cell. It also checks that the relative volume loss stays below that of a 32-sided cylinder, retaining the surface-node and seam closure checks.

The original 0.05 mm² limit now passes at 128 requested segments for this geometry. The two-shell mesh grows from 65,536 to 135,424 triangles there. The coarser 64 and 96 requests remain above that limit.

## Reproduction

The [PowerShell commands](void_commands86.json) give the run order, Python package build and historical source reconstruction. Run each block in a separate PowerShell process from the CAD root. The [verifier](../../../../validation/occt_inner/void_report.py) uses the archived historical observations and fresh current logs. The [regression evidence](void_report86.json) includes the 27-operation survey, 1022 passed Rust tests with 5 ignored in the default release run, and 28 passed Python tests. All measurements used CPU. These tests cover the listed geometries and sampled boundaries. They do not establish arbitrary mixed-shell re-export or differentiability across topology changes.
