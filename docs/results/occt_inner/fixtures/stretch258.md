# Independent axial and radial scale

Round 258 supports positive stretches on coordinate-aligned circular cylinders and cones when the two transverse factors agree. The transform updates the cone angle using the two stretched generator components. The analytical derivative includes both the input angle and the two scale rates, including at equal initial values. The [Rust regression](../../../../crates/solidgrad-core/src/lib.rs) checks the velocity of each sampled vertex and the probe counters.

[CPU probe](../../../../validation/occt_inner/axial_scale.py) · [PowerShell commands](stretch_commands258.json) · [baseline](axial_scale257.json) · [round 258](axial_scale258.json) · [suite and survey](stretch_checks258.json)

Run the command strings from the CAD root in separate PowerShell processes, using the adjacent Python environment recorded in the results. Create target/occt_inner/pkg189 as an empty directory if absent for the build environment. Run b257 and ax257 against the parent 06077217 with the probe available. Use the revision adding this report for the remaining commands. Both ax commands intentionally exit 1 after writing all rows because they find field discrepancies. The raw files record thresholds and native package hashes.

## Comparisons

The six families are a cylinder, shrinking and expanding frusta, a pointed cone, a revolved frustum and a drilled plate. Each has yaw, translation, axis placement and scaling. Z and Y have unequal scale values. X starts with equal values and independent derivatives. CadQuery builds fresh OCCT references from scaled dimensions. Steps of 1e−4 and 5e−5 check ten mass properties with respect to six input parameters against fresh native and OCCT builds. Field tests use steps of 1e−5 and 5e−6.

| CPU check | 257 | 258 |
| --- | ---: | ---: |
| Valid STEP, one solid and shell, mass properties and sampled boundary | 6/18 | 18/18 |
| Closed mesh and mass properties | 6/18 | 18/18 |
| Mass property derivatives | 0/18 | 18/18 |
| Positions and split normals including yaw | 0/18 | 3/18 |
| Explicit unsupported transform errors | 6/6 | 6/6 |

The largest sampled boundary discrepancy in either direction was 1.25e−14 mm or less. The maximum fractions of the allowed derivative errors were 0.000796 for fresh native meshes and 0.201 for OCCT. The limits include mesh discretization error. Sampling provides local checks and does not bound global surface error.

## Open field failures on this build

At Z placement, 384 cylinder samples move in a fresh yaw probe and remain stationary in replay. A circular support is invariant under axial spin but the mesh samples follow its seam. The revolved frustum also keeps both disk centers stationary in replay under shift and radial stretch. At the bottom center, the fresh shift derivative along X is 1.3 and replay gives zero. The drilled plate passed all field checks. Keep these failures in the record even though the integral checks pass.

The Rust workspace passed 1,111 tests with four ignored. All 34 selected Python tests and all 27 operation survey rows passed. The survey exercises one configuration per operation.
