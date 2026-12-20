# Checks excluded from the default Rust suite

The [build 123 run](recut_report123.json) listed five ignored tests. This supplement runs the four Rust tests explicitly and enables the [parser example](../../../../crates/solidgrad-step-parser/README.md) with assertions. Two of the Rust tests only print diagnostics. Their exit status cannot establish that a mesh is valid. The [audit](supplement_report123.json) records hashes, measurements and raw logs including one incorrect test expectation. Run the [PowerShell commands](supplement_commands123.json) from the CAD root using production kernel `33d292b0` and this revision's validation code.

## Rim-only filleting still has a defect

The [generic builder](../../../../crates/solidgrad-fillet/src/fillet_curved.rs) receives the two rims of the [six-arc extrusion](arc_blends.md). The selector omits parallel-axis cylinder junctions. Its [candidate at radius 4 mm](six_arc123.json) has **266 boundary edges and 12 non-manifold edges** when tessellated at 32 segments. The two diagnostics exit successfully while recording those defects.

[Independent OCCT shapes](six_rims123.json) at 18 mm height clarify the requested edge sets.

| OCCT selection | Solid volume, mm³ | Torus faces |
| --- | ---: | ---: |
| Both rims, 12 arcs | 121526.767182 | 12 |
| All 18 edges | 121591.748945 | 24 |

Both OCCT shapes are valid. Filling in the six unselected corners would change the requested shape by 64.98 mm³. The [next geometric check](rim.md) covers the separate rim-only construction.

The public whole-solid fillet uses an axial construction. The [Rust regression](../../../../crates/solidgrad/src/lib.rs) previously allowed a decline followed by an unchanged extrusion. It now requires application at every input edge, six vertical junctions, two planes, 12 cylinders and 24 torus faces, plus a closed mesh. The initial assertion of 18 edge records failed because each cap arc is split into multiple topology edges. The successful check uses the input topology, verifies distinct outcomes and counts vertical junctions separately. All 92 default library tests and all four parser doctests passed in the targeted reruns.

[Three public fillets](six_fields123.json) with different heights, rotations and radii match OCCT within 3.20e−14 mm at the boundary samples and 4.98e−16 relative volume. Projected position and normal derivative errors stay below 5.58e−9 over 18 probes against fresh, frozen and analytic differences. In the [density sweep](arc_density123.json) the 0.05 mm² covariance limit is missed by the plain profile at 64, 96, 128 and 192 segments and by the fillet at 64. Both pass all measured limits at 256, 384 and 512.

## External STEP input

OCCT wrote and reimported [six solids with internal cavities](void_external123.json), including one with two cavities. The native reader reported clean imports with the expected counts. Worst relative mesh and frozen volume errors against the analytic values were below 0.000362. The limit is 0.001.

## Flywheel optimization

The [CPU run](flywheel123.json) stopped with StepConverged after printing radii of 12 and 4.9586 mm. The [smooth objective](README.md#flywheel-design-check) gives a 13.305% mass reduction and a 0.597% inertia shortfall at those rounded dimensions. The loss penalizes deviation from the target inertia and rewards lower mass. It does not require exact equality. The printed satellite radius differs from the smooth optimum by 0.0000772 mm or less.

A separate [differentiable model](../../../../validation/occt_inner/flywheel.py) passes STEP checks at both printed endpoints. The largest relative derivative differences for mass and polar inertia over eight probes are below 8.35e−9 against fresh differences, 1.37e−8 against frozen differences and 0.000884 against OCCT. The log records printed iterates only.
