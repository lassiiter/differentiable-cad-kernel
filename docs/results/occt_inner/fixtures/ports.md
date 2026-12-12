# Differentiating booleans on closed shell walls

Across the same 20 programs, [10 passed before](ports89.json) and [20 passed after](ports90.json). All 20 STEP shapes were valid on both builds. The previous kernel missed 42 of the 160 gradient probes, including a translation that appeared to change the volume of a cylindrical plug.

The [matrix](../../../../validation/occt_inner/ports.py) combines box and cylindrical stock with round and rectangular tools. It opens one wall, cuts through two, adds a boss, intersects a plug or removes half a wall thickness. The independently built OCCT reference subtracts an inner solid and applies its own tool. Closed-form volume, surface area and centroid include the removed or added material. The central differences use 0.0001 and 0.00005 mm for height, thickness, tool radius or half-width, and horizontal displacement. Gradients use 192 requested segments. Geometry checks use 128.

| Largest scaled derivative difference | Previous | Repaired |
|---|---:|---:|
| Native versus fresh builds | 0.654623 | 7.00e−9 |
| Native versus frozen evaluation | 0.001645 | 6.60e−9 |
| Native versus OCCT central differences | 0.000357 | 0.000143 |
| Analytic versus OCCT central differences | 2.06e−9 | 2.06e−9 |

The fixed [scales and thresholds](../../../../validation/occt_inner/bore_grad.py) handle near-zero partials. Maximum relative volume differences were 5.77e−16 for STEP and 0.000102 for the mesh. The greatest sampled two-way boundary distance was 3.92e−15 mm.

## Why the derivatives changed

For the round plug intersected with the box, one complete cap loop ran in the same direction as the wall. The [topology probe](../../../../validation/occt_inner/port_topology.rs) counted 254 unpaired half-edges. The cap at 15.75 mm height sampled 127 points while the other sampled 254. Triangulation between unequally sampled rims depended on small coordinate changes. The sewing pass reverses a completely free planar loop only if every edge has exactly one matching directed use on another face. All 12 topology controls now have reciprocal twins.

The rectangular opening on the drum previously split the two cylindrical walls into 18 faces. Extensions of the tool's planes created extra generators whose positions varied with the tool. When the entire polyhedral tool lies strictly inside an infinite cylinder, convexity excludes any contact with the cylindrical wall. The two cylinders now stay whole. The [Rust regression](../../../../crates/vcad-kernel/tests/closed_ports.rs) covers cuts, unions and intersections with both tool shapes.

## Recovery and scope

The [fit](../../../../validation/occt_inner/port_fit.py) uses box stock with a round opening through one wall. Both solvers receive the same OCCT volume, centroid, covariance and area, bounds and starts. Only scoring uses the withheld dimensions. Across [two starts](port_fit90.json) the maximum absolute parameter errors were 0.000178 mm for native reverse gradients and 1.44e−13 mm for three-point OCCT differences. Both native fits and subsequent edits passed the geometry gates.

The [separate side-notch controls](../../../../validation/occt_inner/port_notch.py) cross the outer wall. Both [previous](port_notch89.json) and [current](port_notch90.json) runs pass STEP and sampled boundary comparisons. Both miss the stricter fresh and frozen derivative gates. The hollow notch also has four degenerate triangles on vertical edges at 128 and 192 requested segments. These two controls remain failures at this revision.

## Reproduction

Use the [PowerShell blocks](port_commands90.json) from the CAD root. The extra diagnostic commands dia89 and deg90 inspect the plug sampling and the collinear notch triangles. The [verifier](../../../../validation/occt_inner/port_report.py) records both failures and passes. The [report](port_report90.json) includes 1024 passed Rust tests with 5 ignored in the default release run, and 28 passed Python tests and the 27-operation survey. All [nine prior shell checks](offset_shells90.json) passed again.
