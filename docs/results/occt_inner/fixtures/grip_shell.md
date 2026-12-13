# Two exact attachments to a tapered cup

A standalone [Rust construction](../../../../validation/occt_inner/grip_shell.rs) joins the two ends of an extruded outline to a revolved cup. All four [renderer cases](handles243.json) now have a working STEP reference produced by the kernel's checked writer. **This fixture bypasses production Boolean dispatch.** The [public union](grip_recheck.md) still needs a fix.

Place the periodic seam on the back of the vessel. Intersect each horizontal end with the outer cone along a circle, and each side of that end along a hyperbola. The ends buried in the wall are discarded. Twin the remaining edges with two new inner loops on the conical face. Each loop contains two arcs of 64 edges and two side traces of 16 edges. The writer reconstructs the four side traces as spline curves.

[OCCT reimport](grip_shell244.json) gives one valid solid and one shell in every case. The maximum relative discrepancies are 5.11e-15 against the independent volume integral and 1.47e-12 against the OCCT surface area. The worst bidirectional distance over vertices and three samples per edge is 3.57e-13 mm. Cutting the imported shape by the independent OCCT fuse, and vice versa, leaves zero summed absolute solid volume in both directions. These tests concern the four supplied shapes.

| Model | Imported volume in mm³ | Unpaired mesh edges | Apparent signed mesh volume error |
| --- | ---: | ---: | ---: |
| Curved | 299816.323363 | 320 | +0.688% |
| Curved taller | 324806.688855 | 320 | +0.633% |
| Straight | 177633.380019 | 320 | +1.013% |
| Straight taller | 191862.657654 | 320 | +0.936% |

Every mesh fails closure at 192 segments. The edge count equals the combined lengths of both trim loops. The signed sums for these open meshes are diagnostic only. This round does not check gradients.

Run the [CPU commands](grip_shell_commands244.json) in order from the CAD root at kernel `d6c96602` with this fixture present. Use the matching Cargo library suffix from the extension build. The final command returns 1 for the mesh failures. Input profiles, probe coordinates and package hashes are retained in the linked files.
