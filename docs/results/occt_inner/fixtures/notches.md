# Wall-crossing slots and vertex derivatives

Six cylindrical parts passed STEP, mesh, boundary, integral-gradient and vertex checks. Three use solid stock and three use closed hollow stock. This resolves the side-notch measurement failures from the [port round](ports.md). A separate native half-edge audit still finds missing twins at this revision.

## Tests and failures

| Trial | Geometry and integrals | Remaining discrepancy |
|---|---|---|
| [90](port_notch90.json) | Both STEP files valid | Four zero-area triangles on the hollow notch and moving vertices far outside the slot |
| [91](port_notch91.json) | Both mesh checks passed | Splitting the cap along extended lines still moved unrelated rim samples |
| [92](port_notch92.json) | All 16 derivative stencils passed | One hollow mesh failed the minimum triangle area check |
| [93](port_notch93.json) | Both mesh and integral checks passed | [24 of 48 field checks](notch_fields93.json) failed across the six geometries |
| [94](port_notch94.json) | All checks above passed, including [four additional geometries](notch_sweep94.json) | Unpaired native half-edges in all six |

The cylindrical intersection code excludes generators outside a polyhedral face's bounds. For a single polygon path with two strict crossings of an unperforated circular cap, the splitter follows the in-disk path between analytic line-circle roots. On a cylinder with intermediate heights at an end column, triangulation connects those samples to a vertex on a different column. On the plane, the collinearity repair also covers a notch that leaves no inner loop.

The [OCCT and analytic control](../../../../validation/occt_inner/port_notch.py) integrates the circular segment removed by the slot. Hollow references subtract a smaller cylinder before the cut. The cavity removes parts of the straight slot walls and adds inward-facing circular area. Neither analytic calculation uses native geometry. The [sweep](../../../../validation/occt_inner/notch_sweep.py) checks two more wall thicknesses, widths and heights at 128 and 192 requested segments. For these six cases the largest relative volume errors were 2.95e−16 for STEP and 8.37e−5 for the mesh. The greatest sampled two-way boundary distance was 8.19e−15 mm. The 48 scaled integral stencils reached 1.04e−8 against fresh meshes, 1.08e−8 against frozen meshes and 5.58e−4 against OCCT.

## Vertex and normal motion

A row midway up the cylinder must move half as fast as the top cap. It had frozen at its original axial coordinate. Interior rows now interpolate between their moving endpoints. On a slot wall, two pieces of the same plane can also share an edge running from the cavity corner to the exterior. The implicit derivative now uses the defining cylinder or plane at the near end when that shared edge extends its intersection to the far end. This completion checks the actual edge, cylinder axis and cap orientation.

The [field probe](../../../../validation/occt_inner/notch_fields.py) compares every position and split normal with reciprocal matching. Matching duplicate corner values requires unchanged multiplicity. It also compares three seeded random projections for each field against reverse-mode gradients. At two step sizes across four parameters the [final run](notch_fields94.json) covered 6,288 positions and 11,164 normal slots. Maximum fresh versus frozen velocity differences were 1.30e−10 for positions and 9.56e−12 for normals. Maximum absolute projection errors were 8.42e−10 and 9.63e−13 respectively.

## Tangent slot regression

A prior regression expected zero edges with opposing normals where a slot ends tangent to a semicircular bore. The improved mesh exposed exactly one such edge. In an [independent OCCT construction](../../../../validation/occt_inner/notch_tangent.py) the [same opposing normals](notch_tangent94.json) meet from (12, 20, 3) to (12, 20, 7) mm. Both inputs are valid solids. The Rust test now requires that exact edge, no additional folds, zero open and overused edges, and agreement with analytic volume within 0.01%. A second input with 0.1 mm clearance requires zero folds. The quality metric retains its original threshold and still counts the tangent edge. The [trial log](notch_history93.json) retains the original failure.

## Native topology and reproducibility

The [direct incidence check](../../../../validation/occt_inner/notch_incidence.rs) counted 16 unpaired half-edges on each solid and 32 on each hollow notch. Each has a same-direction partner. This separate defect is preserved in the [report](notch_report94.json). STEP validity and mesh closure alone do not test native reciprocity.

Use the [final commands](notch_commands94.json) and [historical trials](notch_commands93.json) from the CAD root. The patches reconstruct intermediate kernel sources from the port commit. The [verifier](../../../../validation/occt_inner/notch_report.py) checks the failed trials, current observations and regression evidence. The final run recorded 1025 passed Rust tests with 5 ignored in the default release run, and 28 passed Python tests. The 27-operation survey, [20 port cases](ports94.json), [nine shell cases](offset_shells94.json) and [both recovery starts](port_fit94.json) passed.
