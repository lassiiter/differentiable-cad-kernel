# Diagnosing inverted STEP solids at extreme placements

On [the previous build](far_cylinders.md), tilted cylinders near (10⁹, −2 × 10⁹, 3 × 10⁹) mm sometimes gave valid OCCT solids with **negative signed volume**. Switching unconditionally to a circular extrusion had already caused two invalid imports. BRepCheck identified self-intersecting wires on both the 31° bore and 137° tube. These experiments rewrite STEP in scratch space using the CPU package at `4ed149fa`.

## What changed the result

The [first sweep](tilt190.json) covers 12 tilted orientations with a cylinder, bored block and tube. Aligning the reconstructed rim axes with the cylinder axis eliminated one of the two invalid extrusions. Aligning axial lines too brought the invalid count back to two. Increasing the file uncertainty to 10⁻⁵ mm left both original failures in place. Decreasing it to 10⁻⁷ mm produced four invalid extrusions.

The [second sweep](tilt191.json) uses two explicit parametric lines on the same supporting surface for the periodic seam. They differ by one full turn in the angular coordinate. The edge retains its original 3D line as master. Rim traces alone yielded four invalid solids. Combining rim and seam traces produced a negative volume despite all 36 imports passing validity. Seam traces alone preserved validity and positive orientation on all 36.

The [additional sweep](tilt192.json) uses 18 seeded random angles and translations per axis, X and Y, with the same three part families. Each import uses 84 analytical point labels from [the existing controls](../../../../validation/occt_inner/far_axes.py). All parts in these groups have a periodic seam. Partial cylindrical faces need a separate test.

| Fixture group and representation | Invalid | Negative volume | Wrong state at infinity | Incorrect point labels | Largest volume error (mm³) |
|---|---:|---:|---:|---:|---:|
| Original 36, cylinder | 0 | 15 | 5 | 2454 / 3024 | 3132.81 |
| Original 36, extrusion | 2 | 0 | 0 | 39 / 3024 | 65.98 |
| Original 36, extrusion and seam | 0 | 0 | 0 | 39 / 3024 | 1.20 |
| Additional 108, cylinder | 0 | 46 | 4 | 6862 / 9072 | 3131.62 |
| Additional 108, extrusion | 0 | 2 | 1 | 295 / 9072 | 339.30 |
| Additional 108, extrusion and seam | 0 | 0 | 0 | 146 / 9072 | 0.63 |

Volume errors are absolute and rounded up. The [audit](tilt_summary190.json) verifies counts and environment. The errors that remain include several large OCCT edge tolerances, up to 0.00387 mm. A positive sign and a valid shape are insufficient evidence of accuracy. See the [exact PowerShell commands](tilt_commands190.json) for the variants, seed and BRepCheck probes. For round 191 the key `circle` means matched rim axes with both types of traces.
