# A pointwise discrepancy on trimmed circular edges

The [integrated results](sector_crossing.md) at 658012d4 hide an error in local mesh motion. This [additional test](../../../../validation/occt_inner/crossing_field.py) uses the same 21 geometries, each with 192 requested angular intervals and two height intervals. It perturbs the cutter radius alone by ±0.0001 and ±0.00005 mm. Confirm equal vertex count, unique reciprocal nearest correspondences and nearest distances below half the next candidate distance before comparing fresh and frozen position derivatives. For each stencil compute the autograd derivative at the vertex of maximum discrepancy.

[All 42 stencils](crossing_field76.json) failed the 1e−6 absolute velocity threshold. At each step 108 of 27,635 vertices across the cases differed. There were three discrepancies per radial-end case and six per curved-rim case. The maximum discrepancy was 0.262744 mm/mm, although the maximum position drift for the small perturbations was only 0.00002628 mm. Autograd agreed with frozen differences at the worst vertices within 1.59e−11 mm/mm. In 19 stencils even the fresh triangle arrays remained identical at both perturbations.

For example, on the outer 90° through cut the base vertex 1051 at (9.059223, 7.834870, 0) mm had these derivatives at the larger step.

| Method | X | Y | Z |
|---|---:|---:|---:|
| Fresh central difference | 0.74546449 | −0.71646149 | 0 |
| Frozen central difference | 0.87341476 | −0.48697706 | 0 |
| Native reverse mode | 0.87341476 | −0.48697706 | 0 |

The frozen velocity points radially away from the cutter center. The difference is largely tangential. A renderer tracking individual samples can therefore see an error despite valid STEP, low integrated error and closed meshes. The next check is whether subdivisions between a moving trim endpoint and a fixed angular station carry the correct fraction of the endpoint's angular velocity. [PowerShell measurement and verification](crossing_field_commands76.json) use the package from the [crossing build](crossing_commands.json).
