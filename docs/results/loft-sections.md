# Ruled lofts with collapsed sections

**dcad silently built all six invalid lofts in this development set.**
The six regular controls passed. This [baseline](loft-sections/before.json)
uses `31e418e3` with the native extension from `383c7b0b`. All twelve
examples have rectangular sections on parallel planes and the same
eight input points within each scale. Only the ordering differs.

## Unit-scale example

Connect the vertices of a 6 × 4 mm rectangle at z = 0 to the same
rectangle at z = 10 mm. Traverse the first section counterclockwise
from (−3, −2). The second section uses the indicated permutation of
the first. Straight generators join like indices.

| Top order | Section at z = 5 | Mesh volume, mm³ | Imported STEP volume, mm³ | OCCT valid | dV/dheight, mm² |
| --- | --- | ---: | ---: | --- | ---: |
| 0,1,2,3 | Rectangle | 240 | 240 | Yes | 24 |
| 1,2,3,0 | Regular | 160 | 160 | Yes | 16 |
| 0,3,2,1 | Line | −1.42e-14 | 7.11e-15 | Yes | 2.00e-15 |
| 2,3,0,1 | Point | 80 | 56.30 | No | Inconsistent implicit vertex system |

The reversed section changes the sign of the area. The half-turn
collapses the entire section at one height and reopens. A positive
integrated volume or a valid STEP flag alone misses these defects.
For both regular orders, area is quadratic in normalized height. Use
Simpson integration to determine volume and its derivative with respect
to height. The same failure classes repeated at 0.25× and 10×.

The [loft builder](../../crates/vcad-kernel-sweep/src/loft.rs) orients
the stack using its first section. The ruled construction then assumes
the given correspondence stays regular throughout the stack. Changing
individual vertex order would change the requested geometry.

## Reproduce and gate

Use the [CPU setup](../../README.md#cpu-quick-start) with the extension
rebuilt from the revision being measured. Baseline validation writes
the complete report and exits 1. The [script](../../scripts/validate_loft_sections.py)
expects an explicit build error on both forward and export for the
two invalid orders. Require one valid solid, relative volume error
below 1e-6 in STEP and below 1% for both mesh volume and height derivative
on the regular controls. Float64, 32 columns, CadQuery 2.8.0 and
cadquery-ocp 7.9.3.1.1 were used. This development set checks a midpoint
collapse only. Reserve other collapse positions and regular near misses
before implementation.

```bash
mkdir -p target/loft
python scripts/validate_loft_sections.py target/loft/before.json
```
