# Distant cylindrical faces in OCCT

The [four-generation baseline](assembly_rows.md) includes 40 failures of OCCT classification at world offsets (10⁹, −2 × 10⁹, 3 × 10⁹) mm. The affected controls contain a round bore. Some files pass validity and signed volume but classify the bore center and a point inside the material as being on the boundary.

## Changing only the supporting surface

The [comparison](far_surface181.json) uses kernel `c41956aa` and scratch STEP edits. We replace the elementary cylinder by a circle swept along its normal. The same placement, radius and positive unit axis retain the original surface parameters. This is exact in real arithmetic. Results below measure how the importers handle the two encodings.

- Across the 100 fourth-generation files, raw OCCT passes rose from 60 to 99. The original probe checks solidity, validity, positive signed volume and the material, hole, exterior and infinite point. One remaining failure, cq29, classified the hole as material.
- The 40 affected files were also tested at 138 additional stations each, including points at several heights and radii on either side of the bore and above and below the part. The original files gave 4,319 incorrect states out of 5,520. The extrusion gave 31. Adding a 2D circular trace to the planar face of each rim still gave 31, as did reversing the angular origin by half a turn.
- Re-reading all 100 alternatives in the native kernel preserved the initial topology counts, mesh counts and native signed mesh volumes exactly at all three densities. The extra STEP circle per replaced surface defines the swept profile.
- OCCT volume errors remained as large as 0.098 mm³ in absolute magnitude for these flat controls. Moving the imported shapes back to the origin can also fail validity. Translating before import and after import are distinct experiments.

## Orientation sweep

The additional 24 controls in the comparison include solid cylinders, bored blocks, vertical-edge fillets and tubes. Across three angles and two offsets, point classification errors fell from 1,371 to six. However, one tilted bore lost OCCT validity. A [wider sweep](far_angles181.json) tests a cylinder, bore and tube at 13 angles around X and two placements t × (1, −2, 3) mm. Each instance has 84 analytical point labels.

| Surface | t (mm) | Invalid out of 39 | Negative volume | Incorrect states out of 3,276 |
|---|---:|---:|---:|---:|
| Elementary cylinder | 10⁷ | 0 | 0 | 274 |
| Circular extrusion | 10⁷ | 0 | 0 | 0 |
| Elementary cylinder | 10⁹ | 0 | 17 | 2,677 |
| Circular extrusion | 10⁹ | 2 | 0 | 52 |
| Extrusion with reversed reference | 10⁹ | 1 | 0 | 52 |
| Line revolved around axis | 10⁷ | 3 | 0 | 0 |
| Line revolved around axis | 10⁹ | 12 | 3 | 816 |

The [revolution experiment](far_angles182.json) uses the field `reverse` for the third encoding. At 10⁹ the ordinary extrusion lost validity on a bore at 31° and a tube at 137°. The latter also had measured volume 235.62 mm³ versus 169.65 expected. A blanket switch to any of these encodings would introduce regressions. See the [extrusion commands](far_commands181.json) and [revolution commands](far_commands182.json).
