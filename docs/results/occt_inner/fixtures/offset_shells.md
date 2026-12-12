# Closed shells around perforated solids

The closed-shell builder copied only the outer trim of each face. Holes in the caps disappeared while their walls remained. The new builder copies every inner loop and preserves explicit half-edge twins on both the original and offset boundaries. The [Rust regression](../../../../crates/vcad-kernel/tests/closed_offsets.rs) checks hole counts, reciprocal edge pairs and signed volume for a sketched hole and a boolean drill.

| Input | [Previous](offset_shells81.json) bad directed edges | [Repaired](offset_shells82.json) | Previous STEP shell count | New count |
|---|---:|---:|---:|---:|
| Plate with sketched hole | 128 | 0 | 4 | 2 |
| Plate with boolean drill | 796 | 0 | 4 | 2 |
| Two-hole sketch | 256 | 0 | 6 | 2 |
| Concentric tube | 796 | 0 | 4 | 2 |

All four now import into OpenCASCADE as one valid solid with two shells. The [reference](../../../../validation/occt_inner/offset_shells.py) subtracts a smaller perforated body using independent CadQuery operations, shrinking the stock while growing the bores. It checks volume, area, centroid, covariance and sampled two-way distances to the compound of both boundary shells. The 128-segment mesh checks include winding and minimum area. Maximum relative volume error was 1.34e−15 for STEP and 9.48e−5 for the mesh. Maximum sampled boundary distance was 1.11e−14 mm.

All 24 derivative probes passed at 192 segments for bore radius, height and thickness at two step sizes. The largest scaled discrepancy in volume, area or centroid derivatives was 1.42e−8 against fresh meshes, 1.37e−8 against frozen replay and 5.58e−4 against OCCT. Analytic derivatives agreed with central OCCT differences within 9.26e−10 scaled error.

## Recovery

The [fit](../../../../validation/occt_inner/offset_fit.py) uses a separate 38 × 30 mm plate and independent OCCT measurements of volume, centroid, central covariance and area. The same bounded least-squares procedure uses either native reverse derivatives or three-point OCCT differences. Neither objective includes a penalty on parameters. Bore radius, plate height, wall thickness and both bore center coordinates were withheld until scoring.

[Both imperfect starts](offset_fit82.json) passed with maximum parameter error 0.000316 mm for dcad and 7.84e−12 mm for OCCT. Both native results and their prescribed edits passed STEP, mesh and boundary gates.

## Remaining discrepancies at this revision

The spherical shell imported as two solids. It still emitted two zero-length STEP vectors. The toroidal shell imported as one valid solid with two shells but emitted four zero-length vectors. Its 128-segment mesh also missed the covariance limit. All nine gradient controls passed. The [report verifier](../../../../validation/occt_inner/offset_report.py) preserves these failures. The 27-operation smoke matrix and the ten shell unit tests passed.

[Exact commands](offset_commands82.json) · [Machine-readable summary and test logs](offset_report82.json)
