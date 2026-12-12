# Repeatable STEP for sketch extrusions

Five sketch parts each produced **one STEP hash in 24 exports**, down from 24. The box control retained a single hash. Each process compiled each model once and exported it 12 times. The [reproducer](../../../../validation/occt_inner/extrusion_replay.py) rotates all six models through the same three angles.

The previous extrusion builder picked a representative half-edge and assigned edge IDs in hash-table iteration order. This could swap the endpoints of the same edge and change the corresponding orientation flags. Extrusions and revolutions now [pair edges in creation order](../../../../crates/vcad-kernel-sketch/src/lib.rs). A Rust test checks the order and reciprocal twins on straight and sheared extrusions. The [revolved hollow taper](step_repeat210.json) still produced one hash in 32 exports.

| Shape | Parent hashes | New hashes | Largest absolute difference between autograd and fresh volume slope (mm²), new build |
|---|---:|---:|---:|
| Triangular prism | 24 | 1 | 2.72 × 10⁻¹⁰ |
| Concave prism | 24 | 1 | 2.91 × 10⁻¹⁰ |
| Oblique prism | 24 | 1 | 1.57 × 10⁻⁸ |
| Rectangular window | 24 | 1 | 3.46 × 10⁻¹⁰ |
| Rounded plate with bore | 24 | 1 | 4.69 × 10⁻⁹ |
| Box | 1 | 1 | 4.65 × 10⁻¹¹ |

Bounds rounded up. All 144 imports per build gave one valid positive-volume solid. Vertex and triangle bytes matched across both builds for each of the six fixtures. See parent runs [one](replay209_1.json) and [two](replay209_2.json), corrected runs [one](replay210_1.json) and [two](replay210_2.json), and the [summary](replay_summary210.json). These results cover this Windows build and these inputs. They do not guarantee identical bytes across platforms or kernel revisions.

## Geometry and derivatives

For each distinct corrected file, CadQuery reported zero symmetric-difference volume against a separately built and rotated OCCT reference. The greatest distance between samples on one boundary and the opposite shell was below 8.38 × 10⁻¹⁵ mm, checking both directions at vertices and three stations per edge. The [72 planar controls](plane_controls210.json) all matched their [second process](plane_controls211.json) byte for byte, including placements billions of millimetres from the origin. All 72 matched the OCCT reference counts of faces, edges and vertices. Maximum corner discrepancy was below 8.68 × 10⁻⁷ mm and relative volume error below 8.44 × 10⁻⁸. All hashes differed from the [parent sample](plane_controls208.json).

The volume slope with respect to depth uses float64 autograd and a central step of 0.001 mm for fresh meshes and OCCT. The rotated rounded plate has section area 396 + 5π mm². Its mesh slope depends on the actual arc intervals. The [first calculation](replay_boundary210.json) assumed the requested angular count. That prediction fails at 48 and 768. The [measured intervals](replay_boundary211.json) give 64 and 512 respectively. Summing triangular sectors with their measured angles predicts autograd within 10⁻⁹ mm² in all seven runs. Relative slope error against the exact area fell from 6.81 × 10⁻⁶ at 192 to 1.71 × 10⁻⁶ at 384 and 9.58 × 10⁻⁷ at 512, rounded up. Requesting 768 yielded no further improvement.

## Inverse recovery

The [four fits](oblique_fit210.json) use the [previously tested weighting](oblique_fix.md) and two imperfect starting vectors shared between a straight and an oblique target. Only volume, centroid, six covariance entries and area from OCCT enter the residual. The solver receives no target dimensions as priors. All four fits recovered the extrusion vector, corner radius, bore radius and bore centre within 0.000336 mm after nine function evaluations each. Both the fitted and reflected-lean STEP checks passed in each case. These are regression examples using known cases.

## Reproduction

Run the [PowerShell commands](replay_commands210.json) from the CAD root. Parent kernel `bec90b5c` used package 206. The new CPU package `target/occt_inner/pkg210` has native SHA-256 `275787ead83e80eb5ff297dc1d0ed0e429a93ba99613f14874e23345e0b11591`. The [regression results](replay_regression210.json) record 1,094 passing Rust tests with four ignored, 34 passing Python checks and 27 passing operation controls. The [extreme-coordinate classification errors](compound.md) remain open.
