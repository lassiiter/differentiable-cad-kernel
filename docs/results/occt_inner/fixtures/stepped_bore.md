# Counterbore cut order and annular floors

The [earlier sector tests](sector_bores.md) found a plate whose STEP imported correctly despite 680 unpaired half-edges inside the kernel. The [baseline](stepped_bore68.json) showed why the distinction matters. Drilling the pilot first produced unstable fresh differences. Cutting the recess first prevented a 1 mm fillet. Both sequences exported valid sharp solids.

## Reproducer

Use a 48 × 32 × 12 mm plate centered on the Z axis with bottom at zero. Center both tools at (−7, 2) mm. The pilot has radius 4 mm and overhangs both ends by 2 mm. The recess has radius 8 mm, reaches 5 mm into the stock and extends 3 mm past the opening. Change which side gets the recess and which cut happens first. CadQuery always constructs the pilot first and independently rounds all edges.

The [topology logs and summary](stepped_summary70.json) include the two cut orders. On the original pilot-first cut the 141 segments of the pilot opening and 199 of the recess opening each had two same-direction uses. The kernel had paired the intervening annular floor correctly. Reversing just one wall would have broken that floor.

| Build | Pilot first, top | Recess first, top | Sharp gradient checks | Filleted geometry checks |
|---|---:|---:|---:|---:|
| [68](stepped_bore68.json) | 680 unpaired | unmeasured | 2/4 | 2/4 |
| [69](stepped_bore69.json) | 0 unpaired | 564 unpaired | 4/4 | 2/4 |
| [70](stepped_bore70.json) | 0 unpaired | 0 unpaired | 4/4 | 4/4 |

The first change walks complete paired walls and floors as a component. It checks both uses of each edge, seam pairing, transverse end planes and complete end rings before committing any reversal. The intermediate test found a different case in the opposite order. A previously drilled blind floor already has the correct traversal and a paired outer rim. The pilot meets its new inner loop in the same direction, just as it does at the stock opening. The final change lets that loop serve as a fixed boundary and reverses the new pilot wall.

The [Rust test](../../../../crates/vcad-kernel-booleans/tests/stepped_bore.rs) inspects all 1,388 half-edges of each result for reciprocal twins, matching edge identifiers and opposite endpoints. All four cases passed. Directed triangle edges paired exactly once with their reverses at 79, 128, 192 and 257 requested intervals. The Euler count matched a genus-one shell.

## Geometry and derivatives

All eight final STEP comparisons passed validity and single-solid checks. The sharp OCCT volume is 17,074.831974 mm³ and the fillet gives 16,985.205925 mm³. Against OCCT the largest relative volume error was 4.29e−16 for STEP and 1.67e−5 for the 128-interval mesh. Bidirectional boundary samples were within 4.45e−15 mm. Samples do not bound the continuous Hausdorff distance.

The sharp test differentiates volume, area and three centroid coordinates with respect to plate height, pilot radius, recess radius, depth and both center coordinates. It uses [the bore scales](../../../../validation/occt_inner/bore_grad.py) and steps of 1e−4 and 5e−5 mm. The analytic integral subtracts the two disjoint cylindrical layers and their first moments. The area includes both mouths and the annular floor.

On build 68, 8 of 48 central probes failed, all for pilot radius or Y position. Frozen differences alone would have missed every failure. Face indices changed in 18 of 96 fresh perturbations. On build 70 the 192-interval meshes had 1,451 vertices with stable indices on every perturbation. The nominal volumes across orders and sides agreed to 1e−10 mm³.

| Largest scaled discrepancy | Build 68 | Build 70 |
|---|---:|---:|
| Autograd vs fresh mesh | 0.062342 | 1.92e−9 |
| Autograd vs frozen mesh | 2.32e−9 | 1.92e−9 |
| Autograd vs OCCT | 0.001300 | 0.000325 |
| Autograd vs analytic | 0.001300 | 0.000325 |
| OCCT vs analytic | 9.10e−10 | 9.10e−10 |

These derivatives concern the sharp bore at fixed topology. The fillet check covers geometry. Interrupted rims, noncylindrical walls and topology changes are outside this comparison.

## Replay

[Exact PowerShell commands and the intermediate patch](stepped_commands70.json) include the [OCCT driver](../../../../validation/occt_inner/stepped_bore.py) and [verification script](../../../../validation/occt_inner/stepped_summary.py). The final CPU extension SHA-256 is `db1a6d4d0ef049e8c4babaff76a1c9a2ceb3171dd144f0347a0b787cecfbc7cb`. The [chained cylinder](chained_floor70.json), [20 neighboring cuts and fillets](bore_scope70.json), [12 drilled sectors](sector_bores70.json), [eight jar cases](jar70.json) and 27-operation survey passed. Cargo release reported 1,015 passes and four ignored. All 28 Python regressions passed.
