# Planar cap connectivity

The [moving grid](bore_motion.md) exposed a second source of changes on the flat face. The cap had distance-based diagonal flips. For a single strictly convex, clockwise hole with at least 12 vertices inside a convex quadrilateral, connect each side to its closest supporting rim vertex. Fan each intervening run to the shared corner. Translation and uniform positive scale preserve the relative order of the perpendicular distances. Require strict containment, positive triangle areas and one full rim traversal. Other inputs keep the previous path.

At 23° and rise 2, the extra cuts use (x, y, radius) in mm of (0.6, 9.4, 0.5), (9.9, 2.1, 2) and (4, 4, 3.9). All have 0.1 mm clearance to two walls.

| Comparison at 24 and 128 segments | Before | After |
|---|---:|---:|
| Changed pairs out of 48 near the corners | 8 | 0 |
| Changed pairs out of 80 original checks | 0 | 0 |
| Worst fresh volume gradient error near the corners | 2.97e−7 | 2.97e−7 |
| Completed normal cases at 24 segments | 7 of 8 | 8 of 8 |

All eight previous changes were on the bottom face of the smallest cut. All 54 stress captures used the roof grid. Across 80 normal pairs the largest vector error was 6.63e−8, with projected forward versus reverse disagreement below 1.74e−14 and reverse versus fresh central below 1.18e−6. The maximum point acceleration error in those tests was 5.42e−7.

The larger cut at radius 3.9 produced a **separate STEP volume miss** at both resolutions. Each file contained one valid solid, yet the Gauss–Kronrod volume differed from the analytic integral by 2.80043e−5 mm³, above the unchanged 1e−5 threshold. The cap fix left this error unchanged.

## Runs

[PowerShell commands](bore_commands160.json) cover the [earlier extra cuts](corner159.json), [new extra cuts](corner160.json), [original cases rerun](bore160.json), [normal and stress checks](bore_motion160.json), and [audit](bore_report160.json). The [focused Rust regression](../../../../crates/vcad-kernel-tessellate/src/trim_ring.rs) also exercises touching, crossing and concave trims.

The [full regression report](bore_regression159.json) is for the preceding moving-grid commit `530f9f70`. It records 1,073 release tests passed, four ignored, 28 Python tests passed and 27 surveyed operations. See its [integration summary](integration_report159.json), [short tangent segment](stub_native159.json), [post](crest_fixed159.json), [jar](jar159.json), [bindings](bindings159.json), [STEP repeats](step_repeat159.json), [loft objective](loft_objective159.json), [loft points](loft_points159.json) and [six-field checks](six_fields159.json).
