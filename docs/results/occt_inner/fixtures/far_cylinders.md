# Exporting cylinders far from the origin

The [STEP writer](../../../../crates/vcad-kernel-step/src/writer.rs) now emits an exact circular extrusion for a cylinder whose axis lies more than one million radii from the world origin, subject to a precision check. The reference frame and unit axial vector keep the same angular and axial parameters. The STEP reader recognizes this sweep as an analytic cylinder.

The threshold is an empirical choice. Tilted axes retain the elementary cylinder when f64 epsilon times the largest absolute center coordinate exceeds 1e−7 mm. An axis is treated as aligned when only one component exceeds 1e−14 in magnitude. The [unrestricted experiments](far_surface.md) found tilted extrusions with invalid trims beyond that precision. The guard prevents both observed validity regressions but leaves tilted cases with orientation failures.

## Four STEP writes

All [100 files](assembly_repeat183.json) retained exactly the same native topology counts, mesh counts and signed mesh volumes as the preceding build at every stage and resolution. Each mesh had positive volume, no open edges, no unpaired directed edges and no flat triangles. Of 400 writes, 208 hashes matched the previous build. Across successive generations 86 of 100 inputs still changed bytes.

- On the [first re-export](assembly_cycle183.json), OCCT reported 100 valid shapes and 100 positive signed volumes.
- On the [fourth re-export](assembly_fourth183.json), the original raw checks passed 99/100, up from 60/100. OCCT still identified the bore center of cq29 as material. All 100 passed after translating a copy before import. The [source precision study](assembly_source183.json) retains the initial conversion discrepancies.
- On [40 distant round parts](far_grid183.json), all 40 were valid with positive volume at both stages. Of 5,520 analytical point labels, OCCT disagreed on 34 after one write and 31 after four. The previous fourth-generation result was 4,319. The pre-import local copies had zero disagreements at both stages.
- All 31 fourth-generation [witnesses](far_witness183.json) reproduced in isolated classifiers at tolerances 1e−7, 1e−6, 1e−5 and 1e−4 mm. The minimum measured distance to the imported boundary was 0.26955 mm. Of 186 probes displaced by ±0.0001 mm along a single coordinate, 108 returned the expected state. This sensitivity prevents using raw OCCT classification as a sole oracle here.

## Direct exports at 158 placements

The [axis sweep](../../../../validation/occt_inner/far_axes.py) compares [before](far_axes175.json) and [after](far_axes183.json) on 78 X rotations and 80 Y rotations at several offset magnitudes. Each solid has 84 analytically labeled probes. All 158 exported one valid solid on both builds. No individual case gained point errors.

| Group on new build | Files | Negative volumes before → after | Wrong labels before → after |
|---|---:|---:|---:|
| Circular extrusion | 94 | 11 → 0 | 1,680 → 47 |
| Elementary cylinder retained | 64 | 15 → 15 | 2,454 → 2,454 |

All negative volumes are in the tilted, extreme-coordinate group. Five retained fillet controls differed in byte hash between builds. The largest absolute signed volume error still exceeded 3,132 mm³ on an inverted solid. The result is a partial interoperability fix.

## Verification

The [native summary](assembly_summary183.json) and [placement data](assembly_audit183.json) include the two new unit tests and 34 named instance comparisons. The [release regression](far_regression183.json) passed 1,085 Rust tests with four ignored, all 28 selected Python tests and all 27 operation controls. The tested CPU extension at `target/occt_inner/pkg183` has SHA-256 `576c098a5a6025f273d504e6092f14daa759f1c55c0fa96392eba58860ac9627`. See the [PowerShell commands](far_commands183.json).
