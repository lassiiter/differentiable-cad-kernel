# Two rejected approaches to cylinder wall consistency

The [baseline](assembly_subdivision.md) is `7c2869e7`. We tested each change separately in a copy of the affected Rust crate. The [commands](assembly_commands174.json) include the full edits. Both used the same 100 files through four STEP writes at three tessellation densities. A count change means at least one generation differed in vertex or triangle count from the original read at the same density.

| Approach | Recovered parts | OCCT | Translated | Recentered | Maximum recentered mesh volume drift (mm³) |
|---|---:|---:|---:|---:|---:|
| Baseline | 0 | 0 | 0 | 4 | 5.20e−7 |
| Plane and cylinder intersection for export | 0 | 0 | 0 | 1 | 3.64e−6 |
| Local radius tolerance for wall rows | 2 | 0 | 16 | 0 | 5.20e−7 |

The [export prototype](assembly_repeat173.json) used a cylinder section as the fitted rim of a perpendicular planar face after checking its samples. It left one count change and increased the largest drift in the recentered group sevenfold. See the [native records](assembly_audit173.json) and [first OCCT reload](assembly_cycle173.json).

The [wall prototype](assembly_repeat174.json) accepted one nanometre of tangential mismatch for the interior height row, clamped to 0.1–1 microradians. This stabilized recentered inputs, but 18 distant files then crossed that threshold. See the [native records](assembly_audit174.json).

The [comparison](assembly_compare174.json) lists all affected files. Neither prototype changed topology counts. Neither was adopted as tested.
