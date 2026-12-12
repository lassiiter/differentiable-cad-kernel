# Four generations of native STEP re-export

The [previous repair](seam_recovery.md) prevented circular seams from fragmenting. Rounded inputs could still gain one subdivision when a nominal half turn measured slightly above π. That affected three of ten inputs translated back to the origin, where absolute coordinate magnitude no longer reveals the original rounding.

The reader now accounts for its linear fit tolerance divided by radius when estimating angular uncertainty from projected endpoints, capped at 1e−5 radians. Explicit trim angles keep a 1e−12 allowance. The sweep used for sampling stays unchanged. Uniform edge subdivision accounts for endpoint precision up to one microradian of additional angle and one nanometre of linear uncertainty, capped at 0.001 of a segment overall. The separate sphere contact path skips that additional projection allowance. Axial circle membership permits a bounded radial difference for floating-point roundoff, with at most one extra nanometre at large coordinates.

## Results

The [repeat probe](../../../../validation/occt_inner/assembly_repeat.py) checks 100 flat inputs through four successive writes and reimports. Each stage checks directed edge pairing, open edges, flat triangles, one complete solid and positive native mesh volume at 96, 192 and 384 requested segments. Each next read must reproduce the preceding in-memory reimport. All 100 kept their initial counts of topology vertices, edges and faces through all four writes.

| Source | Files | Mesh counts changed | Max absolute volume drift after one write (mm³) | Max across four writes (mm³) |
|---|---:|---:|---:|---:|
| Recovered parts | 50 | 0 | 2.02e−6 | 4.53e−6 |
| OCCT | 10 | 0 | 1.99e−6 | 2.95e−6 |
| Translated controls | 30 | 0 | 1.28e−5 | 1.28e−5 |
| Recentered controls | 10 | 4 | 5.20e−7 | 5.20e−7 |

The [raw generations](assembly_repeat172.json) compare each mesh to its own initial volume at the same resolution. The four residual mesh changes were on shift23, shift24, shift25 and shift29. Their discrepancies in vertex count matched the number of interior samples along one half-wall. Byte hashes changed across generations for 86 of 100 files. Repeated export of an unchanged in-memory model is a different test.

[Native placement records](assembly_audit172.json) retain all 34 named copy comparisons and the 20 distant assemblies. The [OCCT re-import checks](assembly_cycle172.json) use the first re-export and retain the large-coordinate signed-volume failures. The maximum native volume drift is not a bound on OCCT signed volume.

The release workspace passed 1,082 Rust tests with four ignored. See the [summary](assembly_summary172.json) and [PowerShell commands](assembly_commands172.json).
