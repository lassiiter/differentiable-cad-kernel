# A1 · Through-cut rim correspondence

[Kernel 56fc9c5c](https://github.com/lassiiter/solidgrad/tree/56fc9c5cb7c2c545520334022070f8138b39f374)
records the two intersection circles and follows cap grid points through
sewing to their final partners on the reversed tool wall. The
[decision](../decisions/0002-through-cut-history.md) describes how it
identifies the cylinder seam. The Rust API is opt-in.

## What moved

On a 10 × 10 × 6 mm plate with a centered 2 mm radius cutter, each rim
had 100 points at zero spin, with one shared seam and grid point. Off the
grid each had 101. Fresh builds at spins 0.017, −0.21 and 0.42 rad with
a central step of 1e-5 rad kept all grid positions within 1e-10 mm of
the aligned build. On both rims the seam velocity agreed with
2(−sin θ, cos θ, 0) to within 1e-8 mm/rad. This checks correspondence
by rebuilding. The derivative implementation has yet to consume the record.

Run the [eight regressions](../../crates/solidgrad-booleans/tests/through_cut_history.rs)
with `cargo test --release --locked -p solidgrad-booleans --test through_cut_history`.

## Where correspondence fails

The [driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/df11de66839996142d6e459ccec2b0d7f791d28c/experiments/architecture/rim_probe.rs)
compares ordinary and recorded exact-mode differences on a 16 × 16 × 6 mm
plate. Radii are 0.5, 2 and 5 mm, with 24 or 192 requested segments. It
deliberately concentrates samples near alignment and end contact.
[All 174 rows](https://github.com/lassiiter/solidgrad-benchmarks/blob/3a41208ffe096e24b761816124ae0fff608770a1/results/architecture/a1-rims-56fc9c5c/sweep.csv)
matched on positions, indices, normals, face IDs, fidelity, fallback reason,
open and overused edges and missed cuts. No cases were skipped.

| Sweep | Verified history | Ambiguous rim | Unsupported cut | Triangle fallback | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Signed seam offset | 42 | 68 | 0 | 28 | 138 |
| Lower tool overhang | 6 | 17 | 1 | 12 | 36 |
| Total | 48 | 85 | 1 | 40 | 174 |

All 48 accepted records had two seam endpoints. Across 14,216 points the
largest measured position error was 1.78e-15 mm against a 1e-8 mm limit.
Checks include cap height, radial distance, seam position, circle center,
radius and axial parameter. The other 86 analytic results lacked verified
correspondence. All 40 triangle fallbacks reported `WatertightnessSwap`
and refused history. These counts describe a stress test. They do not
estimate general solid validity or performance.

- Exact alignment and all tested absolute arc offsets from 0.0016 to
  0.01 mm passed. At nonzero offsets through 0.0014 mm, all 48 negative
  offsets retained analytic surfaces but failed correspondence. Of their
  positive counterparts, 28 fell back to triangles and 20 were ambiguous.
  Reproduce first at radius 2 mm, 24 requested segments and signed arc
  offsets ±2e-7 mm. Inspect the two ends of the unwrapped wall profile
  and the seam weld separately. A direction-dependent result for a
  rotationally symmetric cutter remains an open construction issue.
- Flush ends and overhangs of 1e-7 and 7e-7 mm returned 17 ambiguities
  and one unsupported cut. Both 1.1e-6 and 1e-5 mm produced triangle
  fallbacks across all six settings. The 0.02 mm control passed all six.

See the [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/3a41208ffe096e24b761816124ae0fff608770a1/results/architecture/a1-rims-56fc9c5c/manifest.json)
for commands, revisions, tools and hashes. Use a clean checkout for the
temporary example. Runtime and memory with recording enabled remain open.
