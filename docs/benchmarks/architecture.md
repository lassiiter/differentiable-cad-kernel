# A0 · Through-cut and fillet baseline

The first controls use [kernel 26133613c](https://github.com/lassiiter/solidgrad/tree/26133613cc4aa8a3e9bd313af994515ee2e1f665)
and [driver c492e83c](https://github.com/lassiiter/solidgrad/blob/c492e83cd839f27e874e7e683fc46efee423ac57/benchmarks/gradients/architecture.py).
The Rust code and Python package are unchanged between these revisions.
See the [commands](../../benchmarks/README.md#architecture-baseline),
[manifest and SHA-256 hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/58ca69694c757db2f4c7bcd5acb0f70b6320ec28/results/architecture/a0-controls-c492e83c/manifest.json)
and [samples](https://github.com/lassiiter/solidgrad-benchmarks/blob/58ca69694c757db2f4c7bcd5acb0f70b6320ec28/results/architecture/a0-controls-c492e83c/controls.json).

## What happens when the cutter moves

A 10 × 10 × 6 mm plate loses a cylinder of radius 2 mm centered at (5, 5).
Sliding it along x leaves volume unchanged and changes the raw x moment by
−24π mm³ per unit displacement. A second plate uses one cylinder twice at
x and 20 − x. Those moment contributions cancel while individual vertices
still move. The weighted mesh gradients for the two x parameters in their
respective programs were 0.00377 and 0.17237.

1. [Graph evaluation](../../crates/solidgrad-core/src/program.rs) calls
   `run_boolean` in exact mode. The [dispatch log](https://github.com/lassiiter/solidgrad-benchmarks/blob/58ca69694c757db2f4c7bcd5acb0f70b6320ec28/results/architecture/a0-controls-c492e83c/dispatch.txt)
   reaches the [B-rep difference checks](../../crates/solidgrad-booleans/src/api.rs)
   with zero open and overused edges. The overlap probes there guard against a
   missed cut during construction. They are distinct from derivative probes.
2. Source inspection identifies two places to instrument. [Sewing](../../crates/solidgrad-booleans/src/sew.rs)
   copies split faces and discards the returned maps before repair. The
   [analytical seed loop](../../crates/solidgrad-core/src/seed.rs) compares live
   surfaces with operand surfaces for each parameter. The dispatch log alone
   cannot establish the exact sequence of splits or the final identity maps.
3. [Mesh backward](../../crates/solidgrad-core/src/diff.rs) pulls back once,
   synthesizes or reuses parameter seeds and calls `contract_checked` for
   each seed. The [continuous computation](../../crates/solidgrad-core/src/seed/plate.rs)
   uses certified stock and bore data. Its Jacobian repeats synthesis and
   integrates a column per parameter. All three diagnostic reruns reported
   zero local probes and full fallbacks. The timed pass discards its own
   statistics, so actual fallback counts remain open.

## Results

All three weighted position pullbacks passed forward/reverse and frozen
central-difference checks at a 1e-5 mm step. Maximum scaled errors were
3.89e-15 and 4.40e-10 respectively. Both plates passed analytical moment
and rate checks and fresh-build moment differences (maximum scaled error
7.95e-11 or less). Changing circle and height segments from (24, 2) to
(64, 6) increased vertex counts from 308 to 708 and 530 to 1,226. Both sets
of moments and rates stayed within 2.04e-16 of the formulas. The fillet
control covers mesh positions only. These are development cases.

Single-thread release measurements used two warm-ups and 15 fresh captures
per workload. Times below are medians in milliseconds. Brackets give the
first and third quartiles for the first native mesh backward call.

| Case | First backward [Q1, Q3] | Seed synthesis | Cached backward |
| --- | ---: | ---: | ---: |
| Through-cut | 0.604 [0.567, 0.660] | 0.108 | 0.465 |
| Shared cutter | 1.119 [1.034, 1.365] | 0.163 | 0.809 |
| Box fillet | 0.621 [0.589, 0.682] | 0.142 | 0.473 |
| 1 parameter, 1 translation | 0.502 [0.487, 0.525] | 0.018 | 0.462 |
| 1 parameter, 64 translations | 0.515 [0.494, 0.532] | 0.037 | 0.474 |
| 64 parameters, 64 translations | 1.224 [1.185, 1.345] | 0.761 | 0.490 |

All seven translation configurations produced byte-identical meshes and
passed the analytical offset Jacobian check. They span one direction of
motion. First-call synthesis grows with parameter count on this workload.
General scaling and any speedup from a new traversal remain unmeasured.

## Open A0 work

Instrument executed paths for actual node visits, remaps, matches, dependent
rows, probes and rebuilds. Measure retained bytes and peak memory. Set cost
budgets before migration and keep the numerical limits in the driver.
The shared reverse pass, independent validity under cancellation and fillet
reuse still need dedicated implementation and tests.
