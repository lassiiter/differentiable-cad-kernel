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
   reaches the [B-rep difference checks](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/api.rs)
   with zero open and overused edges. The overlap probes there guard against a
   missed cut during construction. They are distinct from derivative probes.
2. Source inspection identifies two places that lose or recover history. [Sewing](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/sew.rs)
   copies split faces and discards the returned maps before repair. The
   [analytical seed loop](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed.rs) compares live
   surfaces with operand surfaces for each parameter. The dispatch log alone
   cannot establish the exact sequence of splits or the final identity maps.
3. [Mesh backward](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs) pulls back once,
   synthesizes or reuses parameter seeds and calls `contract_checked` for
   each seed. The [continuous computation](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate.rs)
   uses certified stock and bore data. Its Jacobian repeats synthesis and
   integrates a column per parameter. All three diagnostic reruns reported
   zero local probes and full fallbacks. The timed pass discards its own
   statistics. The separate native experiment below measures the executed paths.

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

## Native trace

The [instrumented revision](https://github.com/lassiiter/solidgrad/tree/99004d3134003e73d00d6dd0a3e2f8410ba5278b)
adds opt-in counters and a standalone allocator. See the
[reproduction commands](../../benchmarks/README.md#native-work-and-memory),
[manifest and checksums](https://github.com/lassiiter/solidgrad-benchmarks/blob/fab52144593be06eda17018297a2e673419a193f/results/architecture/a0-native-99004d31/manifest.json),
[face trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/fab52144593be06eda17018297a2e673419a193f/results/architecture/a0-native-99004d31/faces.txt)
and [measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/fab52144593be06eda17018297a2e673419a193f/results/architecture/a0-native-99004d31/native.json).

The through-cut follows the general Boolean pipeline. The cutter meets the
stock caps at z = 0 and 6 mm. Both caps split into a disk and a face with
an inner loop. The cylinder wall splits into three bands. Classification
keeps six stock faces and the middle band. Sewing reverses the band. All
seven copied face IDs and surface indices survive to the Boolean result.

| Operand and original face | After splitting | Selected copy in the result |
| --- | --- | --- |
| Stock bottom `1v1` | `7v1`, `8v1` | `8v1` → `5v1`, surface 4, one inner loop |
| Stock top `2v1` | `1v3`, `9v1` | `9v1` → `6v1`, surface 5, one inner loop |
| Tool wall `1v1` | `4v1`, `1v3`, `6v1` | `1v3` → `7v1`, surface 6, reversed |

The stock's discarded disk and the tool's retained band both have key
`1v3`. A1 needs operand and build identity even within a single cut. These
keys describe one build. Test relationships across builds without assuming
that slot numbers persist. The debug trace observes only this path and
does not provide reusable lineage.

### Work and memory

The table counts active node/parameter pairs and surface comparisons on
the first mesh backward pass. The plate Jacobian separately repeated both
counts on every plate workload. Cached backward repeated neither. Live bytes
are measured after the first mesh backward result is dropped with the
capture retained. Peak is the largest phase peak relative to the same
pre-capture baseline. All numbers are requested Rust heap bytes.

| Workload | Nodes built | Seed visits | Surface comparisons | Live bytes | Peak bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Through-cut | 4 | 5 | 126 | 228,073 | 415,365 |
| Shared cutter | 6 | 9 | 286 | 456,016 | 620,016 |
| Box fillet | 2 | 3 | 0 | 170,516 | 722,404 |
| 1 parameter, depth 1 | 5 | 2 | 63 | 230,684 | 418,440 |
| 1 parameter, depth 8 | 12 | 9 | 63 | 252,277 | 440,027 |
| 1 parameter, depth 32 | 36 | 33 | 63 | 326,269 | 514,019 |
| 1 parameter, depth 64 | 68 | 65 | 63 | 424,925 | 612,675 |
| 8 parameters, depth 64 | 68 | 492 | 504 | 428,229 | 612,731 |
| 32 parameters, depth 64 | 68 | 1,584 | 2,016 | 439,557 | 612,923 |
| 64 parameters, depth 64 | 68 | 2,144 | 4,032 | 454,661 | 613,179 |

All ten workloads ran without numerical derivative probes or rebuilds in
the measured derivative phases. The fillet checked 240 dependent constraint
rows on each mesh backward call. The plates exercised zero dependent rows.
A separate prism control triggered one local probe pair and two incremental
node builds. The [counter test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_work.rs)
also detected two full rebuilds with retention disabled. Keep that control
separate from the ten migration cases.

A pilot with one warm-up left a 6,512 byte residual in the first measured
sample of the single-parameter chains. With two warm-ups, each workload's
three samples agreed in live and peak bytes and all 33 returned to baseline
after dropping the capture. This measures warmed Rust heap use. Process RSS,
allocator overhead, stack and Python memory remain outside the measurement.

## Migration budgets

These engineering limits apply to the ten A0 workloads. Set them before
changing construction or derivative behavior. Preserve the original cases
and report any failure. Use the same release profile, machine and thread
counts for the reference and candidate.

- Keep the [numerical limits](../../benchmarks/gradients/architecture.py).
  Maximum scaled errors are 1e-8 for mesh adjoint agreement, analytical
  moments, rates and remeshing, 1e-5 for frozen differences, 1e-6 for
  fresh moment differences and 1e-10 for repeated backward.
- Keep zero derivative probes and rebuilds on supported paths. At A5 require
  zero post-hoc surface comparisons for migrated lineage and at most one
  pullback per reached node on a combined scalar objective. Preserve
  dependent-row validity even when gradients cancel.
- For build, capture, first and cached mesh backward and plate Jacobian
  where applicable, allow at most 1.25 times the paired baseline median
  plus 0.05 ms per phase. Compare three alternating pairs of uninstrumented
  runs using the median of each run's 15 samples and the median across
  runs. The absolute allowance covers small phases with noisy timings.
- For live bytes after capture and first backward, and maximum peak bytes,
  allow at most 1.25 times each workload's native baseline plus 16 KiB.
  Use the median of three warmed samples and report any post-drop residual.
  This reserves space for construction records while bounding growth with
  depth. Investigate any violation before broadening coverage.

These are regression limits. Demonstrate shared traversal through execution
counts and measure any speedup separately. The general target matrix and
independent evaluation remain open.
