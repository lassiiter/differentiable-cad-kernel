# A1 · Through-cut rim correspondence

## Keeping a short interval beside the seam

[Kernel 9fbbdeee](https://github.com/lassiiter/solidgrad/tree/9fbbdeee9eea3b14ae2c04f934b5de3b021c731e)
replays the [original 174 cases](#where-correspondence-fails). All 138
seam cases now produce analytic B-reps. The ordinary and recorded builds
still agree on the mesh and checked diagnostics in every case. All 36
tool-end rows and the 48 previously verified rows are unchanged.

| Sweep | Verified history | Ambiguous rim | Unsupported cut | Triangle fallback | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Signed seam offset | 102 | 36 | 0 | 0 | 138 |
| Lower tool overhang | 6 | 17 | 1 | 12 | 36 |
| Total | 108 | 53 | 1 | 12 | 174 |

Verified histories increased from 48 to 108. The largest error across
32,016 verified points was below 2.67e-15 mm. All nonzero tested seam offsets
below the 1e-6 mm fine weld distance still refused history. Above it, all
tested seam offsets preserved separate seam and grid points. The sweep
intentionally concentrates on these boundaries.

- The [band parser](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/cyl_band.rs) grouped
  a short grid interval with the axial edge. Only one direction of spin
  transferred a lower point to the upper rim. Use the actual axial step
  between level runs while retaining the old direction filter for spikes.
- [Sewing](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/sew/through_cut.rs) can now
  insert the seam between the same two neighbors on the matching cap.
  Check both ends, the supporting planes and cylinder, and reciprocal
  edge pairing on a trial copy before bypassing coarse welding. This
  preserves intervals shorter than the 0.0015 mm coarse repair radius.
- The [frozen plan](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/frozen/bore_seam.rs)
  records the wall, cap, chart alignment and ordered seam neighbors.
  Two distinct vertices can lie within the same 0.001 mm matching radius.
  Require the same ownership and a uniquely closest original slot when
  resolving a short pair. A third match, changed ownership or a switch
  across the grid invalidates replay.

## Spin and replay

The [motion probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/ba345b3c9fe8841100f293e2574f41baa8753596/experiments/architecture/rim_motion.py)
uses nine tool spins and three central steps per successful capture.
The limit is 1e-5 mm/degree maximum component error. Compare how many
probes actually ran before interpreting the error counts.

| Revision | Captures | Matched | Refused replay | Above limit |
| --- | ---: | ---: | ---: | ---: |
| Previous build `890a8d55` | 6/9 | 13/18 | 4/18 | 1/18 |
| Construction alone `8a989c18` | 9/9 | 12/27 | 12/27 | 3/27 |
| With replay checks `d53915bb` | 9/9 | 22/27 | 5/27 | 0/27 |

The construction fix exposed two nearby candidates to the generic replay
matcher. It refused five previously matching probes. The final build
preserved all 13 earlier matches and added nine, with maximum error below
4.45e-9 mm/degree. The largest step at each of ±5.5e-7 rad changed topology.
All three steps at zero spin changed seam ownership. These five probes
required recapture. All nine meshes had reciprocal triangle edges and
zero continuous volume rate under spin. A separate
[seeded test](https://github.com/lassiiter/solidgrad-benchmarks/blob/020c622231d0ffcd7373f82726c9b9d09b26513c/experiments/architecture/rim_neighbors.py)
sampled both sides of ten other grid indices. All 60 probes matched,
with maximum component error below 1.02e-8 mm/degree.

**Limits.** At exact alignment this revision still assigned a seam
velocity. The [A5 motion check](motion-validity.md) now rejects that
spin and both ambiguous offsets before attempting replay. At spins −5.5e-7 and
+5.5e-7 rad the frozen meshes had 210 and 311 vertices respectively.
The two plans are separate, and the sampling asymmetry remains open.
The tool-end fallback also remains open.

[STEP regressions](../../tests/integration/test_short_step_rims.py) cover
eight spin poses and both direct and retained exports. All 16 OpenCASCADE
imports yielded a valid seven-face solid with a cylindrical wall. Radius
rates matched −24π and fresh volume differences. The [motion regressions](../../tests/geometry/test_arc_phase.py)
check positions and weighted corner-normal derivatives at two steps on
each of four close poses and require recapture at three ownership changes.

## Native controls

With optional recording disabled, the ten [A0 workloads](architecture.md#migration-budgets)
and numerical prism control preserved the captured mesh gradients,
moment Jacobians and phase work counts. Median live memory after capture
and first backward rose by 160 bytes for each through-cut workload. Only
the shared-tool case increased peak memory, by 160 bytes. The fillet and
prism controls were unchanged. All samples returned to zero measured
bytes after drop.

See the [commands, versions and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/d7ee695eec98508da2599f293d6c22814706e92e/results/architecture/a1-seam-9fbbdeee/manifest.json),
[construction sweep](https://github.com/lassiiter/solidgrad-benchmarks/blob/d7ee695eec98508da2599f293d6c22814706e92e/results/architecture/a1-seam-9fbbdeee/sweep.csv), [original motion results](https://github.com/lassiiter/solidgrad-benchmarks/blob/d7ee695eec98508da2599f293d6c22814706e92e/results/architecture/a1-seam-9fbbdeee/before.json),
[construction-only results](https://github.com/lassiiter/solidgrad-benchmarks/blob/d7ee695eec98508da2599f293d6c22814706e92e/results/architecture/a1-seam-9fbbdeee/construction-only.json) and
[final motion results](https://github.com/lassiiter/solidgrad-benchmarks/blob/d7ee695eec98508da2599f293d6c22814706e92e/results/architecture/a1-seam-9fbbdeee/after.json). See also the [additional grid cases](https://github.com/lassiiter/solidgrad-benchmarks/blob/d7ee695eec98508da2599f293d6c22814706e92e/results/architecture/a1-seam-9fbbdeee/neighbors.json). The [native trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/d7ee695eec98508da2599f293d6c22814706e92e/results/architecture/a1-seam-9fbbdeee/native.json)
checks the ordinary build with optional history disabled. Timing and
memory with history enabled remain unmeasured.

## Original construction record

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

Run the [through-cut regressions](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/tests/through_cut_history.rs)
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
  and the seam weld separately. The later replay above
  resolves this direction-dependent fallback.
- Flush ends and overhangs of 1e-7 and 7e-7 mm returned 17 ambiguities
  and one unsupported cut. Both 1.1e-6 and 1e-5 mm produced triangle
  fallbacks across all six settings. The 0.02 mm control passed all six.

See the [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/3a41208ffe096e24b761816124ae0fff608770a1/results/architecture/a1-rims-56fc9c5c/manifest.json)
for commands, revisions, tools and hashes. Use a clean checkout for the
temporary example. Runtime and memory with recording enabled remain open.
