# Sliding vertices along extended cutter walls

Round 101 closes the 48 motion errors on stable half-disk meshes.
The [41 programs](half-disk.md#geometry) retain the same shapes,
winding variants, edits and acceptance thresholds. This is a
development study. Seed 973417 remains unused.

## Where the missing constraint comes from

A through cut can split the top and bottom stock faces along
the continuation of a planar wall. In the [original trace](cap-motion/trace.log.gz)
the two ends of a seam in case 9 have different incident
surfaces. The inner end touches the base plane, the cutter
plane and the cylindrical wall. At the far end the topology
only records the base plane and the outer stock wall.
These leave the velocity along the stock edge undetermined.
The minimum-norm solution gave zero even as the intersection
slid. Reversing the winding in case 11 changes the order of
the Boolean subdivisions. There is no such seam in that case.

The [solver](../../crates/vcad-kernel-diff/src/seam.rs) now
follows a reciprocal pair of half-edges across two distinct
faces sharing one cap plane. It checks both endpoints against
the cap and cutter planes, the outer point against its stock
wall and the inner point against the cylinder. The cylinder
axis must be normal to the cap and parallel to both walls.
The cutter must cross the cylinder transversely and the three
plane normals at the outer point must be independent. Only
then does the [new trace](cap-motion/tracePhase.log.gz)
include the cutter plane at the outer endpoint. This supplies
the same constraint in forward and reverse evaluation.
No change to geometry, tessellation or global incidence
tolerance was needed. Oblique, curved and multiply split
traces remain outside this rule.

At fixed stock x the extended diameter has
y = cy + (x − cx) tan θ. Its angular rate is (x − cx) sec² θ
per radian. At fixed y the corresponding x rate is
−(y − cy) csc² θ. After conversion to degrees, all 60
[perimeter rates](cap-motion/after/outer.json.gz) on 15
reversed cuts agree to 5.56 × 10⁻¹⁷ mm/degree. All 60
[previous rates](cap-motion/before/outer.json.gz) failed
at 10⁻⁶. The frozen difference error was at most
1.77 × 10⁻¹⁰ on both builds. The [new tests](../../tests/test_cap_motion.py)
also check two translations and a weighted reverse product
on three diameter cuts and a chord offset 0.2 mm from center.
All four [failed before](cap-motion/basePhase.log.gz).

## Motion and geometry

The [probe](../../scripts/probe_bore_finish.py) uses radius,
angle and a mixed direction at 10⁻⁵ and 5 × 10⁻⁶. It checks
forward velocities, position and normal pullbacks, fresh and
frozen differences and adjoint consistency. Keep the 10⁻⁶
error and 10⁻⁷ replay limits. Count a pair only with stable
indexing, correct signatures and valid meshes on both sides.

| Out of 246 pairs | [Before](cap-motion/before/motion.json.gz) | [After](cap-motion/after/motion.json.gz) |
| --- | ---: | ---: |
| Pass | 128 | 176 |
| Excessive error | 48 | 0 |
| Changed indices | 10 | 10 |
| Changed topology | 48 | 48 |
| Base derivative refused | 12 | 12 |

All former passes remain. Peak measured error fell from
0.20625 to 1.69 × 10⁻⁹. The number passing all six pairs rose
from 16 to 25. Only four programs pass the combined check.
Rotation should leave volume invariant, yet 31 of 39 measurable
meshes exceed 10⁻⁷ mm³/degree with peak 0.0010141.
The change in the volume slopes between builds is below
2 × 10⁻¹⁵. The angular velocity correction concerns points on
straight stock edges. It leaves the mesh volume problem open.

All 82 [STEP imports](cap-motion/after/disk.json.gz) retain
the expected trims, volume and centroid against closed form
and independent OCCT construction. Worst relative volume
error is 4.45 × 10⁻¹⁶ or less. The 24 tilted cases still pass.
The [slot controls](cap-motion/checksPhase.log.gz) retain
85/160 pose pairs, 160/160 edited imports and all 41 radius
cases. Four of 40 very close edits still refuse replay.

At the [sampling threshold](cap-motion/after/threshold.json.gz),
36 of 84 edits still change the segment count. The
[clearance sweep](cap-motion/after/clearance.json.gz) still
refuses ten of 14 gradient requests. A positive gap as large
as 0.0001 mm can bring the plane of a separate stock wall
into the constraint set. Investigate that next, with true
tangency and crossing as controls.

## CPU cost and tests

The [cost study](cap-motion/costPhase.log.gz) uses 12 reversed
cuts, two parameters and one warmup per program. Each cell
reports median milliseconds over eight shuffled rounds
(96 samples). Replay uses the original parameters. Backward
includes the signed mesh volume calculation.

| Stage | Before | After | After repeat | Before repeat |
| --- | ---: | ---: | ---: | ---: |
| Capture | 8.257 | 8.051 | 8.191 | 8.110 |
| Replay | 7.490 | 7.295 | 7.453 | 7.554 |
| Backward | 1.354 | 1.318 | 1.344 | 1.363 |
| Process peak MiB | 707.9 | 707.7 | 706.2 | 707.7 |

All medians differ by less than 3% within a run. Backward
p95 rose from 1.97 to 2.74 ms then fell from 2.43 to
1.81 ms in the opposite order. On the independent slot
controls, median cut backward time rose 13% in the
[first run](cap-motion/timePhase.log.gz) and fell 11% in
the [repeat](cap-motion/repeatPhase.log.gz). Process peaks
include Torch, Python and CadQuery. Tail variability and
the order effects limit inferences about performance.

The [Rust suite](cap-motion/rustPhase.log.gz) passed 1,205 with
four ignored and the existing unreachable pattern warning.
The [OCCT void check](cap-motion/voidPhase.log.gz) passed
separately. [Python](cap-motion/suitePhase.log.gz) passed 673
with 18 skipped. The [optional build](cap-motion/joinedPhase.log.gz)
passed 24 joined tests. Five GPU checks remain unverified.

## Reproduction

Use `2e42c81d7` for the original build and `9d483aaeb` for
the new source, tests and drivers. See the [manifest](cap-motion/manifest.json)
for the binary hashes and versions. Some records predate
the source commit. Only whitespace changed in the native
file after compilation. The original build reuses the previous
[final records](half-disk.md#reproduction) except for the new
edge study and timings.

Follow the [previous commands](half-disk.md#reproduction)
with `t=target/round101` and stages `before` and `after`.
Run both extra tilt and threshold checks on each stage.
Use the same default, optional and OCCT test commands.
Unpack the diagnostics from this archive and run with the
corresponding release extension active, two Rayon threads,
one OpenMP thread and one OpenBLAS thread.

```bash
d=docs/results/cap-motion
mkdir -p "$t" "$t/repeat/$stage"
for file in outer.py cost.py details.py trace.sh trace.rs
do
    gzip -cd "$d/$file.gz" > "$t/$file"
done
u="$t/$stage"
PYTHONPATH=scripts:tests python "$t/outer.py" "$u/outer.json"
bash "$t/trace.sh" "$t"
PYTHONPATH=scripts python "$t/cost.py" --run "$u/cost.json"
```

Repeat cost in reverse order with `u="$t/repeat/$stage"`.
Use the [new validator](../../scripts/validate_cap_motion.py)
for this comparison. To check archived data run the following
with `root=docs/results/cap-motion` or use `root="$t"` for
a fresh run.

```bash
python scripts/validate_cap_motion.py "$root"
PYTHONPATH=scripts python "$t/details.py" "$root"
PYTHONPATH=scripts python "$t/cost.py" "$root"
```
