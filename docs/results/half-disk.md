# Preserving diameter endpoints on a half-disk cut

All 82 STEP imports meet the volume, centroid and trim checks,
up from 44. Motion comparisons improved from 44 to 128 of 246
pairs. The [slot measurements](arc-phase.md) were unchanged.
Rotation, near-contact gradients and mesh indexing remain open.
These are development cases. The [reserved slot cohort](../kernel-targets.md#native-motion-of-line-and-arc-extrusions)
has not been opened.

## Why the endpoints moved

A plane cuts the supporting cylinder on the diameter of the
half-disk. The wall has an exact corner at radius 1.7 mm. A
subdivision on the cap intersects an inscribed chord at radius
1.69907938 mm. [Both points touch paired edges](arc-phase/endpoints/log.gz).
One pair joins separate walls. The other joins pieces of the
same cap. Coarse boundary repair could keep the chord point.
The error exceeded the curve reconstruction tolerance, so STEP
contained line segments on a nominal cylinder.

The [repair](../../crates/vcad-kernel-booleans/src/repair.rs)
still uses the original clusters and 0.0015 mm tolerance.
Only consider two vertices joined by an unpaired half-edge in
a two-point cluster. Prefer a vertex with a reciprocal edge
between different support indices over one with only a
same-support subdivision. Retain the old preference for a paired
endpoint over an unpaired sample. Leave other ties, larger
clusters and unrelated boundaries alone. This rule relies on
support identity in the sewn solid. Separate indices can still
represent coincident geometry. It does not solve the general
problem of choosing weld tolerances for thin features.

The [native test](../../crates/vcad-kernel/tests/half_disk.rs)
checks that each point on either cylinder is on the expected
radius and all four diameter endpoints are present. It
[failed before](half-disk/base100.log.gz). The
[first version](half-disk/trial.patch.gz) restored all
[three native cuts](half-disk/native100.log.gz). The final
version limits support checks to weld candidates, handles
missing topology links and adds a tie-breaking test.

## Geometry

The [driver](../../scripts/probe_half_disk.py) uses the original
split angles 39°, 90° and 123° at radius 1.7 mm. Check the
standalone extrusions at depths ±5 mm, then cut through a
12 × 10 × 10 mm block. The expanded cases use both windings,
radii 0.85 and 2.15 mm, split angles 48° and 119°, rotations
−37°, 17° and 52°, and center (6.35, 4.73) mm. An additional
eight cuts leave 0.12, 0.002, 0.0005 or 0.00005 mm beside
the stock wall. These include both windings.

Compare each direct and retained STEP export against an independent
CadQuery half-disk and closed form. The section has area πr²/2
and centroid offset 4r/(3π) from the diameter. Subtract the first
moment of the opening from that of the stock. Require one valid
solid, relative volume error below 10⁻⁶, centroid error below
10⁻⁵ mm and two cylindrical walls spanning π in total. Check
each axis, radius, sweep, area and both circular cap boundaries.

| Passing imports | [Before](half-disk/before/disk.json.gz) | [Trial](half-disk/trial/disk.json.gz) | [Final](half-disk/after/disk.json.gz) |
| --- | ---: | ---: | ---: |
| Original | 12/18 | 18/18 | 18/18 |
| Other radii and poses | 24/48 | 48/48 | 48/48 |
| Close to stock | 8/16 | 16/16 | 16/16 |

All imports were valid even before the change. Peak relative
volume error fell from 1.31 × 10⁻⁵ to 4.45 × 10⁻¹⁶. Peak centroid
error fell from 4.64 × 10⁻⁵ to 2.94 × 10⁻¹² mm. The largest
distance from an exact diameter endpoint to the mesh fell from
0.000974 to less than 1.5 × 10⁻¹⁴ mm. All 41 meshes are closed,
oriented and within 1% of the exact volume. None used numerical
seeding. For the 39 programs with evaluated derivatives, maximum
endpoint velocity error fell from 0.00110 to 8.44 × 10⁻¹⁵.
Relative radius slope errors stayed below 0.173%. The mesh
volume derivative with respect to angle exceeds 10⁻⁷ in 31 of
39 cases, down from 32. Its maximum magnitude is 0.001015
mm³/degree. Exact volume is independent of rotation.

## Motion study

Compare [before](half-disk/before/motion.json.gz) and
[after](half-disk/after/motion.json.gz) for radius, angle and
the mixed direction (0.3, −0.7), using central differences at
10⁻⁵ and 5 × 10⁻⁶. The [common probe](../../scripts/probe_bore_finish.py)
checks velocity, position and normal derivatives against fresh
and frozen differences and tests the adjoint. Keep the 10⁻⁶
error threshold and 10⁻⁷ replay threshold. Changed indexing
prevents a full fresh comparison. Count a pair as failed when either sign cannot be evaluated.

| Motion pairs | Before | Final |
| --- | ---: | ---: |
| Original | 26/54 | 44/54 |
| Other radii and poses | 12/144 | 60/144 |
| Close to stock | 6/48 | 24/48 |
| Total | 44/246 | 128/246 |

No previous pass was lost. Of the remaining 118 pairs, 12
belong to two programs that refuse differentiation, 48 encounter
a topology change, 10 change indices and 48 exceed the derivative
limit on stable layouts. Only four programs pass the entire
script including the zero pose slope requirement.

All 48 excessive errors occur with reversed winding. The
[local comparison](half-disk/local100.log.gz) shows four stock
vertices in case 9 at x = 0 and x = 12. Each lies on the
extension of the tool diameter, far outside the opening.
Frozen replay moves them as the angle changes. The computed
velocity is zero. Case 11 has the same dimensions and the
opposite winding, four fewer vertices and no such failure.
A [closed-form check](half-disk/boundary100.log.gz) of cases
9–38 finds four such discrepancies per reversed sketch and
none with the other winding. At fixed stock x, the y rate per
radian is (x − cx)/cos²θ. At fixed y, the x rate is
−(y − cy)/sin²θ. All 60 frozen differences agree to within
10⁻⁶ mm/degree after conversion. A first diagnostic considered
only the left and right stock walls. At 52° the line meets
the other pair of walls, so the check covers both formulas.
The peak measured error of 0.20625 is in case 38. Preserve
both windings when fixing correspondence on the subdivision.

All 48 topology changes occur on radius and mixed probes at
radius 2.15 mm. The [canonical sampler](../../crates/vcad-kernel-tessellate/src/canonical_arc.rs)
uses a 0.001 mm sag limit. The transition from 103 to 104
segments is at 0.001 / (1 − cos(π / 103)) ≈ 2.149999549 mm.
A [supplementary sweep](half-disk/after/threshold.json.gz)
checks seven radii on each of the 12 programs. All 36 below
that threshold change signature and layout and refuse replay.
All 48 at or above the original count keep both and replay
within 10⁻⁷. The solid's analytic features can remain the
same across this discrete change. Keep the original probe
steps and denominators.

### Small clearances

A separate [seven-gap diagnostic](half-disk/after/clearance.json.gz)
runs both windings. These overlap the main study and are not
added to its totals. At 0.0005 and 0.00015 mm the radius
gradient runs. At each gap from 0.0001 down to 0.00001 mm
it refuses an inconsistent implicit system on both
[builds](half-disk/before/clearance.json.gz).
The [native trace](half-disk/incidence100.log.gz) finds the
correct wall separation. Geometric incidence admits the
nonadjacent x = 12 stock plane near the cylinder when the
plane residual drops below the 0.0001 mm threshold. At
nominal 0.0001 the measured residual is just below it.
This conflicts with the radial motion. Resolve membership
using verified trim or topology information before changing
the tolerance.

### Earlier cases

All [24 tilted tests](half-disk/tilt100.log.gz) and the nine shared-edge rotation tests pass.
The [comparison](half-disk/audit100.log.gz) checks equality
of the old slot measurements, excluding a separately integrated
OCCT reference on the edits. The two-variable score remains
52/96 and the four-variable score 85/160. All 160 STEP imports
pass, 13 of 80 angular mesh slopes fail and all 16 programs
retain native seeding. All 41 original and 42 finer radius
cases pass. The same four of 40 near-transition cases refuse
a topology change.

## Cost and tests

The [first run](half-disk/time100.log.gz) and [reverse run](half-disk/repeat100.log.gz)
use the two-variable screen and eight measured repetitions per
program in shuffled order after a warmup. Medians in milliseconds
use 64 measurements per cell. Logs include p95 and maxima.

| Model | Call | Before | After | After repeat | Before repeat |
| --- | --- | ---: | ---: | ---: | ---: |
| Tool | capture | 0.732 | 0.681 | 0.674 | 0.682 |
| Tool | replay | 0.165 | 0.158 | 0.160 | 0.161 |
| Tool | backward | 0.736 | 0.684 | 0.677 | 0.647 |
| Cut | capture | 11.131 | 10.871 | 10.841 | 10.616 |
| Cut | replay | 10.538 | 10.289 | 10.503 | 10.183 |
| Cut | backward | 1.555 | 1.389 | 1.350 | 1.287 |

Process peak RSS in column order was 700.1, 698.9, 697.8
and 698.8 MiB, including Python, Torch and CadQuery. Cut
capture, replay and backward all changed direction when the
build order was reversed. Cut backward fell 10.7% in the first
run and rose 4.9% in the repeat. The first run includes a
65.2 ms backward outlier on the new build. These measurements
do not show a consistent speed change for cuts.

[Rust](half-disk/rust101.log.gz) passed 1,205 with four ignored.
The separate [OCCT fixture check](half-disk/void101.log.gz)
passed all six solids. [Python](half-disk/suite101.log.gz)
passed 669 with 18 skipped, including five CUDA checks.
The [optional build](half-disk/joined101.log.gz) passed 24
joined-bore tests. The existing unreachable pattern warning in
`seam_conformity.rs` remains.

## Reproduction

See the [manifest](half-disk/manifest.json) for versions and
binary hashes. Use native source `3de91e9e1` for `before`,
the decompressed [patch](half-disk/trial.patch.gz) applied to
that revision for `trial`, and `18a4a1aeb` for `after`.
Use scripts at `9698908c1` and the new native test on all
three builds. Some measurements precede the source commits.
The final native file received a formatting-only change after
compilation. Identify each binary by hash.

Follow the [slot commands](arc-seeding.md#reproduction)
with `t=target/round100`, `stage` as above, and separate
build directories. Omit time measurements on the trial.
The archive reuses the previous final slot records as the
baseline except for timing. Add the following commands.

```bash
cargo test --release --locked -p vcad-kernel --test half_disk
python scripts/probe_arc_phase.py "$u/dshape.json"
python scripts/probe_half_disk.py "$u/disk.json"
if test "$stage" != trial
then
    python scripts/probe_half_disk.py "$u/motion.json" --motion
    gzip -cd docs/results/half-disk/clearance.py.gz > "$t/clearance.py"
    PYTHONPATH=scripts python "$t/clearance.py" "$u/clearance.json"
fi
```

Run the same full Rust, default Python, optional feature and OCCT
tests as in that study on the final source. For the diagnostics
decompress [local.py](half-disk/local.py.gz) and
[outer.py](half-disk/outer.py.gz) and run each with
`PYTHONPATH=scripts`. After default Rust release tests unpack
[trace.sh](half-disk/trace.sh.gz) and the
[trace source](half-disk/incidence/trace.rs.gz) as
`"$t/trace.sh"` and `"$t/incidence/trace.rs"`, then run
`bash "$t/trace.sh" "$t/incidence"`. Repeat timing in reverse
order using `"$t/repeat/$stage"`. Use
`python scripts/validate_half_disk.py "$t"` for a fresh
comparison or supply `docs/results/half-disk` as the argument
to verify the archive.

For the auxiliary measurements unpack
[clearance.py](half-disk/clearance.py.gz) on both native builds,
and [threshold.py](half-disk/threshold.py.gz) and
[tilt.py](half-disk/tilt.py.gz) on the final build. Each runs
with `PYTHONPATH=scripts` and takes the respective output
`"$u/clearance.json"`, `"$u/threshold.json"` or `"$u/tilt.json"`.
Run [details.py](half-disk/details.py.gz) with the same Python
path and the study root as its argument to check those records.
