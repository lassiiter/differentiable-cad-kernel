# Several close pairs of bores on a shared roof

**Frozen capture rose from 46/112 to 112/112** on the original
arrays. All 32 additional captures passed as well. The independent
motion study exposed a separate problem on the flat base. Two
stocks changed a triangle diagonal under small edits. One more
changed the starting index of a triangle. This leaves
the [motion target](../kernel-targets.md#multiple-close-pairs-on-one-roof)
open.

## Why one grid line can have several drivers

The cylinder walls, STEP trims and ordinary meshes were already
available for these cases. The frozen roof grid rejected any
overlapping padded windows with more than three holes. Reusing
one moving line for several pairs would couple unrelated bores.
For example, moving the bottom left radius must move the nearby
divider without changing the one between the upper two tools.

At `56b7eb2b` the [window partition](../../crates/vcad-kernel-tessellate/src/opening/divider.rs)
accepts isolated pairs whose opposing rim intervals separate
along one coordinate and overlap along the other. Each pair
owns the union of its window spans along the divider. The two
windows meet at the line nearest the midpoint between facing
extrema. The grid shifts only within the owned interval. Reject
a third overlapping window, a span crossing another window or
an ambiguous driver. This is still a restricted grid construction.

The [roof triangulator](../../crates/vcad-kernel-tessellate/src/opening.rs)
can join facing rim stations directly across a thin web when
they remain ordered. It keeps the ends connected to the grid
and checks orientation. Each surviving moving sample gets its
motion from the two opposing stations of its own pair through
the existing frozen ring rule. This preserves native parameter
velocities and the pullback without introducing a numerical
probe, changing the Boolean predicate or moving the exact trims.
The study uses the current equal 384-station circular rims.

## Geometry and derivatives

The [protocol](../../scripts/validate_array_dividers.py) at
`1b6cd7ff` kept 20 four-bore placements, their 20 rotated
versions and 16 six-bore histories. Pair gaps include 0.00002,
0.01, 0.2 and 0.5 mm, plus 1 mm for four bores. The [additional
set](array-dividers/static-reserved.json) uses seed 285107,
independent divider shifts, unequal radii, shuffled order and
new height, lifts and pose. It ran after the candidate commit
and is now regression data.

| Measurement | [Before](array-dividers/before.json) | [Candidate](array-dividers/static.json) | Additional |
| --- | ---: | ---: | ---: |
| Programs | 56 | 56 | 16 |
| Native STEP imports, original and edited | 112/112 | 112/112 | 32/32 |
| Ordinary mesh checks | 112/112 | 112/112 | 32/32 |
| Frozen captures, 24 and 48 segments | 46/112 | 112/112 | 32/32 |
| Minimum ordinary corner cosine | 0.871 | 0.871 | 0.826 |
| Worst relative STEP volume error | 7.78e-15 | 7.78e-15 | 5.78e-15 |
| Worst centroid error in mm | 1.77e-12 | 1.77e-12 | 9.01e-13 |
| Maximum relative mesh volume error at 48 | partial | 6.35e-5 | 1.94e-5 |
| Maximum scaled volume gradient error at 48 | partial | 0.00114 | 0.00118 |

Errors are rounded up. The native probe tried both resolutions
even where Python stopped at the first unsupported capture.
Both ordinary mesh buffers matched and the shared vertex count
was 384 per bore plus four outer edges of n segments each.
Candidate captures passed before and after rounding positions
to f32. STEP reimport through OCCT checked one valid solid and
two faces with all inner wires, including after shrinking the
last tool radius by 0.01 mm. A disk moment integral supplied the
mass reference. Complex-step differentiation of the integral
checked the volume gradient. Both pose components stayed below
7e-14 in absolute value on the candidate at 48 segments.

The [original](array-dividers/controls.json) and [additional](array-dividers/controls-reserved.json)
negative controls enlarge the later radius of each pair by
the gap plus 0.001 mm. All 176 attempts refused at the expected
Boolean node on both STEP export and capture.

### Local edits

Each resolution tests the first, middle and last applied tools
in all three parameters, one lift, both angles and the remaining
radii and center components across each gap. With two step sizes
(5e-6 and 1e-6 mm or degrees) there are 28 central probes for
four bores and 36 for six. The checker pairs fresh and frozen
derivatives only where both endpoints retain the layout.
It checks forward velocities, their adjoint relation and separate
random projections of positions and split normals.

| Study | Accepted signed edits | Central probes passing | Median / worst absolute discrepancy on comparable probes |
| --- | ---: | ---: | ---: |
| Original | 6,784/6,784 | 3,392/3,392 | 9.95e-10 / 5.22e-9 |
| [Additional](array-dividers/motion-reserved.json) | 2,272/2,304 | 1,120/1,152 | 1.90e-9 / 4.59e-9 |

Each discrepancy is the maximum over seven derivative comparisons.
All 9,088 fresh and replayed endpoints retained the B-rep
signature and passed the directed-edge and orientation checks.
The largest absolute position discrepancy was below 7.11e-15 mm
and the largest normal discrepancy below 5.92e-15. There were
no numerical seeding steps. Layout changes account for all 32
failures. All central differences involving those failures remain
unscored and in the denominator. Original shards are
[0](array-dividers/motion-0.json), [1](array-dividers/motion-1.json)
and [2](array-dividers/motion-2.json).

### Why the base switched

[Triangle diagnostics](array-dividers/switches.json) retain the
vertices and both triangulations for every changed endpoint.
Two slots changed on each of 30 edits. On stock 3 the old
diagonal passed near a rim. A +5e-6 mm X edit on tool 4
reduced the minimum altitude from 7.465e-6 to 7.448e-6 mm.
The scale-relative guard is 4 × f32 epsilon × √244 mm, about
7.44843e-6 mm. The replacement cleared 1.63e-4 mm.
On stock 6, the long diagonal ran to a stock corner. For a
+5e-6 mm X edit on tool 2 the candidate diagonal's altitude
increased from 6.97e-6 to 1.08e-5 mm, so the repair ceased
to apply despite the other diagonal clearing 0.007 mm. Both
configurations had positive area. Changing triangle indices
breaks direct correspondence even when the buffers agree.

On stock 15 a +5e-6 mm radius edit on tool 3 cyclically shifted
one base triangle from (2134, 441, 440) to (441, 440, 2134) at
both resolutions. The oriented triangle is identical. The strict
layout test still fails. Both edits count against the gate.

## Cost and regressions

Five warm calls per operation, median milliseconds on the
four-vCPU CPU workspace. The six tools use a shuffled order
on a shifted stock. The timing process shared
the host with other validation. The same 0.5 mm stock saw slower
24-segment capture and faster 48-segment capture. The measurements
are too variable to support a speed claim. The last two rows
time a previously unavailable close capture. Peak process RSS
was 691 to 698 MiB including Python, PyTorch and CadQuery.

| Gap and build | n | STEP | Capture | Replay | Normals | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [0.5 before](array-dividers/cost-before.json) | 24 | 33.0 | 85.3 | 16.0 | 49.5 | 56.6 | 149.8 |
| 0.5 before | 48 | 23.8 | 121.7 | 14.8 | 37.6 | 41.2 | 169.4 |
| [0.5 after](array-dividers/cost.json) | 24 | 42.3 | 114.9 | 15.8 | 49.2 | 38.9 | 138.6 |
| 0.5 after | 48 | 23.4 | 93.7 | 19.4 | 56.0 | 43.3 | 131.2 |
| [0.00002 after](array-dividers/cost-close.json) | 24 | 23.1 | 89.4 | 14.7 | 49.4 | 36.4 | 128.5 |
| 0.00002 after | 48 | 22.3 | 139.6 | 12.8 | 57.1 | 42.6 | 142.4 |

The timing revision identifies the harness checkout. The
extension hash identifies the measured kernel. See
[build hashes and suites](array-dividers/suites.json).
All four new tests failed on the old extension and passed
after the repair. The release suites passed 1,157 Rust tests
with four ignored and 270 Python tests with five CUDA and
nvdiffrast skips. The [earlier controls](array-dividers/prior.json)
and [web and order studies](array-dividers/web.json) reproduced
33 reports after accounting for build metadata and timings.
These include well-spaced array static and native results and
rejection controls. The complete well-spaced array motion study
was last run in the [spacing repair](array-spacing.md).

## Reproduction

Use the CPU setup and a fresh output directory. Build `adc8d927`
separately following the [archive procedure](bore-arrays.md).
Set `old` to its directory containing `pkg` and `src`.
Use `56b7eb2b` for the candidate kernel and the checkpoint
scripts for inspection. The baseline and reserved motion
runs exit 1. Keep their JSON. Each motion shard resumes
by checking its build header and the exact case prefix.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=target/review-dividers
mkdir -p "$d"
PYTHONPATH="$old/pkg" python scripts/validate_array_dividers.py "$d/before.json" --binary "$old/src/target/release/examples/inspect_square_pair" || test $? = 1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair
for s in "" reserved; do
    for mode in static controls; do
        python scripts/validate_array_dividers.py "$d/$mode${s:+-$s}.json" --mode "$mode" ${s:+"--$s"}
    done
done
for j in 0 1 2; do
    python scripts/validate_array_dividers.py "$d/motion-$j.json" --mode motion --shard "$j" 3
done
python scripts/validate_array_dividers.py "$d/motion-reserved.json" --mode motion --reserved || test $? = 1
python scripts/inspect_array_diagonals.py "$d/motion-reserved.json" "$d/switches.json"
for group in stagger web orders guards arrays; do
    bash scripts/recheck_array_dividers.sh "$d/recheck" "$group"
done
python scripts/record_divider_rechecks.py "$d/recheck" "$d"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
PYTHONPATH="$old/pkg" python scripts/profile_array_dividers.py "$d/cost-before.json"
python scripts/profile_array_dividers.py "$d/cost.json"
python scripts/profile_array_dividers.py "$d/cost-close.json" --close
```

Audit the archived measurements and comparison hashes with
`python scripts/check_array_dividers.py docs/results/array-dividers`.
This command checks the recorded misses as well as successes.
The [raw data](array-dividers/) includes the release suite summary.
