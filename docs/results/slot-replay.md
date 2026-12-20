# Slot rotation and tangent sketch openings

Round 127 resolves all 12 previously measured derivative errors
on the [four-variable slot screen](slot-replay/after/pose.json.gz)
and all 13 spurious rotation slopes on the [80 nominal and edited
solids](slot-replay/after/edits.json.gz). **The full score remains
85/160.** All 75 remaining pairs change cap triangles on at least
one side. The [target matrix](../kernel-targets.md#rigid-motion-of-obround-slots)
still counts each as a failure. Seed 973417 remains sealed.

## Why rotation failed

On [case 12](depth-slopes.md#regression-checks-and-priorities),
the shared arc tip at (14, 7.5, 0) mm should move 4π/180 mm per
degree along y. The [original B-rep trace](slot-replay/trace.log.gz)
shows y increasing by 0.000000523599 mm on a positive 10⁻⁵
degree edit and decreasing by 0.000000698132 mm on the opposite
edit. The first displacement follows the center of the cylinder.
The second follows the rotating endpoint. Both surfaces were
present, but a world-aligned sample and a material junction
coincided at capture. A centered difference averaged their rates.

The [new Boolean construction](../../crates/solidgrad-booleans/src/arc_opening/tangent.rs)
uses the original sketch stations as the through-cut rails.
It checks an intact extrusion, a rectangular stock, perpendicular
caps, full penetration and clearance of all supporting disks and
straight sides from lateral stock planes. The lower wire must
close, each wall must match its other rail and adjacent outward
normals must agree. Positive circular sweeps turning through a
total 2π with straight segments certify a convex tangent profile.
Require at least two straight runs. Each stock cap takes a reversed
copy of the cutter boundary. Both ends of each generator keep
their support and phase. The [paired rail builder](../../crates/solidgrad-booleans/src/arc_opening.rs)
is shared with the earlier one-chord construction. Other inputs
continue through the existing paths.

This removes a choice between competing samples at a junction.
The first candidate already passes the native motion checks.
On handles created with `retain_for_grad=False`, the existing
[numerical seed synthesis](../../crates/solidgrad-core/src/diff.rs)
fits an infinite cylinder and drops its axial spin. The first
candidate gave the wrong speed at 184 samples on each affected
split profile, up from four on several cuts. The final change
[recovers the angular speed](../../crates/solidgrad-core/src/seed/extrude.rs)
at a marked sketch seam using the same two probes. For axis a
and reference direction u, it measures (a × u) · (u₊ − u₋)/(2h).
The wall ID, surface, orientation, interval count and frame
directions must remain compatible. This fallback still uses
finite differences. The gradient-enabled slot programs use
native seeds throughout.

## Measurements

Both directions of rotation were checked at 10⁻⁵ and 5 × 10⁻⁶
degrees on each of 16 nominal programs. A one-sided miss means
at least one vertex velocity differs by more than 10⁻⁶ mm per
degree from the signed frozen displacement divided by the step.

| Check | Before | Final |
| --- | ---: | ---: |
| [Native one-sided passes](slot-replay/after/index.json.gz) | 58/64 | 64/64 |
| [Numerical fallback passes](slot-replay/after/detached.json.gz) | 30/64 | 64/64 |
| Nominal and edited rotation slopes below 10⁻⁷ mm³ per degree | 67/80 | 80/80 |
| Full four-variable comparisons | 85/160 | 85/160 |
| Full two-variable comparisons | 52/96 | 52/96 |
| Radius checks on the fine angular band | 36/40 | 40/40 |
| Rounded rectangle comparisons | 188/240 | 204/240 |

All 14 [previous endpoint errors](slot-replay/before/angular.json.gz)
are resolved. Maximum one-sided velocity error fell from 0.03491
to below 8.3 × 10⁻⁹ in both modes. The [intermediate fallback](slot-replay/first/detached.json.gz)
passed only 32/64. The full four-variable screen checks radius,
span, rotation, shift and one mixed edit, two step sizes and both
signs. All available position, split normal, speed and adjoint
errors are below 5.4 × 10⁻¹⁰ with native seeds. The earlier 41
angles, 32 local probes and 42 nearby cases pass. The four
previous topology refusals on the 40 finer cases now succeed.
The 24 tilt checks pass too.

All 160 direct and retained STEP imports of the edited slots
gave a valid solid with the correct plane and cylinder counts,
radii, heights and end sweeps. Worst relative volume error was
below 1.5 × 10⁻¹⁵. Maximum angular mesh slope fell from
0.0003375 to below 1.1 × 10⁻¹⁴ mm³ per degree. Shape gradients
remained within 0.148% of closed form. Both constructions keep
all prior passing derivative pairs.

### Other tangent profiles

The [rounded rectangle screen](slot-replay/after/rectangle.json.gz)
uses two radii, two spans and six angles with alternating offsets.
The reference is the area of a length-by-two rectangle expanded
by a disk, multiplied by the stock thickness. Check rotation and
shift separately from expansion and span. The maximum shape-rate
error rose from 0.0502% to 0.0680%, within the 1% target. Maximum
rotation bias fell from 0.001659 to below 9 × 10⁻¹⁵ mm³ per degree.
Previously, 26 signed edits with a changed triangle layout also
lost position correspondence. All 480 signed edits now agree
within 10⁻⁷ for positions and normals. Thirty-six pairs still
change layout. Of 192 cylindrical walls in 48 STEP imports,
16 previously missed the 10⁻⁷ radian sweep tolerance. All now
pass with a maximum error below 1.9 × 10⁻¹⁴ radians.

### Near the stock wall

The [clearance study](slot-replay/after/clearance.json.gz) puts
the slot 0.5, 0.8, 1.2 or 1.5 × 10⁻⁶ mm from the side, with
two radii and both splits. Both builds reimport all 32 exports
as one valid solid within 10⁻⁶ relative volume. All 16 edits
crossing the 10⁻⁶ mm boundary require a new capture. Among the
32 smaller edits, 11 change fresh indexing. At the two smallest
gaps all eight gradient requests still fail with an inconsistent
implicit vertex system. The [first collection](slot-replay/after/limits_tangent.json.gz)
stopped within each failed case. The second records the gradient
error and continues through export and editing.

The [rotation and radius tests](../../tests/test_slot_incidence.py)
and [rotated block checks](../../crates/solidgrad/tests/tangent_opening.rs)
exercise the new paths. All 900 [previous volume comparisons](depth-slopes.md)
and 96 sampling transitions reproduce their measured records.

## Remaining cap changes

On the 320 signed edits in the slot screen, 100 tool and 32 cut
meshes change connectivity. Comparing oriented triangle sets up to
cyclic permutation, every removed triangle lies on a cap.
Corresponding positions agree with frozen replay to within
4 × 10⁻¹⁵ mm. This isolates the next problem. The 59 tool pairs
need stable triangulation of a convex loop. The 16 cut pairs
need stable triangulation of a rectangular cap with one moving
hole. Do not count unordered agreement as a passing fresh pair.

## Cost and regression tests

The [paired run](slot-replay/paired.py.gz) and [repeat](slot-replay/repeat.py.gz)
use separate processes for each build, alternating which runs first,
with the order reversed in the second run. Seeds 127313 and 127314
shuffle the 16 nominal models. Discard one warmup per model and
retain 16 repetitions, giving 128 measurements per group per build.
Both runs use the four-variable programs and a volume pullback.
Times below are medians in milliseconds. The [validation log](slot-replay/verified.log.gz)
includes p95 values and medians of the paired ratios.

| Call | Before | After | Repeat before | Repeat after |
| --- | ---: | ---: | ---: | ---: |
| Cut capture | 12.456 | 1.076 | 11.016 | 0.942 |
| Cut replay | 11.448 | 0.227 | 10.643 | 0.212 |
| Cut backward | 1.626 | 0.959 | 1.466 | 0.867 |
| Tool capture | 0.816 | 0.844 | 0.754 | 0.757 |
| Tool replay | 0.172 | 0.173 | 0.169 | 0.166 |
| Tool backward | 0.825 | 0.865 | 0.743 | 0.773 |

The cut avoids general intersection and sewing on every build.
The paired construction also uses fewer rim vertices. Capture
took about 8.6% of baseline time and replay about 2% in both runs.
Median paired backward ratios were 0.616 and 0.604. Tool capture
and backward medians rose slightly. Process peak RSS including
Torch and CadQuery was 693–698 MiB. These figures apply only to
the measured through cuts on this CPU. The per-build timing
records collected alongside other jobs are excluded from this
comparison.

[Rust](slot-replay/rustFinal.log.gz) passed 1,226 tests with
four ignored. The existing warning in `seam_conformity.rs`
remains. [Python](slot-replay/suiteFinal.log.gz) passed 911 with
18 skipped. The [optional joined build](slot-replay/joinedFinal.log.gz)
passed 25. The [first check](slot-replay/precheck.log.gz) ran
before tilt collection finished. All 24 cases pass in the final
validation. GPU checks and parity on an independent benchmark
remain open.

## Reproduction

The [manifest](slot-replay/manifest.json) identifies the builds
and archived inputs. Some source commits followed the builds.
Use the extension hashes to identify the binaries. Verify the
published measurements from the documentation revision with

```bash
PYTHONPATH=tests python scripts/validate_tangent_openings.py docs/results/slot-replay
```

Use drivers from `fca5d1230` and the archived scripts. In
separate activated worktrees, build `60660440a` for `before`,
`39f19d50f` for `first` and `8c8890e2c` for `after` with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` tree with its compiled extension
to the corresponding directory below. Run from the repository
root. Use the previous revision's release libraries for the
optional [B-rep trace](slot-replay/trace.rs.gz) with
`bash "$t/trace.sh" "$t"` after unpacking.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review127
mkdir -p "$t"/{before,first,after,depth}
for f in docs/results/slot-replay/*.{py,rs,sh}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
for f in docs/results/depth-slopes/*.py.gz; do
    gzip -dc "$f" > "$t/depth/$(basename "$f" .gz)"
done
# Populate the three extension directories as described above.
for k in before first after; do
    u="$t/$k"
    export PYTHONPATH="$u:tests:scripts"
    python "$t/angular.py" "$u/angular.json"
    python scripts/probe_slot_pose.py "$u/pose.json"
    python scripts/validate_arc_seeding.py "$u" --collect
    python scripts/localize_slot_velocity.py "$u/sweep.json" --sweep
    python scripts/localize_slot_velocity.py "$u/local.json"
    python scripts/probe_obround_slots.py "$u/slot.json"
    python scripts/probe_obround_slots.py "$u/smotion.json" --motion
    for run in near micro edited time; do
        python scripts/validate_slot_incidence.py "$u" --run "$run"
    done
    python "$t/tilt.py" "$u/tilt.json"
    python scripts/probe_tangent_openings.py "$u"
    if test "$k" != first; then
        for key in limits_tangent clearance; do
            python "$t/$key.py" "$u/$key.json"
        done
    fi
    if test "$k" != before; then
        for key in depth chord_end geometry_deep bands limits; do
            python "$t/depth/$key.py" "$u/$key.json"
        done
    fi
done
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
python "$t/repeat.py" "$t"
PYTHONPATH=tests python scripts/validate_tangent_openings.py "$t"
```
