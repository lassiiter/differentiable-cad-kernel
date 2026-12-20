# Native wall derivatives for mixed line and arc sketches

All 16 development programs now compute surface derivatives without
local probes. The [previous implementation](slot-incidence.md)
needed two local probe steps per program, each rebuilding both
sides of one dimension edit. The [motion measurements](arc-seeding/after/pose.json.gz)
are unchanged. Of 160 four-variable derivative pairs, 75 pass.
This is progress on how the derivatives are calculated. Angular
correspondence and stable triangulation remain open.

## Scope

The [wall calculation](../../crates/solidgrad-core/src/seed/extrude/arc.rs)
uses the same forward-mode dual numbers as the polygon path.
For a center C and point P on a circular arc, the radius rate is
the projection of P′ − C′ onto the outward radial unit vector.
Check the rate at both endpoints. For a line from A to B and
extrusion vector D, differentiate the normalized cross product of
B − A with D. Translate the top plane by the full D. These
derivatives describe the supporting surfaces. A trim point can
still slide along one of them.

Require a single mixed loop, structurally shared endpoint expressions,
orthogonal stationary sketch axes, a normal extrusion and fixed
radial directions to first order in the active parameter. Origin,
center, radius and signed depth can move. Check both traversal
orders against the wall loop corners, support frames and face
orientations, accepting only a unique match. Negative depth and
winding reversal each flip the expected arc handedness. Preserve
the numerical path for unverified correspondence, changing arc
directions, oblique panels and curved holes. The [tests](../../tests/test_arc_seeding.py)
cover protruding and recessed semicircles with both windings
and both depth signs, plus two fallback paths.

## Measurements

Follow the [predeclared geometry and derivative gates](../kernel-targets.md#native-motion-of-line-and-arc-extrusions).
The [audit](arc-seeding/time98.log.gz) compares all saved nominal
motion records except seed counters and the overall success flag.
Mesh diagnostics, replay differences, derivative errors, junction
velocities, and the observed layout changes agree wherever recorded.

| Gate | Before | After |
| --- | ---: | ---: |
| Programs with no numerical seeds | 0/16 | 16/16 |
| Two-variable pairs, tool and cut | 4/48 and 48/48 | 4/48 and 48/48 |
| Four-variable pairs, tool and cut | 19/80 and 56/80 | 19/80 and 56/80 |
| Two-variable programs passing all probe checks including native seeds | 0/16 | 8/16 |
| Four-variable programs passing all probe checks including native seeds | 0/16 | 1/16 |
| Junction comparisons, four rates at each of eight corners | 512/512 | 512/512 |
| Original and finer radius sweeps | 41/41 and 42/42 | 41/41 and 42/42 |
| Very near a sampling transition | 36/40 | 36/40 |

The same four cases refuse changes of topology. Two-variable
velocity and pullback errors peak at 4.62 × 10⁻¹⁰ where evaluated.
The four-variable maximum is 0.03491. There are 100 tool and 32 cut
layout changes in 320 signed four-variable edits. A changed layout
precludes a full fresh comparison. No reserved cases were opened.

A [diagnostic](arc-seeding/phase98.log.gz) compares the nearest
sample on each end to rigid rotation about the slot center.
For standalone case 4 and through cut 14 the shared point between
the two quarter arcs is present at both ends. Its computed velocity
is missing 0.0174533 mm/degree, exactly the tangential speed at
1 mm radius to the precision shown. Frozen differences follow
rigid motion there. The unsplit tool in case 0 agrees throughout.
Case 12 has a half-speed frozen discrepancy on the right. Some
unsplit through-cut points are only nearby samples on a separate
angular grid. Do not impose rigid motion on all Boolean samples.
To repeat, decompress [the probe](arc-seeding/phase.py.gz) and run
it with `PYTHONPATH=scripts` on the new extension.

### Edited solids

For each four-variable program, evaluate at nominal dimensions and
independent ±2% radius and span edits. The [80 records](arc-seeding/after/edits.json.gz)
contain an independent CadQuery slot, a direct STEP round trip
and a retained-handle round trip. The [baseline](arc-seeding/before/edits.json.gz)
has the same mesh metrics, shape rates and STEP results. All
160 imports per revision give one valid solid with the expected
plane and cylinder counts. Each end has the expected center line,
radius, wall height and area, with total angular span π. Peak
relative volume error against closed form and OCCT is 1.45 × 10⁻¹⁵.
The maximum centroid error is below 9 × 10⁻¹⁵ mm. The closed,
oriented meshes have maximum relative volume and nonzero shape
slope errors of 0.100% and 0.148% respectively.

The exact volume is independent of pose. Shift passes all 80
checks. Rotation fails the absolute 10⁻⁷ gate in 14 of 80 cases,
all rotated cuts. The largest absolute angular slope is
0.000338 mm³/degree. Two nominal failures expand to fourteen
when testing edited dimensions. Keep both this discretization
error and the wrong motion of split-arc samples visible separately.

## Cost and tests

The [first run](arc-seeding/time98.log.gz) and [reverse run](arc-seeding/repeat98.log.gz)
use the two-variable screen and eight measured repetitions per
program in shuffled order after a warmup. Medians in milliseconds
use 64 measurements per cell. Logs include p95 and maxima.

| Model | Call | Before | After | After repeat | Before repeat |
| --- | --- | ---: | ---: | ---: | ---: |
| Tool | capture | 0.684 | 0.688 | 0.694 | 0.654 |
| Tool | replay | 0.165 | 0.160 | 0.160 | 0.162 |
| Tool | backward | 0.882 | 0.668 | 0.672 | 0.863 |
| Cut | capture | 11.549 | 10.752 | 10.822 | 10.609 |
| Cut | replay | 10.897 | 9.902 | 10.048 | 10.507 |
| Cut | backward | 1.690 | 1.255 | 1.293 | 1.474 |

Process peak RSS in column order was 700.8, 700.3, 700.7
and 698.1 MiB, including Python, Torch and CadQuery. Median
backward time fell 22–24% for the standalone tool and 12–26%
for cuts. Tool capture rose 0.5–6.1%. Cut capture moved in
opposite directions between runs. These CPU measurements
describe only the two-parameter workload on this host.

[Rust](arc-seeding/rust98.log.gz) passed 1,203 with four ignored.
The separate [OCCT fixture check](arc-seeding/void98.log.gz)
passed all six solids. [Python](arc-seeding/suite98.log.gz)
passed 660 with 18 skipped, including five CUDA checks.
The [optional build](arc-seeding/joined98.log.gz) passed 24
joined-bore tests. The existing unreachable pattern warning in
`seam_conformity.rs` remains.

## Reproduction

The [manifest](arc-seeding/manifest.json) records revisions, hashes,
toolchain and thread limits. Compare native sources `8bf120005`
and `e4c9689ce` with drivers at `ec29c2aa4`. Some measurements
precede the source commits. Identify the binary by hash. The
baseline reuses the [previous final records](slot-incidence/manifest.json)
except for the new edits and timings. Run in the activated CPU
environment at each source with its own build directory, sharing
the two output folders. Use `before` and `after` respectively.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/round98
stage=after
u=$t/$stage
mkdir -p "$u" "$t/repeat/$stage"
export CARGO_TARGET_DIR="$PWD/$t/native-$stage"
maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
python scripts/localize_slot_velocity.py "$u/sweep.json" --sweep
python scripts/localize_slot_velocity.py "$u/local.json"
python scripts/probe_obround_slots.py "$u/slot.json"
python scripts/probe_obround_slots.py "$u/smotion.json" --motion
python scripts/probe_slot_pose.py "$u/pose.json"
for run in near micro edited time
do
    python scripts/validate_slot_incidence.py "$u" --run "$run"
done
python scripts/validate_arc_seeding.py "$u" --collect
```

Repeat the time command in reverse build order with output
`"$t/repeat/$stage"`. Run `python scripts/validate_arc_seeding.py "$t"`
to compare both folders or substitute `docs/results/arc-seeding`
to verify the archive. The before/after equality check is specific
to this change. Use the original acceptance gates for future motion
fixes. On the new source run the following checks.

```bash
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
