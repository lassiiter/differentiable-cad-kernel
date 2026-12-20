# Stable planar cap indices for slots

Across the [development programs](../kernel-targets.md#planar-cap-indexing-under-edits),
all 496 derivative pairs now pass. A pair tests both edit signs at
one step. Each signed test checks rebuilt connectivity, split normal
indices and agreement with the retained plan. The new selection
rules affect planar triangles. The CAD boundaries, station positions,
normal values and derivative formulas stay the same.

| Family | Before | After | Largest derivative error after |
| --- | ---: | ---: | ---: |
| Tool with radius, span and pose | 21/80 | 80/80 | ≤ 5.36 × 10⁻¹⁰ |
| Through cut with radius, span and pose | 64/80 | 80/80 | ≤ 5.36 × 10⁻¹⁰ |
| Two-variable tool and cut | 52/96 | 96/96 | 4.62 × 10⁻¹⁰ |
| Rounded rectangle cut | 204/240 | 240/240 | 4.91 × 10⁻¹⁰ |

## Why the same surface changed triangles

A fan connects one boundary vertex to the other edges. On a
standalone tool the [fan selection](../../crates/vcad-kernel-tessellate/src/lib.rs)
scores each corner by its angle divided by the sum of its adjacent
edge lengths plus 0.001. Four junctions are symmetric. On the
[original traces](cap-indexing/before/trace.json.gz), the largest
relative spread in their reconstructed XY scores was 6.67 × 10⁻¹⁵
or less. Roundoff changed the leading candidate. Cases 0 and 4
used two and four different pairs of cap anchors.

The new rule takes the best valid score, considers a relative
tie within 10⁻¹⁰ and prefers the earliest loop index if it passes
the winding test. This keeps the comparison for sorting transitive.
The regular area and coverage checks still apply. This rule can
affect other planar fans with nearly tied scores.

For an enclosed opening, the [ring triangulator](../../crates/vcad-kernel-tessellate/src/trim_ring.rs)
joins each stock side to a support vertex of the convex opening.
At parallel edges a small rotation interchanges the two minimizers.
For rims with at least 12 vertices, consider the earlier adjacent
index only when the absolute sine of the angle is at most 10⁻⁴.
Both corners of the stock side must see a positive triangle on
that rim edge above the scaled area threshold. The difference
between their projected areas must be at most 1% of the smaller.
The separate four-sided frame rule is unchanged. Both cut cases
8 and 12 used three sets of supports. All four traced programs
now use [one set apiece](cap-indexing/after/trace.json.gz).

## Mesh quality and limits

The [quality driver](cap-indexing/quality.py.gz) checks opposite
edge incidence, outward cap winding and the minimum area and
shape on both ends. Shape is 4√3 times area divided by the sum
of squared side lengths. One means equilateral. For 16 slots
and 24 rounded profiles, use the nominal mesh plus both signs
of five directions at both steps. On 192 extra programs use the
nominal mesh and ±10⁻⁵ degree rotations. These include radii
0.65, 1.35 and 2.4 mm, span 3 + 1.4r, offset 0.73 mm, both
construction flags and 48 and 128 segments.

| Set | Meshes per build per precision | Smallest area in mm², f64 | Smallest shape, f64 | Signed layout changes before → after |
| --- | ---: | ---: | ---: | ---: |
| Slots | 336 | 4.72 × 10⁻⁴ | 0.00137 | 132 → 0 |
| Rounded rectangles | 504 | 0.11247 | 0.00275 | 68 → 0 |
| Extra | 576 | 2.50 × 10⁻⁵ | 0.000344 | 187 → 36 |

All 1,416 f64 position and normal hashes matched across builds.
The two index arrays agreed between f32 and f64 in each build.
The f64 minima were unchanged at the precision shown. Some
triangles remain thin. For individual f32 meshes the largest
declines in minimum area and shape were 0.134% and 0.162%
or less. The smallest f32 areas over each set stayed level or
increased. No cap inverted or collapsed.

**The rule has a switching boundary.** All 36 remaining edits
were cuts within 10⁻⁵ degrees of ±arcsin(10⁻⁴), about ±0.005730
degrees. There were 384 signed extra edits. A fresh triangulation
can change across that boundary with no change in the solid.
Check layout before comparing indexed results.

## Regression checks

All 80 nominal and edited slots gave valid direct and retained
STEP reimports. Maximum relative volume error was 1.45 × 10⁻¹⁵
or less, and maximum centroid error was below 9 × 10⁻¹⁵ mm.
Mesh volume and shape slope errors stayed below 0.10% and
0.15%. All 48 rounded profile imports passed. No local or full
numerical probes were needed on the native slot programs.
The 64 one-sided angular checks per mode stayed below 8.3 × 10⁻⁹,
including the separate numerical path. All 24 tilt tests passed.
The 41-angle sweep, 42 near and 40 finer radius probes had no
refusals or errors above 10⁻⁶. All 24 polygon programs passed.
The 900 deeper cuts and 96 sampling transitions reproduced
[the previous records](depth-slopes.md).

[Very small wall gaps](cap-indexing/after/clearance.json.gz)
remain difficult. At 0.5 and 0.8 × 10⁻⁶ mm all eight gradients
were refused. All 32 STEP imports passed. Of 32 smaller edits,
11 changed indexing. All 16 crossings of the construction
threshold were rejected on replay.

## Reserved slot programs

After the development checks, [the predeclared draw](../kernel-targets.md#rigid-motion-of-obround-slots)
used Python 3.12 and seed 973417. The 16 [fresh programs](cap-indexing/reserve/pose.json.gz)
passed 160/160 derivative pairs with no index changes or numerical
seeding. The largest derivative error was 5.43 × 10⁻¹⁰ and the
largest junction velocity discrepancy was below 1.2 × 10⁻¹⁵.
All [80 solids](cap-indexing/reserve/edits.json.gz), including
independent ±2% edits to radius and span, passed both STEP paths.
Maximum relative volume discrepancy was below 1.3 × 10⁻¹⁵.
Maximum centroid discrepancy was below 6.9 × 10⁻¹⁴ mm. Mesh
volume and nonzero slope errors were below 0.082% and 0.127%.
All pose slopes stayed below 10⁻⁷ in absolute value.

These programs extend the dimension and pose range of one
family. They are now regression data. The independent evaluation
across modeling families and competing kernels remains open.

## Cost and test coverage

Two runs alternate workers in opposite orders and shuffle models
with seeds 127313 and 127314. Discard one warmup per model and
retain 16 repetitions each. Each table entry is a median of 128
calls in milliseconds. Backward includes the mesh volume loss.

| Operation | Before | After | Repeat before | Repeat after |
| --- | ---: | ---: | ---: | ---: |
| Tool capture | 0.674 | 0.706 | 0.687 | 0.677 |
| Tool replay | 0.164 | 0.164 | 0.162 | 0.163 |
| Tool backward | 0.713 | 0.720 | 0.692 | 0.651 |
| Cut capture | 0.833 | 0.821 | 0.789 | 0.777 |
| Cut replay | 0.206 | 0.208 | 0.205 | 0.202 |
| Cut backward | 0.733 | 0.756 | 0.738 | 0.680 |

Peak worker RSS was 711,472 → 713,392 KiB and 712,400 → 711,888
KiB on repeat. The first run's 5.3% paired median slowdown for
tool capture did not repeat. Its p95 went from 0.942 to 0.935 ms
and from 0.916 to 0.841 ms. See [both runs](cap-indexing/verified.log.gz).
These small workloads establish no general performance advantage.

The [baseline](cap-indexing/baseTests.log.gz) fails five of eight
new [Python tests](../../tests/test_slot_incidence.py). The
[Rust run](cap-indexing/rust.log.gz) passed 1,227, including both
rotation signs at all 18 ring seams. Four ignored tests cover
two fillet diagnostics, external fixtures and a long optimization.
The [default suite](cap-indexing/suite.log.gz) passed 919. Its 18
skips comprise 13 optional and five GPU checks. The [optional
wheel](cap-indexing/joined.log.gz) passed 25. GPU work is unverified.

## Reproduction

Check the published [manifest](cap-indexing/manifest.json) and
records from the documentation revision with

```bash
PYTHONPATH=tests python scripts/validate_cap_indexing.py docs/results/cap-indexing
```

The source commits are `5d8b5a823` for the previous build,
`96ceed353` for the kernel and `581562939` for the drivers.
Some builds precede their source commit. Whitespace formatting
followed the Rust build. Use the recorded binary hashes. In
separate worktrees build each extension with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`
and copy the full `python/dcad` package into its stage below.
Run the following from the documentation checkout. Use a fresh
output folder for the reserve.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review128
mkdir -p "$t"/{before,after,depth}
for f in docs/results/cap-indexing/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
for f in docs/results/depth-slopes/*.py.gz; do
    gzip -dc "$f" > "$t/depth/$(basename "$f" .gz)"
done
# Populate before/dcad and after/dcad as described above.
for k in before after; do
    u="$t/$k"
    export PYTHONPATH="$u:tests:scripts"
    python scripts/probe_slot_pose.py "$u/pose.json"
    python scripts/validate_arc_seeding.py "$u" --collect
    python scripts/localize_slot_velocity.py "$u/sweep.json" --sweep
    python scripts/localize_slot_velocity.py "$u/local.json"
    python scripts/probe_obround_slots.py "$u/slot.json"
    python scripts/probe_obround_slots.py "$u/smotion.json" --motion
    for run in near micro edited time; do
        python scripts/validate_slot_incidence.py "$u" --run "$run"
    done
    for study in rectangle index detached; do
        python scripts/probe_tangent_openings.py "$u" --study "$study"
    done
    for f in angular tilt clearance limits_tangent trace quality; do
        python "$t/$f.py" "$u/$f.json"
    done
done
for f in depth chord_end geometry_deep bands limits; do
    python "$t/depth/$f.py" "$t/after/$f.json"
done
python scripts/validate_polygon_extrusion.py "$t/after/polygon.json"
python scripts/validate_cap_indexing.py "$t" --development
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
python "$t/repeat.py" "$t"
PYTHONPATH="$t/after:tests" python scripts/validate_cap_indexing.py "$t" --collect-reserve
```
