# Nearly tangent diagonals on a perforated base

A very small change to a bore radius can affect a triangle on
the opposite rim. In the [divider study](array-dividers.md),
30 edits changed a diagonal and two changed a triangle's starting
corner. The surface signatures, fresh positions and replayed
normals still matched. Solvers relying on face and corner indices
need the stronger layout checks.

## From a single exchange to a sequence

The [base triangulator](../../crates/vcad-kernel-tessellate/src/opening/base.rs)
retains the circular boundary stations. Its previous rounding
guard compares the triangle's smallest altitude with four f32
epsilons times the stock diagonal. A change just across that
threshold exchanges a diagonal. That can leave two entirely
valid meshes with different connectivity.

**First candidate.** The [first protocol](../kernel-targets.md#stability-near-tangent-base-diagonals)
and two reduced four-bore tests landed at `6565c5fb`. All four
test settings failed before the change. At `237a559a`, the
triangulator also considers the geometric error between the rim
polygon and its circle. For m equally spaced samples this is
r × (1 − cos(π/m)), evaluated as the diameter times
sin²(π/(2m)). When the original altitude is below that error,
an optional exchange requires both replacement triangles to
clear the incident chord errors and the rounding guard. A
mandatory rounding repair can still run independently.

The [initial build](array-base/initial/) passed the four reduced
tests and all 32 previously failing endpoints. We then tested
seed 681229. The [motion report](array-base/initial/motion-confirmation.json)
keeps all ten new layout changes. Six are cyclic shifts on
stock 11. Four on stock 9 exchange a diagonal. The stock 9
pair lies near a common tangent. Both triangulations have
a very thin triangle. At both resolutions, reducing the first
radius by 5e-6 mm reverses a triangle after rounding its
positions to f32. This defect also reproduces on the
[previous release](array-base/before.json).

**Second candidate.** The [stricter protocol](../kernel-targets.md#grazing-diagonals-under-edits)
at `4315043b` includes a failing winding regression and a failing
corner-order regression. The updated [motion checks](../../scripts/validate_bore_arrays.py)
verify rounded corner agreement after every fresh build and
every frozen replay in this study. They retain the original
layout, mesh, derivative and seed criteria.

At `471177a2` a remaining unsafe triangle can exchange any
interior edge, including a shorter one, with its neighbor.
Each exchange preserves the oriented quadrilateral boundary and
must increase its minimum altitude relative to the active
triangle. Only one triangle may remain inside the rounding band.
The search follows that one, aiming for the chord margin, and
stops after at most one rim traversal. It restores the original
triangles if the last pair still fails the rounding guard.
The existing material vertices determine the first corner and
the final order of the oriented triangles. No new vertices or
boundary changes are required. Triangle numbering on the base
can change across versions. Recapture before comparing two
builds.

This is a local mesh-quality heuristic on planar circular arrays
of at least four bores. It does not guarantee optimality or a
successful exchange on every input. Each neighbor search scans
the triangles, so a run of k attempted exchanges on T triangles
can take O(kT), in addition to sorting. Large world-coordinate
translations can exhaust f32 precision independently.

## Focused comparisons

| Measurement | Published kernel | Chord test | Fan repair and ordering |
| --- | ---: | ---: | ---: |
| Original 32 layout misses recovered | 0 | 32 | 32 |
| Additional 10 layout misses recovered | 0 | 0 | 10 |
| Reversed rounded triangles on those ten edits | 2 | 2 | 0 |
| Smallest rounded projected area on the ten edits, mm² | −1.605e-7 | −1.605e-7 | 1.539e-5 |

The [endpoint probe](../../scripts/probe_base_switches.py)
projects each rounded triangle area onto its own unrounded normal.
The minimum covers the whole mesh. On stock 9 alone it moved
from −1.605e-7 to 1.563e-5 mm². Compare the [earlier kernel](array-base/before.json),
[first candidate](array-base/chord.json), [second candidate](array-base/after.json)
and [original edits](array-base/original.json). This comparison
tests mesh orientation only. The split-corner normals and
position and normal derivatives are separate checks.

## Broader checks

The [first candidate](array-base/initial/) passed 176/176
captures and STEP imports with 224/224 overlap refusals. It
passed 3,392/3,392 derivative comparisons on the 56 development
models and 1,152/1,152 on the 16 original reserved models.
It passed 1,142/1,152 on the 16 confirmation models. The ten
layout failures are included in the denominator. These checks
preceded the rounded edit gate.

The next candidate adds a further 16 six-bore programs at seed
827403, reserved until after the repair commit. All four groups
passed nominal checks for the original and rounded positions,
directed edge incidence, ordinary provenance and normal agreement.
The 208 native STEP exports include a 0.01 mm reduction of the
last radius on every stock. All 272 intentional overlaps were
rejected on both capture and STEP at the intended operation.
See the [shared divider protocol](array-dividers.md#geometry-and-derivatives)
for the common mass and derivative references. All seeds used
here are now regression data.

| Sample | Captures | STEP imports | Worst relative mesh volume error at 48 | Worst scaled gradient error at 48 |
| --- | ---: | ---: | ---: | ---: |
| [Development](array-base/static.json) | 112/112 | 112/112 | 6.35e-5 | 0.00114 |
| [285107](array-base/static-reserved.json) | 32/32 | 32/32 | 1.94e-5 | 0.00118 |
| [681229](array-base/static-confirmation.json) | 32/32 | 32/32 | 2.19e-5 | 0.00115 |
| [827403](array-base/static-verification.json) | 32/32 | 32/32 | 1.61e-5 | 0.00109 |

The table rounds errors up. Across both original and edited
STEP exports the largest relative volume error was below
7.78e-15 and the largest centroid error below 1.77e-12 mm.

### Local motion

All 13,696 signed edits retained the layout, with positive
orientation on both rounded buffers. For each central probe
the discrepancy is the maximum across seven checks of forward
motion, adjoint consistency and fresh and frozen projections
of positions and split normals. The threshold is 1e-6.
The [development shards](array-base/) are numbered 0, 1 and 2.

| Group | Central probes passing | Median / maximum discrepancy | Lowest rounded cosine |
| --- | ---: | ---: | ---: |
| Development | 3,392/3,392 | 9.95e-10 / 5.22e-9 | 0.8708 |
| [285107](array-base/motion-reserved.json) | 1,152/1,152 | 1.29e-9 / 4.59e-9 | 0.9816 |
| [681229](array-base/motion-confirmation.json) | 1,152/1,152 | 1.31e-9 / 5.91e-9 | 0.9766 |
| [827403](array-base/motion-verification.json) | 1,152/1,152 | 1.33e-9 / 5.33e-9 | 0.9734 |

Maximum replay errors stayed below 7.11e-15 mm for positions
and 5.94e-15 for normals. No local probes or full parameter
fallbacks were used. This covers small edits on these specific
stocks. A larger move may still change the admissible connections,
or the support graph itself.

The [well-spaced controls](array-base/spaced/) repeat the 32
earlier programs with four to twelve tools. All 64 original
and edited exports, 64 native settings, 3,072 signed edits and
ten refusal controls passed. The largest of the derivative
discrepancies was below 4.64e-9. This repeat used the earlier
motion protocol, including nominal rounding checks. The stronger
rounded orientation gate on every edit applies to the 13,696
divider edits above.

## Cost and regression suites

On the CPU workspace the [release suites](array-base/suites.json)
passed 1,157 Rust tests with four ignored and 276 Python tests
with five skipped for CUDA and nvdiffrast. The focused test
file passed 10/10. The two failing tests added after the
first repair cover the rounded reversal and cyclic shift.

The six-bore timings use a shifted 0.00002 mm gap, with five
warm samples per operation. Peak resident memory including
Python, CadQuery and PyTorch was about 694 MiB for each build.
The timings are medians in milliseconds.

| Build | n | Capture | Replay | Normal replay | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Before](array-base/cost-before.json) | 24 | 80.33 | 13.29 | 36.04 | 135.32 |
| [After](array-base/cost.json) | 24 | 86.32 | 13.28 | 34.52 | 151.82 |
| Before | 48 | 106.58 | 13.39 | 40.83 | 145.15 |
| After | 48 | 100.87 | 14.18 | 43.09 | 150.31 |

The 24-segment run measured 7.5% higher capture time and 12.2%
higher reverse time. A separate [alternating comparison](array-base/alternating.json)
used four processes per build with seven warm samples per shape
per process. Nine-bore capture fell from 127.57 to 120.06 ms,
and twelve-bore capture from 201.83 to 191.42 ms. Their replay
medians fell 8.5% and 6.1%. The replayed position hashes matched.
The direction depends on the shape and run. These are observations
on one host. They do not demonstrate a general speed gain.

## Reproduction

Use the [CPU setup](../../README.md#cpu-quick-start). The
[raw results](array-base/) include hashes of the loaded modules.
The focused comparison records the harness revision. The
extension hash identifies the kernel. Build `56b7eb2b` and
`237a559a` in separate directories using the archive procedure
in the [array study](bore-arrays.md). Set `prior` and `chord`
to the respective directories containing `pkg` and `src`.
Keep all old data when rerunning. At `237a559a` run the first
three sample sets with that revision's scripts, before adding
the checks for rounded edits. The confirmation exits 1.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d="$PWD/target/review-base"
mkdir -p "$d/initial"
(
    cd "$chord/src"
    export PYTHONPATH="$chord/pkg"
    for set in "" reserved confirmation; do
        for mode in static controls; do
            python scripts/validate_array_dividers.py "$d/initial/$mode${set:+-$set}.json" --mode "$mode" ${set:+"--$set"}
        done
    done
    for j in 0 1 2; do
        python scripts/validate_array_dividers.py "$d/initial/motion-$j.json" --mode motion --shard "$j" 3
    done
    python scripts/validate_array_dividers.py "$d/initial/motion-reserved.json" --mode motion --reserved
    python scripts/validate_array_dividers.py "$d/initial/motion-confirmation.json" --mode motion --confirmation || test $? = 1
)
q="$d/initial/motion-confirmation.json"
PYTHONPATH="$prior/pkg" python scripts/probe_base_switches.py "$q" "$d/before.json" || test $? = 1
PYTHONPATH="$chord/pkg" python scripts/probe_base_switches.py "$q" "$d/chord.json" || test $? = 1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair
python scripts/probe_base_switches.py "$q" "$d/after.json"
python scripts/probe_base_switches.py docs/results/array-dividers/motion-reserved.json "$d/original.json"
for group in static 0 1 2 reserved confirmation verification spaced; do
    bash scripts/recheck_array_base.sh "$d" "$group"
done
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast > "$d/rust.log" 2>&1
python -m pytest -q -rs tests > "$d/py.log" 2>&1
python scripts/record_base_suites.py "$d" "$d/rust.log" "$d/py.log"
PYTHONPATH="$prior/pkg" python scripts/profile_array_dividers.py "$d/cost-before.json" --close
python scripts/profile_array_dividers.py "$d/cost.json" --close
python scripts/profile_array_repair.py "$d/alternating.json" "$prior/pkg"
```

Audit the committed measurements with
`python scripts/check_array_base.py docs/results/array-base`.
