# Frozen replay near a moving opening

On the [previous sweep](roof-clearance.md#where-replay-still-fails),
four replays returned inverted triangles. On the same edits at
`29b7a459`, **all four produce correctly oriented meshes**. At both
resolutions, replay agrees with a fresh build within 1.1e-14 mm on
the independent near-contact set. This result covers double-precision
replay on a 12 × 10 mm graph block. A separate [single-precision
study](#ordinary-meshes) found problems on rotated stock.

## Why this happened

Moving a cutter from 3.1e-5 to 1.1e-5 mm from the wall kept both
endpoints outside the Boolean clearance limit of 1e-5 mm. The
capture-time inset spanned 1.1444e-5 mm on a 12 mm side. During replay
the cutter moved through that inset. A fresh build chose a smaller
material coordinate. In the opposite direction replay stayed oriented,
yet still sampled a different grid. The B-rep signature, triangle indices,
edge counts and positive volume missed all four flips.

The [grid](../../crates/solidgrad-tessellate/src/opening.rs) now uses
four f32 epsilons for the thin band. Its physical width on the same
side is 5.7220e-6 mm. The fixed material coordinates retain their
existing derivative rule. The band still switches to a smaller dyadic
width if the gap is at most 1.5 times the thin width. The standard
resolution-dependent inset for roomy cuts remains unchanged.

Sizing the band alone cannot ensure safety on larger parts. The
[frozen evaluator](../../crates/solidgrad-tessellate/src/frozen.rs)
checks the actual roof triangles after resolving all positions, including
moving circular samples. Let U and V be the two natural edges from the
same corner of a marked through-cut graph. For each triangle A, B, C,
compute the signed area factor

```text
((B − A) × (C − A)) · (U × V)
```

Reverse the reference axis on a reversed face. Since the graph has
affine in-plane coordinates, the sign equals the projected winding in
its chart, independent of height variation and rigid pose. This test
uses f64 arithmetic. It rejects nonfinite and nonpositive results.
It does not certify arbitrary trimmed splines, global self-intersection
or normal agreement on steep but positively projected triangles.

Both [public replay paths](../../crates/solidgrad-core/src/diff.rs) call
the same evaluator. Rust callers matching `FrozenError` exhaustively
must handle the new `InvertedTriangle` variant. Python raises `DiffError`
with a triangle index and a request to recapture. For a fit, reject
the trial or capture a fresh mesh and rebuild correspondence before
continuing. The solver must still handle an uncertified Boolean near
actual contact. No Boolean tolerance changed.

## Replay evidence

The [v1.13 protocol](../kernel-targets.md#frozen-replay-near-a-moving-opening)
and [generator](../../scripts/validate_opening_replay.py) at `f5e5291b`
were frozen before implementation. Each case checks fresh geometry at
both endpoints. Each direction calls both replay entry points separately.
Measurements include positive signed volume, edge pairing, triangle area,
cosine against all split normals, topology and index agreement. For near
contact and matched controls, compare positions and normals within
1e-7. An explicit recapture diagnostic from both calls counts as a
safe refusal at near contact. Controls require successful replay.

The [baseline](opening-replay/before.json) passed 12/16 bidirectional
cases. All eight directions for the four near-contact cases exceeded
the sample tolerances, with maximum errors of 8.58e-6 mm and 1.29e-6
in normals. Four of these directions also inverted 60 and 68 square
triangles and two circular triangles per resolution. The
[repaired run](opening-replay/dev.json) passed 16/16 with no refusals,
including both directions of all [original transitions](opening-replay/transitions.json).

Two transitions deliberately permit different valid discretizations.
The circular ray switch changes indices in four directions. The coarse
band switch preserves indices, with sample differences up to 0.01775 mm
and 0.00266 in normals. For optimization, finite differences across
these boundaries measure two different sampling rules. Keep the plan
fixed on smooth steps and check its validity after each edit.

### Independent check

The [independent run](opening-replay/reserved.json) used seed 971362
after the candidate commit. Sixteen stocks cycle through the four sides,
with heights 6–10 mm, four offsets within ±2 mm, angular pose components
within ±55°, radius or half-width 1.3–2.2 mm and the other center
coordinate within 1 mm of midspan. For each stock, test the square and
disk at 24 and 48 segments, in both directions. The gap moves between
[3e-5, 9e-5] and [1.01e-5, 1.15e-5] mm. A control repeats the same
travel centered at 0.003 mm. All 128 near-contact directions and 128
controls produced meshes. No refusals, flips or index changes occurred.

The columns give median, 95th percentile and maximum over directions,
using the largest absolute component error per direction.

| Cases | Position error in mm | Normal error | Lowest corner cosine |
| --- | --- | --- | ---: |
| Near | 2.66e-15 / 8.88e-15 / 1.07e-14 | 3.33e-16 / 1.40e-15 / 1.67e-15 | 0.94125 |
| Control | 2.66e-15 / 8.88e-15 / 8.88e-15 | 3.61e-16 / 1.40e-15 / 1.69e-15 | 0.94138 |

## Wider stock and recapture

A separate [stress test](../../scripts/probe_opening_widths.py) repeats
the 3.1e-5 to 1.1e-5 mm edit on 8, 12, 20, 24, 30, 40 and 60 mm
widths, with rotations of 25° about X and −30° about Z. Each width
uses the two tools and both resolutions. All 56 fresh endpoints had
positive orientation in f64.

- The [old evaluator](opening-replay/widths-before.json) silently
  returned inversions on 20/28 inward edits.
- With [the new evaluator](opening-replay/widths.json), 12/28 inward
  edits replayed and 16/28 gave explicit recapture diagnostics from
  both entry points. No inverted results were returned. At 8 and
  12 mm all eight directions toward the wall matched fresh samples.
  At 20 mm all four inward replays were oriented but differed from
  fresh positions by up to 5.33e-6 mm. Widths from 24 mm required
  recapture on all 16 inward edits.
- All 28 reverse edits replayed with positive orientation. Eight
  matched fresh samples within 1e-7. On the 20 wider cases a material
  band change caused differences up to 1.42e-5 mm. This is a limit
  on correspondence to a newly sampled grid. Keep these misses
  separate from refusals and actual folds.

The [Python tests](../../tests/test_bicubic_cuts.py) cover both
successful and refused replay on rotated parts. The [Rust regression](../../crates/solidgrad-core/src/program/bicubic.rs)
checks both ordinary mesh entry points on axis-aligned stock, including
the new 1.1e-5 mm gap at 24, 31, 48 and 96 requested segments.

## Ordinary meshes

The [width sweep](opening-replay/widths.json) also rounds f64 samples
to f32 before testing the corner normals. On 56 fresh endpoints this
produced 2,501 triangle disagreements, compared with 2,512 on the
earlier binary. Rounding a frozen output is a different operation from
assembling an ordinary mesh.

The [native diagnostic](../../crates/solidgrad-core/examples/inspect_opening_mesh.rs)
calls both `tessellate_solid` and `tessellate_brep_with` directly, checking
the signed area of each roof triangle in the stock frame. In each run
the two entry points gave identical position and index buffers, zero
boundary edges and zero nonmanifold edges for all 56 fixtures. The
orientation check still fails.

| f32 version | Affected square cases | Affected circles | Nonpositive square triangles | Nonpositive circle triangles |
| --- | ---: | ---: | ---: | ---: |
| [Previous](opening-replay/ordinary-before.json) | 6/28 | 28/28 | 82/87,200 | 2,430/422,352 |
| [Thin band in both paths](opening-replay/ordinary-trial.json) | 7/28 | 28/28 | 85/87,200 | 2,425/422,352 |
| [Final](opening-replay/ordinary.json) | 6/28 | 28/28 | 82/87,200 | 2,430/422,352 |

The trial at `29b7a459` introduced three nonpositive triangles on a
40 mm square-cut part at 24 segments. The ordinary mesh can pick
an inset at each build and needs separation for f32 rounding. The
final revision `554a1360` keeps its original eight-epsilon rule.
Only replayable f64 grids use the thinner band. The previous and
final ordinary reports match byte for byte. This restores the prior
ordinary result and leaves **34/56 rotated f32 cases unresolved**.
Do not rely on a cast to f32 for this geometry without checking the
resulting mesh.

The [boundary breakdown](opening-replay/locations.json) uses vertex
indices shared with non-roof faces. All 2,430 nonpositive triangles
on circular cuts share at least one vertex with an outer wall. For
squares, 68 touch an outer wall and 14 touch the hole rim. None touch
both or sit entirely in the interior. These counts localize the
symptoms. They do not establish whether boundary rounding, interior
sample spacing or the choice of diagonal caused the inversions.

## Regression coverage

The [development](opening-replay/lateral-dev.json),
[regression](opening-replay/lateral-reserved.json) and
[confirmation](opening-replay/lateral-confirmation.json) samples from
the lateral study passed all 86 accepted cuts and preserved the two
required refusals. Each accepted solid reimported successfully in
OCCT before and after editing. All 172 STEP measurements were unchanged.
The maximum scaled shape gradient error was 0.148% or less and the
maximum relative mesh volume error was 0.00502% or less at 48 segments.

The [49 rechecks](opening-replay/regressions.json) on `554a1360`
matched the measured fields of the 42 historical reports and all
seven trial reports, including both transition directions and the
width sweep. The manifest records build headers and timing differences
separately and supplies hashes for each source and reconstructed report.
Matching these reports preserves the recorded limitations as well as
the successful cases.

The release Rust suite passed 1,143 tests with four ignored. It retains
an unreachable-pattern warning in `seam_conformity.rs`.
Python passed 145 tests and skipped five requiring CUDA and nvdiffrast.
The manifest lists all ignored and skipped tests. GPU integration
remains unverified.

## CPU cost

Each cell gives milliseconds on `0e84701e` → `554a1360`. For each
operation, discard the first call and take the median of five warm
calls per process, then the median across three processes. The
[previous](opening-replay/baseline-1.json) and [current](opening-replay/cost-1.json)
runs used the same inputs and produced the same vertex and normal
counts. The velocity is for one shape parameter. Reverse computes
the combined vertex and normal pullback.

| Tool and segments | Build with STEP | Capture | Position replay | Normal replay | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Square 24 | 0.663 → 0.555 | 4.608 → 4.342 | 0.494 → 0.497 | 2.614 → 2.537 | 2.812 → 2.681 | 10.524 → 10.337 |
| Square 48 | 0.580 → 0.558 | 9.883 → 9.448 | 0.999 → 1.072 | 4.455 → 4.518 | 3.140 → 3.110 | 13.872 → 13.641 |
| Disk 24 | 2.937 → 2.769 | 24.715 → 23.522 | 3.613 → 3.536 | 16.962 → 16.663 | 8.604 → 8.290 | 34.346 → 33.044 |
| Disk 48 | 2.892 → 2.778 | 61.708 → 59.885 | 7.281 → 7.092 | 50.930 → 48.673 | 15.952 → 15.367 | 74.293 → 73.063 |

Peak process RSS was 689,852 → 689,496 KiB. The largest median increase
was 7.2% for square position replay at 48 segments. None exceeded
the 10% investigation threshold. Small differences include process
variation. These measurements do not establish an overall speedup.

The [separate narrow run](opening-replay/narrow.json) used a 3e-5 mm
side gap and one process. The 48-segment disk had 10,540 vertices
versus 5,764 in the standard case. Median capture took 120.90 ms,
position replay 14.45 ms and combined reverse 123.13 ms. Peak RSS
was 695,396 KiB. This workload has more samples and is reported
separately from the same-input comparison.

## Reproduce

Tests used Linux x86-64 on an AMD EPYC 9V74 with four vCPUs, Rust
1.100.1, Python 3.12.14, CPU PyTorch 2.16.0, CadQuery 2.8.0 and
cadquery-ocp 7.9.3.1.1. The loaded extension was
`python/dcad/_dcad.abi3.so`. Its SHA-256 prefixes were `55648027670d`
for `0e84701e`, `db6c3d927881` for `29b7a459` and `ebb0eb310aaa`
for `554a1360`. The JSON reports include full hashes. Run the scripts
and diagnostic from this checkpoint against the indicated kernel.
Write fresh results outside the published data.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
d=target/replay-review
mkdir -p "$d"
bash scripts/recheck_openings.sh "$d/verified"
cargo run --locked --release -p dcad-core --example inspect_opening_mesh >"$d/ordinary.json"
cargo run --locked --release -p dcad-core --example inspect_opening_mesh -- --details >"$d/locations.json"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for i in 1 2 3
do
    python scripts/profile_bicubic_block.py "$d/cost-$i.json" --cuts
done
python scripts/profile_bicubic_block.py "$d/narrow.json" --narrow
python scripts/compare_roof_costs.py docs/results/opening-replay/baseline "$d/cost" --mesh-change
```

For the [original failure](opening-replay/before.json) run
`python scripts/validate_opening_replay.py "$d/before.json"` at
`f5e5291b` using the `0e84701e` native build. It exits nonzero after
saving all 16 rows. Run `python scripts/probe_opening_widths.py "$d/widths-before.json"`
on the previous kernel. Copy the Rust diagnostic into the older
checkouts to reproduce both earlier ordinary runs. Use the seven
commands writing to `$out/replay` in [the recheck script](../../scripts/recheck_openings.sh)
on `29b7a459` to regenerate the trial. All published inputs are now
regression cases.

For matched timings use separate release builds and alternate one
process per revision on the same host. The comparison option prints
descriptive ratios without imposing the 3× reverse speedup target
from the [earlier normal study](sliding-normals.md).
