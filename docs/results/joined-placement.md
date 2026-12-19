# Rigid placement of joined through-bores

Round 51 implements the [rigid motion protocol](../kernel-targets.md#rigid-motion-of-the-retained-joined-mesh)
in the opt-in Rust study. All 232 programs now match fresh builds
vertex for vertex in f32, at both resolutions and both tool states.
**10,208 directional checks passed** across the 928 states. Five
edited programs per resolution still change fresh triangulation.
The retained mesh keeps its original indices. Public exact mode
continues to refuse joined openings.

## Why a rigid transform needed a sampling change

Starting at `e9cbc490`, the [previous gradient audit](joined-gradients.md)
passed. The first [placement implementation](../../crates/vcad-kernel/src/joined_replay/placement.rs)
at `10313516` passed the transform and derivative checks. On stock
with one or four rounded vertical edges, however, the outside
fillets used a world-aligned angular grid. Rotating the part moved
the samples relative to the material. Even the nearest vertex on
the new mesh could be **0.04809 mm** away.

| Comparison per resolution | [First run](joined-placement/placement.json) | [After fix](joined-placement/placed.json) |
| --- | ---: | ---: |
| Programs passing all gates | 116 / 232 | 232 / 232 |
| Missing a bijection at base | 96 | 0 |
| Fresh layout changes at base | 112 | 0 |
| Fresh layout changes after radius edit | 117 | 5 |
| Largest nearest vertex distance, mm | 0.0480881 | 0 |

To isolate the effect, vary the outside radius over 0.625,
1.25 and 1.375 mm on both stocks at four poses. Check the lower
left quarter circle on both end caps against equal steps starting
at the edge endpoint. The [original grid](joined-placement/arcs-before.json)
matched 8 of 48 arcs within 2e−6 mm. At `cfe290cb` the
[edge sampler](../../crates/vcad-kernel-tessellate/src/edge_samples.rs)
subdivides the shared arc between its ends at the existing
0.001 mm sag density. The rule requires the study feature, an
outer edge on a planar cap with a single recognized joined hole
and a forward cylindrical side. The [new grid](joined-placement/arcs.json)
matched 48 of 48 arcs. Pose-zero layout matches rose from
8 to 24 of 24. Worst measured sag fell from 0.0009883 to
0.0009833 mm. Both runs had zero open or overused edges.

## Motion and precision

[Capture](../../crates/vcad-kernel/src/joined_replay.rs) recovers
double positions from B-rep vertices and native surface samples
by their welded display coordinates. Missing bindings or competing
samples more than 1e−9 mm apart fail capture. The [two-tool map](joined-gradients.md)
still supplies the 384 moving positions and 1,152 wall corners.
Transporting widened f32 stock samples would miss the 1e−7 mm
field gate on 180 of 232 programs at each resolution and state,
with maximum component error 9.81e−7 mm.

Placement borrows a checked tool evaluation. It rotates from
the original frame into the requested one and applies the new
translation. The plan checks unique finite f32 coordinates and
positive orientation against each split normal. A failed trial
leaves the evaluation intact. The two world angular axes are the
Z-rotated X axis and world Z, scaled by π/180 for degrees. The
forward rule rotates local tool rates and adds the appropriate
angular and translational velocities. The reverse rule sums
position forces for translation and the moments from positions
and normals for rotation. Inverse rotation maps the two fields
back to the tool pullback. Pose edits require no Boolean rebuild.

The [validator](../../scripts/validate_joined_placement.py) uses
the 112 development, 64 prior confirmation and 56 angle cases
at 24 and 48 segments. Repeat after increasing the first radius by
the first published probe step. Use X then Z angles of 126° and
−31° plus half the respective original angles, followed by a
(2.75, −1.125, 3.25) mm shift. Compare against NumPy transforms,
independent motion fields, a mixed position and normal loss,
same-plan central differences and fresh native builds. All 928
trials at a 1e12 mm shift along each axis refused collapse and
permitted reuse. The regression tests also check stale inputs.

| Worst absolute error over both states and resolutions | Measured |
| --- | ---: |
| Rigid position / split normal fields | 7.11e−15 / 4.45e−16 |
| Rigid position / normal rates | 1.67e−16 / 8.68e−18 |
| Central differences at 1e−4 and 1e−5 degrees or mm | 5.29e−11 / 5.33e−10 |
| Rigid reverse contraction | 1.96e−14 |
| Signed mesh volume rate under rigid motion | 3.27e−14 |
| Tool complex step / extended precision differences | 3.10e−9 / 9.70e−9 |
| Tool reverse contraction | 4.22e−9 |
| Tool mesh volume slope error scaled by max(1, absolute analytic slope) | 0.000955 |

Translation produced exactly zero normal rates. Ordinary tool
differences still miss 968 of 2,784 comparisons at base and
962 after the edit per resolution in the new frame. See the
[original pose rerun](joined-placement/gradients.json) for the
separate six-input comparison. These are first derivatives on
a retained mesh with fixed stock, away from tangency.

## Regression checks

At each resolution the [development](joined-placement/fresh.json)
and [prior confirmation](joined-placement/fresh-confirm.json)
runs retained all 4,224 signed edits. Of 1,344 signed
[angle edits](joined-placement/phase.json), 104 still changed
fresh layout. All 1,344 passed retained replay. The angle
driver also tests 352 larger center-line rotations. It exits
one because **eight archived predictions of a layout switch
no longer reproduce** at −1°. These are the two drill orders
on the two vertical fillet stocks at 1.875° and 28.125°.
The original failure flags remain in the file. An independent
[boundary, orientation and area check](joined-placement/rotation.json)
on the new meshes confirms all 230 safe and 122 refused rotations.
The [oblique screen](joined-placement/pose.json) still accepts
56 and refuses 40. No safety decision changed.

All 176 [development](joined-placement/static.json) and
[prior confirmation](joined-placement/static-confirm.json) joined
solids passed STEP reimport with OCCT. The largest relative
STEP volume error was 8.89e−16. This checks the original static
cases. The new placement trials use fresh mesh and field checks.
All 352 static meshes pass split-corner orientation. Using a
single welded normal at a crease still fails on all 352.
All [116 public controls](joined-placement/guards.json) reproduced.

## Stock boundary for the next round

A [fresh stock screen](joined-placement/stock.json) at 1.875°
in one tool order retained connectivity on 15 of 15 positive
1e−4 mm edits per resolution. These vary XYZ lengths and the
fillet radius if present. On the vertical fillets, bracket
`0.001 / (1 − cos(π/80))` mm by ±1e−5 mm. The lower left arc
changes from 20 to 21 segments. The total vertex count changes
from 432 to 434 on one rounded edge and 552 to 560 on four.
This is a discrete sampling boundary. The next round must check
correspondence before using stock derivatives across it.

## Paired costs

Compare `910f4c66` with `cfe290cb` for all eight ordered
1.875° cases on one CPU. Alternate the replay worker order for
eight blocks, discard two, then take medians within case and
across cases. Each block evaluates an edit and a reset. Measure
pose, forward and reverse separately on the new worker. Take
the median of the eleven basis calls for a forward sample.
The outside arc schedule can change the mesh size. The ratios
compare the same input programs across versions.

The [first run](joined-placement/time-first.json) overlapped the
extension build. The largest per-case replay ratio was 1.330.
In the [repeat after compilation](joined-placement/time.json)
no case exceeded 1.059 for capture or 1.053 for evaluation.
These are the repeat medians. Each ratio is the median of
paired case ratios.

| Segments | Capture ms | Tool evaluation ms | Pose µs | Push µs | Pull µs | Capture ratio | Evaluation ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 9.693 | 8.056 | 49.90 | 25.50 | 69.11 | 0.972 | 0.978 |
| 48 | 9.583 | 8.119 | 49.48 | 25.46 | 76.71 | 1.032 | 1.007 |

Peak worker memory ranged from 6,192 to 8,448 KiB for the
baseline and 6,200 to 8,480 KiB for the candidate. The pose
cost assumes an existing tool evaluation. Full tool edits
still spend most of their time rebuilding geometry. These
eight cases give no general throughput guarantee.

## Reproduction

Use [the manifest](joined-placement/suites.json) for revisions
and digests. In separate checkouts, use the release example
build command below at `910f4c66` and `10313516`. Set `old` and
`first` to the absolute paths of the saved copies respectively.
Run the scripts from this checkpoint. The first placement run
predates the added rounded stock diagnostic. The two expected
nonzero exits correspond to the original placement discrepancy
and the changed rotation predictions described above.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
root=$(mktemp -d)
d="$root/placement"
mkdir "$d"
for name in joined-caps joined-gradients bore-web; do
    ln -s "$PWD/docs/results/$name" "$root/$name"
done
python scripts/check_joined_gradients.py docs/results/joined-gradients
cargo test --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
p="$root/study"
cp target/release/examples/joined_bores "$p"
maturin develop --release --locked --uv
sha256sum "$p" python/dcad/_dcad*.so
python scripts/validate_joined_placement.py "$first" "$d/placement.json" || test $? = 1
python scripts/probe_joined_outer_arcs.py "$first" "$d/arcs-before.json"
python scripts/probe_joined_outer_arcs.py "$p" "$d/arcs.json"
python scripts/probe_joined_stock.py "$p" "$d/stock.json"
python scripts/validate_joined_placement.py "$p" "$d/placed.json"
python scripts/validate_joined_gradients.py "$p" "$d/gradients.json"
for source in fresh fresh-confirm; do
    python scripts/validate_joined_replay.py "$p" "$d/$source.json" "$source"
done
python scripts/validate_joined_replay.py "$p" "$d/phase.json" phase || test $? = 1
python scripts/probe_joined_reuse.py "$p" docs/results/joined-caps/phase.json "$d/rotation.json"
python scripts/probe_joined_guard_pose.py "$p" "$d/pose.json"
for flag in '' --confirm; do
    suffix=${flag/-/}
    python scripts/validate_joined_caps.py "$p" "$d/static$suffix.json" --mode static $flag
done
for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$root/guard$suffix.json" --mode static $flag
done
python -m pytest -q tests/test_bore_web.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_joined_gradients.py "$old" "$p" "$d/time.json" --placement
python scripts/check_joined_placement.py "$d" --guards "$root" --write-guards --baseline "$old"
python scripts/check_joined_placement.py docs/results/joined-placement
```

The two candidate example builds matched byte for byte.
Seven example tests and 17 focused public tests passed.
The default Rust suite passed 1,165 tests with four ignored.
After rebuilding, the loaded production extension at
`python/dcad/_dcad.abi3.so` had SHA-256
`15d52cef9f19e31d557e762e4cd3f30f362bcf91b911751e762536964cdd8515`.
The Python suite passed 368 tests and skipped five requiring
CUDA and nvdiffrast. The CPU environment used an AMD EPYC 9V74,
Python 3.12.14, Rust 1.100.1, CadQuery 2.8.0 and PyTorch
2.16.0. No GPU or commercial comparison ran. Seed 364877
remains reserved for integrated evaluation.
