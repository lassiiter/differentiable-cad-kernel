# Native stock derivatives on the joined mesh

Round 53 implements the [stock motion protocol](../kernel-targets.md#joined-stock-motion)
at `c35df062` against `dae94690`. The opt-in Rust study passed
**3,480 stock directions** on the actual retained mesh. All
1,740 fine volume slopes passed. The 116 coarse fillet slope
misses reproduce the [earlier resolution study](joined-stock-screen.md).
Public exact mode continues to refuse the joined cut.

## What the plan owns

The [stock constructor](../../crates/vcad-kernel/src/joined_replay/stock.rs)
builds an explicit box and applies the selected rounds. It
requires the expected number of edges to be requested and
blended. The plan borrows this construction and a fixed
tessellation setting. The four supported selections are plain,
the vertical edge at the origin, all four vertical edges, and
all twelve edges. The shared radius is inactive and must be
zero on sharp stock. There are 14 independent inputs for plain
boxes and 15 with fillets, including both drills and pose.

Capture runs in the local frame. It binds the two rail chains
to the analytic opening, then represents each outside position
by its box corner and a dimensionless radial offset. With a
fixed segment count, changing a length moves the corresponding
high sides. A radius change scales each offset. Only the
upper rail moves with height. Neither rail moves with lateral
dimensions. The material angles on circular and spherical
patches stay fixed, so the stock partials of split normals
are zero. Tool and rotation partials of those fields still
contribute to a mixed loss.

The forward map adds these velocities to the [placed tool
map](joined-placement.md). Reverse accumulation takes forces
back to the local frame, sums their components on each high
side and projects them onto the radius offsets. Angular
moments use the edited positions. Tool changes still require
a checked local evaluation. Stock and pose edits can reuse
it without a Boolean call.

## Admission and rollback

Both disks must fit strictly inside the box inset by the
radius on all four sides at the original tool evaluation
and the requested stock state. This deliberately excludes
some clear drills near sharp sides. Stock lengths, active
radii, tool inputs and poses must be finite and compatible.
The plan checks the actual f32 mesh for collisions between
vertex slots and for triangle inversion. It keeps separate
split normals along the shared generators and cap edges.

The two vertical-round families use the quarter-circle count
from the same sag rule as fresh builds. A count change or
an input within a numerical neighborhood of a count change
returns `Refusal::Layout`. At 24 and 48 segments each of 116
programs accepted the low side of the [published threshold](joined-stock-screen.md#construction-and-readback),
rejected the threshold and high side, and succeeded on a new
high-side capture. Each program also rejected a stock edit
into a bore and an invalid radius, then restored the original
positions and normals. The [example tests](../../crates/vcad-kernel/examples/joined_bores/stock.rs)
exercise mismatched captures, stale parameters, malformed
forces, nonfinite directions, collapsed rounds and a mixed
15-input edit at both difference steps.

This is a retained mesh evaluation. It does not create a
persistent edited B-rep for the caller. The separate STEP
checks rebuild the edited program. The current binding
assumes the tested corner sampling pattern. It does not
cover a general fillet, arbitrary edge subsets, a blind cut
or a drill crossing a blend.

## Independent checks

The [validator](../../scripts/validate_joined_stock_motion.py)
uses all 232 programs in both resolutions at the original
settings and after the combined edit to 12.375 × 9.75 × 8.125 mm
and 1.275 mm rounds. The count includes both tool orders.
It identifies rail slots using the analytic cylinder samples,
reconstructs curved normals by projection onto the inset
box and identifies common planar supports from triangles.
It checks every unrounded position and split normal against
a separately constructed placed mesh. For each active stock
input, compare the native direction with the local material
rule and same-plan two-sided differences. The Rust readback
asserts zero stock normal rates. Independently contract a
linear plus quadratic loss on positions and split normals,
including tool rates from complex step and the two angular
moments in world coordinates.

| Worst error over [928 states](joined-stock/motion.json) | Absolute value |
| --- | ---: |
| Fresh positions, mm | 1.07e−14 |
| Fresh split normals | 5.82e−15 |
| Independent opening positions and normals | 5.98e−13 |
| Independent stock velocity | 7.22e−15 |
| Same-plan differences at 1e−4 / 1e−5 mm | 4.34e−11 / 4.14e−10 |
| Stock reverse contraction against independent rates | 1.29e−14 |
| Drill reverse contraction against complex step | 3.90e−9 |
| Pose reverse contraction | 3.67e−15 |

Differentiate the signed triangle volume and compare with
the analytic volume of rounded stock minus the disk union
times height. Scale error by max(1, absolute analytic slope).

| Segments | State | Within 1% | Median error | Worst error |
| --- | --- | ---: | ---: | ---: |
| 24 | Initial | 812 / 870 | 0.00256% | 3.840% |
| 24 | Edited | 812 / 870 | 0.00250% | 3.835% |
| 48 | Initial | 870 / 870 | 0.00256% | 0.964% |
| 48 | Edited | 870 / 870 | 0.00250% | 0.963% |

All coarse misses are the fully rounded radius. The previous
[scalar rebuild study](joined-stock-screen.md#volume-response)
reproduced this bias independently of the position map.
The fine result has little margin. No general resolution or
higher derivative guarantee follows from this test.

## Controls

All [232 edited STEP imports](joined-stock/step.json) and
independent OCCT builds passed. Worst STEP relative volume
error was below 9e−16. All 464 meshes passed split orientation.
Each had a nonpositive corner with a single welded shading
normal. All [116 public controls](joined-stock/guards.json)
matched the previous results.


The separate [eleven-input placement checks](joined-stock/placed.json)
cover 10,208 directions at base and edited drill radii. Keep
ordinary difference errors near contact distinct from the
independent complex and extended precision references. For
signed tool edits, compare [development](joined-stock/fresh.json),
[prior confirmation](joined-stock/fresh-confirm.json) and
[angle](joined-stock/phase.json) replay. The phase driver
retains the archived expectations from Round 48 and exits
one on the eight superseded layout predictions documented
in [Round 51](joined-placement.md#regression-checks). The
[audit](../../scripts/check_joined_stock_motion.py) rechecks
the actual [rotations](joined-stock/rotation.json) and
[oblique controls](joined-stock/pose.json) separately.

All 5,568 signed edits retained their layout per resolution.
The angle sweep still changed 104 fresh layouts. The separate
rotation checks accepted 230 safe edits and rejected 122
inversions. The oblique screen accepted 56 and refused 40.
Every non-timing row in the seven control files above matched
the corresponding archived row from Rounds 51 and 52. Five
fresh layouts per resolution still change under the positive
drill radius edit. In the large-tilt test ordinary two-sided
differences still miss 968 of 2,784 comparisons at base and
962 after the tool edit, per resolution.

## Paired costs

Use one CPU and eight ordered 1.875° cases, alternating
the previous and current workers over eight blocks. Discard
the first two. For a paired control both binaries perform
the original tool capture, edit and reset. The candidate
separately captures the stock plan and times stock replay,
one forward direction and the full pullback at the initial
and edited dimensions. Take the median of the active stock
directions within a state, then medians within case and
across cases. Each paired ratio is the median of the eight
case ratios. Stock replay assumes an existing guarded tool
evaluation. Capture excludes initial box construction.
These measurements exclude serialization and Python validation.

The [first run](joined-stock/time.json) overlapped the control
audit. The [second](joined-stock/repeat.json) and [third](joined-stock/third.json)
ran after the audit. The largest increases in the first two
runs occurred on different cases at 24 segments. On plain
stock in the first order the tool evaluation ratio was 1.122
then 0.965. For fully rounded stock in reverse order the
capture ratio was 0.957 then 1.175.

| Run | Segments | Stock capture ms | Stock edit µs | Push µs | Pull µs | Tool capture ratio | Tool evaluation ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 24 | 9.078 | 48.82 | 28.79 | 64.78 | 0.978 | 0.996 |
| 1 | 48 | 8.767 | 48.34 | 28.81 | 65.27 | 1.003 | 0.987 |
| 2 | 24 | 9.835 | 49.02 | 29.02 | 69.58 | 0.946 | 0.985 |
| 2 | 48 | 9.546 | 49.13 | 29.08 | 66.01 | 0.984 | 0.997 |
| 3 | 24 | 9.595 | 48.99 | 28.81 | 65.08 | 0.976 | 0.994 |
| 3 | 48 | 9.234 | 49.05 | 28.80 | 66.93 | 0.992 | 0.969 |

In the third run those two ratios were 1.038 and 1.073.
No case increased by more than 9% in that run. Peak worker
memory across the three runs was 6,148–8,436 KiB on the
baseline and 6,192–8,636 KiB on the candidate. The runs do
not establish a general speedup. The cost of preparing a
new tool evaluation still dominates the stock update.

## Reproduction

Use the [manifest](joined-stock/suites.json) for digests.
Build the previous example at `dae94690` in a separate
checkout and set `old` to the saved executable. The archived
previous binary was built at `cfe290cb` with identical Rust
sources. Run the scripts from this results checkpoint. Save
the study executable before running the default suites.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
root=$(mktemp -d)
d="$root/stock"
mkdir "$d"
for name in joined-caps joined-placement bore-web; do
    ln -s "$PWD/docs/results/$name" "$root/$name"
done
python scripts/check_joined_stock.py docs/results/joined-stock-screen
cargo test --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
p="$root/study"
cp target/release/examples/joined_bores "$p"
maturin develop --release --locked --uv
sha256sum "$p" python/dcad/_dcad*.so
python scripts/validate_joined_stock_motion.py "$p" "$d/motion.json"
python scripts/validate_joined_stock.py "$p" "$d/step.json" step
python scripts/validate_joined_placement.py "$p" "$d/placed.json"
for source in fresh fresh-confirm; do
    python scripts/validate_joined_replay.py "$p" "$d/$source.json" "$source"
done
python scripts/validate_joined_replay.py "$p" "$d/phase.json" phase || test $? = 1
python scripts/probe_joined_reuse.py "$p" docs/results/joined-caps/phase.json "$d/rotation.json"
python scripts/probe_joined_guard_pose.py "$p" "$d/pose.json"
for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$root/guard$suffix.json" --mode static $flag
done
python -m pytest -q tests/test_bore_web.py tests/test_drilled_rounds.py tests/test_two_drilled_rounds.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for name in time repeat third; do
    python scripts/time_joined_stock.py "$old" "$p" "$d/$name.json"
done
python scripts/check_joined_stock_motion.py "$d" --guards "$root" --write-guards --baseline "$old"
python scripts/check_joined_stock_motion.py docs/results/joined-stock --compare-prior
```

All nine focused example tests and 33 focused Python tests
passed. The default suites passed 1,165 Rust tests and 368
Python tests. Four Rust tests were ignored and five Python
tests needed CUDA and nvdiffrast.

The production extension `python/dcad/_dcad.abi3.so` retained
SHA-256 `15d52cef9f19e31d557e762e4cd3f30f362bcf91b911751e762536964cdd8515`.
The environment used AMD EPYC 9V74, Python 3.12.14, Rust 1.100.1,
CadQuery 2.8.0 and CPU PyTorch 2.16.0. No GPU, reconstruction
or commercial kernel comparison ran. The next step is an
[owned capture](../kernel-targets.md#owned-capture-for-joined-openings)
for the solver. Seed 364877 remains reserved.
