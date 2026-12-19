# Persistent captures for joined through-bores

Round 54 adds a [typed Rust capture](../../crates/vcad-kernel/src/joined_replay/capture.rs)
to the `joined-bore-study` feature at `eb39d084` against
`bea7a92a`. The [protocol](../kernel-targets.md#owned-capture-for-joined-openings)
tests the lifetime needed for a solver to accept an edit,
evaluate a loss and run backward later. This is a kernel
interface. The public dcad program, PyTorch bridge and
exact-mode refusal remain unchanged.

## What survives a trial

A `Capture` retains the originating program by shared
ownership, the exact inputs, settings, analytic solid, topology
signature, world positions and split normals. A gradient-enabled
capture also retains the material plan and the tool and pose
linearization. The same Rust routines serve the previous
borrowed evaluations and these handles. The chain of references
goes from a result to its source data. No mutable shared
current state, self-reference or leaked builder is needed.
The example requires the handle to be `Send + Sync + 'static`.

A trial checks the new inputs against the original plan.
For unchanged ordered tool bits it shares the local tool
evaluation. Changed tools require a new local evaluation.
After the mesh checks, both paths build a new analytic shell
at the requested dimensions, drills and pose. The capture
checks the signature, wall and cap owners and each directed
rim station against the retained positions to 1e−7 mm. It
keeps the shell for direct STEP serialization. No backward
call constructs a solid. A failed trial returns an error
without replacing the accepted result.

Forward reuse requires the same program allocation, exact
input bits including signed zeros, circle and height settings,
requested signature when supplied and sufficient gradient
retention. A value-only result keeps its shell and output
buffers. It rejects trial and derivative calls. The study
accepts 24 or 48 circle segments with one axial span. The
standard Python default of two height segments is outside
this interface. Ordered layout equality compares face tags,
indices, signature and buffer sizes separately from forward
reuse. Two different accepted parameter vectors can have
identical layouts.

## Evidence

The [worker](../../crates/vcad-kernel/examples/joined_bores/owned.rs)
drops the builder's external reference before the first
derivative. It accepts the combined [stock edit](joined-stock-screen.md),
checks the parent again, drops the parent, tries invalid
edits on the child and then differentiates and exports the
child. Rejected inputs include a stock edge through a drill,
two tangent bores and the high side of the quarter-circle
subdivision change on one and four vertical rounds. Compare
the positions, split normals and pullback before and after
rejection. Focused tests additionally cover equal values on
a different program, an altered signature, stale parameters,
incompatible settings, invalid forces and a value-only child
with both a changed tool and changed stock.

The [cohort](joined-capture/capture.json) has 232 ordered
programs including 58 on plain stock. Compare both resolutions
and both stock settings. At each state compare the unrounded
fields, display coordinates, ordered connectivity, every
forward basis field and the reverse contraction with the
[borrowed map](joined-stock.md) by exact equality. Apply
a mixed linear and quadratic position and split-normal loss.
The [independent rerun](joined-capture/motion.json) checks
the borrowed map against the local support geometry, complex
step for the tools, rigid motion, same-plan stock differences
and a separate placed build. Equality carries that evidence
to the owned path. The study does not independently perturb
each input through the more expensive shell-owning trial.

All 13,688 directions across 928 states matched. There
were 14 active directions on each plain box and 15 on each
rounded box. The median maximum adjoint discrepancy within
a state was 3.11e−15 and the worst was 3.98e−13. The
independent stock checks passed all 1,740 fine volume slopes.
The fully rounded radius still misses the 1% slope gate on
116 coarse states. The known [near-contact conditioning](joined-gradients.md)
remains outside this lifetime change.

The [validation driver](../../scripts/validate_joined_capture.py)
writes STEP from the edited 48-segment capture and reads it
back in OCCT. Both capture settings serialize the accepted
solid. Only the fine capture is reimported. Check one valid
solid, relative volume error below 1e−8, circular supports,
shared generators, endpoints, centers and 17 samples on
each edge against both incident supports to 1e−6 mm.

All 232 edited exports passed. The largest relative volume
error was 8.89e−16. Maximum edge support error was 1.25e−14 mm
and maximum junction error was 4.90e−14 mm. The measured STEP
geometry matched the [earlier independent export](joined-stock/step.json)
on every case. This compares the reimported shape measurements.
STEP byte ordering may differ.

## Reuse controls

The [development](joined-capture/fresh.json), [prior
confirmation](joined-capture/fresh-confirm.json) and
[angle](joined-capture/phase.json) edits now exercise the
owned trial method. Compare the f32 vertices and volume with
independent rebuilds and retain the original triangle order.
The archived phase driver still predicts eight superseded
switches on larger rotations. Keep these failure flags and
check each new prediction with the [independent cap boundary
test](joined-capture/rotation.json). The [oblique test](joined-capture/pose.json)
checks safe areas directly in the unposed plane.

At each resolution, all 5,568 signed tool edits passed.
The frozen plan retained correspondence through 104 changes
to fresh layouts. On the 352 larger rotations the trial
accepted 230 and rejected all 122 inversions. The eight
differences from archived predictions were all at −1°.
The boundary checks confirmed that the new schedule avoided
those switches. The oblique sweep accepted 56 and rejected
40, agreeing with the independent area test to 4.27e−14 mm².
All [116 public controls](joined-capture/guards.json)
retained their previous results.

## Costs

The [first](joined-capture/time.json), [repeat](joined-capture/repeat.json)
and [third](joined-capture/third.json)
runs pin workers to one CPU and alternate the previous and
new borrowed paths over eight blocks on each of eight ordered
1.875° cases. Discard the first two blocks. Each block also
measures the new owned path. Compute medians within case and
then across cases. A push is the median of the active stock
directions. A pull returns every active input. Both are timed
at the original and edited stocks. Serialization and Python
validation are outside the kernel timers. STEP has its own
timer.

The owned initial call includes box construction, material
capture, tool evaluation and construction of the accepted
analytic shell. The edited child shares the local tool
evaluation and constructs a new shell. The earlier borrowed
stock update transforms only the mesh of an existing tool
evaluation. Only like-for-like borrowed costs enter the
regression ratios.

| Run | Segments | Capture ms | Trial ms | STEP ms | Borrowed mesh edit µs | Push µs | Pull µs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First | 24 | 28.31 | 8.63 | 0.858 | 50.2 | 30.1 | 65.6 |
| First | 48 | 26.00 | 8.36 | 0.825 | 50.6 | 31.4 | 57.0 |
| Repeat | 24 | 25.39 | 7.84 | 0.810 | 50.3 | 29.8 | 54.9 |
| Repeat | 48 | 25.02 | 8.12 | 0.801 | 49.8 | 30.2 | 53.6 |
| Third | 24 | 26.02 | 8.66 | 0.802 | 49.9 | 29.9 | 58.6 |
| Third | 48 | 25.52 | 8.34 | 0.807 | 49.7 | 30.0 | 55.5 |

For the borrowed controls, median candidate to prior ratios
ranged from 0.961 to 0.982 for capture, 1.013 to 1.026 for
mesh replay, 1.018 to 1.038 for push and 0.737 to 0.876 for
pull. The largest push slowdown was 18.4% on a reversed
single round in the first run. It fell below 1% in the
second, when reversed vertical rounds rose to 12.0%.
The third run stayed below 7% on every push. The lower
pull medians were concentrated on smaller stocks. On the
fine fully rounded box, ratios ranged from 0.86 to 1.07.
Individual calls also varied widely, including a 2.21 ms
prior pull on this box. The derivative math is unchanged.
Worker allocation histories differ because the new worker
also runs owned trials. These data do not isolate a speedup.

Across the three runs, the highest resident sizes were
7,968 KiB in the previous worker and 9,344 KiB in the
worker exercising both paths. These are process peaks.
The much larger cost of a trial that builds and verifies
a shell compared with mesh replay matters for line searches.
Measure the fraction of rejected trials before deciding
whether to defer shell construction to acceptance.

## Reproduction

Build the prior example at `bea7a92a` separately and set
`old` to a saved copy. The measured previous binary came
from `c35df062` with the same native sources. Build the new
example at `eb39d084` and use the scripts from this results
checkpoint. See the [manifest](joined-capture/suites.json)
for exact digests and suite outcomes. The validator checkpoints
completed input rows and can resume on the same revision.
The phase driver exits one for the known eight archived
layout differences. The checker verifies their classification.
Use `--compare-prior` to require exact STEP metrics on the
archived platform.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
root=$(mktemp -d)
d="$root/capture"
mkdir "$d"
for name in joined-stock joined-caps bore-web; do
    ln -s "$PWD/docs/results/$name" "$root/$name"
done
python scripts/check_joined_stock_motion.py docs/results/joined-stock --compare-prior
cargo test --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
p="$root/study"
cp target/release/examples/joined_bores "$p"
maturin develop --release --locked --uv
sha256sum "$p" python/dcad/_dcad*.so
python scripts/validate_joined_stock_motion.py "$p" "$d/motion.json"
for mode in capture fresh fresh-confirm pose; do
    python scripts/validate_joined_capture.py "$p" "$d/$mode.json" "$mode"
done
python scripts/validate_joined_capture.py "$p" "$d/phase.json" phase || test $? = 1
python scripts/probe_joined_reuse.py "$p" docs/results/joined-caps/phase.json "$d/rotation.json"
for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$root/guard$suffix.json" --mode static $flag
done
python -m pytest -q tests/test_bore_web.py tests/test_mesh_layout.py tests/test_drilled_rounds.py tests/test_two_drilled_rounds.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for name in time repeat third; do
    python scripts/time_joined_capture.py "$old" "$p" "$d/$name.json"
done
python scripts/check_joined_capture.py "$d" --guards "$root" --write-guards --baseline "$old"
python scripts/check_joined_capture.py docs/results/joined-capture --compare-prior
```

Ten feature tests and 39 focused Python tests passed.
The default Rust suite passed 1,165 tests with four ignored.
The Python suite passed 368 tests with five skips requiring
CUDA and nvdiffrast.

The rebuilt production extension `python/dcad/_dcad.abi3.so`
retained SHA-256 `15d52cef9f19e31d557e762e4cd3f30f362bcf91b911751e762536964cdd8515`.
The environment used an AMD EPYC 9V74, Rust 1.100.1, Python
3.12.14, CadQuery 2.8.0 and CPU PyTorch 2.16.0. No GPU or
commercial comparison ran. The [next milestone](../kernel-targets.md#binding-joined-openings-to-the-dcad-program)
is the real dcad program and expression binding. The
integrated evaluation seed 364877 remains unused.
