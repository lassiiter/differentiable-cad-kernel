# Joined through-bores in dcad programs

Round 55 connects the [owned analytic capture](joined-capture.md)
to validated dcad programs. The [adapter](../../crates/solidgrad-core/src/joined.rs)
and [worker](../../crates/solidgrad-core/examples/joined_program.rs)
are behind `dcad-core/joined-bore-study` at `9b5056f1`.
The baseline is `cae94a07`. The [acceptance criteria](../kernel-targets.md#binding-joined-openings-to-the-dcad-program)
cover the Rust side of the solver boundary. PyTorch, solver
integration and ordinary public admission remain open.

## Recognizing the authored construction

The [fixtures](../../scripts/probe_double_drilled_rounds.py)
compile to a cube, an optional blend, two successive differences,
two rotations and a translation. The [recognizer](../../crates/solidgrad-core/src/joined/graph.rs)
starts at the validated output node and follows the referenced
operands. It ignores parameter names, unused nodes and the
order in which independent nodes were created. It preserves
the actual order of the cuts.

Both tools must be upright 48-segment cylinders translated by
the two center expressions and −1 mm in Z. Cylinder height must
be the cube height expression plus a literal 2 mm, in that
order. Even a constant with the same initial height fails
this test. Otherwise a later edit could turn a through cut
into a blind cut with no warning. The outer transforms must
be X then Z rotation with literal zeros on unused axes, then
a world translation. The capture uses one axial mesh span
and 24 or 48 circle segments.

Allowed stock is a plain box, an all-edge fillet or a circular
blend selected by the fixture's vertical direction or proximity.
For the direction, a literal unit Z and 5° tolerance select
the same four edges as the typed 0.01° query on a box. For
proximity, require X and Y to be literal zero and the evaluated
Z point to stay more than 1e−7 mm from both ends inside the
origin vertical. Only this edge then has zero segment distance
under [dcad's selector](../../crates/solidgrad-core/src/program.rs).
Recheck after every trial. This excludes other valid selections
and deliberately rejects ties at a corner. The kernel still
requires two transverse intersecting drills strictly inside
the flat stock core and a compatible sampling schedule.

## Derivatives and reuse

The serialized plain program has 11 parameters. Rounded ones
have 12. The world shift is constant in these fixtures.
The adapter evaluates the author expressions for 15 physical
slots including the optional fillet radius and translation.
For each slot it calls [expression duals](../../crates/solidgrad-core/src/expr.rs)
only for referenced parameters and retains those coefficients.
A forward direction multiplies by this sparse Jacobian. A
reverse pass contracts the native geometry once and applies
the transpose, summing every use of a shared parameter.
An unused parameter gets zero. No numerical probes or shell
rebuilds enter backward.

The supported scalar subset includes constants, parameters,
negation, arithmetic, sin, cos, exp, log and strict min or max.
Ties, unsupported operators, undefined duals and nonfinite
values fail explicitly. Even value-only trials check the
expression domain. Every trial recomputes the Jacobian at its
new parameters. Reuse checks the original dcad program
allocation and every parameter bit before delegating to the
kernel's own input, settings, signature and retention checks.

The [unit tests](../../crates/solidgrad-core/src/joined/tests.rs)
mutate a [serialized example](../../crates/solidgrad-core/src/joined/one.json).
One variation shares a parameter across a squared rotation,
a second rotation and a sine translation, reorders a tool
radius, makes one center coordinate constant and leaves a
logarithm with an invalid argument unreachable. It checks
the analytic chain rule, two central steps and both the
initial and edited Jacobian. Signed zero and an unused
parameter still invalidate forward reuse. Additional controls
exercise a min tie, invalid directions, stale settings and
signature, value-only retention, graph changes, tool-axis
changes, ambiguous selection, blind cuts, coincident, tangent,
contained and separate drills.

## Measurements

The [driver](../../scripts/validate_joined_program.py) calls
the original Python model builder, passes its serialized graph
to `Program::from_json` and saves its SHA-256. The worker
compares every [program](joined-program/program.json) with
a separate typed kernel construction. Compare the initial box
and [combined stock edit](joined-stock-screen.md), both tool
orders and both circle settings. Require exact agreement of
native inputs, signature, unrounded positions, split normals,
display vertices, indices, face tags, all parameter velocities
and the original-order adjoint of a mixed linear and quadratic
loss. Reject a width of 1 mm and verify the retained pullback.
Drop the parent before exercising the edited handle.

The finite difference check uses two full value-only trials
per step and tests every position and split normal. It also
computes the difference of the quadratic loss by contracting
the secant with the average endpoint loss gradient. This
avoids subtracting nearly equal loss totals. Steps are 1e−4
and 1e−5 along a mixed dimension and angle direction in mm
and degrees. Include both tools when the overlap is at least
0.1 mm. For smaller overlaps use stock and pose alone for
this check. All individual tool columns still enter the
typed and adjoint comparisons.

All 10,904 parameter fields matched across 928 states.
The median per-state worst adjoint error was 4.33e−15,
with a maximum of 3.70e−13. All 1,856 central checks passed
the 1e−6 limit. The two directions tested across the cohort
were stock and pose on 592 states and stock, pose and drills
on 336. Smaller steps increased cancellation error.

| Step | Position median / max | Normal median / max | Loss derivative median / max |
| --- | ---: | ---: | ---: |
| 1e−4 | 3.23e−11 / 1.07e−9 | 1.56e−12 / 1.06e−9 | 4.09e−11 / 4.94e−10 |
| 1e−5 | 2.92e−10 / 9.82e−9 | 1.53e−11 / 9.85e−9 | 5.07e−10 / 6.44e−9 |

The earlier [conditioning study](joined-gradients.md) still
has 968 misses in 2,784 ordinary tool differences per state
and resolution. The [stock checks](joined-stock.md) still
have 116 coarse fully rounded radius slope failures and
1,740 passing fine slopes. The archived independent checks
were rerun and the native fields compared by exact equality.
The adapter does not change those error sources.

OCCT reimported all 232 edited 48-segment STEP exports
as single valid solids. The largest relative volume error
was 8.89e−16. Maximum incident surface error was 1.25e−14 mm
and maximum junction error was 4.90e−14 mm. All measured
geometry matched the [typed exports](joined-capture/capture.json).
All [116 public controls](joined-program/guards.json) kept
their previous results.

## Costs

The [timing script](../../scripts/time_joined_program.py)
alternates the previous typed worker and this dcad worker
pinned to the same CPU. Use the same eight ordered 1.875°
cases, eight blocks each, discarding the first two. Take
within-case medians, then medians across cases. The pull
includes both stock states. Binding starts with an already
validated program and includes the graph walk, expressions
and Jacobian. Capture includes building the stock and the
accepted world solid. Trial includes rebinding and constructing
the edited shell. Neither worker times Python, serialization
or STEP in these columns. See [first](joined-program/time.json),
[repeat](joined-program/repeat.json) and [third](joined-program/third.json).

| Run | Segments | Bind µs | Capture ms | Trial ms | Pull µs |
| --- | ---: | ---: | ---: | ---: | ---: |
| First | 24 | 3.29 | 25.58 | 8.29 | 54.3 |
| First | 48 | 2.66 | 24.42 | 8.13 | 54.5 |
| Repeat | 24 | 2.99 | 24.26 | 7.62 | 57.3 |
| Repeat | 48 | 2.59 | 24.32 | 7.76 | 55.7 |
| Third | 24 | 3.14 | 24.79 | 7.96 | 58.0 |
| Third | 48 | 3.25 | 24.81 | 7.96 | 59.7 |

The table shows dcad graph medians. For each case divide
the graph time by the typed time, including binding in the
initial capture. The six median ratios ranged from 0.977 to
1.017 for capture, 0.983 to 1.020 for trials and 0.960 to
1.026 for reverse. The largest trial slowdown was 12.4%
on the reversed vertical rounds at 48 segments. It fell
below 1% in both reruns. The largest reverse slowdown was
20.7% on reversed plain stock at 24 segments in the third
run, after ratios of 0.80 and 0.96. No case exceeded a 10%
slowdown across all three runs. The typed worker additionally
times basis directions outside the reported columns, so the
workers have different cache and allocation histories.

Peak resident sizes reached 9,488 KiB for the typed worker
and 9,584 KiB for the graph worker. These are process peaks.
For these simple expressions, binding took a few microseconds.
Constructing an analytic shell for each valid trial remains
the larger cost.

## Reproduction

Use the [suite manifest](joined-program/suites.json) for
binary and data digests. The prior executable is the
`joined_bores` example from [round 54](joined-capture.md#reproduction)
built at `eb39d084`, with identical Rust sources at `cae94a07`.
Save it as `old`. Use `9b5056f1` with the scripts from this
results checkpoint. Rows are checkpointed incrementally and
require matching inputs, revision and binary to resume.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
root=$(mktemp -d)
d="$root/program"
mkdir "$d"
for name in joined-capture bore-web; do
    ln -s "$PWD/docs/results/$name" "$root/$name"
done
python scripts/check_joined_capture.py docs/results/joined-capture --compare-prior
python scripts/check_joined_gradients.py docs/results/joined-gradients
cargo test --release --locked -p dcad-core --features joined-bore-study --lib joined::
cargo build --release --locked -p dcad-core --features joined-bore-study --example joined_program
p="$root/study"
cp target/release/examples/joined_program "$p"
maturin develop --release --locked --uv
sha256sum "$p" python/dcad/_dcad*.so
python scripts/validate_joined_program.py "$p" "$d/program.json"
for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$root/guard$suffix.json" --mode static $flag
done
python -m pytest -q tests/test_bore_web.py tests/test_mesh_layout.py tests/test_drilled_rounds.py tests/test_two_drilled_rounds.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for name in time repeat third; do
    python scripts/time_joined_program.py "$old" "$p" "$d/$name.json"
done
python scripts/check_joined_program.py "$d" --guards "$root" --write-guards
python scripts/check_joined_program.py docs/results/joined-program --compare-prior
```

The optional `--compare-prior` additionally requires identical
OCCT measurements on the archived platform. It does not compare
STEP byte order.

Five feature tests and 39 focused Python tests passed.
The default Rust suite passed 1,165 tests with four ignored.
The Python suite passed 368 tests with five skips requiring
CUDA and nvdiffrast.

The rebuilt default extension retained SHA-256
`15d52cef9f19e31d557e762e4cd3f30f362bcf91b911751e762536964cdd8515`.
The worker ran on an AMD EPYC 9V74 with Rust 1.100.1,
Python 3.12.14, CadQuery 2.8.0 and CPU PyTorch 2.16.0.
No commercial kernel or GPU comparison ran. The
[next milestone](../kernel-targets.md#joined-openings-through-pytorch)
keeps the integrated evaluation seed 364877 unused.
