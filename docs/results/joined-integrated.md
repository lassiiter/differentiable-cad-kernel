# Joined through-bores from capture to fitted STEP

Round 58 rehearses the [integrated protocol](../kernel-targets.md#integrated-joined-opening-evaluation)
on development data. The driver and opt-in kernel are
`ad945580` on `f3b8a7ab`. The [archive](joined-integrated/runs.json.gz)
contains the full inputs, settings, solver histories, measured
properties, derivative errors and per-stage times. The
[summary](joined-integrated/summary.json) groups results by
drill order and resolution. The [manifest](joined-integrated/suites.json)
records build identities and regressions.

## Scope and method

The [previous study](joined-solver.md) recovered selected
dimensions and pose on 96 controlled targets. This run changes
only height and tests the entire development cohort, including
small overlaps. It combines the 112 original ordered programs,
64 subsequent checks and 56 angle cases. The common stock is
12 × 10 × 8 mm. It is plain or has a 1.25 mm round on one
vertical edge, all four vertical edges or all twelve edges.
Two overlapping drills span both caps. The stock rotates about
X then Z in degrees and translates in world mm. Both orders
and both 24 and 48 circle settings use one axial interval.
The fixed joined wall sampling uses 96 spans per exposed arc.

The [driver](../../scripts/validate_joined_integrated.py)
captures the dcad graph with both rotations and all three
translations as parameters. The plain graph has 14 active
inputs and the rounded graphs have 15. Each solve starts
on that handle. The [solver](../../scripts/validate_joined_solver.py)
matches 384 known rim stations against a separate cosine-law
construction with a 0.137 mm taller stock. Only height can
move, in [7.5, 8.5] mm. It minimizes mean squared 3D distance
with float64 Adam, learning rate 0.06, betas (0, 0.95),
loss ratio 1.25, six backtracks, loss threshold 1e−9 mm²
and at most 200 iterations. The driver checks the handle
at every loss call and the best and last iterates against
the independent points. The integrated checks use the initial
and best handles. A height fit cannot establish recovery of
a barely intersecting pair of radii or inference from images.

The experimental [Python handle](../../crates/solidgrad-py/src/joined.rs)
now exposes ordered native forward velocities and direct
[solid observations](../../crates/solidgrad-core/src/joined.rs).
Check reciprocal half-edge incidence, one shell, two cap
holes, two reversed cylinders and the genus-one Euler count.
Check signed mesh volume, edge pairing and the cosine between
every f32-rounded triangle and its three split normals.
For both STEP reimport and a separate Open CASCADE stock
with two sequential cuts, sample 17 fractions per trim on
its adjacent supports. Compare both generators, arc lengths,
angles, centers and radii. Compare volume and centroid to
the disk-union and rounded-stock formulas. Compare centroidal
inertia in world axes at unit density using OCCT volume
properties with integration tolerance 1e−9. Both solid
measurements use OCCT, so this inertia comparison tests two
constructions with one integration implementation.

The [field checks](../../scripts/joined_fields.py) identify
wall stations and split corners by position and face support.
They reconstruct stock motion from the inset box, rigid motion
from the placed axes and tool motion by complex step on the
cosine-law station formula. Compare both native velocities
and a PyTorch reverse pass on a mixed position and normal
loss against those fields. Compute signed mesh volume gradients
by a separate reverse pass. The scale for a rate error is
the largest absolute component of the independent field.
Report absolute errors for zero reference rates. The 1%
volume slope test uses a unit floor. Rigid volume rates must
also stay below 1e−6 in absolute value.

For each tool direction use 5e−6 and 1e−6 mm multiplied by
min(1, |gap| / 5e−5 mm). At both steps retain native central
differences, ordinary differences of the independent formula
and extrapolated extended-precision differences. Stock and
pose use 1e−4 and 1e−5 mm or degrees. The threshold remains
1e−6. The radius probes also rebuild fresh at both signs of
the smaller step and compare vertex sets bidirectionally.

### Independent ownership and buffer comparison

`same_mesh_layout` includes
[originating program identity](../../crates/solidgrad/src/joined_replay/capture.rs).
A new graph binding creates another internal stock program.
The `layout` flag in the main fresh probe therefore measures
reuse compatibility. It cannot distinguish reordered buffers.
A [second pass](../../scripts/compare_joined_layout.py) replays
each archived height on its original graph, checks the signature
and directly compares position slots, f32 positions, triangle
indices, face IDs and corresponding corner normals. It measures
fresh central errors when correspondence permits. Each record
is bound to its input by SHA-256 during collection. The second
pass retains independent ownership and leaves the solver's
reuse guard unchanged.

## Results

All 464 captures and fits succeeded with no refusal. Each
stock accounts for 116 fits. Overlaps range from 1e−5 to
0.5 mm. The 232 fits per drill order each had 464 valid
initial or fitted STEP solids, 464 passing OCCT rebuilds
and 6,844 passing independent derivative checks. Every fit
accepted six steps and stopped on the seventh forward call.
The maximum height error was 1.367e−5 mm. Fixed priors
remained unchanged. Across the two orders the solver made
6,032 loss calls with no shortened steps.

| Check | Passed / measured | Worst error or observation |
|---|---:|---:|
| Paired analytic boundary | 928 / 928 | One shell, two inner wires |
| Closed oriented display mesh | 928 / 928 | Minimum corner cosine 0.9831 |
| Signed mesh volume | 928 / 928 | 0.1674% |
| STEP relative volume | 928 / 928 | 8.89e−16 |
| STEP support distance | 928 / 928 | 1.15e−14 mm |
| STEP arc length | 928 / 928 | 9.86e−14 mm |
| Independent rebuild relative volume | 928 / 928 | 6.67e−16 |
| STEP analytic centroid error | 928 / 928 | 1.09e−14 mm |
| Reimport versus rebuild inertia | 928 / 928 | 2.09e−10 relative |
| Position rate | 13,688 / 13,688 | 1.76e−9 absolute, 8.87e−12 relative |
| Normal rate | 13,688 / 13,688 | 2.07e−9 absolute, 7.50e−12 relative |
| Adjoint consistency | 13,688 / 13,688 | 3.13e−13 |
| Reverse versus independent loss rate | 13,688 / 13,688 | 3.90e−9 |
| Extended tool differences | 11,136 / 11,136 | 1.17e−8 |
| Stock and pose central differences | 16,240 / 16,240 | 4.47e−10 |
| Fine volume slopes | 6,844 / 6,844 | 0.9642% |
| Coarse volume slopes | 6,728 / 6,844 | 3.841% |

All 116 coarse misses are the stock round radius on the
fully rounded box. Each order has 58. The same issue arose
in the [native stock study](joined-stock.md). For rigid
placement the largest absolute volume rate was 1.10e−13.

### Ordinary differences and fresh triangulation

All 54,752 signed trials retained their parent layout.
The larger and smaller steps respectively missed 1e−6 on
2,096 and 1,776 of 5,568 tool directions each. Both the native
and independent ordinary differences missed on exactly the
same probes. The worst native errors were 0.425 and 0.01693.
For example, program index 167 on the fitted first radius
has a gap of −1.08804e−5 mm. The larger step is one tenth of
that gap. The error reflects the [conditioning near contact](joined-gradients.md)
and remains a failed ordinary check. Per drill order there
were 1,048 and 888 misses out of 2,784 per step.

All 1,856 fresh builds had independent program identities.
Their vertex sets agreed within 4.08e−15 mm and their f32
positions and face IDs matched exactly. **32 changed triangle
indices**, 16 in each drill order. These occurred on plain
and fully rounded stock at 1.875° for positive probes and
28.125° for negative probes, at both heights and both
resolutions. Rebuilding independently and subtracting split
normals by array index would pair unrelated corners in 32
of 928 central comparisons. For the smaller first-radius
probe, 360 of 928 fresh position differences and 360 of
896 comparable fresh normal differences missed 1e−6.
The other 32 normal comparisons are unmeasured.

### Cost and regressions

The main run took 382 seconds across four simultaneous
single-threaded workers. The separate buffer pass and some
regression jobs overlapped. These are single traversals
including cold starts, without warmup or dedicated timing
repetitions. Use them for validation cost only.

| Measurement | Median | p95 |
|---|---:|---:|
| One capture, fit and two full evaluations | 2.57 s | 5.66 s |
| Graph and initial capture | 34.0 ms | 96.4 ms |
| Solver loop | 84.7 ms | 191 ms |
| One trial | 15.7 ms | 49.8 ms |
| Native direction through Python | 65.0 µs | 184 µs |
| Retained PyTorch forward | 228 µs | 814 µs |
| Two reverse passes | 856 µs | 2,872 µs |
| STEP export, reimport and measurement | 59.8 ms | 128 ms |
| OCCT rebuild and measurement | 83.3 ms | 166 ms |

Peak process high-water memory was 808,948 KiB. All 16
coupled recovery regressions reproduced the earlier histories
and STEP observations after excluding timings and memory.
Both builds matched all 116 public web controls. The default
extension digest is unchanged. Default Rust passed 1,165
tests with four ignored, plus five focused opt-in core tests.
Python passed 379 opt-in tests and 368 default tests.
Five CUDA and nvdiffrast checks remain unverified. Two more
opt-in modules skip on the default build. This development
rehearsal leaves generalization, public admission and
broader CAD parity open.

## Reproduction

Use a clean checkout of this checkpoint. The core, Python
extension and integrated driver are identical to `ad945580`.
The final checkpoint includes the separate layout probe and
archive checker. The archived measurements use CadQuery 2.8.0,
NumPy 2.5.5, CPU PyTorch 2.16.0, Python 3.12.14, Rust 1.100.1
and an AMD EPYC 9V74 with a four-CPU quota. Use an isolated
study wheel to keep the ordinary extension available.

```bash
python scripts/check_joined_integrated.py docs/results/joined-integrated
python scripts/check_joined_solver.py docs/results/joined-solver
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
cargo test --release --locked --no-fail-fast
cargo test --release --locked -p dcad-core --features joined-bore-study --lib joined::
t=target/repeat-integrated
mkdir -p "$t/wheels" "$t/opt" "$t/default"
maturin build --release --locked --interpreter python \
  --features extension-module,joined-bore-study --compatibility linux -o "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/opt"
maturin develop --release --locked --uv
python -m pytest -q -rs tests
for flag in '' --reserved --confirm; do
  suffix=${flag/-/}
  python scripts/validate_bore_web.py "$t/default/guard$suffix.json" --mode static $flag
done
(
  export PYTHONPATH="$t/opt"
  python -m pytest -q -rs tests
  python scripts/validate_joined_solver.py coupled "$t/coupled.json"
  for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$t/guard$suffix.json" --mode static $flag
  done
  export RAYON_NUM_THREADS=1
  pids=()
  for k in 0 1 2 3; do
    python scripts/validate_joined_integrated.py "$t/dev" --shard "$k" --parts 4 &
    pids+=($!)
  done
  for job in "${pids[@]}"; do wait "$job" || exit 1; done
  python scripts/compare_joined_layout.py "$t/dev"
)
d=docs/results/repeat-integrated
python scripts/check_joined_integrated.py "$d" --collect "$t/dev" --guards "$t"
python scripts/check_joined_integrated.py "$d"
```

The web flags above refer to previous web controls. This
round makes no new reserved draw. Resume by repeating the
driver and layout commands with the same inputs, revision
and binary. Each complete program and resolution has a
separate atomic result. `--partial` on the layout script
handles completed cases while a run is in progress. Always
run it again without that flag before collection. The checker
regenerates all case IDs and inputs, requires both resolutions
and both signs, and reconstructs the reported counts and
distributions. Inspect separate ordinary and coarse misses
even when the primary checks succeed.

For the next round, keep this candidate and use a separate
empty data directory. Add `--reserved` to the integrated
driver, the layout comparison and both checker commands.
Use seed 364877 exactly once for the 32 physical pairs in
both orders. Count every refusal. Preserve ordinary exact
mode until a separate admission decision.
