# Controlled recovery on joined through-bores

Round 57 connects [TrustRegionAdam](../../python/solidgrad/optim.py)
to the experimental [PyTorch capture](joined-torch.md).
The tested solver is `aaf27426` on `f5268051`. All 96
development fits recovered their selected parameters within
0.001 mm or 0.001°. OCCT reimported all 96 best-fit STEP
files as single valid solids. The [protocol](../kernel-targets.md#joined-openings-in-the-optimizer)
uses exact 3D point correspondences, known stock type and
known inactive parameters. It does not test image inference,
feature discovery, noisy scans or global convergence.

## Using the retained plan

Use the [opt-in extension](joined-torch.md#calling-the-study-build)
and a compiled joined program `p`. The same one-span, 24 or
48 segment restrictions apply. For a scalar mesh loss and
an initial float64 parameter vector `x` use

```python
from dcad import TrustRegionAdam, _dcad

q = _dcad.capture_joined(p.rust_program, x.tolist(), 48, 1)
solver = TrustRegionAdam(p, circle_segments=48, height_segments=1)
result = solver.optimize(x, loss_fn, initial_capture=q)
step = result.best_capture.export_step_bytes()
```

The first forward validates the handle against the originating
program, settings and parameters after bound projection.
Supplying `initial_capture` fixes topology and ordered mesh
layout throughout the fit. A proposed parameter vector must
pass the accepted parent's trial method and the layout check
before the loss runs. Every valid trial gets a no-grad loss
evaluation even with the ratio limit disabled. Only an
accepted child may replace the parent. The next gradient
evaluation must reuse that handle. An exhausted step restores
the parent, parameters, auxiliary tensors and pre-step Adam
state, then halves the learning rates for this run. A
shortened step keeps the accepted parameters and restores
the moments that preceded the full proposal. There is no
finite-difference retry on this analytic path.

The result retains `best_capture` and `final_capture` for
`best_theta` and `theta` respectively. `best_extras` holds
copies of auxiliary tensors in parameter-group order at the
best loss. The ordinary path still uses fresh trial captures.
Both paths now reject a nonfinite current loss explicitly,
record trial outcomes and loss rejections, and keep the
learning rate changes local to the optimization run.

## Baseline and safety

The [baseline](joined-solver/before.json) and
[repeat](joined-solver/after.json) use all eight ordered
1.875° programs at both resolutions. Ordinary exact capture
explicitly refused all 16 cylinder intersections each time.
The experimental initial and independently rebuilt edited
captures had equal signatures but different plan identities
in all cases. A child evaluated on the parent preserved
the layout in all 16. The original optimizer tried to build
fresh geometry for each proposal and discarded the cached
capture after exhausting the backtracking budget.

The [regression tests](../../tests/test_joined_solver.py)
cover a loss rejection followed by a shortened step and two
exhausted searches after an accepted step. They inspect
the actual Adam step counter and first and second moments,
the learning rates, the auxiliary parameters, the parent
identity and the best fit. A fillet subdivision change is
rejected before an indexed loss. A nonfinite trial cannot
win even when no ratio limit applies. Other cases exercise
a nonfinite current loss, stale inputs and a worse last
iterate whose retained solid must differ from the best one.

## Recovery design

The [driver](../../scripts/validate_joined_solver.py)
constructs noiseless targets using the [independent disk
intersection and arc formulas](../../scripts/validate_joined_motion.py)
and a separate rigid transform. It finds the nearest vertex
for each of the 384 distinct initial stations on the two
rims, requires unique matches within 1e−7 mm and holds these
indices fixed. The objective is the mean squared Euclidean
distance to the target points in mm². The reference uses
the same station convention as the kernel. It supplies
considerably more information than unlabeled surface samples.

At each resolution test plain, one vertical round, four
vertical rounds and fully rounded boxes in both orders.
The initial dimensions are 12 × 10 × 8 mm, fillet radius
1.25 mm where applicable and tool radii 1 mm, 1.9 mm apart.
Fix every unselected input at its initial value using equal
lower and upper bounds. Fit height within [7.5, 8.5] mm,
an active radius within [0.96, 1.08] mm and yaw within
[−2, 2] degrees. CPU float64 Adam uses betas (0, 0.95),
no gradient clipping, a 1.25 loss ratio limit, six attempts
per step, an objective tolerance of 1e−9 mm² and 200 steps.
Zero first-moment decay coefficient removes momentum from
these short controlled runs. The separate state tests use
the default Adam betas.

| Series | Changes to target | Learning rate | Recovered | Iterations | Median fit time |
| --- | --- | ---: | ---: | ---: | ---: |
| [Height](joined-solver/height.json) | +0.137 mm | 0.06 | 16/16 | 7 | 93 ms |
| [First radius](joined-solver/radius.json) | +0.023 mm | 0.01 | 16/16 | 7 | 161 ms |
| [Yaw](joined-solver/yaw.json) | +1.37° | 0.6 | 16/16 | 7 | 96 ms |
| [Coupled](joined-solver/coupled.json) | Height +0.137 mm, first radius +0.023 mm, yaw +0.237° | 0.03 | 16/16 | 29–59 | 1.83 s |
| [Varied placement](joined-solver/vary.json) | Height, first radius and yaw, signed changes below | 0.03 | 16/16 | 27–70 | 1.21 s |
| [Order control](joined-solver/second.json) | Coupled, moving the second radius | 0.03 | 16/16 | 29–59 | 1.52 s |

The last two series are follow-up development tests.
Seed 814563 generated four additional stock and tool
configurations with unequal radii, overlap 0.09–0.24 mm,
varying pitch, yaw and translation. Use both orders and
both resolutions. Draw signed height, radius and yaw offsets
of magnitude 0.07–0.17 mm, 0.011–0.022 mm and 0.12–0.35°.
Keep all cases. These are repeated parameter recovery
experiments on a small set of related shapes.

The first coupled fits took 29 iterations in one order and
59 in the other. The first tool refers to a different bore
after reversing the order. The second-radius control pairs
each trial with the same physical edit in reverse order.
All 16 pairs took identical iteration counts. Their largest
fitted parameter difference after swapping tool slots was
2.78e−17. The iteration difference tracks which bore moves
under the combined radius and yaw change.

## Outcomes and cost

The maximum recovered errors across all series were
2.33e−5 mm in height, 3.09e−5 mm in radius and 1.54e−4°
in yaw. The largest discrepancy between retained positions
and independently reconstructed rim points at the reported
best or last vector was 1.25e−14 mm. The exported solid
checks use the fitted dimensions. Maximum relative volume
error was 4.45e−16, incident support error 8.0e−15 mm and
junction error 7.33e−15 mm.

All 96 fits stopped at the objective tolerance. There were
2,538 gradient evaluations including the 96 initial handles,
3,380 trial evaluations and 5,918 total loss calls. All
2,442 accepted children were reused. There were 938 loss
rejections and 938 shortened steps. These fits triggered
no layout or geometry rejections and no exhausted searches.
The focused tests exercise those safety paths. Each archived
history row records loss, backtracks, layout rejections, loss
rejections, trial acceptance and no-grad loss calls. A null
acceptance entry means the current fit met tolerance before
a step was proposed.

The initial control measured 25.51 ms median for independent
capture and 7.96 ms for a stock trial. The repeat measured
25.28 and 8.12 ms. Ordinary refusal took 7.80 and 7.63 ms.
Each control is one traversal of 16 cases. Fit times in
the table include Adam setup and the first gradient through
the last iteration. They exclude initial capture, target
construction, STEP and OCCT. The first case in each process
includes cold PyTorch optimizer startup. The four primary
series ran concurrently with one CPU affinity per worker.
Follow-ups also shared the machine with regression checks.
Peak worker RSS reached 797,488 KiB including PyTorch and
CadQuery. Costs are indicative and no baseline solver
speedup is claimed.

## Reproduction

The [manifest](joined-solver/suites.json) records both
extensions and test results. The [probe](../../scripts/probe_joined_solver.py)
can run on the previous revision with the driver copied in.
Use `f5268051` for `before.json`, then `aaf27426` and the
scripts from the results checkpoint for the other measurements.
The solver change is Python only. The Rust worker is the
unchanged [round 56 reference](joined-torch.md#reproduction).
Run the opt-in checks in a fresh Python process. After running
the solver measurements restore the default extension. The
second-radius follow-up used an isolated opt-in wheel with
the same binary digest. The recovery driver checkpoints each
fit for a matching revision, extension, settings and CPU.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
root=$(mktemp -d)
d="$root/solver"
mkdir "$d" "$root/default"
for name in joined-torch bore-web; do
    ln -s "$PWD/docs/results/$name" "$root/$name"
done
maturin develop --release --locked --uv --features extension-module,joined-bore-study
sha256sum python/dcad/_dcad*.so
# Run the baseline probe in the previous checkout with the supplied driver.
python scripts/probe_joined_solver.py "$d/before.json"
# Run the remaining commands in the solver checkout with the same feature build.
python scripts/probe_joined_solver.py "$d/after.json"
cargo build --release --locked -p dcad-core --features joined-bore-study --example joined_program
python scripts/check_joined_torch.py docs/results/joined-torch --compare-prior
python scripts/validate_joined_torch.py target/release/examples/joined_program "$root/torch.json"
python -m pytest -q tests/test_joined_solver.py tests/test_joined_torch.py tests/test_mesh_layout.py
run_web_controls() {
    for flag in '' --reserved --confirm; do
        suffix=${flag/-/}
        python scripts/validate_bore_web.py "$1/guard$suffix.json" --mode static $flag
    done
}
run_web_controls "$root"
python -m pytest -q -rs tests
for mode in height radius yaw coupled vary second; do
    python scripts/validate_joined_solver.py "$mode" "$d/$mode.json"
done
maturin develop --release --locked --uv
sha256sum python/dcad/_dcad*.so
run_web_controls "$root/default"
python -m pytest -q -rs tests
python scripts/check_joined_solver.py "$d" --guards "$root" --write-guards
python scripts/check_joined_solver.py docs/results/joined-solver
```

The [checker](../../scripts/check_joined_solver.py) verifies
the solver histories and parameter bounds, recomputes the
loss and analytic reference at the fitted vectors, and checks
the reimported geometry. A [fresh PyTorch rerun](joined-solver/torch.json)
matched the prior 928 states, 10,904 gradient entries and
232 STEP measurements after removing timings. Both the
[opt-in](joined-solver/guards.json) and [default](joined-solver/default.json)
builds preserved all 116 public controls.

All 16 focused tests passed. The full Python suites passed
378 tests with the feature and 368 after restoring the
default extension. Five GPU tests were skipped on each
build. The default build also skipped the two opt-in test
modules. No Rust code changed. The [prior default Rust suite](joined-torch/suites.json)
had 1,165 passes and four ignored tests. The AMD EPYC 9V74
environment used Python 3.12.14, CadQuery 2.8.0 and CPU
PyTorch 2.16.0. GPU and commercial comparisons remain
unverified. The [next milestone](../kernel-targets.md#integrated-joined-opening-evaluation)
combines the separate checks before using seed 364877.
The 116 coarse slope misses and ordinary near-contact
conditioning issue remain.
