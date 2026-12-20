# Joined through-bores through PyTorch

Round 56 exposes the [dcad graph binding](joined-program.md)
to the two existing [PyTorch mesh functions](../../python/solidgrad/autograd.py)
through a [feature-gated PyO3 handle](../../crates/solidgrad-py/src/joined.rs).
The tested code is `b83d8833` on `6f60e56c`. The
[protocol](../kernel-targets.md#joined-openings-through-pytorch)
covers first-order CPU gradients, reuse and exchange. This
study leaves the ordinary capture path unchanged. It does
not yet integrate the optimizer.

## Calling the study build

Build with `--features extension-module,joined-bore-study`.
The explicit feature list needs both entries. An initial
build with just `joined-bore-study` omitted the extension
feature and failed to link libpython on this machine.
Use a new Python process after replacing the extension.

```python
import torch
from dcad import _dcad

# p is a compiled program from the joined through-bore domain.
# x is a list of parameters in its declared order.
theta = torch.tensor(x, dtype=torch.float64, requires_grad=True)
q = _dcad.capture_joined(p.rust_program, x, 48, 1)
v, f, n, attr, owners, meta = p.forward_with_normals(
    theta, circle_segments=48, height_segments=1, pre_captured=q,
)
(v.square().mean() + n[:, 0].mean()).backward()
```

The same `pre_captured` argument works with `p.forward`.
An edit uses `child = q.trial(edited)`, followed by forward
with that exact vector and the child handle. Export
`child.export_step_bytes()` after acceptance. Capture and
trial accept `retain_for_grad=False` for value-only results.
Those can be used under `torch.no_grad()` but cannot be
differentiated or used to start further trials. A fresh
capture can choose a different material plan. Only handles
from the same plan can pass the joined layout check.

This optional handle supports the mesh interfaces at runtime.
The ordinary Python stubs describe the default extension.
Signed distances, simulation properties, second derivatives,
other height settings and arbitrary graphs are outside this
study. The [graph restrictions](joined-program.md#recognizing-the-authored-construction)
and all existing material and orientation guards apply.

## Buffer and derivative checks

The [driver](../../scripts/validate_joined_torch.py) builds all
232 serialized graphs. It checks both circle settings and the
original and edited stocks. A [separate Rust process](../../crates/solidgrad-core/examples/joined_program.rs)
constructs the same two states from the physical inputs and
returns arrays without going through the dcad binding or
Python byte conversion. Compare ordered positions, indices,
split normals and triangle owners directly. The attribute
index is the corner number in triangle order. The f32 test
checks the cast from native f64 output with gradients disabled.
It does not establish the accuracy of fitting f32 parameters.

All [928 states](joined-torch/torch.json) matched exactly,
including 593,920 vertices and 3,563,520 split corners.
The driver records a hash of the five buffers for each state.
The [previous Rust gradients](joined-program/program.json) are
matched by cohort, ID, order, angle, stock, dimensions and
placement. Different cohorts reuse some numeric IDs.
The full key and serialized graph digest are both checked.

The PyTorch objective is a weighted sum of all position and
normal components plus their squared norms divided by 4,096
and 32 respectively. The [weight sequence](../../scripts/validate_joined_gradients.py)
uses different offsets for each field. All 10,904 mixed
gradient components matched the archived native values
exactly. Backward on the retained graph repeated exactly.
The separate position-only forward gave the same position
gradient. The maximum component difference between the
combined backward and the sum of position and normal
backwards was 1.85e−13, with a median state maximum of
1.61e−15. The bridge passes `probe_h` for compatibility.
The native pull does not use numerical probes.

The [focused tests](../../tests/test_joined_torch.py) additionally
check a nonlinear parameter shared by the tool and pose,
an unused parameter, central differences at 1e−5, repeated
backward after dropping parent and program references,
stale parameters including signed zero, settings, signature,
different programs, a min tie, a blind drill, invalid
cotangent lengths and NaNs. A subdivision change is
rejected and the original objective and derivative repeat.

## Geometry and guards

Volume follows the ordinary dcad contract of signed mesh
volume. Independent NumPy tetrahedral sums differed by at
most 1.03e−12 mm³. The surface census uses the accepted
analytic B-rep. Every box had six planes, two bore cylinders
and a cylinder for each rounded edge. Fully rounded stock
also had eight spheres. The analytic surface flag describes
those supports. It does not guarantee smoothness across a
topology change or measure discretization error.

The parent was released before the edited state was tested.
After rejecting a width of 1 mm, OCCT reimported all 232
edited fine-resolution exports as single valid solids.
The largest relative volume error was 8.89e−16, incident
support error 1.25e−14 mm and junction error 4.90e−14 mm.
All recorded measurements matched the previous Rust exports.

The [oblique replay](joined-torch/pose.json) compared
the same unequal tools, both orders, four stocks and six
signed angle magnitudes with the [independent orientation
checks](joined-capture/pose.json). At each resolution all
56 safe rotations passed, all 40 inversions failed at the
same triangle, and all eight resets succeeded. The original
positions and normals stayed unchanged through every trial.
The [feature](joined-torch/guards.json) and [default](joined-torch/default.json)
extensions reproduced all 116 ordinary public controls each.

This is a bridge test. The earlier [116 coarse radius
slope misses](joined-stock.md) and [968 of 2,784 ordinary
tool difference misses](joined-gradients.md) per state and
resolution near contact are still open.

## Costs

The [probe](../../scripts/probe_joined_torch.py) pins both
workers to one CPU, alternates the dcad Rust and Python
calls on eight ordered 1.875° cases and discards two of
eight blocks. Report medians within each case and then
across cases. Pool both stock states for the buffer and
gradient timings. See [first](joined-torch/time.json),
[repeat](joined-torch/repeat.json) and [third](joined-torch/third.json).

| Run | Segments | Capture ms | Trial ms | Width refusal µs | Buffers µs | Forward µs | Backward µs | Native part µs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First | 24 | 25.21 | 7.77 | 18.2 | 7.1 | 190 | 389 | 60.4 |
| First | 48 | 24.75 | 7.80 | 20.0 | 6.9 | 211 | 391 | 60.1 |
| Repeat | 24 | 25.22 | 7.88 | 17.1 | 6.8 | 184 | 375 | 57.1 |
| Repeat | 48 | 25.23 | 7.93 | 16.7 | 6.8 | 173 | 369 | 58.1 |
| Third | 24 | 25.13 | 7.79 | 19.1 | 7.1 | 214 | 390 | 61.9 |
| Third | 48 | 24.90 | 7.91 | 18.1 | 7.0 | 196 | 368 | 61.5 |

Capture includes graph binding and construction, starting
from a compiled program. Trial includes rebuilding the
accepted analytic shell. Buffers time materialization of
the five Python bytes objects separately. Forward includes
validation and tensor copies from a retained handle.
Backward times `torch.autograd.grad` on the mixed loss,
including the loss backward, gradient conversion and native
call. The native part includes force decoding and the fused
pullback. Median per-case Python to Rust ratios ranged
from 0.965 to 0.996 for construction and 0.954 to 0.994
for stock trials. The largest per-case ratios were 1.0584
and 1.0469. Worker histories and overhead differ. These
differences do not establish a speedup. Peak Python process
RSS reached 712,908 KiB including PyTorch and CadQuery.

An early width rejection costs far less than rejecting
an inversion after moving the drills. The latter medians
were 8.60 and 9.11 ms at 24 and 48 segments respectively
in the separate oblique run. Accepted rotations took 18.52
and 17.09 ms. Those single-sweep values include checking
the result or exception and were measured alongside other
work. They are indicative only.

In handle metadata, `build_ms` times the final analytic
shell and `capture_ms` covers the remaining native evaluation.
Backward reports one fused pullback and a total. There are
no separate synthesis and contraction phases.

## Reproduction

Use the [suite manifest](joined-torch/suites.json) for exact
digests. Use the code at `b83d8833` and the drivers from the
results checkpoint. Run in an isolated development environment.
The main sweep checkpoints after each case and checks the
revision, native worker, extension, PyTorch and inputs on resume.
The checker can audit archived rows with the default build.
Use `--compare-prior` for exact OCCT measurements on this
platform.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
root=$(mktemp -d)
d="$root/torch"
mkdir "$d" "$root/default"
for name in joined-program joined-capture bore-web; do
    ln -s "$PWD/docs/results/$name" "$root/$name"
done
python scripts/check_joined_program.py docs/results/joined-program --compare-prior
maturin develop --release --locked --uv --features extension-module,joined-bore-study
cargo test --release --locked -p dcad-core --features joined-bore-study --lib joined::
cargo build --release --locked -p dcad-core --features joined-bore-study --example joined_program
p="$root/study"
cp target/release/examples/joined_program "$p"
sha256sum "$p" python/dcad/_dcad*.so
python -m pytest -q tests/test_joined_torch.py
python scripts/validate_joined_torch.py "$p" "$d/torch.json"
python scripts/probe_joined_torch.py "$p" "$d/pose.json" --pose
run_web_controls() {
    for flag in '' --reserved --confirm; do
        suffix=${flag/-/}
        python scripts/validate_bore_web.py "$1/guard$suffix.json" --mode static $flag
    done
}
run_web_controls "$root"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast
for name in time repeat third; do
    python scripts/probe_joined_torch.py "$p" "$d/$name.json"
done
maturin develop --release --locked --uv
sha256sum python/dcad/_dcad*.so
python -c 'import dcad._dcad as d; assert not hasattr(d, "capture_joined") and not hasattr(d, "JoinedCaptureHandle")'
run_web_controls "$root/default"
python -m pytest -q -rs tests
python scripts/check_joined_torch.py "$d" --guards "$root" --write-guards
python scripts/check_joined_torch.py docs/results/joined-torch --compare-prior
```

The default Rust suite passed 1,165 tests with four ignored.
All five Rust binding tests and five focused PyTorch tests
passed. The full opt-in Python suite passed 373 tests. The
restored default build passed 368. Both skipped five GPU
checks requiring CUDA and nvdiffrast. The default build also
skipped the opt-in test module. Its extension matched the
initial SHA-256 and exposed neither experimental entry point.

The AMD EPYC 9V74 worker ran Rust 1.100.1, Python 3.12.14,
CadQuery 2.8.0 and CPU PyTorch 2.16.0. No GPU or commercial
comparison ran. The [next milestone](../kernel-targets.md#joined-openings-in-the-optimizer)
is controlled optimizer recovery. Seed 364877 remains unused.
