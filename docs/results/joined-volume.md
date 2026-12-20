# Continuous volume and native gradients for joined openings

Round 61 adds a scalar volume and its derivatives to the
[optional joined capture](joined-api.md). Code `b434e382`
on `85caa8a0` keeps the existing mesh-volume contract. This
is a closed-form measure of the supported stock and two
intersecting through-cuts. General B-rep integration,
solid centroid and inertia derivatives remain open.

## Using the feature

Build the [optional extension](joined-api.md#using-the-feature).
With the compiled program `p` from that example, use the
following in place of a mesh loss.

```python
import torch

theta = p.initial_theta()
q = p.capture_joined(theta)
volume = p.joined_volume(theta, pre_captured=q)
gradient, = torch.autograd.grad(volume, theta)
print(volume.item(), gradient)
print(q.solid_volume, q.volume)  # continuous and triangle volumes in mm³
print(q.solid_volume_rate([1.0, 0.0]))  # height direction in this example
print(q.solid_volume_pullback(1.0))
```

Without `pre_captured`, `joined_volume` builds a new joined
capture. With an existing handle, pass its settings and exact
parameters on the original program. Use an accepted child
after a trial. The [PyTorch bridge](../../python/solidgrad/autograd.py)
supports first derivatives and returns the input tensor's
dtype and device. Use float64 for quantitative comparisons.
The gradient is in declared parameter order. A value-only
handle still exposes the scalar, but refuses derivatives.
All construction, topology and orientation checks still apply.
Tangency is outside the smooth domain.

## Why the volume changes

The [baseline](joined-volume/before.json) recomputes errors
from the [development](joined-integrated.md) and
[previously reserved](joined-reserved.md) runs. Differentiating
the signed triangle volume tracks the chosen display mesh.
Even correct vertex motion leaves discretization bias when
used as a proxy for physical volume. At 24 segments, 148
of 8,732 mesh slopes miss the 1% test with a unit floor,
all on the fully rounded stock's radius. At 48 segments
all pass that gate. Under the stricter 1e−6 absolute
continuous gradient criterion, 2,516 mesh slopes miss at
each setting. These remain separate mesh results.

The [native measure](../../crates/solidgrad/src/joined_replay/capture/volume.rs)
reads the accepted dimensions and ordered tool axes in
stock coordinates. It uses the construction's guarantee
that both tools span the stock and lie inside its flat core.
Rigid placement preserves volume. For a selected set of
vertical rounds subtract an area of (1 − π/4)r² per corner
before multiplying by height. For the fully rounded box
sum the inset core, six slabs, twelve quarter cylinders
and eight octants. With inset side lengths a, b, c, the
radius partial at fixed outside dimensions is
(2π − 8)r(a + b + c) − 2πr².

Compute the opening area as the two exposed circular sectors
plus the two triangles between their centers and shared
chord. A triangle half-angle expression gives the exposed
angles. The area derivative for either radius is its exposed
arc length. The derivative with respect to center separation
is the shared chord length, distributed along the center
line with opposite signs. This avoids subtracting large
endpoint velocities near contact. Subtract height times
the union area from the stock volume. The [graph binding](../../crates/solidgrad-core/src/joined.rs)
applies the same sparse expression Jacobian as the existing
mesh derivatives, accumulating all uses of a shared parameter.

## Evaluation


The [validator](../../scripts/validate_joined_volume.py)
replayed all 232 development and 64 earlier reserved ordered
programs at 24 and 48 segments. It captured each initial
program, then used a retained trial at the archived best-fit
height. This is a regression evaluation. Each of the 1,184
accepted states was exported to STEP and reimported again.
The analytic checks compare independent disk-lens and stock
formulas, earlier OCCT rebuilds and the new STEP solids.
All recorded boundary observations, STEP measurements, mesh
volumes and mesh slopes matched the prior data. See
[raw results](joined-volume/runs.json.gz) and the
[summary](joined-volume/summary.json).

| Check | Development | Prior reserved | Worst absolute error unless noted |
|---|---:|---:|---:|
| Continuous volume versus formula | 928/928 | 256/256 | 2.23e−16 relative |
| Versus STEP volume | 928/928 | 256/256 | 8.89e−16 relative |
| Versus OCCT rebuild | 928/928 | 256/256 | 6.67e−16 relative |
| Native forward and reverse versus reference | 13,688/13,688 | 3,776/3,776 | 2.14e−14 |
| PyTorch versus native reverse | 13,688/13,688 | 3,776/3,776 | 0 |
| Accepted signed trials | 54,752/54,752 | 15,104/15,104 | Layout retained |

Every continuous scalar and gradient component agreed exactly
between resolutions. All 20,720 ordinary stock and pose
central checks passed. The [tests](../../tests/test_joined_volume.py)
also cover a parameter shared by both tool radii and the
stock fillet, nonlinear expressions, stale parameters,
mutation after forward, incompatible captures, nonfinite
seeds and disabled gradient retention.

### Probe disagreements

Use the [same gap-limited steps](joined-integrated.md#scope-and-method).
For 7,104 tool directions per step, ordinary central
differences on accepted trial volumes missed 1e−6 on 1,528
larger and 304 smaller probes. The largest discrepancies
were 4.57e−5 and 1.83e−6. An extended-precision central
difference using only the independently calculated removed
lens-union volume gave the same aggregate miss counts.
The larger-step results agreed on every classification.
At the smaller step, 32 classifications differed and the
two estimates differed by up to 2.63e−7. Rounding can
change decisions close to threshold.

Halving each step three times and applying Richardson
extrapolation with factors 4, 16 and 64 to the extended
estimates reduced the maximum discrepancy to 9.08e−11
over 14,208 comparisons. This diagnoses truncation in the
ordinary estimates. All ordinary misses remain recorded.

### Recovering the outer fillet

The [recovery experiment](../../scripts/recover_joined_volume.py)
used the fully rounded stock at 1.875° in both drill orders.
The independent target was the volume of an OCCT rebuild with
outer radius 1.40 mm. Each fit started at 1.25 mm and held
all other values fixed. Use PyTorch gradients and scalar
Newton updates bounded to [1.05, 1.55] mm on the same initial
plan. Stop below 1e−9 mm³ residual or after eight updates.
All eight fits reached that loss threshold after four
updates and yielded valid STEP. The [histories](joined-volume/recovery.json)
show why the calibrated parameter and the exported solid
both matter.

| Objective | Segments | Fitted radius, mm | Absolute STEP discrepancy from target, mm³ |
|---|---:|---:|---:|
| Continuous | 24 and 48 | 1.400000 | < 5e−13 |
| Mesh | 24 | 1.372745 | 1.73566 |
| Mesh | 48 | 1.393442 | 0.42036 |

Both orders agreed at the displayed precision. The continuous
loss met the 1e−4 mm parameter target in all four fits. The
mesh loss missed it in all four. This one-input calibration
does not demonstrate general inverse recovery.

## Cost and controls


The [timing driver](../../scripts/time_joined_volume.py) pins a
single CPU, uses one warm-up batch and seven measured batches
per case. It runs the eight fully placed development programs
at 1.875° with both settings. Compare the previous and new
opt-in wheels in separate processes. Across three traversals
the previous build ran first, second, then first. The
[comparison script](../../scripts/compare_joined_volume_cost.py)
verifies identical mesh fingerprints. Each range spans the
three medians over 16 per-case medians. These are CPU calls
through Python on a retained handle except where indicated.

| Operation | Calls per batch | Median range |
|---|---:|---:|
| New capture | 1 | 25.4–26.1 ms |
| Accepted height trial | 1 | 7.93–8.12 ms |
| Signed mesh volume | 100 | 2.36–2.52 µs |
| Continuous volume | 1,000 | 137 ns rounded |
| One continuous direction | 1,000 | 437–442 ns |
| Continuous pullback | 1,000 | 332–339 ns |
| Mesh PyTorch forward, volume and gradient | 10 | 433–437 µs |
| Continuous PyTorch volume and gradient | 100 | 33.4–34.2 µs |

Median paired ratios ranged from 0.975 to 1.022 for capture,
0.969 to 1.012 for trials and 0.952 to 1.041 for the mesh
gradient. Individual cases exceeded a 10% increase, but none
did so throughout. The unchanged mesh volume getter showed
an unexpected ratio of 0.108 to 0.394. Comparing the two
release extensions with `nm -S -C` and `objdump -d` showed
a call to an array mapping helper inside the baseline triangle
loop and an inlined loop in the new binary. The large variation,
especially in the reversed run, precludes attributing a
portable speedup to this source change.

The full validation ran for 397 seconds with four single-threaded
workers and concurrent regression jobs. Peak per-process memory
was 849,420 KiB. The 116 ordinary web controls matched on
both builds. Both integrated archives and the optional API
archive passed rechecking. Rust passed 1,165 default tests
with four ignored plus six opt-in core tests. Opt-in Python
passed 392 tests. The first default run under contention
recorded 22.85 ms on the existing 10 ms pattern synthesis
limit in `tests/test_gradcheck.py`. The unchanged suite
passed all 369 CPU checks on an isolated rerun. Both
extensions skipped five CUDA and nvdiffrast tests. The
default skipped optional tests as well. The installed
default native binary digest is unchanged.

## Perpendicular drilling screen

A separate [ordinary-path screen](../../scripts/probe_cross_drill.py)
found a STEP accuracy issue outside the joined-pair domain.
Use a 5 mm radius, 16 mm long cylinder along Z and an
X-directed 1.5 mm drill at mid-height spanning ±7 mm.
For each Y offset, integrate the product of the two
cylinder chord lengths over their common Y interval.
Compare both an independent OCCT subtraction and the
ordinary program's STEP reimport. The [records](joined-volume/cross.json)
include both supports at 17 samples per edge.

| Offset, mm | Native STEP volume relative error | Worst trim error, mm | Failing straight trims |
|---:|---:|---:|---:|
| 0 | 1.731e−5 | 0.000978 | 184 |
| 0.35 | 1.726e−5 | 0.000978 | 184 |
| 1.5 | 1.648e−5 | 0.000978 | 180 |
| 3.4 | 1.281e−5 | 0.000978 | 184 |
| 7, separated | 3.34e−16 | 8.89e−16 | 0 |

Every STEP solid passed OCCT validity. All four actual cuts
failed both geometric gates. Every trim exceeding 1e−6 mm
was a LINE between cylindrical supports. The independent
cuts had worst relative volume error 6.05e−11 and worst
trim error 5.76e−8 mm. All eight intersecting captures
reported analytic surfaces and mesh volume errors below
0.024%. Surface classification and approximate mesh volume
alone missed the export defect. The separated control
passed STEP but its coarse mesh missed 1% with error
1.1384%, improving to 0.2853% at 48 segments.
The [existing regression](../../crates/solidgrad-booleans/tests/curved_face_classification.rs)
checks removal of material on a different transverse cut.
It cannot certify these trims. The [next priority](../kernel-targets.md#perpendicular-hole-through-round-stock)
is to trace the first loss of curve accuracy and fix or
explicitly refuse unsupported intersections.

## Reproduction

Run the [archive checker](../../scripts/check_joined_volume.py)
in the ordinary CPU environment. It needs both integrated
cohorts at their recorded paths. For a fresh comparison use
the candidate wheel and a separate unpacked Round 60 study
wheel at `$before`. The [manifest](joined-volume/suites.json)
records the actual revisions, checks and hashes. This run
used Python 3.12.14, PyTorch 2.16.0 CPU, CadQuery 2.8.0 and
Rust 1.100.1 on AMD EPYC 9V74 with a four-CPU quota.

```bash
python scripts/check_joined_volume.py docs/results/joined-volume
python scripts/check_joined_api.py docs/results/joined-api
python scripts/check_joined_integrated.py docs/results/joined-integrated
python scripts/check_joined_integrated.py docs/results/joined-reserved --reserved

export CARGO_BUILD_JOBS=2 RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/repeat-volume
d=docs/results/repeat-volume
mkdir -p "$d" "$t/opt" "$t/wheels" "$t/default"
python scripts/probe_joined_volume.py > "$d/before.json"
maturin build --release --locked --interpreter python \
  --features extension-module,joined-bore-study --compatibility linux -o "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/opt"
cargo test --release --locked -p dcad-core --features joined-bore-study --lib joined::
cargo test --release --locked --no-fail-fast
maturin develop --release --locked --uv
python -m pytest -q -rs tests
python scripts/probe_cross_drill.py "$d/cross.json"
for flag in '' --reserved --confirm; do
  suffix=${flag/-/}
  python scripts/validate_bore_web.py "$t/default/guard$suffix.json" --mode static $flag
done
(
  export PYTHONPATH="$t/opt"
  python -m pytest -q -rs tests
  for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$t/guard$suffix.json" --mode static $flag
  done
  python scripts/recover_joined_volume.py "$d/recovery.json"
  export RAYON_NUM_THREADS=1
  pids=()
  for k in 0 1 2 3; do
    python scripts/validate_joined_volume.py "$t/dev" --parts 4 --shard "$k" &
    pids+=($!)
  done
  for job in "${pids[@]}"; do wait "$job" || exit 1; done
)
RAYON_NUM_THREADS=1 PYTHONPATH="$before" python scripts/time_joined_volume.py "$d/time-before.json"
RAYON_NUM_THREADS=1 PYTHONPATH="$t/opt" python scripts/time_joined_volume.py "$d/time-after.json" --study
for i in 2 3; do
  if [ "$i" = 2 ]; then
    RAYON_NUM_THREADS=1 PYTHONPATH="$t/opt" python scripts/time_joined_volume.py "$d/time-after$i.json" --study
    RAYON_NUM_THREADS=1 PYTHONPATH="$before" python scripts/time_joined_volume.py "$d/time-before$i.json"
  else
    RAYON_NUM_THREADS=1 PYTHONPATH="$before" python scripts/time_joined_volume.py "$d/time-before$i.json"
    RAYON_NUM_THREADS=1 PYTHONPATH="$t/opt" python scripts/time_joined_volume.py "$d/time-after$i.json" --study
  fi
done
python scripts/compare_joined_volume_cost.py "$d"
python scripts/check_joined_volume.py "$d" --collect "$t/dev" --guards "$t"
python scripts/check_joined_volume.py "$d"
```

Resume by rerunning the sharded commands with the same
revision, driver, inputs and extension. Each case and
resolution is saved atomically. The checker regenerates
the input references, rechecks the previous errors and
compares every stored STEP measurement with its earlier
counterpart. The reported timings include Python overhead.
