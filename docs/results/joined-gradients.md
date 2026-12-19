# Differentiating the retained joined opening

Round 50 tests the [material motion protocol](../kernel-targets.md#joined-material-motion-on-a-retained-mesh)
on `910f4c66` against `f6add336`. All 232 programs passed the
six bore directions on the actual indexed mesh at 24 and 48
segments, at the original settings and after increasing the
first radius. This gives **5,568 directional checks** over 928
states. All mixed reverse contractions passed. The exact
public Boolean continues to refuse these joined openings.

## Scope of the map

The [previous precision diagnostic](joined-replay.md#precision-before-differentiation)
repeated exactly on 176 programs. All 2,112 pairs exceeded
1e−6 when differencing the rounding residuals. The new
[analytic map](../../crates/vcad-kernel/src/joined_replay/motion.rs)
uses double positions from the rebuilt cap wires and double
normals from the moving circular arcs. The original f32
triangle checks remain active. The stock and pose are fixed.
Positions away from the moving stations retain the original
f32 samples widened to double. The map describes material
motion before quantization.

Capture pairs both directed wall loops with 97 stations per
arc. Each upper and lower loop includes both endpoints. The
final point on one arc and the initial point on the other
use the same position. Assign that vertex to the initial
point once. Preserve each wall's own endpoint normal and
the cap normal separately. The binding covers 384 moving
positions and 1,152 wall triangle corners.

A [guarded evaluation](../../crates/vcad-kernel/src/joined_replay.rs)
builds the joined solid once, checks its posed display mesh
and stores each local station's analytic derivative data.
It also tests the unrounded normals against the rounded
triangles. The forward map rotates station rates into world
coordinates and writes them to the recorded vertex and corner
slots. The reverse map sums both axial layers and all repeated
corner forces at their respective stations, applies the inverse
rotation and runs one [station pullback](../../crates/vcad-kernel-booleans/src/joined_bore.rs)
per occurrence on the two arcs. Neither derivative direction
rebuilds a Boolean or perturbs an input. The caller must
provide the originating plan and the same ordered tools.
Mismatched plans, parameter values, nonfinite seeds and
incorrect force lengths fail explicitly.

## Independent checks

The [Rust reader](../../crates/vcad-kernel/examples/joined_bores/gradients.rs)
returns complete indexed buffers and all six velocity fields.
The [Python validator](../../scripts/validate_joined_gradients.py)
matches slots to an independent placed arc formula by position
and identifies wall owners from the set of incident vertices.
It requires unchanged indices and face tags across the edit,
shared junction slots, one cap normal per incident cap corner,
unit normals and exactly zero velocity on fixed stock slots
and cap normals. The regression also checks one mixed central
difference of the actual evaluated buffers on tilted stock
and reuse after an invalid step.

The [raw results](joined-gradients/gradients.json) cover 112
development, 64 prior confirmation and 56 angle cases in both
drill orders combined. The edit is the first positive step
of the [published schedule](../../scripts/validate_blend_contact.py)
on the first radius. Both evaluations use the original step
sizes. The independent references use complex step of 1e−20,
two ordinary differences and four-level extrapolation in long
double. The mixed loss uses separate deterministic weights
on position and corner components plus quadratic terms.
Its direct contraction uses every output slot. The reverse
reference aggregates the corner forces independently and
contracts them with complex-step velocities. Signed volume
slopes use the oriented triangle sum on the evaluated mesh
and the exact disk union derivative, with a unit denominator
floor for relative error.

| Maximum error over both resolutions | Original | Edited |
| --- | ---: | ---: |
| Moving position in mm | 5.95e−13 | 6.00e−13 |
| Split normal | 5.98e−13 | 6.86e−13 |
| Position rate against complex step | 1.76e−9 | 3.44e−9 |
| Normal rate against complex step | 2.07e−9 | 3.44e−9 |
| Relative rate error against complex step | 8.87e−12 | 1.22e−11 |
| Rate against extrapolated differences | 1.17e−8 | 9.13e−9 |
| Forward versus reverse contraction | 2.42e−13 | 2.28e−13 |
| Reverse versus independent contraction | 3.90e−9 | 2.75e−9 |
| Relative volume slope error | 0.0955% | 0.0955% |

Values are rounded upward. The 95th percentile absolute error
against complex step stayed below 7.7e−10 for positions and
normals. At each resolution and state **968 of 2,784 ordinary
two-sided checks missed** the 1e−6 target. These were the 608
development and 360 prior confirmation misses. None of the
672 angle probes missed. Worst ordinary errors were 0.425
before the edit and 0.335 after it. The conditioning issue near
contact remains. No derivative is claimed at tangency.

The trial driver now runs the guarded evaluation for all
[2,688 development](joined-gradients/fresh.json),
[1,536 confirmation](joined-gradients/fresh-confirm.json)
and [1,344 angle](joined-gradients/phase.json) signed edits
per resolution. All retained the original layout and exactly
matched fresh f32 positions, including the 104 fresh switches.
All 230 safe rotations passed and 122 inversions were refused.
The [oblique rotation screen](joined-gradients/pose.json)
again accepted 56 and refused 40. The [control manifest](joined-gradients/controls.json)
records matching STEP, geometry and local motion results
including 176 valid STEP imports. All [116 public controls](joined-gradients/guards.json)
repeated. The new driver does not export each edited state
to STEP. Production solver integration, pose derivatives,
stock motion and held-out seed 364877 remain open.

## Cost

The [timing study](joined-gradients/time.json) uses one CPU,
four stock variants, the 1.875° switch and both tool orders.
Two warm-up blocks precede six measured blocks per case.
Alternate old and new workers. Each executes the first radius
edit and unchanged base. The prior worker evaluates the guarded
display mesh. The candidate also prepares double wall fields
and the linearization. In a separate call on the candidate,
time a pull and each of six individual pushes after evaluation.
Exclude seed construction, external comparisons and JSON.
Take the median per case first, including the median of the
six direction times per evaluation, then the median over cases.

| Segments | Capture ms | Evaluation ms | One push µs | One pull µs | Capture ratio | Evaluation ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 8.877 | 7.682 | 8.37 | 9.54 | 0.981 | 1.005 |
| 48 | 9.064 | 7.756 | 8.35 | 9.48 | 1.010 | 0.988 |

Ratios compare case medians against the prior worker. The
largest increases were 5.6% for capture and 7.4% for evaluation.
Peak resident memory was 5,972–8,364 KiB for the prior worker
and 6,204–8,396 KiB for the candidate across these workloads.
Preparing a new analytic solid still dominates the derivative
cost. Neither renderer throughput nor general scaling follows
from these eight cases.

## Reproduction

Use the [suite manifest](joined-gradients/suites.json) to
identify the two binaries. Build the old example at `f6add336`
in a separate checkout using the same build command below.
Set `old` to its saved absolute path. The earlier precision
driver exits one on the documented misses. These commands
write new results to a temporary folder with access to the
prior data. Save the study executable before the default
suite can replace it.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
root=$(mktemp -d)
d="$root/gradients"
mkdir "$d"
for name in joined-caps joined-replay bore-web; do
    ln -s "$PWD/docs/results/$name" "$root/$name"
done
python scripts/check_joined_replay.py docs/results/joined-replay
python scripts/probe_joined_precision.py "$old" "$root/baseline.json" || test $? = 1
cargo test --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
p="$root/study"
cp target/release/examples/joined_bores "$p"
maturin develop --release --locked --uv
sha256sum "$p" python/dcad/_dcad*.so
python scripts/validate_joined_gradients.py "$p" "$d/gradients.json"
for source in fresh fresh-confirm phase; do
    python scripts/validate_joined_replay.py "$p" "$d/$source.json" "$source"
done
python scripts/probe_joined_guard_pose.py "$p" "$d/pose.json"
for flag in '' --confirm; do
    suffix=${flag/-/}
    for mode in static motion; do
        python scripts/validate_joined_caps.py "$p" "$root/$mode$suffix.json" --mode "$mode" $flag
    done
done
for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$root/guard$suffix.json" --mode static $flag
done
python -m pytest -q tests/test_bore_web.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_joined_gradients.py "$old" "$p" "$d/time.json"
python scripts/check_joined_gradients.py "$d" --rerun "$root" --write-controls --baseline "$old"
python scripts/check_joined_gradients.py docs/results/joined-gradients
```

The last command audits the committed results independently.
The five example tests and 17 focused public tests passed.
The default suites passed 1,165 Rust tests with four ignored
and 368 Python tests with five CUDA and nvdiffrast skips.
The production extension `python/dcad/_dcad.abi3.so` retained
SHA-256 `ced45ddd104722f0e8c7e177c8a263eacd4768e127331355855425df22bfd57a`.
The environment used an AMD EPYC 9V74, Python 3.12.14,
Rust 1.100.1, CadQuery 2.8.0 and CPU PyTorch 2.16.0. No
GPU, reconstruction or commercial kernel comparison ran.
