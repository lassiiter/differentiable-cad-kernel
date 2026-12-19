# Spline parameter scale audit

**The corrected evaluator passed 42/42 development and 192/192 reserved
probes.** The original returned incorrect normals on regular patches.
The companion STEP change repaired a separate volume discrepancy near
20% on two parameterizations of a bicubic solid.
An initial [baseline on `e456b65c`](spline-scales/before.json) passed
6/42 development probes. All six unit-domain probes passed. Each domain
was tested at three points on both a B-spline surface and a NURBS surface.
These are deliberately extreme reparameterizations of two patches.
The failure rate measures this stress set alone.

## What to reproduce

The Rust [surface probe](../../crates/vcad-kernel-nurbs/examples/parameter_scales.rs)
builds a degree (1,1) tensor product over [0,a] × [0,b]. Its poles are
(0,0,0), (0,1,0), (0,0,1), (h,1,1) in row-major order. Second-column
weights are w and all other weights are 1. For normalized coordinates
u,v, let y = wu/(1+(w−1)u). The physical surface is
(hyv, y, v). Its unit normal is proportional to (1, −hv, −hy).
Each JSON input is [a,b,u,v,w,h]. The [validator](../../scripts/validate_spline_scales.py)
compares position, the position returned by the partial derivative routine,
the unit normal and all first and second partials after converting them to
the normalized domain. Require finite Euclidean errors below 1e-10 for
every vector. A null discrepancy identifies a nonfinite result.

| Domains a,b | Probes passed | First observable issue |
| --- | ---: | --- |
| 1, 1 | 6/6 | No discrepancy above tolerance |
| 1e9, 1e9 and 1e18, 1 | 0/12 | Correct positions and partials, wrong normals |
| 1e-30, 1 | 0/6 | Position and derivative evaluation disagree |
| 1, 1e-35 and 1e-40, 1e-40 and 1e40, 1e-40 | 0/18 | Basis functions discard nonzero spans |

For example at u = v = 0 and a = b = 1e9 the correct normal is +X.
[Both surface implementations](../../crates/vcad-kernel-nurbs/src/lib.rs)
substitute +Z for a cross product shorter than 1e-15. At a = 1e-30
the basis routine treats the denominator as nonzero but the derivative
routine discards it. Below that value both routines discard it.
These checks are absolute in parameter units. A regular surface can
therefore produce collapsed basis values or nonfinite rational derivatives.

## Evaluation and differentiation

Revision `1d0b0c3a` uses exact zero for a repeated knot interval in the
basis and derivative recurrences (Piegl and Tiller, *The NURBS Book*,
2nd edition, algorithms A2.2 and A2.3). Changing a cutoff from 1e-30
to a smaller absolute constant would just move the failure.

A [shared tangent frame](../../crates/vcad-kernel-geom/src/tangent.rs)
divides each partial by its largest absolute component before taking
their cross product. The reciprocal vectors U and V are tangent and
satisfy U·Su = V·Sv = 1 and U·Sv = V·Su = 0. Differentiating the unit
normal gives dn = −U(n·dSu) − V(n·dSv). The
[normal pullback](../../crates/vcad-kernel-diff/src/normals.rs) transposes
that same expression. [Sliding constraints](../../crates/vcad-kernel-diff/src/implicit.rs)
use the reciprocal vectors for parameter rates. Inversion terminates
only when both updates are small relative to their own domain widths
or the iteration budget is exhausted.

The [development](spline-scales/dev.json) and [reserved](spline-scales/reserved.json)
measurements use `383c7b0b`. Revision `5372bb1b` fixed the cases and
1e-10 absolute threshold before the changes. Python seed 426117 draws
96 independent pairs of domain sizes log-uniformly over 1e-40 to 1e40,
interior coordinates and heights. Each pair has one polynomial and one
positive rational weight setting. Errors are Euclidean norms, taking
the maximum within each group per probe.

| Reserved error | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| Position, both APIs | 5.74e-17 | 2.26e-16 | 5.09e-16 |
| Unit normal | 5.64e-17 | 2.26e-16 | 4.01e-16 |
| First partials | 2.22e-16 | 5.06e-16 | 2.93e-15 |
| Second partials | 2.22e-16 | 1.83e-15 | 2.30e-14 |

Additional Rust tests cover repeated knots on a cubic and a rational
circle, velocity and acceleration on a sliding saddle, and a
[bicubic solid](../../crates/vcad-kernel-diff/tests/rational.rs) with
moving poles and weights. The solid kept its triangles and matched the
unit-domain velocities, accelerations, normals and normal velocities
to 1e-9 at three additional scales. Its projected forward and reverse
normal derivatives agreed within 1e-9.

## STEP exchange

Even with distinct knots serialized at round-trip precision, an
[intermediate result](spline-scales/step-before.json) passed only 4/8
checks through Open CASCADE. The unedited tiny-domain solid was reported
valid but its measured volume was 800 mm³ instead of 996.0844 mm³.
The mixed-domain solid was also invalid. Each failure repeated after
an edit. These are measurements of the full exchange path. They do
not isolate a specific reader routine.

The [writer](../../crates/vcad-kernel-step/src/writer/parameter.rs)
now changes units on each surface axis whose active width falls outside
[√ε, 1/√ε] for binary64 machine epsilon ε. It uses a power of two and
checks that each knot maps back exactly. Associated 2D trim controls
follow the same scale. This preserves the physical surface and leaves
the model's native parameterization unchanged. A consumer may observe
different UV values. Subnormal spans and unsafe rescalings retain
their original units.

[All eight transfers passed](spline-scales/step-after.json) at
`383c7b0b`. The [reference](../../scripts/validate_spline_step.py)
integrates the rational graph over the base rectangle with its projected
Jacobian. It checks convergence at Gaussian orders 24 and 48. Require
one valid solid, relative volume error below 1e-6 and center error
below 1e-5 mm. OCCT volume integration uses tolerance 1e-9. Maximum
errors were 2.84e-10 in volume and 2.74e-7 mm in center.

### Independent bicubic solids

A [second generator](../../scripts/validate_spline_exchange.py)
at `31e418e3` moves one pole off a flat roof and varies its weight.
The polynomial reference also checks V = xy(z + lift/16). Each case
passes through STEP directly and again through dcad import and re-export.
Both are measured by OCCT against the same quadrature gates. Seed
293761 varies dimensions, lift, independent U and V spans and positive
weight. The 32 reserved evaluations represent 16 draws in two forms.

| Cases | Direct | After dcad re-export |
| --- | ---: | ---: |
| [Development](spline-scales/exchange.json) | 8/8 | 8/8 |
| [Reserved](spline-scales/exchange-reserved.json) | 32/32 | 32/32 |

Both paths had reserved median, p95 and maximum relative volume errors
of 4.44e-16, 4.95e-11 and 1.92e-9. The corresponding center errors
were 7.48e-14, 3.53e-9 and 2.90e-8 mm.

## Remaining limits

The tested domains are regular. The frame rejects zero columns and
scaled cross products of length at most 16 machine epsilons. A singular
surface still has the legacy +Z fallback where the API requires a
direction. The implicit constraint path can refuse such a frame.
Finite-precision limits on closely spaced knots, very large offsets,
subnormal spans and intermediate overflow remain. No claim covers
all imported trims or generic surface intersections. These are Rust
surface and exchange probes. At this revision the Python model supported helical sweeps
with spline panels. A [later study](bicubic-block.md) adds polynomial
bicubic blocks. General tensor-product surface authoring remains open.

## Cost and regressions

The [bicubic microbenchmark](../../crates/vcad-kernel-nurbs/examples/profile_spline.rs)
uses a fixed unit-domain graph on an AMD EPYC 9V74. Each process
runs one warmup batch then seven measured batches. The table gives
the median of three process medians in ns per call. Batches contain
65,536 points, 16,384 normals or 1,024 point evaluations followed
by inverse queries from the center. The last workload measures cost,
with no independent inverse accuracy claim.

| Workload | [Before](spline-scales/cost-before.json) | [After](spline-scales/cost-after.json) |
| --- | ---: | ---: |
| B-spline point | 124 | 128 |
| B-spline normal | 766 | 735 |
| B-spline point and inversion | 8,364 | 8,045 |
| Rational point | 163 | 164 |
| Rational normal | 759 | 729 |
| Rational point and inversion | 8,850 | 8,579 |

The largest increase was 3.13%. The sample is too small to infer a
general speedup. Memory of the primitive calls was not isolated.

The [regression record](spline-scales/regressions.json) reports 1,131
passing Rust tests with four ignored, 110 passing Python tests and
five GPU skips requiring CUDA and nvdiffrast. Twenty earlier benchmark
reports matched numerically, including the known refusals and recovery
failures. All file hashes matched after applying the recorded metadata
and timing fields using the [previous procedure](coaxial-torus.md#cpu-cost-and-regression-checks).

The [operation audit](spline-scales/operations.json) completed all 19
examples. The largest error in the signed-volume derivative divided by
max(1, |central difference|) was 2.61e-8 with step 1e-6. The helical
sweep used 136 spline panels and two planes. This corrects the older
coverage description in the historical Boolean matrix. These timings
were collected during other work and are unsuitable for speed comparisons.

## Reproduce

Use the [CPU setup](../../README.md#cpu-quick-start) on Linux. This run
used Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0+cpu, CadQuery 2.8.0
and cadquery-ocp 7.9.3.1.1. Use `5372bb1b` to repeat the 6/42
baseline and the benchmark source from `0df5d47d` on that kernel.
Use `1d0b0c3a` for the 4/8 STEP result. Each failing validator writes
its JSON before exiting 1. Use `31e418e3` for all current commands.
The native kernel is identical to `383c7b0b`. Run the [intersection](coaxial-torus.md#reproduce)
and [bore](coaxial-difference.md#reproduce) validation commands for
the 20 prior reports. Separate the performance runs from compilation.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=target/scales-review
mkdir -p "$out/step"
maturin develop --release --locked --uv
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/audit_ops.py
python scripts/validate_spline_scales.py "$out/dev.json"
python scripts/validate_spline_scales.py "$out/reserved.json" --reserved
DCAD_RATIONAL_DIR="$PWD/$out/step" cargo test --release --locked \
    -p vcad-kernel-diff --test rational parameter_units_preserve_bicubic_roof_motion
python scripts/validate_spline_step.py "$out/step" "$out/step.json"
python scripts/validate_spline_exchange.py "$out/exchange.json"
python scripts/validate_spline_exchange.py "$out/exchange-reserved.json" --reserved
for i in 1 2 3
do
    cargo run --quiet --locked --release -p vcad-kernel-nurbs \
        --example profile_spline > "$out/cost-$i.ndjson"
done
```
