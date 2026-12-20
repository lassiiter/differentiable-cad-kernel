# Differentiating ruled lofts

At `916ab007` all **36/36 smooth calls** passed the volume derivative
gate, up from 27/36. The largest absolute gradient error on the new
[24 reserved shapes](loft-motion/reserved.json) was 2.28e-13, rounded up.
All 24 passed motion checks and edited STEP reimport. These measurements
cover polygonal profiles and first derivatives on a stable capture.

## Failure and repair

For a 6 × 4 mm rectangle, map each vertex (x, y) to (rx − ky, kx + ry)
on the upper plane. Translate the upper section by (dx, dy, H) and apply
a common rigid pose. The section area at fraction t is
24((1 − t + rt)² + k²t²). Integration gives

    V = 8 |H| (1 + r + r² + k²)
    dV/dr = 8 |H| (1 + 2r)
    dV/dk = 16 |H| k
    dV/dH = 8 sign(H) (1 + r + r² + k²)

Both in-plane offsets and both pose angles have zero volume derivative.
The [probe sweep](../../scripts/probe_loft_motion.py) evaluates the native
dcad mesh through PyTorch in float64 with 32 capture segments. It uses
r = ±2, H = 10 mm, eight k values and three local steps.

| Outcome | [Original](loft-sections/probes.json) | [New](loft-motion/probes.json) |
| --- | ---: | ---: |
| Smooth gradient error below 1e-6 | 27 | 36 |
| Smooth gradient above limit | 6 | 0 |
| Smooth input, neighboring build or topology error during differentiation | 3 | 0 |
| Planar input with twist changing the surface class | 3 | 3 |
| Singular or unresolved initial construction | 9 | 9 |

At k = 1e-4, a local step of 1e-4 landed on a planar loft for
r = 2 and a collapsed intermediate section for r = −2. Smaller steps
could amplify roundoff. The worst absolute error among returned
gradients fell from 2.22e-6 to 1.14e-13. The [Rust tests](../../crates/solidgrad-core/src/seed/loft.rs)
check all 36 smooth calls for zero local probes and zero full fallbacks,
using explicit line segments for the negative scales. They also check a
planar taper built in the negative height direction.

The [shared profile evaluator](../../crates/solidgrad-core/src/seed.rs)
differentiates the sketch origin, normalized basis directions and vertex
expressions. It requires structural continuity for explicit segments.
The loft path checks whether construction reversed the rings, verifies
the positions of all vertices and reads each face loop by vertex ID.
Bilinear patches take the four corner velocities in parameter order.
Planes use the derivative of the oriented area vector and the velocity
of the plane origin. In-plane spin cancels under anchor projection.

If a corner would leave a plane to first order, or correspondence is
ambiguous, the existing topology-checked probe path still applies.
At r = 2 and k = 0, varying twist changes the side supports from
planes to bilinear patches. The volume formula remains smooth, but the
capture cannot reuse the same parameterization. All three tested steps
report a topology change. At r = −2 the exact collapse and two positive
twists inside the numerical refusal zone still fail during construction.

## Independent checks

The [protocol](../kernel-targets.md#loft-motion-evaluation-protocol) and
[validator](../../scripts/validate_loft_motion.py) were committed at
`e39a3e23`. The candidate was committed before running seed 519034.
The [baseline](loft-motion/baseline.json) and [candidate](loft-motion/dev.json)
each passed 8/8 development shapes. Worst absolute volume gradient error
fell from 3.11e-7 to 1.14e-13. The reserved set adds 24 shapes with
both windings, direction signs, translations and rotations. All seven
parameters were checked on each shape.

Each row below summarizes per-shape maxima over the applicable steps,
vertices, components and parameters. P95 uses nearest rank. Volume
gradients use three local step settings. Motion checks use two central
difference steps, 1e-5 and 5e-6 in parameter units, retaining face
indices and topology. Reverse projections use separate fixed random
weights for positions and split normals. The STEP tests multiply r
by 0.91 and H by 1.08. Open CASCADE checks validity, solid count,
volume and bounds against the eight posed corners. A bilinear function
on the unit square attains its extrema at corners.

| Reserved error, 24/24 passed | Median | P95 | Maximum |
| --- | ---: | ---: | ---: |
| Mesh volume, mm³ | 7.11e-14 | 2.27e-13 | 3.41e-13 |
| Volume gradient | 5.68e-14 | 2.27e-13 | 2.27e-13 |
| Forward velocity vs fresh | 6.89e-10 | 1.16e-9 | 1.39e-9 |
| Frozen vs fresh position derivative | 7.11e-10 | 1.07e-9 | 1.42e-9 |
| Frozen vs fresh normal derivative | 1.36e-10 | 7.88e-10 | 9.58e-10 |
| Position pullback vs fresh | 1.35e-11 | 2.61e-11 | 2.89e-11 |
| Normal pullback vs fresh | 2.54e-12 | 2.84e-11 | 5.76e-11 |
| Position pullback vs frozen | 9.49e-12 | 2.25e-11 | 2.30e-11 |
| Normal pullback vs frozen | 2.47e-12 | 2.90e-11 | 5.53e-11 |
| Edited STEP volume, relative | 2.22e-16 | 7.77e-16 | 8.88e-16 |
| Edited STEP bounds, mm | 3.55e-15 | 7.11e-15 | 7.11e-15 |

The worst forward velocity occurred on case 5 and worst normal
projection on case 7. The [Python regressions](../../tests/test_loft_sections.py)
include a moving normalized frame spanning three sections. Volume
agreement for this family does not establish general tessellation
accuracy. Tilted and closed loft self-intersections, arbitrary surface
trimming, curvature and higher derivatives remain open. OCCT was an
exchange consumer. Comparative performance against other kernels and
GPU inverse tests remain unverified.

## Cost and regressions

The [CPU benchmark](../../scripts/profile_loft_motion.py) sums active
coefficients to k = 0.5 at r = 2 and H = 10 mm. It isolates parameter
count at fixed geometry, 332 vertices and 348 split normals. All
coefficients affect the same twist, so the experiment measures cost
with many parameters in one direction. A left-associated sum of 128
terms hit the JSON nesting limit during compilation. Both timed
versions use the same balanced tree from `85663681`. Deep expressions
remain a separate authoring limitation.

Each timing uses a fresh capture with preparation outside the timed
interval for derivatives. Entries are medians across three processes,
each with one initial call and five subsequent calls. Raw measurements
include process RSS and all timing samples in milliseconds.

| Parameters | Capture before → after | One velocity before → after | Position and normal reverse before → after |
| ---: | ---: | ---: | ---: |
| 1 | 0.640 → 0.598 | 0.115 → 0.042 | 2.742 → 2.627 |
| 8 | 0.636 → 0.611 | 0.113 → 0.047 | 2.883 → 2.906 |
| 32 | 0.584 → 0.667 | 0.137 → 0.053 | 3.138 → 3.092 |
| 128 | 0.606 → 0.597 | 0.147 → 0.066 | 5.221 → 4.886 |

These are medians of the warm medians. One velocity took 55–64% less
time. The full reverse pass includes other costs and changed by −6.4%
to +0.8%. At 128 parameters the reverse process medians spanned
5.08–6.15 ms before and 4.52–4.96 ms after. Peak process RSS including
the Python runtime was 234,656 KiB before and 234,432 KiB after on
AMD EPYC 9V74. First calls are recorded separately and can include
initialization, especially on the first shape in each process.

The 32-parameter warm capture median rose 14.2%. Individual process
medians ran from 0.574 to 0.707 ms on the candidate. The
[capture constructor](../../crates/solidgrad-core/src/diff.rs) does not run
the changed derivative code. A second three-process candidate run gave
0.596–0.610 ms and a median of 0.599 ms, 2.5% above baseline. The
increase above 10% did not repeat. A small difference remains possible.

- Baseline runs [1](loft-motion/before-1.json), [2](loft-motion/before-2.json), [3](loft-motion/before-3.json)
- Candidate runs [1](loft-motion/after-1.json), [2](loft-motion/after-2.json), [3](loft-motion/after-3.json)
- Repeat runs [1](loft-motion/repeat-1.json), [2](loft-motion/repeat-2.json), [3](loft-motion/repeat-3.json)

The [regression record](loft-motion/regressions.json) includes 1,138
Rust passes, four ignored tests, 118 Python passes and five skips for
CUDA and nvdiffrast. All 25 earlier reports matched after replacing
metadata and timings. Check source and reconstructed hashes with
`python scripts/verify_kernel_rechecks.py docs/results/loft-motion/regressions.json`.

The [12 section controls](loft-motion/sections/controls.json),
[15 interval tests](loft-motion/sections/intervals.json) and
[48 earlier reserved inputs](loft-motion/sections/reserved.json)
kept their expected outcomes. Only three development height derivatives
changed. Their worst relative error fell from 5.34e-9 to 2.22e-16.
All other evaluated fields apart from timing and metadata matched.

## Reproduce

Use the [CPU environment](../../README.md#cpu-quick-start) and separate
builds at `85663681` for the baseline and `916ab007` for the candidate.
The baseline motion and timing scripts have identical contents at both
revisions. The original sweep was recorded on `0aa78c5d` and the eight
development cases on `e39a3e23`, both with the same extension as the
baseline timing runs. Each report identifies its extension by SHA-256.
The scripts ran on Linux with Rust 1.100.1, Python 3.12.14, PyTorch
2.16.0+cpu, CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=target/motion-$(git rev-parse --short HEAD)
mkdir -p "$out"
maturin develop --release --locked --uv
python scripts/probe_loft_motion.py "$out/probes.json"
python scripts/validate_loft_motion.py "$out/dev.json"
for i in 1 2 3
do
    python scripts/profile_loft_motion.py "$out/cost-$i.json"
done
# Candidate and later revisions
python scripts/validate_loft_motion.py "$out/reserved.json" --reserved
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The [loft safety commands](loft-sections.md#reproduce) reproduce the
three section checks and link to the earlier regression runs. Keep
timings separate from compilation and other test processes. All
published evaluation cases now belong to the regression set.
