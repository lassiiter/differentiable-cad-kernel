# Material motion of a transverse drill

Round 63 tested `51eb0139` on `f45c3477`. The [radius checks](cross-motion/slope.json.gz)
that previously disagreed at all 88 comparable cut stencils now
pass. The largest pointwise error against a fresh derivative fell
from 6.67 to 4.94e−7 mm/mm. The [combined tests](#combined-edits)
pass on four development and twelve new programs. Strict coverage
is still incomplete at cap alignment and near internal tangency.

## Why a third equation is needed

The [previous screen](cross-drill.md#radius-motion) showed a
position derivative satisfying both cylinder equations but moving
points along the trim. In this case the existing completion in
`carry_rows` follows the stock in the remaining tangent direction.
For a stationary stock it gives the minimum-norm solution, even
though the sampled points have a different motion.

The [intersection routine](../../crates/vcad-kernel-booleans/src/ssi.rs)
places samples around the drill relative to the stock axis. The
optional extra sample at the tool's own seam follows the tool frame.
On a radius edit at fixed angle in the local X-directed frame,

```text
dy/dr = sin(t)
dz/dr = cos(t)
dx/dr = -y sin(t) / x
d²x/dr² = -((dx/dr)² + (dy/dr)²) / x
```

The [Boolean pipeline](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
keeps this convention only for a difference of simple cylinders
with the drill strictly inside the stock's cap and lateral limits
and extending beyond both sides. Each of the two closed sample
lists must survive sewing. Their union must match the complete
drill wall vertex set one to one within 1e−8 mm, with every point
also present on the stock. Splitting a contour clears this tag.
STEP import, skew or blind holes and longer Boolean histories do
not inherit a general fixed-angle guarantee.

The [row assembly](../../crates/vcad-kernel-diff/src/seam.rs)
uses the drill's circumferential tangent for the third constraint.
The right hand side includes motion of the drill axis at that axial
station plus radius times the angular speed about the drill axis.
The stock supplies this angular speed for regular stations and
the drill supplies it at its seam. The [dcad seeding path](../../crates/dcad-core/src/seed.rs)
retains the drill's axial spin here. This reuses the same moving
meridian rule for forward velocity, reverse accumulation and
acceleration. [Rust tests](../../crates/vcad-kernel-diff/tests/transverse_drill.rs)
check both signs and the second radius derivative on three cuts.
[Python tests](../../tests/test_cross_motion.py) check that pure
tool spin moves exactly two additional vertices and that a mixed
edit preserves indices. Changing the number of samples or moving a
seam off an exactly coincident grid station can change topology.
No smoothness claim extends across that event.

## Original stencils and controls

| Check | Result |
| --- | --- |
| Comparable radius stencils | 88/88 pass, previously 0/88 |
| Stationary controls | 16/16 pass |
| Aligned radius stencils | 0/16 stable |
| Mesh volume slope | 60/60 accepted states within 1% |
| [Direct and retained STEP](cross-motion/cases.json.gz) | 90/102 pass. Four thin-wall cases each refused on all three routes |
| Prior blend and parallel bore controls | 172/172 match expected acceptance and refusal |

The maximum analytic component error against the angle formula
was 5.27e−14. Both cylinder rows hold within 5.38e−14. For the
88 comparable nonstationary checks the worst normal pullback error
was 2.58e−10. The worst discrepancy between mesh and continuous
volume slopes **increased** from 0.378% to 0.510%. It still passes
the 1% gate. An accurate mesh derivative need not minimize the
error against a different, continuous model.

Of 240 signed edits, 208 retained layout, 12 changed layout with
the same signature, 16 failed replay with a topology error and 4
failed fresh construction. These counts include both mesh resolutions.
The [aligned cases](cross-motion/layout.json.gz) isolate 16 distinct
edited solids at Y = ±1.5 mm, with both X directions and drill
radius 1.5 ± 1e−6 or ± 5e−6 mm. All 14 accepted solids pass on
all three STEP routes. Only positive X at Y = 1.5 with a shrinking
drill hits `WatertightnessSwap`, for both step sizes. All 16 OCCT
references pass. The original coarse separated mesh still exceeds
the volume target in four configurations. Exact construction
still refuses a 0.0001 mm ligament in four configurations.

## Combined edits

The [protocol](../kernel-targets.md#combined-drill-motions) and
[driver](../../scripts/validate_cross_motion.py) were committed
before running the reserved seed. Each program uses both 24 and 48
segments with one height segment. Test seven inputs individually
and one simultaneous direction, each with central steps 5e−6
and 1e−6. Both fresh and frozen differences must match all
velocity components and two weighted pullbacks on positions and
split-corner normals. The formula check additionally differentiates
the stock equation, rotation of the tool seam and rigid placement.
The angular inputs use degrees.

An [exploratory run](cross-motion/dev0.json.gz) with the derivative
change alone passed 72/128 stencils. The 56 misses came from the
stock radius, rigid rotation, translation and mixed directions.
In 104 of 256 signed edits the layout changed. Equivalent fan
origins on a circular cap were ranked by floating-point chord
geometry. Switching the origin renumbered cap vertices referenced
by the cylinder mesh. The [tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
now uses the first loop vertex on these intact convex caps, retaining
the existing area and orientation checks. This only affects the
tagged construction. The exploratory JSON names the parent revision
because the changes were uncommitted. To isolate the effect in a
scratch checkout, use the candidate with only that tessellator file
from `f45c3477` and rerun the development driver.

| Measurement | [Development](cross-motion/development.json.gz) | [Reserved](cross-motion/reserved.json.gz) |
| --- | ---: | ---: |
| Programs | 4 | 12 |
| Signed edits retaining layout and orientation | 256/256 | 768/768 |
| Central checks passing | 128/128 | 384/384 |
| Velocity error, median / p95 / max | 1.69e−9 / 1.07e−7 / 4.94e−7 | 1.48e−9 / 1.03e−8 / 1.55e−8 |
| Worst position pullback error | 4.64e−10 | 1.97e−10 |
| Worst normal pullback error | 1.09e−10 | 8.27e−11 |
| Worst forward/reverse contraction error | 5.56e−17 | 1.53e−16 |
| Worst pointwise analytic trim error | 3.20e−14 | 2.57e−14 |
| Original and edited STEP imports | 16/16 | 48/48 |
| Worst relative STEP volume error | 2.87e−12 | 2.24e−12 |
| Worst trim residual in mm | 2.58e−10 | 2.89e−10 |

There were no local probes or full fallback parameters during
seeding. Replayed coordinates and normals matched the fresh
buffers exactly on this set. The p95 uses sorted index
`floor(0.95 n)` starting at zero. Each original and edited STEP
comparison is repeated per resolution and uses direct export.
These 12 new programs now belong to regression data. The study
does not establish general curved Boolean coverage or performance
parity with another kernel.

## Reproduction

Use the default build at `51eb0139` with the new audit, alignment
and timing scripts from this report's commit. The [manifest](cross-motion/suites.json)
identifies the measured extension, runtime, suites and file hashes.
Use an empty results directory. Start from the normal dcad validation
environment with CadQuery and SciPy.

```sh
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/cross-motion
mkdir -p "$out"
python scripts/probe_cross_drill_motion.py "$out/slope.json"
python scripts/validate_cross_drill.py "$out/cases.json"
python scripts/validate_cross_motion.py "$out/development.json"
python scripts/validate_cross_motion.py "$out/reserved.json" --reserved
python scripts/probe_cross_layout.py "$out/layout.json"
python scripts/validate_blend_contact.py "$out/blend.json" --mode static
python scripts/validate_blend_contact.py "$out/blend-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard.json" --mode static
python scripts/validate_bore_web.py "$out/guard-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard-confirm.json" --mode static --confirm
python scripts/check_cross_motion.py "$out"
python scripts/check_cross_drill.py docs/results/cross-drill
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_cross_motion.py "$out/time.json"
```

`scripts/check_cross_motion.py` checks the published outcomes,
including expected misses at alignment. The [historical audit](../../scripts/check_cross_drill.py)
defaults to the original failures for the previous archive.

## CPU checks and cost

The [default suites](cross-motion/suites.json) passed 1,169 Rust
tests and 371 Python tests. Four Rust tests were ignored. Thirteen
Python checks need the optional joined-bore feature and five need
CUDA and nvdiffrast. These were skipped.

The [timing run](cross-motion/time.json) used the four combined
development programs, 48 segments and one height segment. After one
warmup per program, ten rounds yielded 40 observations in a separate
process following the regression runs. The forward measurement
includes mesh construction, normals and a retained capture. Reverse
uses the gradient of mean squared coordinates plus mean normals
against all seven inputs. STEP measures export from that handle.

| Operation | Median ms | Maximum ms |
| --- | ---: | ---: |
| Forward | 18.00 | 19.56 |
| Reverse | 1.80 | 2.26 |
| STEP to bytes | 1.71 | 3.08 |

Peak process resident set size was 725,208 KiB including Python,
PyTorch and CAD libraries. This does not isolate kernel memory
or measure speedup over the previous implementation.
