# Continuous mass properties of a clipped circular segment

Round 135 extends `program.plate_moments(theta)` to the intersection
of a rectangular block and a perpendicular through extrusion with
one chord and coaxial circular arcs. All [1,288 previous
refusals](clip-moments/before/integrals134.json.gz) now return
volume, three world first moments and their derivatives. This
includes 168 exact contacts where the mesh still has ambiguous
vertex motion. All 144 noiseless two-parameter fits started at
contact and recovered both dimensions.

## Example

```python
import math
import torch
import dcad as dc

model = dc.Model()
r = model.param("radius", 1.7)
x = model.param("center_x", 10.3)
p = model.sketch().move_to(r, 0.)
a = math.radians(73.)
p.arc_to(r*math.cos(a), r*math.sin(a), center=(0., 0.))
p.arc_to(-r, 0., center=(0., 0.)).close()
tool = p.extrude(12.).translate(x, 5., -1.)
program = model.compile(model.cube(12., 10., 10.) & tool)
theta = program.initial_theta(dtype=torch.float64)
mass = program.plate_moments(theta, circle_segments=48)
center = mass[1:] / mass[0]
dx, = torch.autograd.grad(center[0], theta)
```

At this wall contact the centroid's x coordinate follows the
center translation at unit speed. Use a fresh capture after
editing the parameters. The vertex diagnostic still applies to
mesh losses and frozen replay across the switch.

## How the derivative works

The earlier [boundary integrals](trimmed-moments.md#method-and-limits)
used inward-facing circular walls around a removed opening. The
[capture](../../crates/solidgrad-core/src/diff.rs) now records which
material survives. For intersections it requires the
[shared contour builder](../../crates/solidgrad-booleans/src/arc_opening.rs)
and checks both uncut operands in either order. This excludes
unverified general Boolean assemblies. The extrusion must span
the block with clearance at both ends. The existing subtraction
checks still exclude tangent support planes.

The [integrator](../../crates/solidgrad-core/src/seed/plate/trimmed.rs)
follows both cap rails. Adjacent retained faces use the same
boundary vertices, so projected joins can use identical coordinates
even when distinct stations are closer than the support tolerance.
The stock clip face distinguishes the wall from the chord. The
outward circular normal speed is the radius rate plus the center
velocity projected onto the radial direction in the moving frame.
Integrating this speed and its product with position gives section
area and first-moment rates. Extrusion height and rigid motion
complete the world derivatives. The closed triangle check guards
capture validity. All measurements use continuous support integrals.

At an isolated transverse endpoint switch the newly swept corner
has area of order δ² for displacement δ. At a circular tangency
the affected band has width of order √δ and area of order δ to
the power 3/2. Both contributions vanish after dividing by δ,
also with bounded position weights. Any existing clip wall of
positive length still contributes normal flux. This argument does
not establish second derivatives, coincident boundaries of positive
length or unique vertex motion.

## Independent checks

For each component divide absolute error by the larger of one and
the magnitude of its reference. Each row reports its largest
component error. The [independent reference](clip-moments/independent.py.gz)
subtracts a cap or a sector and signed triangles from the original
segment at 72 decimal digits. It reconstructs nominal contact before
taking signed radius and x steps of 10⁻³² times scale. The smooth
checks use the actual float64 inputs. The two one-sided references
agree within 1.66 × 10⁻¹³. The development target was 10⁻⁸.

| Check | Cases | Median | p95 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| [Fresh values](clip-moments/after/integrals134.json.gz) | 1,288 | 3.13e-16 | 9.39e-16 | 1.57e-15 |
| Full 4 × 2 autograd Jacobian | 1,288 | 2.35e-14 | 2.40e-13 | 2.38e-11 |
| [Retained Jacobian](clip-moments/after/captures.json.gz) | 2,576 | 2.35e-14 | 2.40e-13 | 2.38e-11 |
| Weighted reverse derivative | 2,576 | 1.99e-15 | 2.84e-14 | 1.31e-13 |
| Fresh edits from contact | 1,344 | 3.88e-16 | 1.02e-15 | 1.83e-15 |
| [Tilted 4 × 8 Jacobian](clip-moments/after/posed135.json.gz) | 96 | 7.56e-13 | 4.56e-12 | 5.76e-12 |

The 1,120 fine edits and 168 contacts include both windings,
reflections and operand swaps. Fresh inference and retained values
at 48 and 128 circle segments passed. All 336 contact captures
still rejected mesh x velocities. The 96 valid edits with
[short STEP edges](clip-clearance.md) are included. The reader
limit at original scale remains unchanged.

Finite secants near contact converge slowly. At 2 × 10⁻⁷ and
2 × 10⁻⁸ times scale, maximum scaled slope discrepancies at
tangency were 0.742 and 0.235, consistent with square-root decay.
At other contacts they were 0.0393 and 0.00400. All 1,344 edited
values passed against their own finite-displacement formulas.
Using the finite slope as the limiting derivative would fail.

The 96 additional programs use seed 135072, 24 random placements,
two windings and two operand orders. We differentiated a sector
and two triangles with PyTorch for radius, x, y, angle, stock
width, height, tilt and translation. Fresh central differences
at 10⁻⁶ times scale in mm and 10⁻⁴ degrees had maximum scaled
error 4.97 × 10⁻⁶. All paired STEP paths agreed byte for byte.
Open CASCADE returned one valid solid with four planes and two
cylinders each. Maximum relative volume error was 5.11 × 10⁻¹⁵
and maximum centroid error was 1.92 × 10⁻¹⁴ mm.

## Fitting from contact

The [Newton experiment](clip-moments/recover135.py.gz) supplies
only volume and centroid x to the solver, with known stock, scale,
chord ratio, orientation and vertical placement. The analytical
targets move radius by ±0.012 and x by ±0.020 mm times scale
in the same direction. All 72 starting placements ran in both
directions. Each iteration built a fresh capture. The [144
fits](clip-moments/after/recover135.json.gz) needed four evaluations
in 96 cases and five in 48. Maximum parameter distance was
2.21 × 10⁻¹² mm. Every fitted STEP file matched retained export
and reimported as one valid solid. Maximum relative volume error
was 1.46 × 10⁻¹² and centroid error was 1.85 × 10⁻¹² mm.
This is a local noiseless study with two unknowns.

## Cost and regressions

For 1,288 calls per resolution, median capture, retained value and
backward times were 0.570, 0.076 and 0.244 ms at 48 segments and
0.952, 0.110 and 0.263 ms at 128. Backward p95 was 1.89 and
1.80 ms respectively. Python process peak RSS was 727,912 KiB
including PyTorch, CadQuery and records. CPU jobs overlapped on
a four-core quota. The baseline rejected the operation. No
speedup comparison follows from these timings.

The [trial](clip-moments/trial.patch.gz) changed four error strings.
The [historical comparison](clip-moments/edges.log.gz) caught this.
The final build restores those messages. All 188 previous moment
Jacobians and the associated negative and edge controls match
the earlier rows. [Rust](clip-moments/finalRust.log.gz) passed
1,230 with four ignored. [Python](clip-moments/finalSuite.log.gz)
passed 1,083 with 18 skipped. [Optional tests](clip-moments/optional.log.gz)
passed 93. Five CUDA and nvdiffrast checks remain unverified.

All [112 obround slots](clip-moments/after/slots135.json.gz) have
analytical surface motion but lack continuous moments. They have
two straight sides and arcs about distinct centers. The next
study should generalize boundary integration with explicit
profile provenance.

## Reproduction

Use the [manifest](clip-moments/manifest.json) for binary hashes
and versions. Early data headers name the checkout before commit.
The native hashes identify baseline `3fc1e4507`, the trial patch
on that revision and final source `f6940faa1`. The validator is
at `fbdd94198`. Replay the [saved checks](clip-moments/validated.log.gz)
with `PYTHONPATH=tests python scripts/validate_clip_moments.py docs/results/clip-moments`.

To regenerate, build each revision in a separate activated worktree
with `CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Use the checkout containing this report for drivers. Copy the baseline
and final `python/dcad` packages including extensions to the indicated
folders. For the optional trial, repeat the final measurements using
the patched package. Compare its controls to the previous rows to
reproduce the diagnostic difference.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review135
mkdir -p "$t"/{before,after,prior,controls/after}
for file in docs/results/clip-clearance/{sections,contact,integrals134}.py.gz docs/results/clip-moments/*.py.gz; do
    gzip -dc "$file" > "$t/$(basename "$file" .gz)"
done
for file in docs/results/thin-stock/*.py.gz; do
    gzip -dc "$file" > "$t/prior/$(basename "$file" .gz)"
done
# Copy baseline and final packages to "$t/before/dcad" and "$t/after/dcad".
for k in before after; do
    for f in contact stations134; do
        gzip -dc docs/results/clip-clearance/verified/"$f".json.gz > "$t/$k/$f.json"
    done
    PYTHONPATH="$t/$k:tests:scripts" python "$t/integrals134.py" "$t/$k/integrals134.json"
done
export PYTHONPATH="$t/after:tests:scripts"
python "$t/independent.py" "$t/expected.json"
for f in captures posed135 slots135 recover135; do python "$t/$f.py" "$t/after/$f.json"; done
python "$t/prior/edges.py" "$t/controls/after/edges.json"
python "$t/prior/collect.py" "$t/controls/after" moments
python scripts/validate_clip_moments.py "$t"
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py tests/test_clip_clearance.py tests/test_clip_moments.py
```
