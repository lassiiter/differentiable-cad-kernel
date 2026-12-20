# Continuous mass properties for slots and tapered profiles

Round 136 extends `plate_moments` to convex perpendicular sketch
extrusions and selected enclosed through cuts with multiple arc
centers. The kernel now passes all [112 earlier refusals](slot-moments/before/slots135.json.gz),
96 unequal-radius cases and 96 confirmation cases. The four
outputs are volume and world first moments. The mesh-based
simulation inertia path is unchanged.

## Example

```python
import torch
import dcad as dc

model = dc.Model()
r = model.param("radius", 1.0)
span = model.param("span", 6.0)
a = span/2
wire = model.sketch().move_to(-a, -r).line_to(a, -r)
wire.arc_to(a, r, center=(a, 0.)).line_to(-a, r)
wire.arc_to(-a, -r, center=(-a, 0.))
tool = wire.extrude(12.).translate(10., 7.5, -1.)
part = model.compile(model.cube(20., 15., 10.) - tool)
theta = part.initial_theta(dtype=torch.float64)
m = part.plate_moments(theta)
centroid = m[1:]/m[0]
rates, = torch.autograd.grad(m[0], theta)
```

The volume derivatives with respect to radius and span are
−10(2π + 12) and −20 mm². Compiling the tool alone measures
the 12 mm extrusion. The stock subtraction removes only 10 mm.

## Method and scope

The [section integrator](../../crates/solidgrad-core/src/seed/plate/trimmed.rs)
had required a single straight chord and coaxial circles. The
[existing boundary flux](trimmed-moments.md#method-and-limits)
already uses the center, radius and velocity of each arc. This
change expands the geometry it can certify. Integrating the
individual supports avoids a slot-specific area formula in the
kernel and keeps the derivative independent of triangle sampling.

For a standalone line-and-arc extrusion require one profile
without holes, at least two straight segments, cylindrical arc
walls and two parallel caps. Check matching rails, oriented
boundary closure, nonnegative normal turns at junctions within
10⁻¹⁰ radians and total turning of 2π including the arc sweeps.
This excludes concave corners and repeated circuits. The
[enclosed cut builder](../../crates/solidgrad-booleans/src/arc_opening/tangent.rs)
also checks tangent joins, stock clearance over each arc and
strict penetration of both caps. Its paired contour is required
for cuts with multiple straight sides. General sewing gives
insufficient evidence for this use.

The Jacobian requires analytical surface seeds. Moving the
radial angle of an endpoint within its sketch can still require
local probes and raise an error on backward. The [permanent
tests](../../tests/test_slot_moments.py) also exercise sharp
convex corners, both windings, negative depth, inward turns,
concave arcs and incomplete cuts.

## Results

The [driver](slot-moments/study136.py.gz) uses 48 and 128
segments, both standalone and cut forms and both whole and split
end arcs. Errors divide each absolute discrepancy by the larger
of one and the reference magnitude, then take the largest
component per case. The gate for native values, Jacobians and
reverse contractions was 10⁻⁸. All 608 captures passed without
local probes or fallback parameters. Fresh inference values
matched the same references.

| Programs | Count | Median Jacobian error | p95 | Maximum | Maximum fresh central difference error |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Original](slot-moments/after/original.json.gz) | 112 | 2.13e-14 | 1.15e-13 | 1.45e-13 | 1.82e-7 |
| [Tapered](slot-moments/after/taper.json.gz) | 96 | 6.78e-14 | 1.88e-13 | 3.48e-13 | 3.64e-7 |
| [Confirmation](slot-moments/after/confirmation.json.gz) | 96 | 2.75e-14 | 7.38e-14 | 1.30e-13 | 1.82e-7 |

The original and confirmation programs vary radius, center span,
bearing and horizontal shift. The original combines 16 fixed
programs and 24 random placements with four variants each. Seed
136491 supplied 24 additional placements after kernel commit
`9f5c3d1cd`. This is development confirmation. For the tapered
group, seed 136075 supplies 24 sets of nonparallel sides and
tilted poses. A fixed normal component s sets the second radius
to the first radius minus s times span. A trapezoid plus two
circular segments gives independent values and five parameter
derivatives, including tilt. Fresh centered probes use 10⁻⁵ mm
and 10⁻⁴ degrees. The worst weighted reverse error was 8.08 × 10⁻¹⁴.

All 304 meshes were closed with positive volume and outward
corner normals. The maximum scaled triangle volume derivative
error at 48 segments was 0.00208. Direct and retained STEP bytes
matched for each program. All 304 imports and all 304 independent
CadQuery builds were valid single solids. Maximum relative volume
error across both paths was 2.45 × 10⁻¹⁵ and maximum centroid
distance was 3.08 × 10⁻¹² mm.

In the [wall sweep](slot-moments/after/wall136.json.gz), all
28 gaps from 1.01 × 10⁻⁸ through 1.5 × 10⁻⁶ mm passed. The
other 28 placements at or below 10⁻⁸ mm failed during construction,
including eight larger penetrations with nonmanifold or open
boundaries. Side-crossing slots remain unsupported. No gradient
was reported on those failed solids.

## Observability and inertia

For a symmetric slot in this experiment, volume fixes area and
centroid x provides an offset. The angle drops out. A different
radius and span can produce the same area. With a singular value
cutoff of 10⁻⁸, the four-output Jacobian has rank two in all
[208 symmetric programs](slot-moments/after/inertia136.json.gz).
Adding six independent components of centroidal inertia in world
axes raises the analytical rank to four in every case. This is
local information. A half turn still gives the same shape.

The [reference](slot-moments/inertia136.py.gz) sums a rectangle
and two translated half disks, rotates the second moments and
uses the parallel-axis theorem for the stock and tool. Units are
mm at unit density. The [external study](slot-moments/after/accuracy136.json.gz)
recomputes Open CASCADE volume properties at three tolerances.
At 10⁻¹⁰, 12 of 208 tensor comparisons exceeded the scaled
10⁻⁸ threshold. At 10⁻¹² and 10⁻¹⁴ all passed, with maxima
5.32 × 10⁻⁹ and 1.17 × 10⁻¹⁰ respectively.

The [triangle integral](../../python/solidgrad/sim.py) computes the
properties of the sampled mesh. Against the continuous formulas,
zero of 208 tensor values and zero of 208 Jacobians met 10⁻⁸ at
either resolution. Maximum scaled errors at 48 segments were
0.00458 for inertia and 0.00549 for its rates. At 128 they
fell to 0.000645 and 0.000773. This motivates a continuous
second-moment API. Simulation exports were unchanged.

## Verification and cost

[Replay](slot-moments/validation.log.gz) confirms identical earlier
measurements, excluding timing fields, for 1,288 intersection
cases, 96 poses, 144 fits and 188 cut Jacobians with negative
controls. [Rust](slot-moments/rust.log.gz) passed 1,230 with four
ignored. [Python](slot-moments/suite.log.gz) passed 1,103 with
18 skipped. The [optional build](slot-moments/optional.log.gz)
passed 113. Five CUDA and nvdiffrast checks remain unavailable.

Median capture, retained value and backward times at 48 segments
were 0.762, 0.118 and 0.417 ms. At 128 they were 1.235, 0.162
and 0.381 ms. Backward p95 was 0.665 and 0.561 ms respectively.
Peak process RSS was 740,820 KiB including PyTorch, CadQuery and
records. CPU jobs overlapped. There is no baseline speedup
comparison because the earlier method rejected these inputs.

## Reproduction

Replay with `PYTHONPATH=tests python scripts/validate_slot_moments.py docs/results/slot-moments`.
See the [manifest](slot-moments/manifest.json) for hashes and
versions. Development runs before commit are identified by the
extension hash. Build baseline `57a821cd7` and final `9f5c3d1cd`
in separate activated worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Run the drivers at this report's revision with the final package
installed. Copy the baseline package with its binary to the folder
indicated below. The validator is at `b74ee8448`.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review136
mkdir -p "$t"/{before,after,prior,previous/after,previous/controls/after}
for file in docs/results/clip-clearance/{sections,contact,integrals134}.py.gz docs/results/{clip-moments,slot-moments}/*.py.gz; do
    gzip -dc "$file" > "$t/$(basename "$file" .gz)"
done
for file in docs/results/thin-stock/*.py.gz; do
    gzip -dc "$file" > "$t/prior/$(basename "$file" .gz)"
done
# Copy the baseline python/dcad folder to "$t/before/dcad".
PYTHONPATH="$t/before:tests:scripts" python "$t/slots135.py" "$t/before/slots135.json"
export PYTHONPATH=tests:scripts
python "$t/slots135.py" "$t/after/slots135.json"
for f in original taper confirmation; do python "$t/study136.py" "$t/after/$f.json"; done
for f in wall136 inertia136 accuracy136; do python "$t/$f.py" "$t/after/$f.json"; done
for f in contact stations134; do
    gzip -dc docs/results/clip-clearance/verified/"$f".json.gz > "$t/previous/after/$f.json"
done
for f in integrals134 captures posed135 recover135; do python "$t/$f.py" "$t/previous/after/$f.json"; done
python "$t/prior/edges.py" "$t/previous/controls/after/edges.json"
python "$t/prior/collect.py" "$t/previous/controls/after" moments
python scripts/validate_slot_moments.py "$t"
unset PYTHONPATH
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py tests/test_clip_clearance.py tests/test_clip_moments.py tests/test_slot_moments.py
```
