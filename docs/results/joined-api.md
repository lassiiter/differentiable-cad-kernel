# Optional capture of overlapping through-bores

Round 60 exposes the [tested joined kernel](joined-reserved.md)
as `CompiledProgram.capture_joined`. A box with two overlapping
vertical through-cuts can now be captured directly. The
[graph matcher](../../crates/solidgrad-core/src/joined/graph.rs)
accepts an optional X rotation, optional Z rotation and optional
final translation, in that order. Ordinary capture and direct
program export keep their previous exact-mode behavior.

## Using the feature

In a separate environment with the [CPU dependencies](../../README.md#cpu-quick-start)
build the optional extension and start a fresh Python process.

```bash
maturin develop --release --locked --uv --features extension-module,joined-bore-study
```

```python
from pathlib import Path
import dcad as dc

m = dc.Model()
h = m.param("height", 8.0)
r = m.param("radius", 1.0)
stock = m.cube(12.0, 10.0, h)
for x in (5.0, 6.9):
    drill = m.cylinder(r, h + 2.0, segments=48)
    stock = stock.difference(drill.translate(x, 5.0, -1.0))

p = m.compile(stock)
theta = p.initial_theta()
settings = dict(circle_segments=48, height_segments=1)
q = p.capture_joined(theta, **settings)
vertices, faces, normals, _, owners, meta = p.forward_with_normals(
    theta, pre_captured=q, **settings
)
loss = vertices.square().mean() + normals[:, 2].square().mean()
loss.backward()
print(p.param_names, theta.grad)

edited = q.trial([8.2, 1.0])
Path("joined.step").write_bytes(edited.export_step_bytes())
```

Use the same segment settings, parameters and program instance
for a forward call on a retained handle. The optional capture
defaults to 24 circle segments and one height segment. Ordinary
forward calls default to two height segments, so pass the
settings explicitly. The [handle protocol](../../python/solidgrad/_joined.py)
covers positions, split normals, native first-order derivatives,
topology and STEP. The `volume` property measures the signed
mesh volume. Distance queries and simulation mass properties
are outside this interface.

For [optimization](joined-solver.md), pass `initial_capture=q`
to `TrustRegionAdam.optimize`, with the same settings on the
optimizer. Export `result.best_capture.export_step_bytes()`.
Trials return separate handles. A rejected trial leaves its
parent available. For value-only evaluation use
`retain_for_grad=False` and `torch.no_grad()`. Such a handle
cannot run backward or start another trial. On a default
installation the method raises `CadBuildError` with build
instructions.

### Supported inputs

- Start with a plain box or a common circular fillet on the
  vertical edge at the origin, all four vertical edges or all
  twelve edges. Use the [validated selectors](joined-program.md).
- Use two 48-segment cylinders as above. Each height expression
  must be structurally the stock height plus 2 mm. Each lower
  end is at −1 mm. Both disks must lie within the flat core,
  with two transverse intersections. Near contact, containment,
  trim interference or poor sampling may cause refusal.
- Use separate X then Z rotations in degrees. Inactive axes
  must be literal zero. A parameter initialized to zero can
  move and is not a constant. Duplicate, reordered or unsupported
  operations are rejected. Place the translation last.
- Use 24 or 48 circle segments for the mesh and one axial span.
  The [coarse fillet bias](joined-reserved.md#accuracy-and-remaining-failures)
  and near-contact central difference errors remain. Recapture
  can change triangle correspondence. Recheck layout before
  evaluating an indexed loss.

## Evidence

The [baseline](joined-api/before.json) on `6f250304` admitted
only 16 of 128 programs through the low-level study capture.
The same 128 with explicit transforms all worked. The old
matcher required three trailing nodes even when a transform
was unnecessary. The [candidate](joined-api/after.json) on
`b9ba0bbc` reads just the compatible suffix from the output
backward, assigning literal zero expressions to omitted
components. It then requires the two original difference
operations. The [Python wrapper](../../python/solidgrad/cad.py)
shares the native implementation with the earlier study.

All eight placement subsets on eight ordered programs at
1.875° passed at both resolutions. The variants use X = 23°,
Z = −31° and translation (1.7, −0.8, 2.3) mm where present.
The [explicit control](../../scripts/probe_joined_api.py)
retains parameters set to zero for every omitted transform.
The compact program has no parameters for those operations.
The [comparison](../../scripts/validate_joined_api.py)
maps active columns by physical parameter. It compares
positions, split normals, indices, face ownership, corner
indices and signatures. At initial and fitted values it
compares every active native position and normal velocity,
mixed loss pullback and signed mesh volume slope.

| Measurement | Result |
|---|---:|
| Compact captures | 128/128 |
| Initial buffers identical to the previous explicit build | 128/128 |
| States matching explicit buffers on the new build | 256/256 |
| Active parameter columns matching exactly | 3,136/3,136 |
| Height recovery within 0.001 mm | 128/128 |
| Valid fitted STEP imports | 128/128 |
| Maximum fitted height error | 1.367e−5 mm |
| Maximum STEP relative volume error | 7.78e−16 |
| Maximum trim support error | 8.94e−15 mm |
| Maximum analytic centroid discrepancy | 8.49e−15 mm |

The controlled 0.137 mm height increase used the
[previous 384 rim correspondences](joined-integrated.md#scope-and-method)
and fixed priors. All fits stopped in seven forward iterations
with no backtracks. Matching explicit controls verifies the
graph and interface change. It is a regression exercise on
known geometries. The [independent evaluation](joined-reserved.md)
used the preceding explicit matcher.

Median capture was 28.5 ms, p95 77.3 ms. The solver took
64.6 ms median, p95 171.1 ms. Peak process memory was 799,236
KiB. Earlier explicit captures had a median of 32.2 ms. The
runs used different concurrent test loads and one traversal
without warmup. These timings do not establish a speedup.

Both builds reproduced all 116 ordinary web controls. Both
integrated archives passed rechecking. The [regressions](../../tests/test_joined_api.py)
include a shared drill radius, unused parameters, invalid
axes, incompatible settings, refusal followed by reuse and
a fit without placement. The opt-in build passed 390 Python
tests, the default 369. Both skipped five GPU checks. The
default also skipped ten new optional tests and two earlier
optional modules. Default Rust passed 1,165 tests with four
ignored. Five focused optional core tests passed.
See the [manifest](joined-api/suites.json) for exact builds.

## Reproduction

Use the [CPU setup](../../README.md#cpu-quick-start) and a
clean checkout. The archive checker works with the default
extension. The run used the same AMD EPYC 9V74 environment
as the [reserved study](joined-reserved.md#reproduction),
Python 3.12.14, CPU PyTorch 2.16.0, Rust 1.100.1 and
CadQuery 2.8.0.

```bash
python scripts/check_joined_api.py docs/results/joined-api
python scripts/check_joined_integrated.py docs/results/joined-integrated
python scripts/check_joined_integrated.py docs/results/joined-reserved --reserved
```

For a fresh comparison, use the probe from this checkpoint
with a study wheel built on `6f250304` in a separate checkout.
Set `before` to the absolute path of its unpacked wheel and
`old` to the absolute path of that clean earlier checkout. The previous
run reused the [verified earlier wheel](joined-reserved/suites.json).
Set up a fresh results directory alongside the archived web
controls. Run these commands from the current checkout.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=2
t=target/repeat-api
d=docs/results/repeat-api
mkdir -p "$t/opt" "$t/wheels" "$t/default" "$d"
root=$PWD
(
  cd "$old" || exit 1
  PYTHONPATH="$before:$old/scripts" python "$root/scripts/probe_joined_api.py" "$root/$d/before.json"
)
cargo test --release --locked -p dcad-core --features joined-bore-study --lib joined::
cargo test --release --locked --no-fail-fast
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
  python scripts/validate_joined_api.py "$d/after.json"
  for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$t/guard$suffix.json" --mode static $flag
  done
)
python scripts/check_joined_api.py "$d" --guards "$t"
python scripts/check_joined_api.py "$d"
```

The probe records the current Git checkout and the native
extension digest separately. The candidate validator
resumes at the last completed case for matching revision,
driver and binary.
The checker verifies all active columns and recomputes the
volume and STEP gates against the input and fitted height.
