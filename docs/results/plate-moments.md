# Recovering dimensions with continuous plate moments

[Round 84 protocol](../kernel-targets.md#continuous-volume-and-first-moments-for-recovery)
was committed in `6c480d8e`. The [native changes](../../crates/solidgrad-core/src/seed/plate.rs)
landed in `7aeb429b`. The four original plates passed before freezing the
[driver](../../scripts/probe_plate_moments.py) at `2a88cc75` and running
the twelve reserved cases. All 16 recovered both hole radii and the rim
finish at both sampling settings. Seed 841073 is now regression data.

## Using the feature

```python
import torch
import dcad as dc

model = dc.Model()
r = model.param("radius", 2.)
c = model.param("finish", .5)
plate = model.cube(20., 15., 10.) - model.cylinder(r, 12.).translate(8., 7., -1.)
program = model.compile(plate.chamfer_edges(c, near=(10., 7., 10.)))
theta = program.initial_theta(dtype=torch.float64)
handle = program.capture(theta)
m = program.plate_moments(theta, pre_captured=handle)
volume, centroid = m[0], m[1:] / m[0]
gradient, = torch.autograd.grad(centroid[2], theta)
```

The last three entries integrate world coordinates over the solid. For
millimeter inputs the units are mm³ and mm⁴. Omit `pre_captured` for a
new capture. Reuse requires the same program, parameters and sampling,
plus retained intermediates when differentiating. Existing mesh volume,
inertia and mesh losses keep their definitions. The new method requires
a successful ordinary capture even though the integration is independent
of its triangles.

Supported inputs are certified rectangular plates, optionally with four
equal quarter-round vertical corners, one or two separated straight
through bores and at most one 45° equal-leg chamfer or quarter-torus
fillet at a rim. The native method requires the topology metadata from
the through-drill and finish builders. It rejects unrecognized stock.
Backward requires analytic seeds and a fixed supported topology. There
is no geometry or gradient fallback. Keep dimensions away from contact,
selection changes and feature collapse. Arbitrary trims, multiple rim
finishes, second derivatives, extreme scales and large world offsets
remain outside the evidence here. Use float64 when subtracting moments
with a large common origin.

## Construction and derivatives

For width W, depth D, thickness H and corner radius R, start with
`H (W D − (4 − π) R²)` at the intersection of the stock midplanes.
Subtract `π r² H` at each drill's intersection with the midplane.
At inward depth `c u` from a treated cap the annular cut adds width
`c w` with `w = 1 − u` for a chamfer and `w = 1 − √(1 − (1 − u)²)`
for a fillet. Integrate `π (2 r c w + c² w²)` over depth for the
additional volume. Multiply the integrand by depth for the inward
first moment. Accumulate relative to the stock center before shifting
to the world origin. The outward band axis selects the sign on either cap.

First-order dual scalars propagate the integrals through support
velocities, including side-plane motion at the center, the moving drill
intersection, and the tilted cap normal. This uses dcad's native surface
seeds. The first backward call computes four rates per parameter and
the autograd context retains them for further contractions. There is
no added computation on the ordinary mesh path. Complexity depends on
the number of active parameters, features and surfaces.

## Recovery and geometry

Exact synthetic measurements came from independent CadQuery 2.8.0
construction and OCCT mass integration at tolerance 10⁻¹⁰. Known
inputs include stock, pose, centers, finish type and operation order.
Only volume and local X and Z first moments about (Ax, 0, H/2)
enter the Newton residual. Each step uses a fresh capture. Scale the
update uniformly to limit each dimension change to 0.2 mm and stop
below 10⁻⁸ maximum absolute residual. The selector stays at the
initial guess. The continuous run permits ten evaluations, the earlier
mesh study eight. All converge in five to seven. Unscaled Jacobian
condition numbers ranged from 16.4 to 208.2 and depend on units.
This test cannot establish identifiability under noise or recovery from images.

| Measurements used in solve | Dimensions within 10⁻⁴ relative | Intended fit and edit STEP passes | Worst relative dimension error |
| --- | ---: | ---: | ---: |
| Original mesh 48 | 0/4 | 0/8 | 2.77 × 10⁻³ |
| Original mesh 128 | 1/4 | 0/8 | 6.95 × 10⁻⁴ |
| Two-resolution estimate | 4/4 | 4/8 | 4.73 × 10⁻⁵ |
| Continuous original, each resolution | 4/4 | 8/8 | 3.05 × 10⁻¹³ |
| Continuous reserved, each resolution | 12/12 | 24/24 | 1.98 × 10⁻¹¹ |

The [old mesh run](plate-moments/base.json.gz) and
[new mesh run](plate-moments/recovery-complete.json.gz) agree exactly
apart from timing and metadata. The solver fits biased measurements
even when the mesh residual vanishes. Continuous fits followed identical
trajectories at 48 and 128. Reserved median relative errors were
4.50 × 10⁻¹⁵, 2.61 × 10⁻¹⁵ and 5.26 × 10⁻¹³ respectively for radii A,
B and the finish. See the [original](plate-moments/dev.json.gz) and
[reserved](plate-moments/reserved.json.gz) trajectories.

All 64 STEP imports, including a +0.05 mm finish edit at every fit,
contained one valid solid with the expected surface counts. Both wall
rings and the cone or torus profile were checked after undoing placement.
Maximum profile discrepancy was 1.43 × 10⁻¹⁴. Against intended solids
the worst relative volume error was 2.01 × 10⁻¹⁴ and centroid distance
1.73 × 10⁻¹³ mm. Against STEP at the actual recovered dimensions,
native integration differed by at most 6.67 × 10⁻¹⁶ relative and
1.21 × 10⁻¹⁴ mm. OCCT also rebuilt each actual shape independently.

## Gradients and cost

All 256 directional checks passed. Each of 16 programs used the
two radii, finish, X rotation in degrees, three translations and a
mixed direction, each at steps 10⁻⁵ and 5 × 10⁻⁶. Every native endpoint
required the original topology signature. For a contraction with
weights (1, 0.04, −0.03, 0.05) divided by 1000, peak absolute
difference divided by max(1, absolute slopes) was 5.34 × 10⁻¹⁰
against fresh native evaluations and 4.37 × 10⁻¹⁰ against independent
OCCT. Removing the factor 1/1000 gives 2.15 × 10⁻⁸ and 2.11 × 10⁻⁸.
Single-hole tests also check every component by fresh finite differences.

Median / nearest-rank p95 in ms for the three measurements and their
3 × 3 Jacobian on CPU, 12 shuffled repetitions per original plate,
48 samples per cell. A first call per job is recorded separately.

| Segments | Mesh fresh | Continuous fresh | Mesh reused | Continuous reused |
| ---: | ---: | ---: | ---: | ---: |
| 48 | 36.70 / 45.77 | 29.14 / 34.89 | 8.56 / 11.65 | 0.71 / 1.14 |
| 128 | 52.58 / 71.59 | 34.41 / 44.65 | 16.95 / 27.54 | 0.72 / 1.32 |

Fresh timing includes tessellation. Reuse excludes the original capture.
Capture alone took 28.11 and 36.02 ms before, 28.09 and 34.54 ms after.
Separate process runs cannot distinguish small changes from host variation.
Peak RSS was 736840 KiB for the mixed timing process and 716448 KiB for
the old capture-only process, including imports and retained handles.
These different workloads do not isolate kernel allocations or establish
a general speedup over another kernel.

## Reproduction

See [manifest and hashes](plate-moments/manifest.json). CPython 3.12,
CPU PyTorch 2.16.0 and `python/dcad/_dcad.abi3.so`. For the prior
measurement build `58485d94` separately, save its loaded `dcad`
package under `$prior` and use the timing script from `db8344f5`.
On the current revision run the following from the repository root.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/round84
mkdir -p "$t/single"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so
python -m pytest -q tests/test_plate_moments.py
python scripts/probe_plate_moments.py "$t/dev.json"
python scripts/probe_plate_moments.py "$t/grad.json" --grad
python scripts/probe_plate_moments.py "$t/reserved.json" --reserved
python scripts/probe_plate_moments.py "$t/rgrad.json" --reserved --grad
python scripts/check_plate_moments.py "$t"
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
PYTHONPATH="$prior" python scripts/time_plate_moments.py "$t/previous.json" --prior
python scripts/time_plate_moments.py "$t/time.json"
python scripts/check_plate_moments.py docs/results/plate-moments
python scripts/check_bore_orders.py docs/results/plate-moments
```

The [round 83 commands](bore-orders.md#reproduction) with the new
output directory reproduce the mesh study, histories, contact and
single-hole checks. All 168 paired builds, 120 single-hole builds,
336 derivative pairs and 108 web decisions passed. The four exterior
controls retain their earlier limitations. Rust passed 1195 with four
ignored. Python passed 552 with 18 skipped, including 13 optional
joined-study checks and five GPU checks. CUDA remains unverified.
