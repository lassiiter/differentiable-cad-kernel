# Fixed local coordinates for differentiable meshes

A float32 consumer can lose an entire thin wall when the part is
far from the origin. With a fixed frame on the stock wall, all
286 enclosed cuts retained positive clearance. This includes
the 88 losses in the [earlier 238 cases](mesh-precision.md#coordinate-frames).
World output remains the default. A caller who needs a float32
mesh can now choose coordinates before rounding. Keep model
dimensions in double precision.

## Using the frame

See the [example](../../README.md#mesh-precision) and
[tests](../../tests/test_mesh_frame.py). Give `dcad.MeshFrame`
an origin in model units and three local axes as rows of a
right-handed orthonormal matrix Q in world coordinates. Identity
axes are the default. Coordinates are copied. The constructor
checks finiteness, handedness and orthogonality to 10⁻¹². Use
float64 for floating arrays and tensors. Trainable frames are
unsupported. Use the same frame for all steps in a fit.

- Pass `mesh_frame=frame` to the program, `forward` or
  `forward_with_normals`. Retrieve it from `meta.mesh_frame`.
  World points p become `(p - origin) @ Q.T` and split normals
  become `n @ Q.T` in double precision, then round to the requested
  output type. The retained handle, velocities and exports stay
  in world coordinates. Local indices and winding stay unchanged.
- Use `points_to_world` and `vectors_to_world` to restore the
  pose in double precision. Use `vectors_to_local` on native
  velocities. The backward pass rotates both incoming gradients
  by Q in double precision before applying the native pullback.
- For an ordinary retained handle, `frame.evaluate_frozen(meta.handle,
  edited_theta, mesh_dtype=torch.float32)` returns positions and
  split normals without autograd. It evaluates two double replays.
  A changed topology or unresolved correspondence can refuse.
  Use the program for gradients. The optional joined handle
  uses its own trial interface for edits.

The [Rust check](../../crates/solidgrad-py/src/mesh_frame.rs) compares
rounded triangle orientation with the rotated original area vector
on the host before device transfer. A bad origin can still cause a
collapse or inversion and raise `CadBuildError`. Positive orientation
alone cannot certify every clearance or rule out self-intersection.
A single frame can be unsuitable for distant features. Restoring
the world pose cannot recover bits lost during rounding.

## Geometry and independent references

[Inputs](local-mesh/screen.py.gz) include the original 142 enclosed
cuts, 80 transverse cuts, 96 axis and placement combinations and
48 ordinary boxes and cylinders. [Seed 120313](local-mesh/frames.py.gz)
adds 24 three-axis poses in both windings. Eight poses sample
±0.00001° around 0°, 37°, 90° and 180° in the last angle.
The origin is on the outer wall at cutter y and stock mid-height
in the unrotated part. Apply the stock placement and use the
rotated stock axes. All 414 use double inputs, 48 circle segments
and local float32 output.

All [414 cases](local-mesh/after/frames.json.gz) pass the mesh
checks. Fresh and reused outputs match the PyTorch double
transform followed by a single cast. Indices, face IDs, volume,
signature and census agree. Base replay agrees with the transformed
world replay. Projecting the restored points onto the wall normal
tests clearance against both extremes of the wall vertices.

| Quantity | Count | Maximum error |
| --- | ---: | ---: |
| Restored position, mm | 414 | 2.00 × 10⁻⁶ |
| Restored split normal | 414 | 4.13 × 10⁻⁸ |
| Relative wall gap | 286 | 2.78 × 10⁻⁷ |
| Weighted pullback against NumPy rotation | 1,242 | 2.23 × 10⁻¹⁵ |
| Translation velocity | 366 | 8.89 × 10⁻¹⁶ |
| Relative STEP volume | 732 | 2.58 × 10⁻¹⁴ |
| STEP centroid, mm | 732 | 4.61 × 10⁻¹³ |

The pullback comparison rotates position, normal and callable
output weights independently and uses a separate world capture.
Direct and retained STEP exports for all 366 cut parts reimport
as one valid solid in OpenCASCADE. Volume and centroid use
analytic references. The [world controls](local-mesh/after/screen.json.gz),
[STL](local-mesh/after/stl.json.gz) and [bicubic block](local-mesh/after/roof.json.gz)
repeat the prior rows exactly. The 732 world evaluations with two
input types still include 170 precision refusals and two construction
failures. The local study makes no claim about low-precision inputs.

## Edited geometry and gradients

[Motion](local-mesh/motion.py.gz) uses ±0.001° for sketch and stock
rotations, ±0.0001 mm times scale for stock translation and cutter y,
and one eighth of absolute clearance for cutter x. All 3,660 signed
fresh edits give usable double and float32 local meshes. Thirty
change layout including 12 changed signatures. Frozen replay
refuses 24 angular edits and 16 cutter x edits. The remaining
3,620 match their rounded double replay. On matching layouts,
fresh and replayed double outputs agree within 3.7 × 10⁻¹³.
Deliberately crossing the wall separately gives 336 topology
errors and 30 build errors near sketch junctions.

Compare every position velocity and both weighted derivatives
against central differences. Divide absolute error by the larger
of one and reference magnitude and require a maximum below 10⁻⁶.
Analytic pose checks agree within 2.84 × 10⁻¹⁴ and the forward
and reverse position derivatives agree within 1.34 × 10⁻¹⁴.

| Double probes | Pass | Miss | Layout or replay unavailable |
| --- | ---: | ---: | ---: |
| [Original](local-mesh/after/motion.json.gz) fresh | 1,720 | 92 | 18 |
| Original frozen | 1,720 | 84 | 26 |
| [Step sweep](local-mesh/after/sweep.json.gz) fresh | 1,046 | 184 | 38 |
| Step sweep frozen | 1,084 | 184 | 0 |
| [Four-point](local-mesh/after/stencil.json.gz) fresh | 80 | 0 | 0 |
| Four-point frozen | 80 | 0 | 0 |

All aligned misses are cutter x probes. The original steps
amplify cancellation for small translated gaps and incur
truncation error near transverse intersections. The [sweep](local-mesh/sweep.py.gz)
includes 2,536 signed edits. Half and three quarters of the
enclosed gap resolve every aligned check. All 286 frozen pairs
pass at each of these steps. Smaller angle steps at junctions
still change some layouts. On transverse cuts, steps of 2%,
0.5%, 0.125% and 0.03125% of penetration miss 80, 80, 8 and
14 times per mode. The [four-point check](local-mesh/stencil.py.gz)
combines the central slopes at 2% and 4% with Richardson
extrapolation using the measured half-widths. Maximum scaled
error is 9.48 × 10⁻⁷. These are development measurements.

Finite differences of the rounded float32 outputs pass just
two original pairs per mode and zero sweep pairs. Autograd
transports continuous geometry derivatives. Check them in double
precision. Mesh usability and finite-difference accuracy are
separate requirements.

## Runtime and failed trials

The [initial implementation](local-mesh/timing.log.gz) checked
triangles with PyTorch. Reuse medians were 0.263 and 0.284 ms
during concurrent experiments. An [intermediate version](local-mesh/numpy.patch.gz)
also changed matrix arithmetic to NumPy. It failed an
[exact regression](local-mesh/optimized.log.gz) and the
[exact output check](local-mesh/numpyFrames.json.gz) on 120
cases. The final implementation keeps PyTorch arithmetic and
moves triangle checks to Rust. All geometry, motion and sweep
rows match the first implementation.

[Final timings](local-mesh/finalTiming.log.gz) are median / p95
milliseconds. [Seed 120314](local-mesh/timing.py.gz) shuffles the
146 world-compatible parts and the three worker processes per
part. One warmup and nine measured rounds yield 432 ordinary
and 882 enclosed samples per path. Frame setup is excluded.
Reuse averages eight calls. The pullback uses unit position
weights. Velocity measures the first native parameter in world
coordinates.

| CPU operation | Prior world | Current world | Current local |
| --- | ---: | ---: | ---: |
| Ordinary fresh | 0.517 / 1.099 | 0.503 / 1.038 | 0.587 / 1.266 |
| Ordinary reused | 0.046 / 0.125 | 0.045 / 0.097 | 0.088 / 0.224 |
| Ordinary pullback | 0.417 / 1.040 | 0.382 / 0.972 | 0.429 / 1.149 |
| Ordinary velocity | 0.055 / 0.117 | 0.053 / 0.118 | 0.052 / 0.115 |
| Enclosed fresh | 0.905 / 1.570 | 0.875 / 1.512 | 0.944 / 1.874 |
| Enclosed reused | 0.047 / 0.117 | 0.048 / 0.118 | 0.096 / 0.237 |
| Enclosed pullback | 0.708 / 1.493 | 0.665 / 1.426 | 0.707 / 1.472 |
| Enclosed velocity | 0.145 / 0.333 | 0.142 / 0.317 | 0.143 / 0.291 |

Peak RSS in the same order was 746176, 745752 and 748964 KiB.
The extra work roughly doubles reuse time on these small parts.

## Reproduction

Run `python scripts/validate_local_mesh.py docs/results/local-mesh`
with the [validator](../../scripts/validate_local_mesh.py) at
`61fc938d0` and the prior archives in place. The [manifest](local-mesh/manifest.json)
records extension hashes because some runs precede their source
commits. [Rust](local-mesh/rust.log.gz) passed 1,223 with four ignored
for the default workspace members. The Python extension is built
separately. [Python](local-mesh/finalSuite.log.gz) passed 845 with
18 skipped. The [optional build](local-mesh/finalJoined.log.gz)
passed 25. CUDA and nvdiffrast remain unverified.

For new measurements, build `7eb878d45`, `fbde5af10` and `611a76fb9`
in separate worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory into the corresponding
`before`, `trial` or `after` folder. Use the report revision for
the drivers, tests and validator.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review120
mkdir -p "$t"/{before,trial,after}
for f in docs/results/local-mesh/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
# Populate the three dcad/ directories as described above.
for k in trial after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python -c 'from dcad import _dcad; print(_dcad.__file__)'
    for name in frames motion sweep; do
        python "$t/$name.py" "$t/$k/$name.json"
    done
done
for name in stencil screen stl roof; do
    python "$t/$name.py" "$t/after/$name.json"
done
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/timing.py" "$t"
python scripts/validate_local_mesh.py "$t"
```
