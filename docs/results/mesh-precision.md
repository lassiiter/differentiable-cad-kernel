# Mesh precision at the output boundary

Round 119 preserves **98 usable float32 meshes out of 142** in the
[thin-stock study](thin-stock.md#precision-limits) and flags the
44 that lose the wall. Previously, those 44 returned triangles of
zero area. A refusal counts against float32 coverage. The original
double-precision mesh, native pullback and STEP solid remain available.

## Using the checks

- Use double-precision parameters to preserve dimensions. Request
  `mesh_dtype=torch.float64` for tight clearances. Both PyTorch
  forward methods now raise `dcad.CadBuildError` when a float32
  output would collapse or invert a triangle. A retained capture
  supports `vertices_f32_bytes()` and `evaluate_frozen_f32_bytes(theta)`.
  Replay checks the new positions. An earlier valid capture cannot
  guarantee representability after an edit.
- Binary STL always stores single precision. [Export](../../python/solidgrad/export.py)
  checks the rounded positions and computes unit normals from the
  resulting triangles in double precision before opening the file.
  Passing float64 inputs to STL still requires this check. Prefer STEP
  for the original solid. Casting or transforming an already returned
  tensor outside dcad bypasses the guard.
- In Rust, use `Solid::try_to_mesh`, `try_to_mesh_with_chord` or
  `try_to_preview_mesh`. The existing infallible methods emit a
  diagnostic to standard error and return the original buffers for
  compatibility. **They can still return unusable geometry.**
  `TriangleMesh::check_precision` checks finite positions, index
  buffers and nonzero areas on a stored mesh.

The [native conversion](../../crates/solidgrad-tessellate/src/precision.rs)
widens the rounded coordinates back to double before testing
triangle areas. This avoids a fixed minimum area and avoids float32
underflow for small but representable triangles. With both position
buffers available, require a positive dot product of the two oriented
area vectors. The Rust display path already stores float32 positions.
Its [facade](../../crates/solidgrad/src/lib.rs) also compares tagged
planar triangles on paired arc cuts against the original oriented
support normals. The [first display trial](mesh-precision/initial.txt.gz)
missed eight oblique cuts when testing area alone. Each had two
inverted cap triangles despite positive area magnitude and paired edges.

These are local checks. They cannot certify global clearance,
self-intersections, untagged face orientation or accuracy of dimensions.
No vertex is nudged, no triangle is removed and no implicit origin shift
is applied.

## Measurements

The [driver](mesh-precision/screen.py.gz) starts with 142 enclosed
cuts and 80 transverse openings from the prior study. Add 96 enclosed
cuts using two windings, wall positions of ±32 and ±1024 mm, gaps of
5 × 10⁻⁷, 3 × 10⁻⁶ and 10⁻⁴ mm, and four rotations. The original x
axis either stays fixed, moves to y or −z, or turns by 37° about z.
Seed 119313 adds 24 boxes and 24 cylinders with randomized dimensions,
placement and angle. Each of 366 parts runs with both parameter dtypes
at 48 circle segments. The requested mesh type in this table is
float32 in both rows.

| Parameters | Usable | Collapse flagged | Inversion flagged | Earlier build refusal |
| --- | ---: | ---: | ---: | ---: |
| float64 | 278 | 80 | 8 | 0 |
| float32 | 282 | 74 | 8 | 2 |

The [old build](mesh-precision/before/screen.json.gz) returned all
170 bad conversions. On the [new build](mesh-precision/after/screen.json.gz)
ordinary forward, forward with normals, retained reuse, unedited frozen
replay and binary STL agree on every decision. Parameter rounding
changes some physical inputs. With float32 parameters the original
construction failures on rows 108 and 109 persist. Six of the 80
transverse cases lose triangles with float32 inputs. All 80 pass with
float64 inputs. On every successful double output the position, face
and split-normal hashes match between revisions.

All 560 returned meshes pass the directed-edge, corner orientation
and signed volume checks. Their vertices and normals equal the
independently rounded double outputs. Weighted position and normal
pullbacks with integer cotangents agree exactly with the double
output path. The derivative is that of the underlying continuous
geometry. Quantization itself is discontinuous. Frozen results equal
their own rounded double replay. On 44 cylinder runs the fresh and
replayed float32 values differ by up to 5.33e−15 mm near zero.

The [independent Rust probe](mesh-precision/display.txt.gz)
checks the 318 cuts made from double dimensions. All three checked
interfaces agree, with 230 usable and 88 refused. The display log
gives case index, success for fixed resolution, chord tolerance and
preview, then flat, inverted cap, repeated and unmatched edge counts
and the inverted triangle and face indices. The [legacy output](mesh-precision/display.log.gz)
contains 88 warnings. The [bicubic roof study](mesh-precision/after/roof.json.gz)
separately repeats the 56 double-input endpoints of the
[width sweep](opening-replay.md#ordinary-meshes). The Python check
keeps all 22 usable square-cut outputs and refuses the six other
squares and all 28 circular openings with orientation failures.

Both STEP paths yield 636/636 valid single solids in OCCT. Maximum
relative volume error against the circular segment formula is
2.58e−14 and maximum centroid error is 4.61e−13 mm. The
[Trimesh import](mesh-precision/after/stl.json.gz) keeps the 278
usable double-input STL results with identical face counts, winding,
volume and minimum area. All 366 earlier STLs reported watertight
and winding consistent in that consumer, including 80 flat cases
and eight local inversions. Edge incidence alone missed those defects.

## Coordinate frames

The [experiment](mesh-precision/local.py.gz) uses only the 238
enclosed cuts with double inputs. It subtracts a fixed origin and
applies a rigid basis before rounding, then restores world placement
in double precision. Bound the gap using the minimum and maximum
projected wall coordinates and the most outward inner vertex.
The accuracy test uses the worse relative error of those two bounds.

| Coordinates | Oriented with positive clearance | Relative gap error below 10⁻⁶ |
| --- | ---: | ---: |
| World | 150/238 | 0/238 |
| Centered on bounding box | 212/238 | 0/238 |
| Centered on wall at cutter station | 238/238 | 214/238 |
| Centered there and aligned to wall | 238/238 | 238/238 |

With the fixed wall frame, maximum relative gap error is 2.78e−7
and maximum absolute position error is 1.88e−6 mm. This diagnostic
uses the known feature placement. An opt-in local mesh API, gradient
transport through a declared frame, and stable frame choice over
edits remain open. Recombining a local mesh and its world transform
in float32 can lose the same clearance again.

## CPU timings

The [paired driver](mesh-precision/timing.py.gz) alternates two
processes within each shuffled block, using seed 119314. Each of
the 48 ordinary parts and 98 usable enclosed cuts gets one warm-up
and nine measured iterations. This gives 432 and 882 paired samples.
Use double parameters, float32 forward with normals, reuse the
same capture eight times, differentiate the vertex sum and write
binary STL from the float32 output. RSS includes imports.

The [first run](mesh-precision/timing.log.gz) showed a median
paired STL slowdown of 22% on ordinary parts and 23% on enclosed
cuts. With already rounded inputs both area vectors were identical.
The final writer computes one cross product in that case and
retains the orientation comparison on double inputs. All screen
and STL import rows [match](mesh-precision/exportCheck.log.gz)
between those two implementations.

The [final comparison](mesh-precision/postTiming.log.gz) reports
milliseconds on this CPU. Results depend on file system and load.

| Group and operation | Old median | New median | Old p95 | New p95 |
| --- | ---: | ---: | ---: | ---: |
| Ordinary fresh | 0.3976 | 0.3959 | 0.7487 | 0.7686 |
| Ordinary retained | 0.0369 | 0.0392 | 0.0753 | 0.0795 |
| Ordinary gradient | 0.3095 | 0.3150 | 0.7544 | 0.7441 |
| Ordinary STL | 0.2474 | 0.2748 | 0.4923 | 0.5795 |
| Enclosed fresh | 0.6583 | 0.6550 | 1.2237 | 1.3225 |
| Enclosed retained | 0.0398 | 0.0417 | 0.0823 | 0.0851 |
| Enclosed gradient | 0.5475 | 0.5324 | 1.3188 | 1.1335 |
| Enclosed STL | 0.2748 | 0.2968 | 0.6189 | 0.6305 |

The median of paired STL time ratios fell to 1.080 for ordinary
parts and 1.072 for enclosed cuts. The additional work includes
widening coordinates, finite checks and validation of triangle area.
The ordinary STL median rose by 0.0274 ms. Fresh forward and
gradient medians changed by less than 3% in either group.
Peak RSS was 745268 KiB before and 746348 KiB after.

## Reproduction

Run `python scripts/validate_mesh_precision.py docs/results/mesh-precision`
using the [validator](../../scripts/validate_mesh_precision.py) from
`42f0064fe`. Keep the prior thin-stock archive in place.
The [manifest](mesh-precision/manifest.json) identifies native binaries.
The [Rust suite](mesh-precision/finalRust.log.gz) passed 1,223 with
four ignored. The [Python suite](mesh-precision/finalSuite.log.gz)
passed 826 with 18 skipped, including the optional build and CUDA
checks. [Joined](mesh-precision/postJoined.log.gz) passed 24 in a
separate build. The [prior extension](mesh-precision/beforeTests.log.gz)
failed all nine [regression tests](../../tests/test_mesh_precision.py).
CUDA and nvdiffrast were unavailable.

For a new run build `e963b9cb3` and `4fb0cf661` in separate worktrees
with `CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory into the corresponding
`before` or `after` folder. Use the drivers at this report revision.
The intermediate Rust display test uses the initial patch instead
of the final change to `crates/vcad-kernel/src/lib.rs`. The archived
trial screen precedes the additional replay and STEP diagnostics.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review119
mkdir -p "$t"/{before,after}
for f in docs/results/mesh-precision/*.{py,rs,sh}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
# Populate the two dcad/ directories as described above.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python -c 'from dcad import _dcad; print(_dcad.__file__)'
    for name in screen roof stl; do
        python "$t/$name.py" "$t/$k/$name.json"
    done
done
python "$t/local.py" "$t/after/local.json"
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
python "$t/display_inputs.py"
bash "$t/trace.sh" "$t" > "$t/display.txt" 2> "$t/display.log"
gzip -dc docs/results/mesh-precision/initial.txt.gz > "$t/initial.txt"
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/timing.py" "$t"
python scripts/validate_mesh_precision.py "$t"
```
