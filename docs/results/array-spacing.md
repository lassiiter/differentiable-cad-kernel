# Four-bore spacing and base winding

The [spacing test](../kernel-targets.md#four-bore-spacing-and-rim-identity)
separates ordinary meshes, rounded capture positions and the
ability to build a frozen plan. **All 80 ordinary meshes passed**,
up from 62. The display fixes preserve the 36 supported frozen
captures. The other 44 still refuse overlapping grid windows.

## Failures and repair

On a 12 × 10 mm block, cut two parallel pairs of vertical 0.75 mm
radius bores. Vary the axis, placement and separation as in the
[original screen](bore-arrays/spacing.json). The 20 additional
placements keep those gaps but change the height, lifts, rotation
and cut order. The [test protocol](../../scripts/validate_array_spacing.py)
at `07a819bc` reserves seed 716493. That set was first run after
the repair commit and is now regression data.

At 0.00002 mm clearance the regular roof grid cannot fit separate
padded windows and the ordinary mesher uses a general trimmed
surface. Both walls and the roof still have the same rim samples.
The previous weld used its 0.001 mm spatial hash on this path,
merging stations on opposite cylinders. The unrotated meshes lost
16 shared vertices apiece. On the rotated stocks the loss was
between 5 and 12. In the [Rust regression](../../crates/solidgrad-core/src/program/bicubic.rs)
the centered Y case failed on a non-manifold edge even though
the boundary edge test passed.

At a centered 1 mm Y gap, rounding the positions of a long,
nearly tangent triangle on the planar base to f32 reversed its
winding. It was visible in both ordinary meshes and both rounded
captures. Edge pairing alone passed. So did the f64 motion tests.

At `06cd092b` the [ordinary tessellators](../../crates/solidgrad-tessellate/src/lib.rs)
use the fine seam weld for marked circular arrays with four or
more bores, including the general trim path. On the
[base](../../crates/solidgrad-tessellate/src/opening/base.rs)
the triangulator checks each triangle's minimum altitude against
four f32 epsilons times the stock diagonal. When it is unsafe,
the code looks for the triangle across the longest side. It
exchanges the diagonal only if both new triangles have positive
orientation and clear the altitude margin. No boundary changes,
extra samples or coordinate perturbations are required. The
search is linear per unsafe triangle and can be quadratic in the
worst case. This is a local quality improvement. There is no
guarantee that an alternative diagonal exists, or that f32
precision survives arbitrarily large translations.

## Measurements

| Sample | Paired ordinary | Positive ordinary | Captures | Positive after f32 rounding |
| --- | ---: | ---: | ---: | ---: |
| [Original before](array-spacing/before.json) | 32/40 | 38/40 | 18/40 | 16/18 |
| [Original after](array-spacing/after.json) | 40/40 | 40/40 | 18/40 | 18/18 |
| [Rotated before](array-spacing/reserved-before.json) | 32/40 | 40/40 | 18/40 | 18/18 |
| [Rotated after](array-spacing/reserved.json) | 40/40 | 40/40 | 18/40 | 18/18 |

Both ordinary APIs agreed. Each roof shared all 1,632 or 1,728
expected vertices at 24 or 48 segments. The worst signed cosine
with the owner surface normal was 0.93059. All 40 STEP reimports
passed on both builds. The largest relative volume and centroid
errors against the integrated stock were 7.33e-15 and 1.77e-12 mm.

All 36 accepted settings on the new kernel retained their layout
for 1,728 signed edits. All 864 derivative comparisons passed.
The maximum absolute discrepancy was 4.74e-9. Checks include
JVPs, position and normal VJPs against fresh and replayed central
differences at 5e-6 and 1e-6, and the position adjoint identity.
The same 432 comparisons passed on the original 18 accepted
settings before repair. The rotated baseline measured static
geometry only. A spacing row can pass the ordinary checks and
record a refused capture. The checker tests those counts separately.

The [earlier well-spaced cases](array-spacing/arrays/) also change.
The minimum f64 triangle area increased on all 64 meshes. Over the
full sample its minimum rose from 8.64e-8 to 6.39e-7 mm². The
largest absolute change in any volume-gradient component was
1.43e-14. The smallest cosine on each unrounded capture was
unchanged. The alternate diagonals can change triangle indices
between builds. Create new captures when changing the kernel.
All 3,072 signed edits retained layout and all 1,536 derivative
comparisons passed again, including the original reserved set.
All 64 STEP imports and all ten contact and unsupported-tool
controls passed.

## Cost

The 48-segment table uses the [earlier protocol](bore-arrays.md#cost).
Medians and ranges are over five warm calls in milliseconds,
with one process per count and peak RSS across both resolutions.
Each linked file also includes the first call and 24-segment data.

| Tools | Capture range | Capture | Position replay | Joint reverse | Peak MiB |
| ---: | ---: | ---: | ---: | ---: | ---: |
| [4](array-spacing/arrays/cost-4.json) | 48.97–50.83 | 50.25 | 8.28 | 83.05 | 673.9 |
| [6](array-spacing/arrays/cost-6.json) | 74.46–84.59 | 77.72 | 12.65 | 132.72 | 688.9 |
| [9](array-spacing/arrays/cost-9.json) | 124.15–144.57 | 132.17 | 22.02 | 190.59 | 708.5 |
| [12](array-spacing/arrays/cost-12.json) | 197.45–218.34 | 203.25 | 36.13 | 238.42 | 737.1 |

Two short measurements increased relative to the previous study.
At nine cutters and 24 segments median capture went from 112.98
to 159.52 ms. At twelve cutters and 48 segments median position
replay went from 30.98 to 36.13 ms. An
[alternating comparison](array-spacing/alternating.json)
ran four fresh processes per build in ABBA BAAB order. Each ran
eight captures of the same stock and replayed the lift edit
once per new handle. The first measurement per setting is excluded
from each process median. Both builds returned identical replay
position bytes on the final call in every process.

The median of the four process medians rose from 124.72 to
133.78 ms for capture (+7.3%) and 34.02 to 35.23 ms for
replay (+3.6%). The smaller penalties in the alternating
run are still worth tracking. The altitude check and search for
a neighboring triangle run only during triangulation. Frozen
replay does not repeat that search. This comparison cannot
attribute the time changes to a specific routine. Keep the
repair for the demonstrated orientation and seam fixes and
profile capture and replay separately before claiming a speedup.

## Next test

In a [six-bore screen](array-spacing/three-pairs.json) the three
pair midpoints either coincide on the separation axis or move
apart by 0.06 mm per pair. The latter case also rotates the stock
and interleaves the cutter order. All 16 STEP exports and all
32 ordinary meshes passed. The worst ordinary signed cosine was
0.87124. Only 4/16 and 6/16 captures passed at 24 and 48 segments
respectively. As with the four-bore screen, the 0.5 mm gap passed
and the centered 0.2 mm gap passed at 48 only. The
[next gate](../kernel-targets.md#multiple-close-pairs-on-one-roof)
covers both samples. A single moving row attached to the first
pair would couple the motion of three independent gaps.

## Reproduction

The [build record](array-spacing/suites.json) identifies the CPU
test builds, the isolated wheel and native probe used in the study,
and the editable installation used by the full Python suite.
The merged kernel `f7902ed9` has identical Rust and package sources
to `06cd092b`. The unmodified kernel at `dd02e0a7` supplied both
old binaries. The reserved baseline's revision names the newer
checkout running the script. Its binary digests identify the old
kernel. The runtime and thread settings follow the
[bore array study](bore-arrays.md#reproduction).

The release Rust suite passed 1,157 tests with 4 ignored. Python
passed 266 with five CUDA and nvdiffrast skips on an idle machine. An earlier
concurrent run passed 265 and missed the three-bar linear pattern
timing bound at [line 828](../../tests/test_gradcheck.py#L828).
It measured 21.966 ms against a 10 ms limit with compilation and
four motion studies running. The threshold was unchanged.

A [focused check](../../scripts/profile_pattern_synthesis.py)
repeated the pattern on 31 fresh captures. Synthesis took at most
0.631 ms [during compilation](array-spacing/pattern-during-build.json) and
0.316 ms [in isolation](array-spacing/pattern-idle.json), with a
warm idle median of 0.104 ms. Scaled differences from the
same-plan central reference stayed below 1e-5. These reruns
do not establish the cause of the timing outlier.

The optional [cavity import test](array-spacing/voids.json) also
passed separately after generating its fixtures. CadQuery produced
a box, sphere, torus, cylinder, bored block and a block with two
cavities. The native STEP reader, ordinary mesh and frozen plan
passed all six controls. The maximum relative volume error against
the analytic solid was 0.000362 on the hollow sphere.


Audit the saved data with
`python scripts/check_array_spacing.py docs/results/array-spacing`.
To regenerate from the checkpoint, build `dd02e0a7` separately
using the archive procedure in the bore array study. Set `old` to
the resulting directory containing `pkg` and `src`. The two old
measurements and the three-pair screen exit with status 1.
The unsharded motion command below gives the same case order as
the archived data. To split the work, run three jobs with
`--shard 0 3` through `--shard 2 3` into `motion-0.json` through
`motion-2.json` and use `python scripts/combine_array_motion.py`
on their directory.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=target/review-spacing
a=$d/arrays
mkdir -p "$a"
(
    export PYTHONPATH="$old/pkg"
    binary="$old/src/target/release/examples/inspect_square_pair"
    python scripts/validate_array_spacing.py "$d/before.json" --binary "$binary" --motion || test $? = 1
    python scripts/validate_array_spacing.py "$d/reserved-before.json" --binary "$binary" --reserved || test $? = 1
)
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair
python scripts/validate_array_spacing.py "$d/after.json" --motion
python scripts/validate_array_spacing.py "$d/reserved.json" --reserved --motion
python scripts/validate_bore_arrays.py "$a/controls.json" --mode controls
for m in static native motion; do
    python scripts/validate_bore_arrays.py "$a/$m.json" --mode "$m"
    python scripts/validate_bore_arrays.py "$a/$m-reserved.json" --mode "$m" --reserved
done
for n in 4 6 9 12; do python scripts/validate_bore_arrays.py "$a/cost-$n.json" --mode cost --count "$n"; done
python scripts/profile_pattern_synthesis.py "$d/pattern-idle.json"
python scripts/profile_array_repair.py "$d/alternating.json" "$old/pkg"
python scripts/probe_array_rows.py "$d/three-pairs.json" || test $? = 1
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$d/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
```
