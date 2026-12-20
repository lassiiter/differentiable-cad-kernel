# Thin stock around a through cut

Round 118 covers a circular segment extruded through a rectangular
plate with a small positive clearance to one side. All **80 inward
edits** now yield closed, oriented double-precision meshes, up from
51. Two cap loops survive on each end, including after STEP exchange.
Single precision remains unsafe on 44 of 142 development examples.

## Geometry and sketch identity

[Round 117](shallow-openings.md) recovered cuts that break through the
side of the plate. Moving the center inward by twice the penetration
leaves a strip of material along that side. At these clearances a
general Boolean can sew the cut into the exterior or leave a cap open.
The [earlier export check](thin-stock/before/clear_step.json.gz)
succeeded on 14 of those open meshes. We check the mesh and exported
solid separately.

The [Boolean](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
now constructs the outer rectangle and inner sketch loop separately
for a marked, through-going arc chain with a chord. The arc must span
the direction toward the nearby wall. The clearance must exceed
10⁻⁸ mm and be at most `r(1 − cos(π/32))`, matching the angular
neighborhood of a shallow opening. The other lateral planes must
clear the full supporting circle by more than 10⁻⁶ mm. Both cap
rings share their vertices with the corresponding side strips.
The new path leaves global weld and exact-contact policies unchanged.

The [first version](thin-stock/first.patch.gz) closed these meshes.
Uniform sampling missed the nearest point on the arc in
[four earlier tests](thin-stock/oldTrial.log.gz). The final version
puts a generator at that point unless a sketch endpoint already lies
within 10⁻⁶ mm along the arc. This gives a sample whose motion can
be differentiated. It initially split one original cylinder into
[two STEP faces](thin-stock/splitTest.log.gz). The
[writer](../../crates/vcad-kernel-step/src/writer/sketch.rs)
removes the extra generator in a private export copy, requiring a
unique internal seam with the same marked cylinder support index
on both sides. The original sketch junction keeps its two distinct
supports. The [regression tests](../../tests/test_thin_stock.py)
check the 73° and 107° spans, orientation, closest point, velocity,
normals, moments and incompatible edits.

## Inward edits

The [input study](shallow-openings.md#independent-checks) contributes
48 combinations of clearance, scale and winding and 32 randomized
placements. Repeat the two-parameter edit using the original center
and separately rebuild the eight-parameter program with its original
13° rotation and 2 mm translation. These calculations can differ in
the last bit of the center. Both programs now pass even on rows 19
and 27, where the original mesh succeeded and the placed derivatives
failed.

| Measurement | Before | After |
| --- | ---: | ---: |
| Closed edited meshes | 51/80 | 80/80 |
| Edited STEP, both paths | 65/80 | 80/80 |
| Placed moment Jacobians available | 49/80 | 80/80 |
| Edited meshes open despite valid STEP | 14/80 | 0/80 |

The [wire audit](thin-stock/after/wires.json.gz) undoes the pose and
walks the oriented boundary of the cap triangles. All 320 caps have
four outer corners, one diameter and an inner arc subtending π.
The maximum x coordinate preserves the specified clearance to
10⁻¹⁰ mm. All triangles on each cap have the correct sign. Each
cap in the 320 reimported solids has two wires. Both direct and
retained STEP pass the volume and centroid bounds of 10⁻⁶ relative
and 10⁻⁵ mm against analytical volume and independent OCCT construction.

[Complex steps at 72 digits](thin-stock/section_ref.py.gz) check
all 80 placed moment Jacobians and their weighted reverse products.
Median, p95 and maximum scaled Jacobian error are 1.97e−13,
6.81e−12 and 1.10e−11. The worst reverse error is 4.78e−15.
Scaling divides by the larger of one and absolute reference magnitude.
[All 640 parameter columns](thin-stock/after/axis_inside.json.gz)
keep mesh layout on both signed edits. Maximum vertex velocity
error against fresh and frozen central differences is 1.90e−7 and
1.75e−7 respectively. Weighted normal errors stay below 5.1e−9.

## Neighboring cases

[Further checks](thin-stock/thin.py.gz) use the 80 enclosed cases,
16 more placements with both windings from seed 118313 and 30
junction probes. Random cases span scales 0.35 to 3.8, rotations
−85° to −12°, log-uniform gaps from 10⁻⁷ to 10⁻³ mm and translations
of ±25 or ±1000 mm. Junction probes use three scales, both windings,
a 5 × 10⁻⁷ mm gap and angular offsets of 0°, ±0.0001° and ±0.005°
from a sketch junction at the closest point.

All 142 double-precision meshes pass. All 284 STEP results have two
cylindrical faces and two wires per cap. Worst relative volume and
centroid errors are 2.14e−14 and 2.47e−12 mm. Position, split
normal, forward velocity and both weighted reverse checks at the
three sketch stations and distinct closest points agree with the
circle equations within 1.3e−13. No fallback parameters or local
probes were reported.

Of 3,408 signed edits, all build and retain the topology signature.
At the junction 20 angle, four radius and four center edits change
mesh layout. The [step sweep](thin-stock/validateFinal.log.gz)
passes on 1,676/1,704 fresh pairs with 28 unaligned, and 1,704/1,704
frozen pairs. Use the actual representable step for each central
difference. Worst aligned position and normal errors were 2.32e−7
and 3.91e−8. This leaves fresh correspondence open. Moving back
through the wall rejects all 142 old handles. Of those, 112 report
changed topology and 30 fail construction. Freshly building those
30 mirror openings on both revisions gives 26 open-boundary errors,
two nonmanifold generator errors and two refused fallbacks.

## Precision limits

[Public Python float32 results](thin-stock/after/precision.json.gz)
improve from 57 to 98 valid meshes out of 142, preserving all earlier
passes. In the [Rust display mesh](thin-stock/measureDisplay.log.gz)
the same 44 gaps round to zero, including 20/80 inward edits,
14/32 translated edits and 10/30 junction cases. All edge indices
pair, yet 36 meshes have two flat triangles and eight have four.
The display log records index, requested gap, B-rep gap, float32 gap,
flat triangle count, repeated and unmatched directed edges and
distance to the tip. Use double precision for these thin features.
The float32 calls can still return degenerate triangles.

[Earlier studies](thin-stock/validateFinal.log.gz) retain all 80
transverse cuts, six tangent refusals, 188 supported moment Jacobians,
654 base cases, 488 smooth endpoint checks, 288 whole-mesh checks
and 840 one-sided builds. The original 41 half-disks retain 188/246
motion passes, 48 topology refusals and ten index changes. Coarse
mesh slope failures, including 33/41 pose misses, remain. These are
development results. The held-out evaluation, GPU and comparison
with production kernels remain open.

## CPU measurements

[Paired runs](thin-stock/paired.log.gz) use two release processes
and alternate order within shuffled blocks from seed 118314.
Each process reconstructs the two-parameter enclosed cut. After
one warm-up per input and nine measured repetitions the 51 cases
completing on both binaries yield 459 pairs. All 720 measured calls
finish on the new build. The [before data](thin-stock/before/paired.json.gz)
retain the 29 failing cases.

| Shared inputs, milliseconds | Old median | New median | Old p95 | New p95 |
| --- | ---: | ---: | ---: | ---: |
| Capture | 10.131 | 0.626 | 15.087 | 0.873 |
| Retained STEP | 0.627 | 0.308 | 0.936 | 0.447 |
| Radius velocity | 0.499 | 0.148 | 0.760 | 0.252 |
| Unedited replay | 9.397 | 0.143 | 14.193 | 0.230 |

Peak RSS including imports rose from 713608 to 714104 KiB.
The new median capture across all cases is 0.616 ms. Avoiding
general splitting and sewing reduces work. Mesh density also
changes. On the closed inward edits the original median triangle
count is 526. The new median over all 80 is 218 at the same
resolution. Treat timings as local to this workload.

## Reproduction

Run `PYTHONPATH=tests python scripts/validate_thin_stock.py docs/results/thin-stock`
with the earlier studies in place. The [Rust suite](thin-stock/rustFinal.log.gz)
passed 1,220 with four ignored. The [Python suite](thin-stock/suiteFinal.log.gz)
passed 817 with 18 skipped. The [optional joined build](thin-stock/joined.log.gz)
passed 24. Separate [void](thin-stock/void.log.gz) and
[revolution](thin-stock/finalrevolved.log.gz) checks passed. CUDA
and nvdiffrast were unavailable.

Build `61339d43f` and `824a0a245` in separate worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each `python/dcad` directory including its extension into
the corresponding `before` or `after` subdirectory below. Run at
the report revision using the [validator](../../scripts/validate_thin_stock.py)
from `7396aa27a`. The [manifest](thin-stock/manifest.json) records
binary hashes because the data headers can precede local commits.
The early trial used the archived patch on the baseline. The
intermediate split build used only the final Boolean change.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review118
mkdir -p "$t"/{before,after}
for f in docs/results/thin-stock/*.{py,rs,sh}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
# Populate the two dcad/ directories as described above.
cp docs/results/shallow-openings/after/extended.json.gz "$t/before/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python -c 'from dcad import _dcad; print(_dcad.__file__)'
    if [ "$k" = after ]; then
        for group in crossings layout moments checks; do
            python "$t/collect.py" "$t/after" "$group"
        done
        for f in partition many axis_partition; do python "$t/$f.py" "$t/after"; done
    fi
    for f in tangent near inside clear_step; do python "$t/$f.py" "$t/$k"; done
done
for f in axis_inside thin wires; do python "$t/$f.py" "$t/after"; done
for k in before after; do
    PYTHONPATH="$t/$k:tests:scripts" python "$t/precision.py" "$t/$k"
done
python scripts/validate_revolved_solids.py "$t/revolved.json"
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
python "$t/display_inputs.py"
bash "$t/trace.sh" "$t" > "$t/measureDisplay.log"
PYTHONPATH=tests python scripts/validate_thin_stock.py "$t"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
```
