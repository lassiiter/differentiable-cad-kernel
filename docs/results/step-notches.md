# Short circular trims after STEP healing

Round 130 fixes the displaced shared vertices and lost circles
from the [transfer study](step-transfer.md). The writer changes
shell face order and declared distance uncertainty on a restricted
class of parts. The native model and its derivatives are unchanged.
All acceptance results use CadQuery 2.8.0 with cadquery-ocp
7.9.3.1.1 and the default STEP reader.

| Check by part | Before | After |
| --- | ---: | ---: |
| Single opening, six circular edges | 232/232 | 232/232 |
| Single opening, shared vertices within 10⁻⁸ mm | 196/232 | 232/232 |
| Opposing trims, eight circular edges, original set | 6/24 | 24/24 |
| Opposing trims, eight circular edges, additional placements | 32/64 | 64/64 |

The largest single-opening vertex displacement fell from 4.95 × 10⁻⁸
to 2.01 × 10⁻¹² mm. Checking just the curve endpoints missed this
error. A valid solid can have a shared vertex that differs from
both evaluated curve ends within the reader's own tolerance.

## Where the curve changes

Compare the [original part](step-notches/test.step.gz) and
[updated export](step-notches/fixed.step.gz). The stock overlaps
the circular tool by 0.5 × 10⁻⁶ mm. At each end of the opening
a short arc runs almost parallel to the stock wall. The STEP
entities and raw translation retain all eight circles. The raw
shape fails validity. The default import is valid but replaces
two circles with lines. With notch repair alone disabled in the
diagnostic repair sequence, all eight survive. See the
[trace](step-notches/trace.log.gz).

OCCT [checks for a notch](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_9_3/src/ShapeAnalysis/ShapeAnalysis_Wire.cxx#L1651-L1775)
by comparing nearby edges in surface coordinates. A short arc
projects inside a line segment close enough to resemble a seam.
[Wire repair](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_9_3/src/ShapeFix/ShapeFix_Wire.cxx#L3484-L3604)
can then [reuse the second curve and average the vertex](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_9_3/src/ShapeFix/ShapeFix_Wire.cxx#L3709-L3756).
Reversing a plane and its face sense protected the circle at
one end in Round 123. With two opposing trims each sense leaves
one end exposed.

The first face also matters. In an isolated `ShapeFix_Face`
experiment with minimum tolerance 10⁻⁷ mm and precision 10⁻¹⁰ mm,
the wire tool's minimum falls to 10⁻¹⁰ after the first face.
At precision 10⁻⁶ it stays at 10⁻⁷. This is consistent with
[restoring precision](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_9_3/src/ShapeFix/ShapeFix_Face.cxx#L644-L647)
and [lowering the minimum](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_9_3/src/ShapeFix/ShapeFix_Root.cxx#L58-L66).
The following edits to baseline files isolate these effects on
the 24 pairs and 98 sensitive single openings.

| Trial | All eight circles | Single vertex check |
| --- | ---: | ---: |
| Original or explicit cap parameter curves | 6 | 62 |
| Uncertainty 10⁻¹⁰ mm alone | 6 | 62 |
| Straight wall first alone | 6 | 62 |
| Wall first and 10⁻⁸ mm | 8 | 98 |
| Wall first and 10⁻⁹ mm | 20 | 98 |
| Wall first and 10⁻¹⁰ or 10⁻¹¹ mm | 24 | 98 |
| Bilinear spline caps with expanded parameter range | 24 | 98 |

Uncertainty alone saved one of the two lost circles on 18 parts.
The spline experiment lost two analytic plane classifications.
See the [representation trials](step-notches/before/variants.json.gz)
and [ordering trials](step-notches/before/ordered.json.gz).

## Writer limits

The [writer](../../crates/vcad-kernel-step/src/writer.rs) leads
with an adjacent straight wall when the short arc projects inside
the wall segment within 10⁻⁷ mm on a qualifying split opening.
It retains the earlier plane reversal for a unique candidate.
The [precision checks](../../crates/vcad-kernel-step/src/writer/sketch.rs)
restrict the finer file uncertainty to one body and shell with
planes, cylinders, no inner loops and open fitted arc chains
without synthetic points. The budget of 2.5 × 10⁻¹¹ mm covers
each support residual and bounds frame roundoff by requiring
128 times machine epsilon times the coordinate norm below the
budget. For a fitted circle the check includes center offset,
radius mismatch where applicable and the radius times the sine
of the axis misalignment on both carriers. This is an engineering
margin. General coordinate ranges and other readers need separate
validation. Distant and compound exports retain the usual 10⁻⁶ mm
uncertainty in the [Rust regression](../../crates/vcad-kernel/tests/short_rim.rs).

Of 320 parts, 148 used the finer uncertainty. Across both builds,
hashes of the serialized entities agree after normalizing the
uncertainty and sorting shell references. The [entity audit](step-notches/after/audit.json.gz)
checks paired edge traversal, endpoints and analytic supports.
Maximum measured deviation was 1.55 × 10⁻¹³ mm. Direct and
retained bytes matched within each build.

## Independent imports and regressions

The original pairs cover scales 0.5, 1 and 3, both windings
and four widths from 1.01 × 10⁻⁶ to 0.0005 mm. Seed 130819
adds 32 placements in both windings with varying scale, tilt,
phase, overlap and width. These are development cases. All 176
direct and retained imports now give one valid solid with eight
planes, four cylinders and eight circular edges. Maximum relative
volume error was 5.33 × 10⁻¹⁵. Centroid, vertex and interval
errors were below 4.91 × 10⁻¹³, 6.87 × 10⁻¹² and 6.88 × 10⁻¹² mm
respectively. The 232 singles include 48 earlier rails, 152
sweep cases and 32 additional cases. The largest rim error
was 2.01 × 10⁻¹² mm.

All 96 original rail imports and the 62 earlier junction controls
were rechecked. All 56 earlier control files match by row across
builds, including the 654 cuts and 188 moment Jacobians. Two
smallest-step normal differences in the 80-case motion check
remain above 10⁻⁶ on both fresh and frozen probes. The five
[intersection volume misses](step-notches/controls/after/ops.json.gz)
remain outside the 654 passing cuts. See the
[validator output](step-notches/verified.log.gz).

Six new [regressions](../../tests/test_short_step_rims.py)
fail on the old build. The new build passes 1,230 Rust tests
with four ignored, 929 Python tests with 18 skipped and 25
optional joined-bore tests. Five GPU tests remain unverified.

## CPU cost

Two workers alternate order for the same 232 parts, with seed
123314, one warmup and nine measured runs per part. Times in
milliseconds include writing a temporary file for direct export.

| Group | Operation | Median before → after | p95 before → after |
| --- | --- | ---: | ---: |
| 98 changed | Capture | 0.754 → 0.752 | 1.103 → 1.090 |
| | Retained bytes | 0.310 → 0.311 | 0.474 → 0.482 |
| | Direct write | 0.562 → 0.570 | 0.967 → 1.006 |
| 134 unchanged | Capture | 0.742 → 0.744 | 1.102 → 1.157 |
| | Retained bytes | 0.309 → 0.305 | 0.473 → 0.473 |
| | Direct write | 0.561 → 0.567 | 0.855 → 0.902 |

Changed payloads grew by one byte at the median. Peak worker
RSS was 720,092 and 719,424 KiB. The modest increases in direct
write time also occur on controls. This run establishes no speedup.

## Reproduction

Replay the [archive](step-notches/manifest.json) from this checkout
with `PYTHONPATH=tests python scripts/validate_step_notches.py docs/results/step-notches`.
The manifest records versions, file checksums, extension hashes and
the expected baseline failures. The variant driver initially lacked
a torch import and stopped before data collection. The archive uses
the corrected driver. For fresh results build `a29e3d6e6` and
`bd836073a` in separate activated worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Use the checkout containing `1bde6152c` and this report for the
following commands. Copy the full `python/dcad` packages including
their extensions into the indicated folders.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review130
mkdir -p "$t"/{before,after,prior,controls/before,controls/after,removed,retained}
for group in thin-stock local-mesh junction-crossings retained-junctions step-notches; do
    case "$group" in
        thin-stock) dest="$t/prior" ;;
        local-mesh|junction-crossings) dest="$t/removed" ;;
        retained-junctions) dest="$t/retained" ;;
        step-notches) dest="$t" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$dest/$(basename "$f" .gz)"
    done
done
for f in test fixed; do
    gzip -dc "docs/results/step-notches/$f.step.gz" > "$t/$f.step"
done
# Populate before/dcad and after/dcad as described above.
export PYTHONPATH="$t/before:tests:scripts"
for f in options trace order face_trace; do python "$t/$f.py"; done
for f in variants ordered; do python "$t/$f.py" "$t/before/$f.json"; done
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    for f in double offsets imports audit; do python "$t/$f.py" "$t/$k/$f.json"; done
    for f in frames motion; do python "$t/removed/$f.py" "$t/$k/$f.json"; done
    for f in near randomized; do python "$t/removed/$f.py" "$t/$k"; done
    for f in retained randomized export; do python "$t/retained/$f.py" "$t/$k"; done
    for group in crossings layout moments checks; do
        python "$t/prior/collect.py" "$t/controls/$k" "$group"
    done
    for name in partition many axis_partition tangent near; do
        python "$t/prior/$name.py" "$t/controls/$k"
    done
done
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
PYTHONPATH=tests python scripts/validate_step_notches.py "$t"
```
