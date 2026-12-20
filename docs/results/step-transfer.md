# Keeping short circular edges through STEP repair

Round 123 follows [retained junctions](retained-junctions.md).
The original 48 cuts now keep all six circular edges on **96/96**
default OpenCASCADE imports, up from zero. All trims pass the existing
10⁻⁸ mm check. Additional tests still find shifted vertices and
conflicting repairs at opposite ends of the same cap.

## Locating the change

The [old file](step-transfer/test.step.gz) describes a shallow
opening through a tilted plate. A sketch junction lies just inside
the stock. The tiny arc from that junction to the wall shares a
vertex with a much longer straight edge.

1. Translate the manifold solid directly with `StepToTopoDS_Builder`
   at precision 10⁻⁶ mm and maximum tolerance 1 mm. The intermediate
   result is invalid but has six circles.
2. Run `ShapeFix_Shape` on a fresh translation. It produces a valid
   solid with five circles. Disabling just `FixNotchedEdgesMode` on
   another copy preserves all six and gives a valid solid.
   See the [mode trace](step-transfer/trace.log.gz). The acceptance
   tests always use the default CadQuery reader.
3. OpenCASCADE 7.9.3 [checks adjacent curves in the surface parameter
   plane](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_9_3/src/ShapeAnalysis/ShapeAnalysis_Wire.cxx#L1651-L1775)
   for a narrow return within 0.1 rad and tests overlap by projection.
   Its [wire repair](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_9_3/src/ShapeFix/ShapeFix_Wire.cxx#L3484-L3604)
   can split the long edge and repair the pair as a seam. The result
   depends on the order of the two edges.

Reverse the plane axis and `ADVANCED_FACE` sense together, independently
on each cap. This preserves the oriented surface while changing the
positive traversal on the support. Each cell below counts circles
replaced by lines **per part** in the [original experiment](step-transfer/before/experiment.json.gz)
and [clearance sweep](step-transfer/before/sweep.json.gz).

| Junction side | Parts | Neither | Lid | Base | Both |
| --- | ---: | ---: | ---: | ---: | ---: |
| Negative | 24 + 20 | 1 | 2 | 0 | 1 |
| Positive | 24 + 20 | 1 | 0 | 2 | 1 |
| Larger clearance, both sides | 112 | 0 | 0 | 0 | 0 |

The sweep uses both windings and sides, angles 0.0008, 0.002,
0.02 and 0.097 rad and ten wall clearances from 2 × 10⁻⁸ to
10⁻⁵ mm. Eight of 160 combinations fall outside this study
because arc length is at most 10⁻⁶ mm. The 40 sensitive cases
have clearances below 10⁻⁷ mm. Samples at 0.99 and 1.01 times
that distance bracket the transition in this family.

## Writer change and independent checks

[The writer](../../crates/vcad-kernel-step/src/writer/sketch.rs)
looks for a single eligible cap on a split arc opening. The arc
precedes a straight edge and the far end of the arc projects inside
that segment within 10⁻⁷ mm. The check requires a single interval
on the cylindrical strip, a parallel cap normal, forward orientations,
no inner cap loops and a plane used by just one face. Only the plane
axis and face sense change. This avoids adding parameter curves,
moving endpoints or changing native geometry.

Add 16 random placements in both windings with seed 123313, scales
0.5–3.5 and tilts within ±88°. Compare direct and retained bytes
and reimport with default settings. The [entity comparison](step-transfer/after/entities.json.gz)
accounts for numeric formatting and checks each changed axis and
sense. The other 134 payloads are byte identical to the previous build.

| Development inputs | Six circles before | Six after | Vertices within 10⁻⁸ mm after |
| --- | ---: | ---: | ---: |
| Original | 0/48 | 48/48 | 48/48 |
| Sweep | 112/152 | 152/152 | 124/152 |
| Random placements | 22/32 | 32/32 | 24/32 |
| Total | 134/232 | 232/232 | 196/232 |

Every [default result](step-transfer/after/imports.json.gz) is a
valid solid with eight planar and three cylindrical faces. Maximum
relative volume error is 7.56 × 10⁻¹⁰ or less and centroid error
is below 5.16 × 10⁻⁹ mm against the analytic reference. On the
original 96 imports the maximum errors against an independent
OpenCASCADE construction are 1.18 × 10⁻¹⁰ relative and
4.50 × 10⁻¹⁰ mm or less. The largest rim error is 5.26 × 10⁻⁹ mm.

Two limits remain.

- [Separate endpoint checks](step-transfer/after/offsets.json.gz)
  compare both cap heights at the sketch junction and crossings.
  Curve endpoints are within 2.01 × 10⁻¹² mm. In 36 cases the
  shared topological vertex moves by more than 10⁻⁸ mm on both
  builds, up to 4.951 × 10⁻⁸ mm, about half the clearance. The
  diagnostic copy with notch repair disabled stays within
  2.01 × 10⁻¹² mm. Keep the original tolerance.
- [Two competing junctions](step-transfer/after/double.json.gz)
  require opposite cap choices. The writer leaves these unchanged.
  At three scales, two windings and four widths all 24 files have
  eight circles and import as valid solids. Only six retain eight
  circles. The other 18 retain six.

## Mesh volume gradients

All [90 mesh probes](step-transfer/after/resolution.json.gz)
now close across five overlaps, both windings and nine requested
resolutions from 48 through 1,024. Against the circular segment
derivatives, 58 radius and 18 center translation slopes are within
1%. **Forty translation slopes have the wrong sign.** At 10⁻⁵ mm
overlap and 48 requested segments the first mesh gives −73.54 and
−20.21 mm² versus about −53.29 and +0.117 mm² for the solid.

An optimizer using signed triangle volume can move away from the
solid target even if each vertex velocity is correct. The
[chord error](wall-crossings.md#chord-error) depends on how
interior angles move with the wall intersection. Test a sampling
rule that keeps interior stations fixed relative to the cutter
and resolves moving ends locally. Differentiate the actual mesh
and compare it with fresh builds, frozen differences and the
independent solid integral.

## Regression and cost

The original native results including radius and translation
motion are unchanged. The [validator log](step-transfer/final.log.gz)
keeps the small-step misses. Controls include the earlier 654 cuts,
188 moment Jacobians, 80 transverse and six tangent probes, 62 cuts
with discarded junctions, 414 frame cases and 366 motion cases.
All four new regressions fail on the old extension and pass on the
new one. The focused run passed 34. Rust passed 1,223 with four
ignored. Python passed 859 with 18 skipped and the optional joined
build passed 25. GPU and held-out performance remain unverified.

[Paired CPU measurements](step-transfer/timing.log.gz) alternate
workers in shuffled case order with seed 123314. Discard one warmup
and keep nine repetitions per part. Times are milliseconds.

| Group | Operation | Median before → after | p95 before → after |
| --- | --- | ---: | ---: |
| 98 changed | Capture | 0.643 → 0.648 | 1.226 → 1.335 |
| | Retained bytes | 0.338 → 0.333 | 0.683 → 0.588 |
| | Direct write | 0.649 → 0.645 | 1.468 → 1.879 |
| 134 unchanged | Capture | 0.625 → 0.624 | 1.171 → 1.338 |
| | Retained bytes | 0.332 → 0.332 | 0.660 → 0.630 |
| | Direct write | 0.645 → 0.638 | 1.815 → 1.753 |

Changed payloads grew by one byte at the median. Peak worker RSS
was 720,456 and 720,708 KiB. Direct write p95 increased by 28%
on changed parts in this run. The similar medians and mixed tails
do not establish a speed improvement.

## Reproduction

At `df258ac01` or the accompanying documentation commit, replay with
`PYTHONPATH=tests python scripts/validate_step_transfer.py docs/results/step-transfer`
once the archive is available. The [manifest](step-transfer/manifest.json)
records versions, checksums and the expected nonzero runs. These include
the old regression failures, an initial compile error and a premature
control check. Build `ccf4ffc03` and `898147116` in separate worktrees
in activated environments with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory including its extension to
the corresponding folder below. Run from the repository root.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review123
mkdir -p "$t"/{before,after,prior,controls/after,removed,retained}
for group in thin-stock local-mesh junction-crossings retained-junctions step-transfer; do
    case "$group" in
        thin-stock) dest="$t/prior" ;;
        local-mesh|junction-crossings) dest="$t/removed" ;;
        retained-junctions) dest="$t/retained" ;;
        step-transfer) dest="$t" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$dest/$(basename "$f" .gz)"
    done
done
gzip -dc docs/results/step-transfer/test.step.gz > "$t/test.step"
# Populate before/dcad and after/dcad as described above.
export PYTHONPATH="$t/before:tests:scripts"
python "$t/trace.py"
python "$t/flip.py"
for f in experiment sweep; do python "$t/$f.py" "$t/before/$f.json"; done
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    for f in imports entities double; do python "$t/$f.py" "$t/$k/$f.json"; done
done
for f in resolution offsets; do python "$t/$f.py" "$t/after/$f.json"; done
for f in frames motion; do python "$t/removed/$f.py" "$t/after/$f.json"; done
for f in near randomized; do python "$t/removed/$f.py" "$t/after"; done
for f in retained randomized export; do python "$t/retained/$f.py" "$t/after"; done
for group in crossings layout moments checks; do
    python "$t/prior/collect.py" "$t/controls/after" "$group"
done
for name in partition many axis_partition tangent near; do
    python "$t/prior/$name.py" "$t/controls/after"
done
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
PYTHONPATH=tests python scripts/validate_step_transfer.py "$t"
```
