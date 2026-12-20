# Preserving short circular edges in STEP

Round 113 compares `7c1945a65` and `83885db5b` on CPU.
**640/640 captured cuts now pass the STEP volume gate
on each export path**, up from 620/640. Open CASCADE
reimported one valid solid per cut with maximum relative
volume error 4.86 × 10⁻⁷ and maximum centroid distance
2.39 × 10⁻⁶ mm from its independent Boolean build.
Fourteen additional inputs still refuse capture.
[Three small arcs](#where-the-arc-is-already-missing)
still disappear before export, even though the volume
gate passes.

## Recovering the adjacent faces

The [area discrepancy](cylinder-fans.md#short-arcs-in-step)
was consistent with replacing circular arcs by chords.
On cutoff row 4 the [topology trace](short-rims/traced.log.gz)
shows the cap and cylinder both traverse vertices
73 → 77 → 78 → 117. Each loop has its own half-edges
with neither a parent edge nor a twin. This bypasses
reconstruction for paired edges. The point fitter
requires at least five points on an open circle.
Reducing that minimum would also admit sparse polygons.

During the existing junction scan, the [writer](../../crates/vcad-kernel-step/src/writer.rs)
now indexes orphan half-edges by unordered vertex IDs.
[Short runs](../../crates/vcad-kernel-step/src/writer/short_rim.rs)
of one to three chords may use this index only when
each segment has exactly two uses by the same two
distinct faces. The plane must be perpendicular to
the cylinder axis within the existing rim tolerance.
The common circle comes from the wall radius and the
axis projection of the first point. The original tests
for a transverse rim must pass for the whole run and
each constituent chord, including endpoint residuals,
nonzero turn and a sweep of at most a quadrant. All
turns must agree in direction. The writer emits one
shared circular edge, using the existing cache for
the other traversal. Ambiguous adjacency, a diameter
or an unverifiable fit leaves the prior behavior in place.
This change only affects STEP emission.

## Arc coverage

The [reimport sweep](short-rims/spans.py.gz) checks direct
export and export from a retained 48-segment capture.
[Before](short-rims/before/spans.json.gz) and
[after](short-rims/after/spans.json.gz) counts were the
same for both paths. The first two rows are subsets
of the 640 cuts. The third adds 24 random placements
and their reversed sketches, seed 113313, scale 0.32
to 1.2, rotation magnitude 28° to 36.5° and tilt
between −65° and 65°.

| Family | Circular trims before | After | Volume passes before | After |
| --- | ---: | ---: | ---: | ---: |
| Six station cases | 2/6 | 6/6 | 2/6 | 6/6 |
| Smallest cutoff cases | 4/32 | 32/32 | 16/32 | 32/32 |
| Additional tilted parts | 28/48 | 48/48 | 44/48 | 48/48 |

The [edge check](../../tests/test_short_step_rims.py)
undoes the rigid placement. At both ends of the cut it
checks edge type, circle center and radius, endpoint
residuals, arc length and contiguous angular coverage
within 10⁻⁸ mm. With cutter radius R, wall distance d
and clockwise rotation α, the retained interval in this
family goes from acos(d/R) to π − α. This catches 28
cases per path where volume alone had hidden incorrect
geometry. Maximum absolute cap area error across the
38 original parts is now 1.60 × 10⁻¹⁴ mm² on direct
reimport. All 12 rotated polygon controls with 3, 4,
5, 6, 8 or 12 sides kept their 3n straight edges and
n + 2 planar faces in both builds and both paths.

[Six regression cases](short-rims/priorArcs.log.gz)
failed on the baseline and [pass now](short-rims/finalArcs.log.gz).
The [initial Rust test](short-rims/initial.rs.gz) expected
four circles and [found two](short-rims/oldRim.log.gz)
on the original forward sketch. The first corrected
export [had six](short-rims/newRim.log.gz) on the reverse
sketch. Its additional partition produces three intervals
per end. The [final test](../../crates/vcad-kernel/tests/short_rim.rs)
checks both counts with incidence validation. The first
[diagnostic](short-rims/traceRim.log.gz) tried to follow a
detached half-edge. The [corrected diagnostic](short-rims/trace.rs.gz)
skips entries without a loop or successor.

## Where the arc is already missing

[Twenty-four earlier inputs](short-rims/after/lower.json.gz)
place the end of the diameter just inside the stock.
Now β = acos(d/R) is less than α and a second arc
of length R(α − β) should survive below the opening.
OCCT's independently constructed solid contains this
arc in all 24 cases. Nine refuse dcad capture. Twelve
build with distinct endpoints, correct native forward
rates and continuous volume gradients. All twelve now
preserve the short arc at both ends in direct STEP.
Seven previously used at least one straight segment.

On the remaining three, the nearest mesh vertex for
both analytical endpoints has **the same index**.
The corresponding interval is absent from direct STEP.
These failures precede the writer. The current result
does not identify which Boolean stage merged the points.

| Original chord index | Expected length in mm | Shared node | Largest endpoint error in mm |
| --- | ---: | ---: | ---: |
| 6 | 0.0000139524 | 1 | 0.0000139524 |
| 24 | 0.0000279049 | 0 | 0.0000279049 |
| 42 | 0.0000837146 | 1 | 0.0000837232 |

At fixed cutter position a radius edit moves the free
diameter endpoint with velocity (cos α, −sin α).
The wall intersection instead moves with velocity
(0, −R/√(R² − d²)). A single node cannot satisfy both.
Keep the explicit failure until the geometry is fixed.
Trace the two vertices through splitting, sewing,
boundary repair and capture. Check the opposite winding,
which refuses all three builds, and exact contact,
where the two points should coincide.

Two diagnostic runs kept the same 24 inputs.
[Skipping coarse gap repair](short-rims/after/no_weld.json.gz)
with `VCAD_NO_WELD=1` yielded zero valid meshes and zero
successful direct exports. [Skipping only the weld](short-rims/after/no_weld2.json.gz)
with `VCAD_NO_WELD2=1` yielded 16 valid meshes and five
successful direct exports. Both still map the pair to one
node on all three cases. Neither setting is a fix. Both
settings were confined to these diagnostics.

## Cost and regressions

[Paired CPU workers](short-rims/timingRim.log.gz)
alternated binaries over the six station and 32 cutoff
fixtures, with shuffled order, one warmup and 16 measured
repetitions each. The 608 matched pairs give these timings.
The last column reports median ratios of matched times.

| Operation | Median before, ms | After, ms | p95 before, ms | After, ms | After/before |
| --- | ---: | ---: | ---: | ---: | ---: |
| Capture | 7.406 | 7.396 | 9.759 | 9.677 | 1.002 |
| Retained export to memory | 0.423 | 0.420 | 0.641 | 0.649 | 1.003 |
| Direct export to disk | 7.424 | 7.450 | 10.065 | 9.440 | 1.005 |

Peak worker RSS rose from 714,796 to 715,788 KiB. Median
retained file size fell from 35,362.5 to 34,105.5 bytes.
The [first pass](short-rims/costRim.log.gz) overlapped
repair diagnostics and is archived as `overlap.json`
for each build. The table uses the subsequent isolated
run. These small timing differences do not establish a
speed change on larger models.

[Geometry and motion checks](short-rims/finalArcs.log.gz)
retain the previous meshes, endpoint measurements, 640
unedited replays, 449/488 smooth endpoint passes, 277/288
whole-mesh passes and 70 explicit contact refusals.
The 175 full moment Jacobians and their weighted reverse
derivatives still agree with high-precision references.
Their 350 STEP reimports pass. The older `contact`
driver uses a nominal volume that ignores material outside
the stock. The checker compares those crossing cuts with
their independent Boolean references.

[Rust](short-rims/rustRim.log.gz) passed 1,215 with
four ignored. [Python](short-rims/suiteRim.log.gz) passed
756 with 18 skipped, plus six separate new reimport
regressions added during the suite. The [optional
build](short-rims/joinedRim.log.gz) passed 24 tests and the
[separate OCCT void check](short-rims/voidRim.log.gz)
passed. CUDA and nvdiffrast remain untested. These are
development results. Seed 973417 remains sealed.


## Reproduction

The [manifest](short-rims/manifest.json) records source
revisions, packages, builds and checksums. Check the saved
measurements with
`PYTHONPATH=tests:scripts python scripts/validate_short_rims.py docs/results/short-rims`.
To rebuild, use `7c1945a65` in a separate worktree with
the same release command. Save its `python/dcad` directory
including the extension under `$t/before/dcad` before
starting the loop. Run these commands on `83885db5b`
with the archived drivers from this report. A new full
Python run includes the six reimport tests. For the
topology diagnostic copy `trace.rs.gz` after decompression
into `crates/vcad-kernel/tests` in a scratch worktree at
`7c1945a65` and run `cargo test --release --locked -p vcad-kernel --test trace -- --nocapture`.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review113
mkdir -p "$t"/{before,after}
for f in docs/results/short-rims/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra stations threshold more adjacent cutoff repairs finer new; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python "$t/contact8.py" "$t/$k/endpoint.json"
    python "$t/precision107.py" "$t/$k"
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
    python "$t/motion108.py" "$t/$k" chord extra stations
    python "$t/motion109.py" "$t/$k" threshold
    python "$t/motion110.py" "$t/$k" more
    python "$t/motion111.py" "$t/$k" adjacent
    python "$t/full.py" "$t/$k" more
    python "$t/adjfull.py" "$t/$k" adjacent
    python "$t/cutfull.py" "$t/$k" cutoff
    for f in normals step108 planes singular planar110 planar111 self adjself cutself tips centers cutcenters posed step112 rims112 spans lower; do python "$t/$f.py" "$t/$k"; done
done
for n in 1 2; do
    folder="$t/diagnostic$n"
    mkdir -p "$folder"
    cp "$t/after/chord.json" "$folder/"
    if [ "$n" = 1 ]; then
        VCAD_NO_WELD=1 python "$t/lower.py" "$folder"
        cp "$folder/lower.json" "$t/after/no_weld.json"
    else
        VCAD_NO_WELD2=1 python "$t/lower.py" "$folder"
        cp "$folder/lower.json" "$t/after/no_weld2.json"
    fi
done
python scripts/validate_short_rims.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
cargo test --release --locked -p vcad-kernel --test short_rim -j 2
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
