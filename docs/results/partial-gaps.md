# Short crossings and incomplete stock edges

Round 106 repairs the nine open meshes in the [previous
study](stock-trim.md#remaining-failures). All six nonmanifold
tangencies now refuse capture. Of the 84 actual overlaps,
**71 build with verified derivatives and 13 explicitly fail**.
A new 54-case study finds three open results when the endpoint
of the chord lands exactly on the stock wall. Both STEP paths
can return an inverted solid there.

## Why the two caps disagreed

At 0.106 mm overlap, one end of the cutter chord lies just
0.00691 mm inside the block. Its continuation reaches the wall
in about 0.0074 mm. When the line crosses the notched cap, the
[splitter](../../crates/vcad-kernel-booleans/src/split.rs)
previously treated intersections within 0.01 mm as the same
vertex. On one cap that removed a real crossing and changed
which pair bounded the cut. The order of the polygon walk
mattered. The [previous trace](stock-trim/traceCap.log.gz)
shows the two caps choosing different endpoints.

Use the same 10⁻⁶ mm distance as vertex welding and the
zero-length cut guard. This change applies to the line crossing
search on planar faces. The [isolated trial](partial-gaps/short.patch.gz)
alone recovered all nine openings, while three tangent inputs
still returned open meshes.

The [boundary checks](../../crates/vcad-kernel-booleans/src/validate.rs)
run in [exact differences with a sketch arc](../../crates/vcad-kernel-booleans/src/api.rs)
when the tessellation reports unpaired or overused edges.

- On polyhedral stock, project collinear neighbors onto each
  suspect unpaired stock edge and merge their intervals. Require
  coverage within 10⁻⁸ mm along the whole segment. The old midpoint
  test missed partial gaps. Differently subdivided edges can
  still match. The check does not establish orientation or
  exclude multiple coverage. Its worst case with many collinear
  segments is O(E² log E).
- The [tangent trace](partial-gaps/endpoints.log.gz) has two
  plane and two cylinder faces sharing the same vertical line
  from (12, 5, 0) to (12, 5, 10) mm. Count uses by unordered
  endpoint IDs, including paired edges. Reject more than two
  uses when a cylinder generator is involved. The test counts
  planar spans and axial cylinder spans only. It can miss a
  different subdivision or different vertex IDs. The new
  `ValidityError::NonManifoldGenerator` variant requires a
  matching arm in downstream exhaustive Rust matches.

## What improved

The [90 placements](partial-gaps/after/edges.json.gz) use
the previous three scales, both windings and seed 105027.

| Inputs | Passing before | Passing now |
| --- | ---: | ---: |
| 48 shallow overlaps | 42 | 42 |
| 36 deeper overlaps | 20 | 29 |
| 6 nonmanifold contacts, correct refusal | 3 | 6 |

The six shallow refusals are at 0.0000005 mm. The other
seven refusals are all reversed cuts. No original passing
row regressed. [New regression tests](../../tests/test_rim_clearance.py)
check directed edge pairing, both cap endpoints, radius
and translation motion and continuous derivatives. The
[focused suite](partial-gaps/afterGapTests.log.gz) went
from [25/37](partial-gaps/beforeGapTests.log.gz) to 37/37.

For [the nine repaired cases](partial-gaps/after/new.json.gz),
all 108 signed parameter edits preserved valid meshes,
topology signatures and layouts. At the four endpoints,
worst absolute forward and weighted reverse velocity errors
were 2.67 × 10⁻¹⁴ and 1.54 × 10⁻¹⁴ against circle geometry.
Fresh and frozen central differences agreed within
1.41 × 10⁻⁸, 4.78 × 10⁻⁸ and 1.29 × 10⁻⁷ relative error
at steps 10⁻⁷, 5 × 10⁻⁸ and 2.5 × 10⁻⁸ mm respectively.

The [validation log](partial-gaps/checkGap.log.gz) retains
the earlier five-step study. Across 98 original and 71
additional eight-parameter cuts, all 338 direct and retained
STEP reimports had one valid solid with worst relative volume
error 7.77 × 10⁻⁷ and centroid error 2.13 × 10⁻⁶ mm. Maximum
scaled error in the native Jacobians was 1.73 × 10⁻⁹ against
the [high-precision reference](stock-trim.md#checking-the-reference).
The same 16 float64 reference discrepancies persist. The
30 other Boolean records, including five intersection export
misses, matched exactly. The separate mesh volume slope study
remains at 6/12 and 6/48 within 1%.

## When the chord endpoint reaches the wall

The [new driver](partial-gaps/chord.py.gz) tests the -21°
half-disk cutter at scale factors 0.5, 1 and 3. At unit scale
the chord endpoint reaches the wall at 1.7(1 − cos 21°) ≈
0.112913275 mm penetration. Vary the penetration by 0, ±0.00001,
±0.0005, ±0.004 and ±0.01 mm before scaling. Check both sketch
directions and compare a separate single-arc OCCT construction.
All 54 reference solids were valid.

For a radius r, distance d from center to stock wall and
angle θ = 21°, let β = acos(d/r), h = √(r² − d²). The
retained cutter arc spans α = π − β − min(β, θ) and the
mouth length is L = h + min(h, d tan θ). By the planar
divergence theorem the area removed is (r²α + dL)/2.
For stock height H, the remaining solid volume derivatives
are −Hrα in radius and HL in outward center translation.

| Location | Valid meshes before → after | Continuous derivatives before → after |
| --- | ---: | ---: |
| Endpoint inside, 24 | 8 → 15 | 8 → 12 |
| Exactly on wall, 6 | 0 → 0 | 0 → 0 |
| Endpoint beyond, 24 | 24 → 24 | 22 → 22 |

The [before](partial-gaps/before/chord.json.gz) and
[after](partial-gaps/after/chord.json.gz) files show 10 open
meshes falling to three. Both STEP paths passed the volume
and centroid thresholds on all 39 valid meshes. Five of
these still refuse continuous moments at the smallest
nonzero offsets. The [trace](partial-gaps/transitionGap.log.gz)
at +0.00001 mm shows a wall running from y = 4.520778 to
4.520748 over the height. Passing a volume test does not
establish correct vertical geometry.

At zero offset, rows 8, 26 and 44 return open meshes, and
both STEP reimports report one valid solid with **negative
signed volume** at each scale. At unit scale the imported
volume is −1155.527452 mm³ against +1155.527452 mm³.
This defect is present in both builds. In the trace the
lower cap has a segment across the mouth from y = 4.520774
to 5.739226 while the upper cap does not. Inspect the
duplicated cap regions and the chord through an existing
rim vertex before permitting these results.

## Cost and regressions

[Rust](partial-gaps/rustGap.log.gz) passed 1,206 tests with
four ignored. The existing unreachable pattern warning in
`seam_conformity` remains. [Python](partial-gaps/suiteGap.log.gz)
passed 720 with 13 optional and five GPU checks skipped.
The [optional build](partial-gaps/joinedGap.log.gz) passed 24
joined tests. The [OCCT void check](partial-gaps/voidGap.log.gz)
passed on six shapes.

[Alternating CPU processes](partial-gaps/costGap.log.gz) on
19 unchanged cases, one warmup and 16 shuffled repetitions
each, gave 304 paired samples. Median capture went from
11.04 to 10.82 ms and inference from 10.86 to 10.67 ms.
Median paired ratios were 0.982 and 0.991. On the 144 calls
to the nine recovered placements, capture took 8.96 ms median
and 17.68 ms p95. Given a capture, continuous forward took
0.208 ms median and weighted backward 0.536 ms. Peak worker
RSS, including all libraries, was 714480 and 712756 KiB
respectively on the two builds. This single CPU study checks
for a regression on these programs.

## Reproduction

See [manifest](partial-gaps/manifest.json) for versions, source
revisions, loaded extension hashes and recorded files. Verify
the archive with `PYTHONPATH=tests:scripts python scripts/validate_partial_gaps.py docs/results/partial-gaps`.
For fresh trials use drivers at `d8f286384`. Build `e6057d823`
in a clean worktree with the same release command, then copy
its `python/dcad` including the binary to `$t/before/dcad`.
For the intermediate trial apply the decompressed `short.patch`
to that baseline, rebuild and copy the package to
`$t/short/dcad`. Run from the current source tree.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review106
mkdir -p "$t"/{before,short,after,transition}
for f in docs/results/partial-gaps/*.{py,sh,rs,patch}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
gzip -dc docs/results/partial-gaps/transition/trace.rs.gz > "$t/transition/trace.rs"
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
PYTHONPATH="$t/short:tests:scripts" python "$t/edges.py" "$t/short/edges.json"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord repairs finer; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python "$t/precise.py" "$t/$k"
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
done
PYTHONPATH=tests:scripts python "$t/new.py" "$t/after/new.json"
PYTHONPATH=tests:scripts python scripts/validate_partial_gaps.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
VCAD_SPLIT_DEBUG=1 bash "$t/trace.sh" "$t/transition"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```

Run `bash "$t/trace.sh" "$t"` after building baseline Rust
tests to reproduce the original tangent trace. This diagnostic
uses the local Rust libraries and runs outside the Python
exact-mode error path.
