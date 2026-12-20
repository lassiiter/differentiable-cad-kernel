# Closing openings near the stock edge

Round 105 recovers all seven [previously refused
cuts](trimmed-moments.md#coverage) without removing the open
boundary guard. Both sketch directions now work at 0.1 mm
overlap and at three shifted placements with 0.000006 mm
overlap. **All 98 original nonsingular solids pass** for
continuous properties and both STEP paths. A wider study
still finds 22 unsupported nonsingular cases, including nine
with open meshes that ordinary capture returns.

## Why the cap spanned the opening

At 0.000006 mm penetration the two real intersections along
one edge are about 0.00903 mm apart. The polygon splitter used
a 0.01 mm corner threshold to collapse them, then applied the
same threshold to the minimum span. The stock wall had two
separate endpoints. The caps had no corresponding split.

The [splitter](../../crates/vcad-kernel-booleans/src/split.rs)
at `c5cd688c2` retains a close pair when both roots lie inside
the same edge and the arc height exceeds the 10⁻⁶ mm vertex
weld tolerance. For radius r, chord length c and tolerance ε,
test c² > 4ε(2r − ε) with r > ε. This avoids subtracting
two nearly equal lengths. The existing corner rule still
applies to roots on different edges.

The reversed 0.1 mm overlap encounters the chord before
splitting the circle. The [trace](stock-trim/trialCap.log.gz)
shows a triangular region on each cap with 0.0002565 mm² area,
below a 0.001 mm² filter. Its inradius is 2A/P ≈ 0.00566 mm,
over 5,000 times the welding tolerance. The multi-arc splitter
now keeps such small triangles if their inradius exceeds the
tolerance. Other small polygons retain their previous guard.
Both changes affect the shared planar splitter. The regression
study cannot exclude changes on untested Boolean programs.

## Geometry and motion

| Set | Before | After | Direct and retained STEP reimports after |
| --- | ---: | ---: | ---: |
| Original crossings | 11/12 | 12/12 | 24/24 |
| Shifted cuts | 42/48 | 48/48 | 96/96 |
| Eight-parameter models including clearance, offset chords and tilt | 91/98 | 98/98 | 196/196 |
| Additional overlaps at three scales | 26/84 | 62/84 | 124/124 attempted |

The first two rows measure the original unposed programs.
The third revisits placements using different programs, so
do not sum them as unique geometries. The 98 and 84 independent
OCCT constructions each produced one valid solid. Both kinds
of STEP reimport on the supported inputs had one valid solid,
less than 10⁻⁶ relative volume error and less than 10⁻⁵ mm
centroid error. Six controls in the 104-input study still
refuse continuous moments across the two windings at tangency,
blind depth and flush depth.

[Focused tests](../../tests/test_rim_clearance.py) now require
opposite directed mesh edges, no side triangles spanning the
opening, all four crossing points and both radius and center
velocities. At half the welding tolerance two further controls
still require refusal. The [seven recovered cases](stock-trim/after/repairs.json.gz)
had at most 8.50 × 10⁻⁸ absolute forward velocity error and
3.66 × 10⁻⁸ weighted reverse error. Compute the distance to
the wall from the actual center and width in the program.
Reassociating those operations changes the last bits and
moves the worst error past 10⁻⁷ at these small overlaps.

| Central step in mm | Worst relative velocity error, frozen and fresh |
| --- | ---: |
| 10⁻⁷ | 3.48 × 10⁻⁵ |
| 5 × 10⁻⁸ | 8.73 × 10⁻⁶ |
| 2.5 × 10⁻⁸ | 2.22 × 10⁻⁶ |
| 1.25 × 10⁻⁸ | 5.61 × 10⁻⁷ |
| 6.25 × 10⁻⁹ | 3.75 × 10⁻⁷ |

The [two finer steps](stock-trim/after/finer.json.gz) were
added after seeing the first three. All 140 signed edits
preserved validity, topology signature and mesh layout. Both
methods gave the same maximum errors. Only 6/12 and 6/48 mesh
radius slopes respectively pass the separate 1% test.
The [mesh bias](wall-crossings.md#chord-error) remains.

## Checking the reference

The float64 reference for [continuous moments](trimmed-moments.md#method-and-limits)
failed the 10⁻⁶ scaled Jacobian check on **16 of 62**
additional supported cases. Differentiating the two terms
of a small circular segment separately involves large
opposing terms near tangency. The worst discrepancy reached
3.44 × 10⁻⁵. Keep those results in the [raw study](stock-trim/after/extended.json.gz).

The [second reference](stock-trim/precise.py.gz) computes
segment area as r²(α − sin(2α)/2) and the axial first moment
as 2(r sin α)³/3 for half-angle α. Perturb each of eight
parameters along the imaginary axis, divide the imaginary
part of each world moment by the step, and retain the
same segment branch. Results at 48 and 72 decimal digits
with steps 10⁻²⁴ and 10⁻³⁶ agree after rounding to float64.
[All 160 native Jacobians](stock-trim/after/precise.json.gz)
agree with that check. Maximum per-entry error divided by
max(1, |reference|) was 9.75 × 10⁻¹¹ on the original 98
and 1.73 × 10⁻⁹ on the additional 62. Both weighted reverse
maxima were below 7 × 10⁻¹². This is a post hoc numerical
cross-check using the same geometry formulas. OCCT validates
values and geometry separately.

## Remaining failures

The [extra sweep](stock-trim/edges.py.gz), seed 105027,
covers scale factors 0.5, 1 and 3. It improved from 14 to
42 valid results on 48 shallow overlaps. All six refusals
at 0.0000005 mm persist. Near the chord endpoint at
0.09–0.11 mm overlap scaled with the stock, 12 of 36
improved to 20 of 36. Seven still fail construction and
nine return open meshes. Six further exact tangencies
produced three refusals and three open meshes. In all 12
open cases continuous properties refuse. Every accepted
baseline case was unchanged. See the [previous](stock-trim/before/edges.json.gz)
and [current](stock-trim/after/edges.json.gz) records.

The [native trace](stock-trim/traceCap.log.gz) shows the
forward 0.106 mm cut at unit scale. The lower cap runs
from y = 4.388121 to 5.590901 at x = 12. The upper cap
uses the circular intersection y = 4.409099 for the lower
end. Inspect the short line crossings between the chord
endpoint and the wall. The current stock-edge guard only
tests midpoint coverage, so partial overlaps can escape it.

## Regression and cost

[Checks](stock-trim/checkCap.log.gz) preserved 212 of 220
records exactly. The eight changes are the seven recovered
cuts plus a separate motion record for the reversed 0.1 mm
cut. All 30 union, intersection and reverse difference records
matched, including five intersection STEP volume misses.
[Focused tests](stock-trim/afterCapTests.log.gz) went from
[25/32](stock-trim/beforeCapTests.log.gz) to 32/32.
[Python](stock-trim/suiteCap.log.gz) passed 705 with 13 optional
and five GPU checks skipped. The [optional build](stock-trim/joinedCap.log.gz)
passed 24 tests.

[Rust](stock-trim/rustCap.log.gz) passed 1,205 with four ignored
and an existing unreachable pattern warning in `seam_conformity`.
The [OCCT void test](stock-trim/voidCap.log.gz) passed six shapes.

[Timing](stock-trim/costCap.log.gz) used separate CPU processes,
alternating order, one warmup per placement and 16 shuffled
repeats. On 12 unchanged cuts (192 paired calls), median capture
went from 10.90 to 10.93 ms and inference from 10.61 to 10.83 ms.
Median paired ratios were 0.993 and 1.015. On the seven recovered
cuts (112 calls), median capture was 12.08 ms, p95 16.58 ms.
With a retained capture, continuous forward and weighted backward
took 0.282 and 0.637 ms median. Peak worker RSS including libraries
was 713096 KiB before and 713140 KiB after. These timings apply to
this development workload on one CPU.

## Reproduction

Use [the manifest](stock-trim/manifest.json) to identify the
loaded binaries. Check the archive with
`PYTHONPATH=tests:scripts python scripts/validate_stock_trim.py docs/results/stock-trim`.
For a fresh run use code `c5cd688c2`. Separately build
`3c353943a` in a clean worktree using the same release command.
Copy its built `python/dcad` directory to `$t/before/dcad`.
The precision check uses mpmath 1.3.0.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review105
mkdir -p "$t"/{before,after}
for f in docs/results/stock-trim/*.{py,sh,rs}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    VCAD_SPLIT_DEBUG=1 python "$t/debug.py"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
done
export PYTHONPATH=tests:scripts
for f in extended repairs finer; do
    python "$t/$f.py" "$t/after/$f.json"
done
python "$t/precise.py" "$t/after"
python scripts/validate_stock_trim.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
VCAD_SPLIT_DEBUG=1 bash "$t/trace.sh" "$t"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
