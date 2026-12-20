# A chord endpoint on the stock wall

Round 107 repairs the [three inverted solids](partial-gaps.md#when-the-chord-endpoint-reaches-the-wall)
and the three refused reverse cuts at exact contact. A wider
sweep adds 40 exact contacts. **All 46 now close and reimport
with positive volume on both STEP paths.** Small offsets still
expose incorrect mesh motion, misplaced vertices and refusals.
These are development cases.

## The third hit

At unit scale the lower endpoint of the cutter chord meets
the block wall at (12, 4.52077449) mm. The first cut changes
the boundary encountered by the second cut. The [before
trace](chord-endpoint/multi.log.gz) shows why reversing the
sketch changes the failure.

- Circle first. A line cuts a notched face at three points.
  The trimmed hint spans the whole face and matches neither
  adjacent pair. One cap encounters x ≈ 12, 8.82669, 0 in that
  order and selects the first interval, which lies in the
  notch. The opposite cap encounters the hits in reverse
  order. A duplicate region on one cap opens the mesh. At
  unit scale both STEP imports report −1155.527452 mm³.
- Chord first. The circle hits the new corner, then crosses
  each adjacent edge in its interior. At the corner both
  edges enter the disk, so the third hit does not switch
  sides. Treating it as another crossing breaks the pairing.

In the [splitter](../../crates/vcad-kernel-booleans/src/split.rs),
a line with exactly three hits on a face without inner loops
now checks the midpoint of the selected interval. If it is
outside, look for an adjacent pair with an inside midpoint.
For three circle hits, omit the corner from the list of
crossings only when both incident directions point inward
and both edges also have interior crossings. Keep the corner
in the polygon. The vertex and interior tests use 10⁻⁸ and
10⁻⁶ mm respectively. See the [new trace](chord-endpoint/testPath.log.gz).
These rules leave general multiple contacts, curved edge
classification and scale-dependent tolerances open.

## Coverage

The [original sweep](chord-endpoint/after/chord.json.gz)
uses a half disk of radius 1.7 mm, rotated −21° and displaced
0.13 mm from the midline before scaling by 0.5, 1 or 3.
The [additional sweep](chord-endpoint/after/extra.json.gz)
uses seed 107313, scales 0.4, 0.85, 1.3 and 4, rotations
−12°, −26°, −37°, −58° and −69°, and shifts up to 0.9 mm
before scaling. Both use both sketch directions. The signed
offset is the x coordinate of the chord endpoint minus the
wall position, before scaling. The wider sweep uses 0 and
±0.015 mm.

| Group | Cuts | Closed before → after | Continuous volume and both slopes before → after |
| --- | ---: | ---: | ---: |
| Original, exact | 6 | 0 → 6 | 0 → 6 |
| Original, offset | 48 | 39 → 39 | 34 → 34 |
| Additional, exact | 40 | 9 → 40 | 9 → 40 |
| Additional, offset | 80 | 75 → 75 | 75 → 75 |

All 37 changed rows recovered at exact contact. Fourteen
had returned open meshes with negative volume on both
STEP paths. The other 23 had refused capture. The 14
remaining build failures are off contact. Five more
original meshes refuse continuous moments. Open CASCADE
built a valid reference for all 174. For every successful
capture the two exports each reimport as one valid solid
within 10⁻⁶ relative volume and 10⁻⁵ mm centroid distance.
Both cap boundaries form oriented cycles and the largest
relative tessellated cap area error is below 6.6 × 10⁻⁵.
Volume and closure alone miss errors at the endpoints.

## Motion at the transition

Let θ be the positive magnitude of the clockwise rotation,
d the wall distance from the circle center, r the radius,
s = √(r² − d²), β = acos(d/r), α = π − β − min(β, θ)
and L = s + min(s, d tan θ). The area removed is
(r²α + dL)/2. For plate height H, the remaining volume
has radius and center-x derivatives −Hrα and HL. Across
155 supported cuts the largest absolute discrepancy in
these two slopes was below 2.2 × 10⁻¹² mm². Separately,
[six tilted programs](chord-endpoint/after/endpoint.json.gz)
at exact contact pass the full eight-parameter volume
and first-moment Jacobian check. The maximum error against
[high precision](chord-endpoint/after/precise.json.gz),
scaled by max(1, |reference|), is 4.48 × 10⁻¹² or less.
The earlier 169 Jacobians and 338 STEP checks are unchanged.

The upper wall endpoint moves in y with rates (r/s, d/s).
The lower endpoint switches from (−r/s, −d/s) to (0, tan θ)
as the chord reaches the wall. There is no single smooth
endpoint velocity there. The [edit study](chord-endpoint/after/edits.json.gz)
matches endpoints geometrically across fresh builds. All
68 successful one-sided edits changed mesh layout. Four
negative steps in the reverse direction failed to build.
Each successful edit agrees with its analytical endpoint
within 10⁻⁸ mm. The following errors compare finite secants
with the limiting slopes, so they include truncation error.

| Step before scaling, mm | Accepted of 24 | Max scaled endpoint error | Max scaled volume error |
| ---: | ---: | ---: | ---: |
| 0.020 | 22 | 0.05379 | 0.04426 |
| 0.010 | 24 | 0.02565 | 0.02175 |
| 0.005 | 22 | 0.01254 | 0.01078 |

## Remaining motion failures

Of 48 smooth original cuts, 28 pass both native directions,
fresh and frozen endpoint differences and fresh continuous
volume differences at 10⁻⁶, 5 × 10⁻⁷ and 2.5 × 10⁻⁷ mm times
scale. Maximum scaled error across those 28 is below
1.15 × 10⁻⁷. Nine cuts refuse capture. Nine more reject
vertex velocity, and two give wrong rates. The [checker](chord-endpoint/verifyEndpoint.log.gz)
records zero-based rows.

- Nine of the 45 closed original meshes miss an endpoint by
  more than 10⁻⁸ mm. All 115 additional closed meshes pass
  that distance check. Motion was measured on the original
  sweep only.
- In rows 12 and 13 the top and bottom ends of the same
  opening follow different constraints. At scale 0.5 and
  offset +0.0005 mm the top endpoint is displaced by
  0.00074644 mm. Its radius velocity is −2.78448 where a
  chord crossing requires zero. The bottom velocity is
  correct. Frozen evaluation also loses correspondence.
- [Disabling welding](chord-endpoint/noWeld.log.gz) gives
  zero valid meshes on the 54 transition cases and 90 prior
  controls. Trace the original cap intersections and
  [boundary repair](../../crates/vcad-kernel-booleans/src/repair.rs)
  together before changing either tolerance. Keep the
  [mesh volume bias](wall-crossings.md#chord-error) separate
  from these solid integrals.

## Cost and regressions

[Rust](chord-endpoint/rustEndpoint.log.gz) passed 1,206
with four ignored. The existing unreachable pattern warning
in `seam_conformity` remains. [Python](chord-endpoint/suiteEndpoint.log.gz)
passed 732 with 13 optional and five GPU tests skipped.
The [optional build](chord-endpoint/joinedEndpoint.log.gz)
passed 24 joined tests and the [OCCT void check](chord-endpoint/voidEndpoint.log.gz)
passed on six fixtures.

[Alternating CPU processes](chord-endpoint/costEndpoint.log.gz)
tested 28 unchanged placements, one warmup and 16 shuffled
repetitions each. Across 448 pairs median capture went from
10.79 to 10.71 ms and inference from 10.67 to 10.66 ms.
Median paired ratios were 0.995 and 1.006 respectively.
The six recovered contacts had 96 timed captures, median
10.37 ms and p95 17.02 ms. With the capture available,
continuous forward took 0.222 ms median and weighted
backward 0.567 ms. Worker peak RSS including libraries was
713600 KiB before and 715000 KiB after. These timings check
for regressions on this CPU and workload only.

## Reproduction

See the [manifest](chord-endpoint/manifest.json) for versions,
hashes and source revisions. Check the archive with
`PYTHONPATH=tests:scripts python scripts/validate_chord_endpoint.py docs/results/chord-endpoint`.
The [12 tests](../../tests/test_chord_endpoint.py) all
[fail on the baseline](chord-endpoint/baseEndpoint.log.gz)
and [pass on this revision](chord-endpoint/testEndpoint.log.gz).
For fresh runs use drivers at `2e294a15b` and build baseline
`6d52d891e` in a separate worktree using the same release
command. Copy its `python/dcad` including the extension into
`$t/before/dcad`. Run from the updated checkout.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review107
mkdir -p "$t"/{before,after,no-weld}
for f in docs/results/chord-endpoint/*.{py,sh,rs}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra repairs finer new; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python "$t/precise.py" "$t/$k"
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
done
python "$t/contact8.py" "$t/after/endpoint.json"
python "$t/precision107.py" "$t/after"
python "$t/edits.py" "$t/after"
for f in chord edges; do
    VCAD_NO_WELD=1 python "$t/$f.py" "$t/no-weld/$f.json"
done
python scripts/validate_chord_endpoint.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
bash "$t/trace.sh" "$t"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```

For the baseline trace run the same diagnostic after building
Rust tests in the baseline worktree. The diagnostic instruments
a copy of the splitter and uses local release libraries. The
first motion run stopped each row on a derivative error.
`edits.py` records the fresh probes even on those rows.
