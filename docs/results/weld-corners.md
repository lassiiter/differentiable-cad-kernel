# Keeping a planar corner during boundary repair

Round 110 recovers **40 smooth cuts** with native endpoint
motion and continuous volume gradients. **38** pass all
replay and rebuild checks. Direct and retained STEP exports
now meet the volume target on 16 more cuts each. Four
[short-span failures](chord-motion.md#short-spans-in-step)
remain. This is a development study of a through cut with
one circular arc and one chord in rectangular stock.

## Why the top and bottom disagreed

In [case 16](corner-incidence.md#where-geometry-still-fails)
a cap and the chord wall each end in a short unpaired edge
at the same vertex. The two other endpoints are close enough
to merge. Encounter order previously chose the exact corner
on the bottom and a sample 0.000215398 mm away on top. See
the [old trace](weld-corners/weldBefore.txt.gz) and the
[new trace](weld-corners/traceWeld.log.gz). The upper cap
now keeps vertex 68 at y = 1.705547308 mm.

[Boundary repair](../../crates/vcad-kernel-booleans/src/repair.rs)
now receives the geometry during sewing. Consider only
existing groups of three with two unpaired internal links
on different supports meeting at one point. Require exactly
three incident planar supports with absolute unit-normal
determinant above 10⁻⁶. The shared point must be the unique
member within 10⁻⁸ mm of all three planes and lie within
the weld tolerance of both other members. Retain that point.
Cluster membership, positions of surviving vertices, the
two-member rule and topology-only repair are unchanged.
This rule depends on the fixed millimetre tolerances.

The [Rust test](weld-corners/rustWeld.log.gz) varies the
initial survivor and checks ambiguity, an off-plane junction
and a larger group. The three new Python regressions
[failed before](weld-corners/oldWeld.log.gz) and
[pass now](weld-corners/newWeld.log.gz). The negative
offset near contact still exercises the inconsistent
velocity rejection.

## Motion and export

Keep the [earlier inputs and limits](corner-incidence.md#sweep-across-the-incidence-tolerance).
The [new sweep](weld-corners/more.py.gz) uses development
seed 110313, scale factors 0.32, 0.6, 1.4 and 3.3, rotations
−17°, −33°, −51° and −68°, and both windings. Draw a shift
per scale and angle. Place the wall intersection 0.3, 0.8
and 1.3 times the incidence tolerance inside the circle.

| Smooth cuts | Inputs | Native before → after | Full before → after |
| --- | ---: | ---: | ---: |
| Original | 48 | 34 → 36 | 30 → 32 |
| Wider angles and shifts | 80 | 75 → 75 | 75 → 75 |
| Close subdivisions | 72 | 72 → 72 | 72 → 72 |
| Incidence sweep | 96 | 81 → 96 | 78 → 93 |
| New sweep | 96 | 73 → 96 | 56 → 77 |
| Total | 392 | 335 → 375 | 311 → 349 |

The [checker](weld-corners/checkWeld.log.gz) compares both
cap endpoints, forward motion and a weighted pullback for
radius and horizontal position. Use 10⁻⁸ mm for endpoint
distance, 10⁻⁷ for native rates and 10⁻⁶ for central
differences scaled by max(1, |reference|). Across the 375
current native passes all 4,500 fresh edits reproduce the
analytical endpoints and volume. Full passes require
agreement on all three step sizes with stable signature,
layout and indices, frozen replay and fresh volume slopes.
14 smooth cases refuse capture, three refuse motion,
19 lose a frozen match and seven others change layout.
Original rows 6, 24 and 42 still refuse velocity and
continuous moments. Row 42 also misses both endpoints at
the lower side of the opening by 0.000083723 mm.

On 70 exact contacts the mesh derivative remains unsupported.
All retain the continuous volume slopes. 745 of 840 one-sided
edits build with correct endpoints and volume. All 745 change
layout. The other 95 refuse. The separate 175 full solid
Jacobians and 350 STEP checks are unchanged.

Both STEP routes yield one valid positive solid per captured
program on all 448 captures. Each route now passes relative
volume error below 10⁻⁶ on 444. All centroids are within
10⁻⁵ mm of the independent Open CASCADE rebuild. The eight
previous misses in the incidence sweep and eight in the new
sweep are fixed, including the centroid miss on new row 4.
The four remaining volume misses are station rows 6, 7, 8
and 10.

## Unedited replay

All 266 normal pullbacks pass, up from 228. The six constant
plane normals at the chord endpoints match on 1,016 frozen
and 1,040 layout-compatible fresh probes out of 1,064 each.
The other 48 frozen probes refuse and 24 fresh probes change
layout.

[Replaying the original parameters](weld-corners/after/self.json.gz)
reproduces positions and normals on 440 of 448 captures in
both builds. The same eight cases refuse before any edit.
New rows 30–35 and 58–59 are all at −33°. Every one of
their 96 small edits keeps the mesh layout and loses frozen
correspondence. Rows 30 and 32 gained native derivatives
here. The other six already had them.

The [edge trace](weld-corners/neighborsWeld.log.gz) identifies
a competing vertex on the cap. In row 30 a point with just
one supporting plane lies 0.000752212 mm from a cap, chord
and cylinder junction at the far end of the chord. In row
58 a cap point lies 0.000943101 mm from a wall subdivision,
itself 0.000238675 mm from the three-plane corner. The
[frozen matcher](../../crates/vcad-kernel-tessellate/src/frozen.rs)
reports the second distance as the nearest distance. On
all eight failures the [instrumented matcher](weld-corners/frozenWeld.log.gz)
has an exact first match at distance zero. On row 30 it
tries to match the cap-only point first. On row 31 it tries
the corner first. Check same-plane subdivisions and their edge
connectivity before excluding any candidate. Preserve
ambiguity checks on unrelated surfaces and real changes of
topology.

## Cost and regressions

[Alternating workers](weld-corners/costWeld.log.gz) ran
one warmup and 16 timed repetitions of 30 unchanged cuts
and incidence rows 2, 12, 16 and 24 in shuffled order.
Across 480 unchanged pairs, median capture moved from
11.03 to 10.95 ms and p95 from 20.30 to 19.69 ms. Median
paired ratios were 0.987 for capture, 0.989 for inference,
0.979 for both velocity calls and 0.982 for replay. On
64 repaired runs median capture was 7.75 ms and p95 was
10.24 ms. Both velocity calls took 0.484 ms median and
0.598 ms p95. Peak worker RSS including libraries was
714620 KiB in both processes. These measurements check
for regressions on this CPU and workload.

[Rust](weld-corners/rustWeld.log.gz) passed 1,209 with
four ignored. The [OCCT void test](weld-corners/voidWeld.log.gz)
ran separately. [Python](weld-corners/suiteWeld.log.gz)
passed 744 with 18 skipped. The [optional build](weld-corners/joinedWeld.log.gz)
passed 24 joined tests. GPU checks remain unverified.

## Reproduction

See the [manifest](weld-corners/manifest.json) for source
revisions, packages and binary hashes. Check the archive with
`PYTHONPATH=tests:scripts python scripts/validate_weld_corners.py docs/results/weld-corners`.
Build `8eb9ae5ee` in a separate worktree using the release
command below and copy its `python/dcad` including the
extension into `$t/before/dcad`. Use the following drivers
from `a0ba7a8d1`.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review110
mkdir -p "$t"/{before,after}
for f in docs/results/weld-corners/*.{py,sh,rs}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra stations threshold more repairs finer new; do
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
    for f in normals step108 planes singular planar110 self; do python "$t/$f.py" "$t/$k"; done
done
python scripts/validate_weld_corners.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
python "$t/cluster.py" "$t"
bash "$t/trace.sh" "$t/clusters"
python "$t/neighbors.py" "$t"
bash "$t/trace.sh" "$t/neighbors"
python "$t/frozen.py" "$t"
bash "$t/frozen/trace.sh" "$t/frozen"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
