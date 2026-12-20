# Corner motion on a subdivided stock edge

Round 108 fixes **46 incorrect mesh derivatives** in three
development sweeps. Of 200 nonsingular cuts, 173 now pass
the complete endpoint motion check. Fourteen still fail to
build and 13 reject velocity. Four small cuts also miss the
STEP volume threshold on both builds. The [previous
report](chord-endpoint.md) defines the geometry and slopes.

## Why one cap moved the wrong way

The [repair trace](chord-motion/firstMotion.log.gz) changes
the diagnosis of rows 12 and 13. At half scale with offset
+0.0005 mm, both ends of the opening already lie on the
chord after Boolean repair, at y = 2.260483209 mm. Each cap
also contains a subdivision of the stock edge where the
circle crossed it, at y = 2.259736768 mm. These distinct
points are only 0.00074644 mm apart.

[Frozen capture](../../crates/vcad-kernel-tessellate/src/frozen.rs)
merged the pair within its 0.001 mm tolerance. The first
topology vertex won, so the top cap kept the subdivision
and the bottom cap kept the corner. Increasing the cutter
radius then moved the top endpoint at −2.78448 mm/mm. The
chord position is independent of radius. Both rates now
equal zero and both center-x rates match tan(21°).

- On a collision between two topology vertices, look for
  a short paired edge. Require two shared planes through
  both points and a third independent plane through only
  the corner. Prefer that corner in either traversal order.
  The lookup is built lazily with a pass over the loops.
- Save the canonical vertex pair and the three support
  indices. During frozen evaluation require the same
  incidence and short edge, and the corner must still be
  uniquely nearest. Exclude only its known subdivision
  from the ambiguity search. Reject any other candidate
  within tolerance. Keep the generic ambiguity check
  for adjacent real corners.
- The [initial trial](chord-motion/corner.patch.gz) checked
  the nearest identity but could ignore a third nearby point.
  The final revision checks the remaining candidates with
  both the spatial grid and linear lookup. The
  [regressions](../../tests/test_chord_endpoint.py) include
  edits beyond the accepted short edge.

The rule applies to planar support triples with a reciprocal
edge. It leaves general close features, nonlinear trims,
welding in the Boolean operation and changes of topology
outside this result.

## Motion checks

The [new placements](chord-motion/after/stations.json.gz)
use seed 108313, scales 0.35, 0.75 and 1.1, rotations
−16°, −29°, −43° and −63°, random y shifts and both sketch
directions. To put the adjacent points on either side of
the mesh merge threshold, advance the endpoint by
δ sin(θ) cos(θ) in x with δ = 0.0003, 0.00075 or 0.0011 mm.
This sets their first-order separation to δ.

| Smooth cases | Inputs | Build refusals | Velocity refusals | Wrong rates before → after | Full passes before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 48 | 9 | 9 | 2 → 0 | 28 → 30 |
| Wider angles and shifts | 80 | 5 | 0 | 0 → 0 | 75 → 75 |
| New close subdivisions | 72 | 0 | 4 | 44 → 0 | 24 → 68 |
| Total | 200 | 14 | 13 | 46 → 0 | 127 → 173 |

Compare the [baseline](chord-motion/before/motion108.json.gz)
with the [current build](chord-motion/after/motion108.json.gz).
Each complete pass requires two closed oriented caps, endpoints
within 10⁻⁸ mm, both native forward rates and a weighted reverse
check within 10⁻⁷. Check fresh and frozen endpoint differences
and fresh continuous volume differences at three steps from
10⁻⁶ to 2.5 × 10⁻⁷ mm times scale. Divide errors by the greater
of one and the absolute reference. The largest scaled error
across passes was below 1.15 × 10⁻⁷. No prior pass regressed.
Twelve smooth edits changed mesh layout on both builds,
all in the refused velocity group.

At the 46 exact contacts we checked the 552 one-sided edits
separately. 492 rebuilt with accurate endpoints and volume,
60 refused. Every successful edit changed mesh layout.
The original 175 eight-parameter Jacobians and 350 associated
STEP checks were unchanged.

The [normal study](chord-motion/after/normals.json.gz) covers
both original wrong rates and the 72 new cuts. Compare the
cap, wall and chord normals at both ends of the vertical
edge. These normals are constant under radius and x edits.
All 296 fresh edits agree. Frozen normal replay rose from
96/296 to 296/296. The weighted reverse derivative returned
zero on 70/74 cases and refused the remaining four on both
builds.

## Remaining derivative failures

The [diagnostic](chord-motion/incidenceTrace.log.gz) traces
the two conflicting nodes of each velocity refusal in a
separate Rust build. It logs each failed radius solve and
continues with a zero placeholder only to find the next
failure. No such substitution runs in dcad or in the
derivative measurements.

- On new rows 24, 25, 48 and 49 the three topological
  planes meet at the corner. The [incidence
  search](../../crates/vcad-kernel-diff/src/seam.rs) also
  adds cylinders with residual about 0.0000827 mm, inside
  its 0.0001 mm tolerance. These impose incompatible motion.
  Check whether those cylinders actually bound the corner.
- Original rows 6, 10, 11, 24, 28, 29, 42, 46 and 47 also
  refuse velocity. Rows 10, 28 and 42 still miss a cap
  endpoint by up to 0.00008373 mm. On row 6 the chord
  plane itself misses the sampled point by 0.00001395 mm.
  The topology and surface geometry need separate checks.
  Five original cuts still refuse continuous moments.

## Short spans in STEP

All 72 new cases have correct continuous volume slopes and
one valid positive solid on each STEP path. Centroid error
is under 3.12 × 10⁻⁶ mm. **Only 68/72 meet the 10⁻⁶ relative
volume limit.** Rows 6, 7, 8 and 10 exceed it by returning
1.600 to 1.611 ppm too much material in both builds. The
[initial validation](chord-motion/checkMotion.log.gz)
stopped at row 6. The [full audit](chord-motion/validateMotion.log.gz)
records all eight misses separately.

On the [six direct reimports](chord-motion/after/step108.json.gz)
at scale 0.35 and angle −29°, tightening OCCT integration
from 10⁻¹⁰ to 10⁻¹² gives the same discrepancy. The
cylindrical area divided by height agrees with the expected
arc length. On the four misses each cap has three short
straight spans where the two controls have arcs. For each
chord of length l on radius r, let φ = 2 asin(l/(2r)).
The sum of r²(φ − sin φ)/2 matches the excess cap area
on each end to within 10⁻¹⁰ mm². Inspect [analytic edge
reconstruction](../../crates/vcad-kernel-step/src/reconstruct.rs)
before changing any integration threshold.

## Cost and regressions

[Rust](chord-motion/rustMotion.log.gz) passed 1,206 with
four ignored. The prior unreachable pattern warning in
`seam_conformity` remains. [Python](chord-motion/suiteMotion.log.gz)
passed 736 with 13 optional and five GPU tests skipped.
The [optional build](chord-motion/joinedMotion.log.gz) passed
24 joined tests. The [OCCT void check](chord-motion/voidMotion.log.gz)
passed on six shapes. Both new direction tests
[fail on the baseline](chord-motion/baselineTests.log.gz).
All [17 focused tests](chord-motion/focusedTests.log.gz)
pass, including the nearby square corner guard.

[CPU timings](chord-motion/costMotion.log.gz) used alternating
processes, one warmup and 16 shuffled repetitions for each of
28 unchanged and two repaired cuts. Across 448 unchanged pairs
median capture went from 11.97 to 11.59 ms. Median paired
ratios were 0.995 for capture, 1.004 for inference, 1.009
for both velocity calls and 1.004 for replay. On the 32
repaired samples median capture took 7.81 ms and replay
6.88 ms. Peak worker RSS including libraries was 712940
and 712736 KiB respectively before and after. This is a
local regression check on a single CPU workload.

## Reproduction

[Manifest](chord-motion/manifest.json) with revisions, binary
hashes and versions. Check the archive using
`PYTHONPATH=tests:scripts python scripts/validate_chord_motion.py docs/results/chord-motion`.
For fresh trials build `7d4cc2668` in a separate worktree
using the same release command. Copy its `python/dcad`
including the extension into `$t/before/dcad`. Use drivers
at `f3c53e6e6` from the updated checkout. The optional trial
applies `corner.patch` to the baseline before rebuilding.
For that build run `chord.py`, `extra.py` and `edits.py` as in
[round 107](chord-endpoint.md#reproduction).

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review108
mkdir -p "$t"/{before,after}
for f in docs/results/chord-motion/*.{py,sh,rs,patch}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra stations repairs finer new; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python "$t/contact8.py" "$t/$k/endpoint.json"
    python "$t/precision107.py" "$t/$k"
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
    python "$t/motion108.py" "$t/$k" chord extra stations
    python "$t/normals.py" "$t/$k"
done
python "$t/step108.py" "$t/after"
python scripts/validate_chord_motion.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
bash "$t/trace.sh" "$t"
bash "$t/diagnose.sh" "$t"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
