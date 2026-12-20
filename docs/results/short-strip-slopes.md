# Volume gradients on short cylinder strips

Round 125 fixes the [38 translation misses](mesh-slopes.md#generalization-and-remaining-errors)
on shallow openings. The previous mesh gave the wrong sign on 26
of them. All 184 extended cases now meet the 1% slope gate for both
radius and translation. The 90 original results are unchanged.
A separate depth sweep finds 56 remaining translation errors on
larger cuts. Seed 973417 remains sealed.

## From a projected fan to a strip

In the split circular opening, a retained arc of at most π/16
radians can have just one interval on each cap of the B-rep.
With four or fewer stations per cap the tessellator can join the
boundary to a projected center. Both the center and endpoints
can have accurate velocities while the tessellation loses enough
volume to reverse the sign of the solid derivative.

The [sampling rule](../../crates/vcad-kernel-tessellate/src/paired_chords.rs)
now uses at least four [paired chord intervals](mesh-slopes.md#paired-chords)
on each qualifying short rail in a differentiable capture. The five
or more stations allow the existing ruled tessellator to connect
the two cap chains along cylinder generators. The cap and side use
the same samples. The B-rep, STEP writer, ordinary display mode and
continuous integral are unchanged.

Require an opening on a marked strip with a stock wall on one
upright. For radius r and axis-to-wall distance d, require
d ≥ r cos(π/32), the narrow opening domain of the Boolean builder.
Keep the existing sampling if the end-to-end chord c satisfies
c² ≤ 8r × 10⁻⁷ mm or c ≤ 2 × 10⁻⁴ r. The first guard uses a
lower bound on the sagitta. The second keeps the angular spacings
above the strip builder’s direction threshold. Tiny retained
junctions and deeper fan cases stay on their previous paths.
[Frozen replay](../../crates/vcad-kernel-tessellate/src/frozen.rs)
checks the sampling choice in addition to the topology and
the subdivision bin.

## Accuracy and geometry

[The extended study](short-strip-slopes/after/neighbors.json.gz)
repeats the 184 cases on both builds. Only the 38 missed cases
change. Of the 368 edits on each build, 332 replay with matching
results and the other 36 require new captures.

For closer inspection, use the 38 failures, 32 additional random
cuts in both windings with seed 125313, and 16 cuts bracketing
π/16 by 10⁻⁴ rad on either side of the opening at two scales.
These 118 cases include 80 new placements. They overlap the
184-case study. The [input generator](short-strip-slopes/short_cases.py.gz)
varies radius scale, wall angle, shift and requested segment count.
The [validator](../../scripts/validate_short_strip_slopes.py)
compares signed mesh derivatives with a high-precision differentiated
sector integral.

| Study | Radius within 1% before → after | Translation within 1% | Wrong translation signs |
| --- | ---: | ---: | ---: |
| Prior 38 misses | 12 → 38 | 0 → 38 | 26 → 0 |
| 64 randomized cuts | 40 → 64 | 6 → 64 | 34 → 0 |
| 16 cutoff probes | 8 → 16 | 8 → 16 | 8 → 0 |
| All 118 | 60 → 118 | 14 → 118 | 68 → 0 |

All meshes are closed and oriented. Maximum relative radius error
fell from 47.8% to 0.109% or less. Maximum relative translation
error fell from about 500 to 5.98 × 10⁻⁹ or less. Maximum relative
volume bias fell from 4.43 × 10⁻⁵ to 4.21 × 10⁻⁵ or less.
Median vertex count rose from 281 to 291. Of these 118 cases,
110 contain short arcs. The other eight are just above the cutoff.
On short arcs the median cap subdivision rose from two to four
intervals.

### Geometric decomposition

[Recover the two cap chains](short-strip-slopes/after/strips.json.gz)
and each angular rate from the position and velocity relative to
the moving center. For ruled walls, sum the [circular segment
deficits](wall-crossings.md#chord-error) and their derivatives.
For a fan, the center lies on the cylinder above the angular
midpoint. At fractional height t from one cap toward the middle,
the cross-section consists of the triangle through that midpoint
and a scaled correction from the cap polygon. The correction
scales as (1−t)² and averages to 1/3. Weight the cap polygon
deficit by 1/3 and the two half-arc deficits by 2/3. The resulting
volume and slope discrepancies agree with the measured ones to
2.11 × 10⁻⁹ in mm³ or mm² across both builds.

Holding the longer rails fixed, replace only the short rail angles
by uniform angles at the new counts. That calculation predicts
96 radius passes, 24 translation passes and 40 wrong signs. It
reproduces all three previous counts at the previous densities.
The [early calculation](short-strip-slopes/geometry.log.gz) also
changed the longer rails. Use the [final comparison](short-strip-slopes/final.log.gz)
to isolate this change.

### Motion and exchange

Each build has 1,416 valid, layout-preserving perturbations per
mode. The [three central steps](short-strip-slopes/after/short.json.gz)
are 2%, 1% and 0.5% of the smaller of penetration and 10⁻⁵ mm
times scale. Each mode has 708 derivative comparisons. Relative
errors use a 10⁻⁴ denominator floor for scalar pullbacks.
Velocity error divides the largest absolute difference by one
plus the largest absolute velocity.

All new volume derivatives agree to 1.91 × 10⁻⁵ or better.
At the largest step both parameters in both windings of random
case 8 exceed 10⁻⁴ on velocity, weighted positions and weighted
normals in each mode. The peak is 3.08 × 10⁻⁴. Both smaller
steps pass. [Richardson extrapolation](short-strip-slopes/after/high.json.gz)
with consecutive step sizes brings those three errors below
2.69 × 10⁻⁷ over all 472 comparisons per mode. The volume rate
has a larger extrapolated error, up to 1.31 × 10⁻⁵.

All 236 direct and retained reimports per build are valid single
solids. The bytes match between paths and builds, and maximum
relative volume error is below 9 × 10⁻¹⁶. The [STEP transfer
study](step-transfer.md) reproduces all 232 single-junction
results and 24 competing cases, including the 36 shifted vertices
and 18 competing junction failures.

## Depth sweep

The [48 boundary edits](short-strip-slopes/after/bands.json.gz)
cross the angular bin, sagitta criterion, π/16 arc cutoff or π/32
wall angle in either direction at three scales and both windings.
All rebuild with valid meshes and reject the old capture. Twelve
bin changes preserve triangle indices and still require recapture.
Six probes just beyond π/32 miss the translation gate.

In a separate [360-case sweep](short-strip-slopes/after/depth.json.gz)
vary β = acos(d/r), five short spans between 0.006 and 0.195 rad,
both sides, both windings and 48, 128 or 512 requested segments.
All meshes close. All 360 radius slopes pass and all translation
signs are correct. Translation passes increase from 272 to 304.

| β in radians | Translation within 1% before → after | Peak relative error after |
| --- | ---: | ---: |
| 0.085 | 28 → 60 | < 10⁻¹² |
| 0.10 | 28 → 28 | 11.92% |
| 0.17 | 44 → 44 | 4.15% |
| 0.27 | 52 → 52 | 1.67% |
| 0.44 | 60 → 60 | 0.66% |
| 0.53 | 60 → 60 | 0.58% |

For deeper cuts, test an error bound based on the measured strip
and fan derivatives. Keep the historical fan motion tests and
evaluate the cost of additional subdivision.

## Regression and cost

The [regression checks](short-strip-slopes/controlCheck.log.gz)
preserve 654 cuts and both STEP paths, 188 continuous moment
Jacobians, 488 smooth crossings, 840 contact edits, 288 whole-mesh
cases, 414 local frames and the previous motion counts. Of 3,660
historical edits, 40 still refuse replay and 30 change layout.
The 62 discarded junctions and 48 short retained junctions also
pass their previous checks.

[CPU timings](short-strip-slopes/final.log.gz) alternate two isolated
workers over the 118 inputs, shuffling with seed 125314. Discard
one warmup and keep nine repetitions for 1,062 matched pairs.
Reverse includes signed volume and the gradient calculation. Replay
returns double positions after a small translation.

| Operation | Median ms before → after | p95 ms before → after | Median paired ratio |
| --- | ---: | ---: | ---: |
| Capture with normals | 1.206 → 1.229 | 3.564 → 3.725 | 1.019 |
| Volume and reverse | 0.939 → 0.976 | 2.304 → 2.362 | 1.043 |
| Frozen positions | 0.227 → 0.231 | 0.491 → 0.494 | 1.010 |

Peak worker RSS was 719,372 and 718,712 KiB. These costs apply to
this short-strip workload. The earlier increase in CPU time for
the 90 longer-rail cases remains relevant.

All 12 new slope tests and four recapture checks fail on the
previous binary. The [complete slope file](../../tests/test_mesh_slopes.py)
passed 30 tests on the new binary. Rust passed 1,224 with four
ignored. The full Python run passed 885 with 18 skipped before
the four recapture cases were added. The optional joined build
passed 25. GPU performance and held-out comparisons remain unverified.

## Reproduction

Use `387d682b0` or the accompanying documentation commit. The
[manifest](short-strip-slopes/manifest.json) records hashes, versions and
nonzero experiments. To check the published measurements, run

```bash
PYTHONPATH=tests python scripts/validate_short_strip_slopes.py docs/results/short-strip-slopes
```

For fresh collection, build `3b57189d3` and `76a204286` in separate
activated worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory with its compiled extension
to the corresponding folder below. Run from the repository root.
The commands below collect the verified comparisons.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review125
mkdir -p "$t"/{before,after,prior,controls/after,removed,retained,transfer}
for group in thin-stock local-mesh junction-crossings retained-junctions step-transfer short-strip-slopes; do
    case "$group" in
        thin-stock) dest="$t/prior" ;;
        local-mesh|junction-crossings) dest="$t/removed" ;;
        retained-junctions) dest="$t/retained" ;;
        step-transfer) dest="$t/transfer" ;;
        short-strip-slopes) dest="$t" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$dest/$(basename "$f" .gz)"
    done
done
# Populate before/dcad and after/dcad as described above.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    for f in resolution neighbors short strips bands depth; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
done
for f in chord differences high; do python "$t/$f.py" "$t/after/$f.json"; done
gzip -dc docs/results/step-transfer/test.step.gz > "$t/transfer/test.step"
for f in imports entities offsets double; do
    python "$t/transfer/$f.py" "$t/after/$f.json"
done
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
PYTHONPATH=tests python scripts/validate_short_strip_slopes.py "$t"
```
