# Volume gradients at shallow circular openings

Round 124 addresses the [wrong gradient signs](step-transfer.md#mesh-volume-gradients)
when fitting a cutter against a stock wall. All 90 original meshes
meet the 1% slope gate in both parameter directions. Broader testing
finds 26 wrong translation signs on short pieces of the cylinder.
These are CPU development results. Seed 973417 remains sealed.

## Where the error comes from

Translate a half-disk cutter of radius 1.7 mm across a 12 × 10 × 10 mm
block. A sketch junction divides the semicircle at 73°. In the original
study the cutter is rotated −21°. Let d be the distance to the wall,
s = √((r−d)(r+d)) and β = atan2(s,d). The remaining solid has signed
volume derivatives −10r(π−2β) for radius and +20s for translation.
At 10⁻⁵ mm overlap, the previous mesh with 48 requested segments gave
−73.54 and −20.21 mm². The new values are about −53.23 and +0.11662 mm².
The solid values are −53.29 and +0.11662 mm².

The old mesh matched differences of its own signed volume. Each
[chord](wall-crossings.md#chord-error) spans an angle δ. Its area
deficit r²(δ−sin δ)/2 changes with δ. Near contact, the wall
intersection speed is proportional to 1/s. Uniformly distributing
the change in sweep among all the chords moves the interior angles
fast enough that the derivative of the deficit dominates +20s.

There is a second geometric effect. A narrow four-corner strip may
join its corners to a center projected onto the cylinder. Its volume
exceeds the chord prism by a pyramid of base width 2r sin(δ/2),
height above the chord r(1−cos(δ/2)) and axial length 10 mm.
[Using only cap angles](mesh-slopes/measure.log.gz) missed 0.00299 mm²
on ten deeper cuts. Subtracting this pyramid from the deficit and
differentiating its width and height brings the largest absolute
residual below 1.68 × 10⁻¹¹ across both builds, for volume in mm³
and derivatives in mm². This decomposition uses the measured vertex
velocities. The solid formulas and central differences provide
independent checks.

## Paired chords

Keep the analytic surfaces, Boolean intersection vertices and STEP
data unchanged. In differentiable capture, [identify the cylindrical
rails](../../crates/vcad-kernel-tessellate/src/paired_chords.rs) that
terminate on the stock. Apply the rule to multi-interval rails on
split arc openings. A shared pair of cap stations and their twins
must agree even when traversed in reverse.

Split each sampled edge into adjacent intervals h+x and h−x. Together
they miss area r²(h−sin h cos x). For one fixed layout choose a
constant D and solve

```text
h − sin h cos x = D
x = 2 asin √((D − (h − sin h)) / (2 sin h)).
```

A series through degree nine evaluates h−sin h near zero. Group edge
angles by upper bounds U spaced by a factor of 5/4 from π/32.
Use m = 2 ceil(0.82 U N / (2π)) subintervals for effective circle
resolution N. Take h = |δ|/m and D = 1.125 (U/m)³/6. The margin
keeps the inverse away from zero displacement. Within the supported
range |x| < 0.64 h, so even the longer interval fits the requested
angular spacing. Translation has zero derivative of the paired
area deficit within a bin. Radius still changes the r² factor.

The [first prototype](mesh-slopes/trial/after/neighbors.json.gz)
shifted every midpoint in the positive axis direction with narrower
bins and a smaller margin. On the historical motion study 42 of
3,660 edits refused replay, two more than before. Moving midpoints
toward the stock end and revising the bins recovered the two edits.
[Frozen replay](../../crates/vcad-kernel-tessellate/src/frozen.rs)
uses the captured count and the same midpoint function for position,
dual evaluation and the adjoint. A bin change requires recapture,
even if the underlying solid topology is unchanged. There is no
guarantee of continuity across such a switch. Rust struct literals
for `frozen::RimSample` now require `pair: None` for ordinary samples.
The Python API and ordinary display tessellation are unchanged.

## Results

Use five overlaps from 10⁻⁵ to 0.1 mm, both sketch windings and
nine segment requests from 48 to 1,024. Counts refer to requests.
Some share the same effective density. Every mesh is closed with
positive volume and oriented triangles. The [old binary](mesh-slopes/before/resolution.json.gz)
reproduced every archived baseline row.

| Metric on 90 cases | Previous | Paired |
| --- | ---: | ---: |
| Radius within 1% | 58 | 90 |
| Translation within 1% | 18 | 90 |
| Translation wrong sign | 40 | 0 |
| Maximum radius relative error | 38.0% | 0.115% |
| Maximum translation relative error | 17,428% | 0.0261% |
| Maximum relative volume bias | 5.59 × 10⁻⁵ | 4.18 × 10⁻⁵ |
| Median / maximum stations per cap on the cut | 138 / 274 | 186 / 358 |
| Median / maximum vertices | 417 / 825 | 561 / 1,077 |

To isolate the effect of adding vertices, [calculate the uniform
alternative](mesh-slopes/equal.py.gz) with the same number of intervals
per arc. It reproduces the previous mesh bias to 2.25 × 10⁻¹⁰.
At the new counts the uniform calculation predicts only 74 radius
passes, 24 translation passes and 24 wrong signs. This is a
geometric calculation with fixed counts, separate from the measured
[paired results](mesh-slopes/after/chord.json.gz).

[Central differences](mesh-slopes/after/differences.json.gz) use
2%, 1% and 0.5% of the smaller of penetration and 10⁻⁵ mm. On each
build all 1,080 edited meshes per mode retained layout and validity.
Each mode checks 540 derivatives. On the new build the largest
relative signed volume rate discrepancy is below 1.68 × 10⁻⁵
in both modes. Weighted position and corner normal pullbacks agree
within 5.35 × 10⁻⁵ relative with a 10⁻⁴ denominator floor. The
maximum velocity discrepancy divided by one plus the maximum
absolute velocity stays below 5 × 10⁻⁵.

### Generalization and remaining errors

[Neighboring inputs](mesh-slopes/after/neighbors.json.gz) include
three orientations and eight depths in both windings. Seed 124313
adds 64 placements in both windings, varying angle, scale, depth,
shift and segment request. Eight further cases use larger edits.

| Group | Radius within 1% before → after | Translation within 1% | Wrong translation signs |
| --- | ---: | ---: | ---: |
| 48 nearby | 0 → 42 | 0 → 42 | 48 → 6 |
| 128 random | 42 → 108 | 0 → 96 | 84 → 20 |
| 8 larger edit bases | 0 → 8 | 0 → 8 | 8 → 0 |

The [initial reference](mesh-slopes/after/initial.json.gz) assumed
that both intersections lie on the circular boundary. One placement
in both windings meets the straight cutter chord. For rotation −α let
γ = min(α,β). The area outside the stock is
(r²(β+γ)−d(s+d tan γ))/2. The corrected driver also skips a
junction already outside the wall when measuring the retained span.
The [validator](../../scripts/validate_mesh_slopes.py) independently
differentiates the sector minus triangle formula at 60 decimal digits.

All 146 placements with crossing arcs longer than π/16 pass both
slope checks. All 38 translation misses have a single-interval
strip at a crossing. This strip can use the projected fan described
above. Its sampling is unchanged. Keep all 38 for the next study.

All 96 small neighboring edits replayed on both builds. Random edits
went from 238/256 to 236/256. The same 18 edits exceed correspondence
limits and two additional edits require resampling, one placement in
both windings. All 16 larger edits built fresh and refused replay on
both binaries. These refusals are separate from the slope results.

## Regression and cost

The [control checks](mesh-slopes/crossCheck.log.gz) preserve 654
cut captures, both STEP exports and unedited replay, 188 continuous
moment Jacobians, 488 smooth openings, 840 contact edits and all
288 two-column whole-mesh checks. The largest fresh or frozen error
in the last group is below 6.46 × 10⁻⁹. Checks also cover 80 near
tangencies, six singular cases, 62 discarded junctions and 48 retained
junctions including the 96 STEP reimports. All 414 local frame cases
and 1,242 gradient transports pass. The local motion study still has
40 refusals and 30 layout changes on 3,660 edits. Historical finite
difference misses and single precision limitations remain visible.

[CPU timing](mesh-slopes/final.log.gz) uses separate workers,
alternating call order by case and iteration with seed 124314.
Discard one warmup and keep nine runs per input for 810 pairs.
Reverse includes the PyTorch signed volume calculation. Replay
returns double precision positions after a 10⁻⁷ mm translation.

| Operation | Median ms before → after | p95 ms before → after | Median paired ratio |
| --- | ---: | ---: | ---: |
| Capture with normals | 1.810 → 2.512 | 4.421 → 5.277 | 1.26 |
| Volume and reverse | 1.516 → 1.782 | 3.236 → 4.010 | 1.20 |
| Frozen positions | 0.303 → 0.373 | 0.560 → 0.697 | 1.21 |

Peak worker RSS went from 717,680 to 718,888 KiB. The added
vertices have a measurable CPU cost. These are small parts in
one environment. Large-model performance remains open.

All [14 regressions](../../tests/test_mesh_slopes.py) fail on the
previous extension. The new focused run passed 111 tests. The
full Python suite passed 871 with 18 skipped before two additional
recapture cases joined the focused run. The optional joined build
passed 25. Rust passed 1,224 with four ignored. GPU, production
kernel parity and held-out generalization remain unverified.

## Reproduction

Use `ad736495e` or the accompanying documentation commit. The
[manifest](mesh-slopes/manifest.json) records hashes, versions and
nonzero experiments. To check the published measurements, run

```bash
PYTHONPATH=tests python scripts/validate_mesh_slopes.py docs/results/mesh-slopes
```

For fresh collection, build `d744027fc` and `68f291d4a` in separate
activated worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory with its compiled extension
to the corresponding folder below. Run from the repository root.
The initial trial and superseded neighbor reference are historical
diagnostics. The commands below collect the verified comparisons.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review124
mkdir -p "$t"/{before,after,prior,controls/after,removed,retained}
for group in thin-stock local-mesh junction-crossings retained-junctions mesh-slopes; do
    case "$group" in
        thin-stock) dest="$t/prior" ;;
        local-mesh|junction-crossings) dest="$t/removed" ;;
        retained-junctions) dest="$t/retained" ;;
        mesh-slopes) dest="$t" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$dest/$(basename "$f" .gz)"
    done
done
# Populate before/dcad and after/dcad as described above.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    for f in resolution chord differences neighbors; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
done
python "$t/equal.py" "$t"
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
PYTHONPATH=tests python scripts/validate_mesh_slopes.py "$t"
```
