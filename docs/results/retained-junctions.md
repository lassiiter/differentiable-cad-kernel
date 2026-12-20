# Very short retained sketch arcs

All 24 [previously refused cuts](junction-crossings.md#decision-boundary)
with a surviving sketch station 1.01 or 5 nm along the cylinder
from a stock intersection now build. All 24 new random cuts
also recover. The two stations remain distinct under motion.
All 96 default STEP reimports yield valid solids. Each import
changes one very short circular edge into a line.

## Geometry

The [previous algorithm](junction-crossings.md) already measured
distance along the discarded portion of a narrow opening. On the
retained side, testing plane clearance still rejected a distinct
station near tangency. For a junction angle q measured from the
wall normal, fold |q| into [0, π] and multiply its absolute
difference from the opening half-angle by the cylinder radius.
This measures separation along the circle from the nearer crossing
on either side. The [Boolean change](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
keeps the 10⁻⁶ mm exclusion, the chord endpoint checks, the
tangency guard and the wider-opening path.

The [boundary sweep](retained-junctions/after/boundary.json.gz)
keeps the 24 discarded-side successes and the 36 refusals at
zero and ±0.99 nm unchanged. The [24 recovered cases](retained-junctions/after/rails.json.gz)
cover both sides, both sketch windings and scales 0.5, 1 and 3.
[Seed 122313](retained-junctions/randomized.py.gz) draws 12 additional
cuts at scales 0.4 to 3.6, varying arc length, penetration, lateral
offset and export tilt. Both windings gave open boundaries on
the [previous build](retained-junctions/before/randomized_rails.json.gz).
All [24 now pass](retained-junctions/after/randomized_rails.json.gz).
The reserved evaluation seed remains sealed.

## Position, normals and motion

Use 24, 48 and 128 requested segments. The Boolean builder
clamps the arc grid to at least 64 intervals. The 144 meshes
are closed, oriented and replayable. Each short patch has four
triangles surrounding a projected center. The initial
[measurement](retained-junctions/rails.py.gz) incorrectly looked
only for triangles with all three corners on the perimeter.
The [final driver](retained-junctions/retained.py.gz) locates the
common face and checks its four corners, center and split normals.

For both caps, track the two wall intersections and the adjacent
sketch station. The center lies at the angular midpoint of the
short arc and halfway up the stock. Evaluate the circle equations
at 60 digits and use complex steps for radius and cutter x.
Compare position velocities, the weighted position and normal
pullbacks and the separate pullback on all four strip normals.
Scale errors by the larger of one and the reference magnitude.
Moment Jacobians use a separate eight-parameter posed program
with 48 and 72 digit [section references](retained-junctions/section_ref.py.gz).

| Quantity | Maximum error |
| --- | ---: |
| Point distance, mm | 2.01 × 10⁻¹² |
| Base replay, positions or normals | 7.11 × 10⁻¹⁵ |
| Split normal | 4.69 × 10⁻¹³ |
| Velocity or weighted pullback | 1.05 × 10⁻⁹ |
| Volume and first moments | 1.47 × 10⁻¹⁴ |
| Moment Jacobian | 1.05 × 10⁻⁹ |
| Weighted moment pullback | 2.11 × 10⁻¹² |

No fallback parameters or local probes were reported. Increasing
penetration by 5% removes the junction in all 144 cases. Fresh
builds are valid and frozen replay reports a topology change.
Decreasing penetration by 5% keeps layout and allows replay.

A centered difference can cross the junction. Use four one-sided
steps toward smaller penetration and the base point. Fit the
derivative on the actual representable nodes. Small uniform
steps amplify cancellation. Since the crossing distance varies
as the square root of penetration near tangency, also try
uniform fractions of that square root. For base penetration p
and signed change δ the new coordinate is
`2p (sqrt(1 + δ/p) − 1)`. Its derivative at zero is one.

[Results](retained-junctions/after/resolved.json.gz) are per mode.
Fresh and frozen have the same counts. A changed layout stops
the paired probe before comparing arrays. All 24 such probes
built valid solids with unchanged topology signatures.

| Increment | Pass | Above 10⁻⁶ | Layout changed |
| --- | ---: | ---: | ---: |
| 1% penetration | 162 | 126 | 0 |
| 0.75% penetration | 126 | 162 | 0 |
| 0.5% penetration | 84 | 204 | 0 |
| 6% square root | 276 | 0 | 12 |
| 5% square root | 288 | 0 | 0 |
| 4% square root | 282 | 0 | 6 |
| 2% square root | 270 | 12 | 6 |

The 5% increment was added after the initial sweep. Its worst
scaled error is 6.10 × 10⁻⁷ in both modes. This is a development
check on the seven tracked points and their normals.

## STEP curve identity

[Raw STEP inspection](retained-junctions/after/raw.json.gz)
finds six circular edges per file, three at each height. Each
has two uses with opposite orientation. The cap intervals match
the chord ends, junction and intersections to 2.01 × 10⁻¹² mm.
For each part, the direct and three retained files are identical.

Each direct and retained 48-segment file reimports into OpenCASCADE
as one valid solid with three cylindrical faces. The maximum
relative volume error is 1.18 × 10⁻¹⁰ and maximum centroid error
against a separate OpenCASCADE cut is 4.50 × 10⁻¹⁰ mm. The
interval and length checks stay within 5.26 × 10⁻⁹ mm. **Curve
identity remains open on all 96 imports.** The reader reports
five circles and a line. The line occupies the short interval
on the lower cap for the negative-angle junction and on the
upper cap for the positive one.

On the [first file](retained-junctions/test.step.gz), changing
[circle placement and uncertainty](retained-junctions/occt.log.gz),
[cylinder axes](retained-junctions/cylinder.log.gz),
[loop order](retained-junctions/order.log.gz),
[edge direction](retained-junctions/reverse.log.gz) and
[reader precision](retained-junctions/precision.log.gz) left the
line in place. The [shape-fix experiment](retained-junctions/modes.log.gz)
does not establish that a particular healing pass was disabled.
The exact transfer stage responsible remains unknown. No writer
or reader setting was changed in the product.

## Runtime and regressions

[Two CPU workers](retained-junctions/paired.py.gz) alternated
order on 54 shuffled cases, seed 122314, one warmup and nine
measured rounds. Times are median / p95 milliseconds. Control
columns use 270 captures of the earlier discarded-junction
cases. The recovered column uses 216 previously failing captures.

| Operation | Prior controls | Current controls | Recovered |
| --- | ---: | ---: | ---: |
| Capture | 0.600 / 1.097 | 0.585 / 1.075 | 0.733 / 1.678 |
| Retained STEP | 0.322 / 0.672 | 0.320 / 0.625 | 0.360 / 0.691 |
| Radius velocity | 0.145 / 0.254 | 0.146 / 0.383 | 0.154 / 0.304 |
| Position replay | 0.146 / 0.292 | 0.147 / 0.349 | 0.156 / 0.396 |

Prior refusals took 19.511 / 36.928 ms. Peak RSS was 718084
and 715504 KiB. The velocity and replay tails rose on controls.
One host run cannot establish a stable change. All 56 previous
control studies, 62 discarded-junction cases, 414 local meshes
and 366 local motion records retain the earlier results. Rust
passed 1,223 with four ignored. Python passed 855 with 18 skipped.
The optional joined build passed 25. CUDA remains unverified.

## Reproduction

Use `PYTHONPATH=tests python scripts/validate_retained_junctions.py docs/results/retained-junctions`
at `ecc8474e7` with the earlier archives in place. The
[manifest](retained-junctions/manifest.json) gives native hashes,
versions and the [final log](retained-junctions/final.log.gz).
All four new [regressions](../../tests/test_arc_partition.py)
fail on the prior binary. Build `8f390f745` and `4351061e2` in
separate worktrees with `CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` into the corresponding
`before` or `after` directory. Use the report revision for drivers.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review122
mkdir -p "$t"/{before,after,prior,controls/after}
for f in docs/results/thin-stock/*.py.gz; do
    gzip -dc "$f" > "$t/prior/$(basename "$f" .gz)"
done
for f in docs/results/{local-mesh,junction-crossings,retained-junctions}/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
gzip -dc docs/results/junction-crossings/randomized.py.gz > "$t/removed.py"
# Populate before/dcad and after/dcad as described above.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python "$t/boundary.py" "$t/$k/boundary.json"
    python "$t/randomized.py" "$t/$k"
done
for name in retained multi root_steps resolved export near removed; do
    python "$t/$name.py" "$t/after"
done
for name in frames motion; do
    python "$t/$name.py" "$t/after/$name.json"
done
for group in crossings layout moments checks; do
    python "$t/prior/collect.py" "$t/controls/after" "$group"
done
for name in partition many axis_partition tangent near; do
    python "$t/prior/$name.py" "$t/controls/after"
done
mkdir -p "$t/trial"
python "$t/rails.py" "$t/trial"
for name in probe occt cylinder order reverse modes precision; do
    python "$t/$name.py"
done
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
PYTHONPATH=tests python scripts/validate_retained_junctions.py "$t"
```
