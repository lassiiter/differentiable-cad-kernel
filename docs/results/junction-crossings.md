# Shallow wall cuts across sketch junctions

All 30 mirrored thin-stock cases now build, including both
windings. Another 32 randomized cuts also go from zero successes
to full coverage. All 124 STEP reimports pass. A separate sweep
near the decision boundary recovers 24 cuts and identifies 24
failures on the opposite side where a short arc must survive.

## Why the junction matters

Two arcs of a half-disk meet at 73°. Rotate the sketch by −73°
and the junction lies at the point nearest the stock wall. Move
the cutter slightly through the wall. The wall now intersects
both arcs. The portion outside the stock, including the junction,
disappears. Plane clearance alone cannot distinguish this case
from an intersection at the junction.

For radius r and center-to-wall distance d, the half-angle β is
`atan2(sqrt((r-d)(r+d)), d)`. An internal junction at signed angle
q from the wall normal has distance `r (β − |q|)` to the nearer
cut along the discarded arc. In the existing narrow-opening
path, a distance above 10⁻⁶ mm proves that both intersections
are clear of this discarded junction. The [Boolean code](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
keeps the original plane guard at the chord ends and on surviving
junctions. Tangency and half-width guards remain in place.
The change uses the existing analytic cylinder construction,
seeding and export paths.

## Geometry and independent checks

[Mirror](junction-crossings/near.py.gz) the gap in indices 112–141
of [thin stock](thin-stock/after/thin.json.gz) to −5 × 10⁻⁷ mm.
Three scales, both windings and five angles cover 0°, ±0.0001°
and ±0.005° from alignment. The [old build](junction-crossings/before/near.json.gz)
gave 26 open boundaries, two nonmanifold generators and two
rejected fallbacks. The [new build](junction-crossings/after/near.json.gz)
preserves both endpoints at both cap heights. No side triangle
bridges the opening. The unedited capture replays. Crossing
back into the wall requires a fresh capture.

[Seed 121313](junction-crossings/randomized.py.gz) draws 16 scales
between 0.35 and 3.8, penetrations log-uniform from about 1.26 × 10⁻⁷ to
8.91 × 10⁻⁷ mm and junction angles within ±0.95β. Test both windings.
All 32 [prior cuts](junction-crossings/before/randomized.json.gz)
gave open boundaries. All [32 now pass](junction-crossings/after/randomized.json.gz).
These are development fixtures. The reserved seed remains unopened.

| Maximum error | Mirrored | Random |
| --- | ---: | ---: |
| Endpoint distance, mm | 2.01 × 10⁻¹² | 2.89 × 10⁻¹² |
| Base position or normal replay | 7.11 × 10⁻¹⁵ | 7.11 × 10⁻¹⁵ |
| Position velocity | 8.89 × 10⁻¹⁰ | 1.75 × 10⁻⁹ |
| Weighted position or split normal pullback | 8.89 × 10⁻¹⁰ | 1.75 × 10⁻⁹ |
| Volume and first moments | 8.08 × 10⁻¹⁵ | 1.56 × 10⁻¹⁴ |
| Moment Jacobian | 8.89 × 10⁻¹⁰ | 1.62 × 10⁻⁹ |
| Moment pullback | 1.98 × 10⁻¹² | 3.33 × 10⁻¹² |
| STEP volume, relative | 5.11 × 10⁻¹⁵ | 9.11 × 10⁻¹⁵ |
| STEP centroid vs analytic, mm | 2.18 × 10⁻¹³ | 2.62 × 10⁻¹³ |
| STEP centroid vs split rebuild, mm | 7.95 × 10⁻¹² | 1.33 × 10⁻⁹ |

Scaled errors divide absolute differences by the larger of one
and the reference magnitude. Use the two-parameter unplaced
program for the mesh endpoints and the eight-parameter tilted
and translated program for integrals and export. Endpoint
derivatives use 60-digit circle equations evaluated at the
binary inputs. [Complex-step references](junction-crossings/section_ref.py.gz)
for the continuous Jacobians agree after rounding at 48 and
72 digits. The 48 and 128 segment integral checks pass. Seeding
reports no local probes or full parameter fallbacks.

The direct program and retained capture each export one valid
solid with two cylindrical faces on every OpenCASCADE reimport.
An independent single-arc OpenCASCADE cut produced invalid
solids on random cases 24 and 25, the two windings of one
placement. Its [initial failure](junction-crossings/dry.log.gz)
is retained. Six other valid random reconstructions have just
one cylindrical face. [Rebuilding with both arcs](junction-crossings/split.py.gz)
gives 62 valid solids with two cylindrical faces. Both export
paths are checked against this reference and analytic moments
on every part and against the single-arc build where valid.
This comparison is specific to the tested sketch constructions.

## Perturbations

For radius and cutter x, probe ±4%, 2%, 0.5%, 0.125% and
0.03125% of penetration. All 1,240 signed edits keep layout
and valid meshes. For each of the first three step sizes,
all 124 derivative pairs miss 10⁻⁶ for endpoint positions and
normals in fresh and frozen mode. Curvature near tangency makes
these differences inaccurate. The last two steps pass every
pair. Worst scaled error at 0.125% is 5.11 × 10⁻⁷. At the
smallest step, normal error reaches 7.98 × 10⁻⁷.

The [whole-mesh study](junction-crossings/columns.py.gz) checks
all eight columns on the 30 mirrored cases in the fixed local
frame. Compare every position velocity and both weighted
pullbacks with four-point differences. Combine central slopes
at h and 2h using their measured widths. Use 10⁻⁸ mm for radius,
cutter x and stock width, 10⁻⁴ mm for cutter y, height and
translation, and 0.001° for the sketch and stock rotations.
All 240 fresh and 230 available frozen columns pass. The larger
tilt step moves a node 0.001047 mm on ten scale-three parts,
exceeding the correspondence limit. [Halving just the tilt
step](junction-crossings/after/half.json.gz) gives 240 passes in
each mode with maximum scaled error 3.32 × 10⁻⁷.

## Decision boundary

The [84 placements](junction-crossings/boundary.py.gz) vary
signed arc distance near both cuts for both windings and all
three scales. Positive means discarded. All previously failed.
The 24 at +1.01 and +5 nm now build, replay and agree with the
analytic velocities. At 0 and ±0.99 nm all 36 refusals remain.
The 24 cases at −1.01 and −5 nm also still fail. These require
preserving a very short retained rail. The fix makes no claim
about them.

## Cost and regressions

[Paired CPU workers](junction-crossings/paired.py.gz) alternate
order on 110 shuffled cases with seed 121314. Discard one warmup
round and measure nine. The 80 prior transverse cuts give 720
paired samples. The 30 recovered cuts give 270 samples. Times
are median / p95 in milliseconds, with 48 segments and double
inputs. Capture excludes program construction.

| Operation | Prior controls | Current controls | Recovered |
| --- | ---: | ---: | ---: |
| Capture | 0.550 / 0.856 | 0.548 / 0.831 | 0.589 / 0.913 |
| Retained STEP bytes | 0.319 / 0.490 | 0.323 / 0.521 | 0.310 / 0.486 |
| First radius velocity | 0.136 / 0.241 | 0.129 / 0.247 | 0.136 / 0.252 |
| Position replay | 0.142 / 0.272 | 0.140 / 0.276 | 0.141 / 0.228 |

The old path took 17.425 / 33.604 ms to refuse the mirrored
cases. Peak RSS was 722244 KiB before and 724192 KiB after.
These measurements cover small programs on one CPU host.

All 56 [control files](junction-crossings/controls/after) reproduce
the [earlier rows](thin-stock/after) including 654 base cuts,
188 supported moment Jacobians, 80 transverse openings, six
tangency refusals and the exact sketch contacts. All 414
[local outputs](junction-crossings/after/frames.json.gz) match
the previous study, including 286 enclosed parts. The only
changes in [366 edited cases](junction-crossings/after/motion.json.gz)
are the deliberate crossings on the 30 mirrored inputs.
These now give `TopologyChangedError` on the old capture.
The earlier 40 frozen edit refusals remain.

## Reproduction

Run `PYTHONPATH=tests python scripts/validate_junction_crossings.py docs/results/junction-crossings`
with [validator](../../scripts/validate_junction_crossings.py) `b3c04e63e`.
Keep the earlier archives in place. The [manifest](junction-crossings/manifest.json)
records binary hashes. Some runs precede commits. All six added
[tests](../../tests/test_arc_partition.py) fail on the old build.
[Rust](junction-crossings/rust.log.gz) passed 1,223 with four
ignored. [Python](junction-crossings/suite.log.gz) passed 851
with 18 skipped. The [optional joined build](junction-crossings/joined.log.gz)
passed 25. GPU and nvdiffrast validation remain outstanding.

Build `7c07d14d7` and `7a60854eb` in separate worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory into the corresponding
`before` or `after` folder. Use this report revision for the drivers.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review121
mkdir -p "$t"/{before,after,prior,controls/after}
for f in docs/results/thin-stock/*.py.gz; do
    gzip -dc "$f" > "$t/prior/$(basename "$f" .gz)"
done
for f in docs/results/{local-mesh,junction-crossings}/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
# Populate the two dcad/ directories as described above.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python -c 'from dcad import _dcad; print(_dcad.__file__)'
    python "$t/near.py" "$t/$k"
    python "$t/randomized.py" "$t/$k"
    python "$t/boundary.py" "$t/$k/boundary.json"
done
for name in split frames motion columns half; do
    python "$t/$name.py" "$t/after/$name.json"
done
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
PYTHONPATH=tests python scripts/validate_junction_crossings.py "$t"
```
