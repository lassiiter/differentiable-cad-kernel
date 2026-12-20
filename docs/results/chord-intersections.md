# Intersections that shorten the closing chord

Round 132 repairs the [60 crossings](intersection-volumes.md#when-the-wall-meets-the-chord)
where the stock wall meets a straight edge at one end and a
circular edge at the other. All 60 now have closed, oriented meshes
and pass the volume and centroid limits on both STEP paths.
All radius and translation slopes meet the 1% target. The
[contact study](#exact-contact-remains-open) is separate.
Six exact contacts still allow gradients on open meshes.

| Original grid | Before | Final |
| --- | ---: | ---: |
| Closed, oriented mesh | 36/60 | 60/60 |
| Valid STEP solid via both paths | 36/60 | 60/60 |
| Volume and centroid within tolerance | 30/60 | 60/60 |
| Radius derivative within 1% on a valid mesh | 36/60 | 60/60 |
| Translation derivative within 1% on a valid mesh | 8/60 | 60/60 |

The baseline rerun matches Round 131 by row. The worst relative
volume error after repair was 1.34 × 10⁻¹⁵ or smaller. Maximum
centroid distance was below 7.52 × 10⁻¹³ mm. All imports in
this report use CadQuery 2.8.0 with cadquery-ocp 7.9.3.1.1.
These are development cases.

## Two different failures

The previous [intersection builder](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
retained two arc intervals and the entire closing chord.
It declined the construction if the stock plane crossed the
chord. It also required the unwrapped arc to pass through the
circle's point nearest the wall. A chord endpoint can be
outside the stock even when the active arc excludes that
extremum. In the general Boolean path, four cap and wall
edges could be left unpaired. Both STEP writers rejected the
result, but [independent mesh checks](chord-intersections/before/uncoupled.json.gz)
show that all 24 open cases still returned gradients.

At `d177f0ad6` the builder selects the angular turn containing
the retained circle crossing. It interpolates the chord at
the stock plane using the signed distances of its endpoints.
This intersection replaces either the start or the end of
the chord. The straight stock strip and both caps share the
same stations. The adjacent cylinder still carries the
[paired sampling rule](intersection-volumes.md#why-the-mesh-gradient-needed-another-change).
The subtraction path keeps its original angular and width
conditions.

A second problem appeared in a clearance sweep. The existing
10⁻⁶ mm weld guard rejected an endpoint outside the wall even
though that point disappears from the result. At `124b95915`,
when an endpoint is inside that tolerance band, accept the
intersection only if the retained chord endpoint clears the
plane by more than 10⁻⁶ mm, the discarded one is confidently
outside and the two actual wall stations are separated by
more than 10⁻⁶ mm. The sign check uses 10⁻⁹ mm plus 64 times
machine epsilon times the sum of the center norm, radius
and plane distance. This numerical guard has no proof
for arbitrary coordinate scales. Supporting-circle tangency
and internal sketch junction checks still apply.

| 108 clearance cases | Closed and oriented | STEP volume within 10⁻⁶ | Both slopes within 1% on a valid mesh |
| --- | ---: | ---: | ---: |
| [Baseline](chord-intersections/before/boundary132.json.gz) | 60 | 8 | 8 |
| [Shortened chord](chord-intersections/after/boundary132.json.gz) | 88 | 48 | 48 |
| [Surviving stations](chord-intersections/fine/boundary132.json.gz) | 108 | 108 | 108 |

The [sweep](chord-intersections/boundary132.py.gz) spans
2 × 10⁻⁸ to 0.2 mm penetration, both windings, both chord
ends and three endpoint angles. One baseline case refused
mesh evaluation and 47 returned open meshes. The second change
keeps the 48 earlier successes identical by row. The final
worst relative radius and translation errors were 0.116%
and 0.000056% or less.

## Measuring the clipped profile

The [analytic reference](chord-intersections/sections.py.gz)
reflects the section if necessary so the remaining arc is above
the chord. Let `r` be the radius, `d` the distance from center
to wall, `c` the chord offset divided by radius and `h` the
extrusion height inside the stock. The unclipped section has
area `r²(acos(c) − c√(1 − c²))`. The first moment along the
inward chord normal is `2r³(1 − c²)^(3/2)/3`. Subtract the
sector from the discarded endpoint to the wall crossing,
and two signed triangles connecting those points through
the chord crossing. Integrate their first moments separately.

For retained area `A` and width `W` on the wall, `∂A/∂d = W`.
The profile scales quadratically with `r` and `d` together
at fixed angle and dimensionless chord offset. The volume
derivatives are therefore `h(2A − dW)/r` for radius and
`−hW` for translation toward the wall. The validator compares
these to the pullback of signed triangle volume. On the 60
diameter cases it also checks the previous polar integration
reference.

Seed 132081 adds 24 placements in both windings and both
operand orders. These vary chord offset, rotation, lateral
translation and scale, alternating which end is trimmed.
The 156 profiles include the original 60. Mesh checks use
48 and 128 requested segments for 312 captures.

| Check | Worst observed error, rounded up |
| --- | ---: |
| Radius derivative, 48 and 128 segments | 0.216% and 0.054% |
| Nonzero translation derivative, both requests | 1.84 × 10⁻¹⁰ relative |
| Three station positions on both caps | 1.07 × 10⁻¹³ mm |
| Corresponding split normals | 3.58 × 10⁻¹⁴ |
| Forward velocities and weighted position and normal pullbacks | 8.70 × 10⁻¹² scaled |
| Capture replay, positions and normals | 7.11 × 10⁻¹⁵ |

The [motion study](chord-intersections/fine/motion132.json.gz)
uses three central difference steps for radius and translation.
The largest step is the smaller of 2% of penetration and
`0.00035 √(r² − d²)/r` mm. Divide by four and sixteen for the
other steps. All 1,872 signed perturbations preserve layout and
orientation. Maximum slope differences were below 1.65 × 10⁻⁵
on fresh meshes and 1.71 × 10⁻⁵ on frozen meshes, scaled by
the larger of one and the absolute autograd slope. All 156
attempts to replay across the topology change were rejected.
The station and normal comparisons use analytic derivatives
of the two wall points and the surviving chord end. All 312
captures report zero local seed probes and zero full fallbacks.

A separate edit increases the radius by 10% of the penetration
and backs the center away by 20%. The 156 initial and 156
edited exports match retained bytes for both segment requests.
On the 624 direct and retained imports all shapes are valid
single solids with four planes, two cylinders, eight straight
and four circular edges. Worst relative volume error was below
1.78 × 10⁻¹⁵ and centroid distance below 4.05 × 10⁻¹² mm.
The [interval check](chord-intersections/fine/intervals132.json.gz)
measures line lengths, arc lengths and endpoint incidence.
Every one of the eight expected vertices has three incident
edge ends. The largest distance or length error was below
1.13 × 10⁻¹³ mm.

## Independent Open CASCADE reconstruction

The [external driver](chord-intersections/independent.py.gz)
constructs a new prism from three-point circular arcs and
a straight edge, extrudes it, and intersects it with a box
using CadQuery's default solid intersection. It checks both
the original two-arc decomposition and a single analytic arc.
This is a fresh Boolean construction. The dcad column measures
the result of importing its STEP file into the same reader.
The gate requires one valid solid with a clipping face and
the expected wall and chord vertices within 10⁻⁸ mm.

| Grid | dcad STEP | OCCT two arcs | OCCT one arc |
| --- | ---: | ---: | ---: |
| 156 development profiles | 156 | 156 | 156 |
| 108 clearance cases | 108 | 68 | 68 |

All OCCT reconstructions pass the volume and centroid gates,
including the 40 that miss the vertex check. On these 40,
both decompositions return one fewer plane and three fewer
lines. The largest distance from an expected station to the
nearest vertex is 0.000825 mm. Both ordinary and Gauss–Kronrod
integration agree on volume within the target. A separate
[1,000× reconstruction](chord-intersections/enlarged.py.gz)
scales every length before the Boolean and converts distances
back to millimeters at original scale. All 108 cases now
pass for both decompositions. The discrepancy depends on
absolute scale. No general kernel ranking follows from these
development inputs, tolerance choices or this reader.

## Exact contact remains open

In a [separate 28-case grid](chord-intersections/fine/limits.json.gz)
the diameter ends exactly on the wall. Four placements have
zero penetration. The other 24 use the two chord endpoints
at the two angular boundaries of the clipped wedge, three depths,
two windings and two reflections. All rows match the baseline.

- Six open meshes still allow gradients. Two occur at tangency
  and four at the negative angular boundary at 0.00001 mm
  penetration. Direct export refuses all six.
- Of the 22 closed meshes, eight refuse differentiation at the
  three-surface junction and 14 return gradients. Ten of the
  22 direct exports exceed the relative volume limit. Retained
  export and one-sided derivative behavior remain to be checked
  on this grid.

## Regression and cost

The final and intermediate builds reproduce 15 earlier profile
studies and 56 stock control files by row, including 654 cuts
and 188 moment Jacobians. The final Python suite passed 987 with
18 skipped. The verified optional build passed all 25 joined
tests and the 38 new chord tests. Five CUDA and nvdiffrast
tests remain unverified.

The final Rust run passed 1,230 tests with four ignored.
Two separate CPU workers alternate order on the original
60 cases with seed 132314 and 48 requested segments. Discard
one warmup per case and keep nine runs. The 24 recovered
cases have no comparable successful STEP timings on the
baseline. The other 36 completed both operations in both
builds, including six inaccurate baseline volumes. Peak
worker RSS was 716,800 and 716,884 KiB. The table uses
milliseconds and interpolated percentiles. Backward includes
the triangle volume calculation.

| Stage | 36 paired median before → after | Paired p95 before → after | 24 recovered median | Recovered p95 |
| --- | ---: | ---: | ---: | ---: |
| Capture | 8.896 → 0.727 | 10.577 → 1.009 | 0.699 | 1.006 |
| Mesh with normals | 9.163 → 0.745 | 10.726 → 1.076 | 0.771 | 1.068 |
| Loss and backward | 1.061 → 0.808 | 1.368 → 1.199 | 0.829 | 1.194 |
| Direct STEP | 8.997 → 0.553 | 10.520 → 0.791 | 0.567 | 0.835 |
| Retained STEP | 0.291 → 0.268 | 0.572 → 0.418 | 0.264 | 0.413 |

## Reproduction

Run `PYTHONPATH=tests python scripts/validate_chord_intersections.py docs/results/chord-intersections`
from the repository root. The [manifest](chord-intersections/manifest.json)
records package versions, file checksums and native extension
hashes. The baseline is `c026183c5`, the intermediate geometry
change is `d177f0ad6` and the final change is `124b95915`.
The validator includes `6b88e6764`. Builds preceded their
commits. Identify the loaded extension using the recorded hashes.

Build the three revisions in separate activated worktrees
with `CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` package, including its native
extension, to the folder corresponding to the revision below.
Use the checkout containing this report for all drivers.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review132
mkdir -p "$t"/{before,after,fine,prior,removed,retained,controls/after,fine-controls/after}
for group in thin-stock local-mesh junction-crossings retained-junctions step-notches intersection-volumes chord-intersections; do
    case "$group" in
        thin-stock) dest="$t/prior" ;;
        local-mesh|junction-crossings) dest="$t/removed" ;;
        retained-junctions) dest="$t/retained" ;;
        *) dest="$t" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$dest/$(basename "$f" .gz)"
    done
done
# Copy the three packages into before/dcad, after/dcad and fine/dcad.
for k in before after fine; do
    export PYTHONPATH="$t/$k:tests:scripts"
    for f in chord uncoupled boundary132; do python "$t/$f.py" "$t/$k/$f.json"; done
    if [ "$k" != after ]; then python "$t/limits.py" "$t/$k/limits.json"; fi
    if [ "$k" = before ]; then continue; fi
    controls="$t/controls/after"
    if [ "$k" = fine ]; then controls="$t/fine-controls/after"; fi
    for f in sections motion132 double offsets imports audit stations segments; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python "$t/screen.py" "$t/$k/study.json"
    python "$t/refine.py" "$t/$k/refined.json"
    for f in frames motion; do python "$t/removed/$f.py" "$t/$k/$f.json"; done
    for f in near randomized; do python "$t/removed/$f.py" "$t/$k"; done
    for f in retained randomized export; do python "$t/retained/$f.py" "$t/$k"; done
    for group in crossings layout moments checks; do
        python "$t/prior/collect.py" "$controls" "$group"
    done
    for name in partition many axis_partition tangent near; do
        python "$t/prior/$name.py" "$controls"
    done
done
for f in intervals132 independent enlarged; do python "$t/$f.py" "$t/fine/$f.json"; done
python -m pytest -q tests/test_chord_intersection.py tests/test_arc_intersection.py
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/whFine"
python -m zipfile -e "$t"/whFine/*.whl "$t/verifiedOptional"
PYTHONPATH="$t/verifiedOptional" python -m pytest -q -rs tests/test_joined_*.py tests/test_chord_intersection.py
python "$t/paired.py" "$t"
PYTHONPATH=tests python scripts/validate_chord_intersections.py "$t"
```

For the negative runs, test `tests/test_chord_intersection.py`
at `d177f0ad6` against the baseline binary, and the final file
against the intermediate binary. These produce 22 failures
out of 28 and ten failures out of 38 respectively. The first
validation run stopped on an incorrect diagnostic key for an
edited row. The corrected validator replayed the same records.
The first optional extraction picked up the earlier wheel.
The [verified rerun](chord-intersections/verifiedJoined.log.gz)
used the new wheel in a clean directory. The initial Rust
run overlapped edits. Use [fineRust](chord-intersections/fineRust.log.gz)
for the final revision.
