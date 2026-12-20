# Volume gradients for deeper circular openings

Round 126 recovers all 56 misses from the [360-case sweep](short-strip-slopes.md#depth-sweep)
and all six misses at the shallow boundary. The largest translation
error on that sweep falls from 11.9131% to 0.7113%. Another 540
development cases vary the placement, sketch junction, winding
and whether the closing line reaches the stock wall. All meet
the 1% derivative target. These are differentiable captures of
through cuts in rectangular stock. The held-out seed stays sealed.

## When a fan needs more stations

The [previous sampling rule](short-strip-slopes.md) kept a short
cylindrical strip on its original grid whenever the half angle β of
the opening was above π/32. Even at β = 0.1, moving a sampled
endpoint rotates it fast enough for a single chord to introduce
significant bias. A correct pullback of this mesh can misrepresent
the solid.

Let the radius be r, the distance to the plane d, the half chord
of the supporting circle s = √((r − d)(r + d)) and the actual
opening width W. A translation normal to the plane changes the
removed area at absolute rate W. For two circular ends W = 2s.
When one end meets the closing line, measure W between the two
cut edges projected perpendicular to the cylinder axis.
A circular endpoint moves through angle at absolute rate 1/s.

For an arc of sweep u and chord length c = 2r sin(u/2), a single
chord loses area r²(u − sin u)/2. The [fan calculation](short-strip-slopes.md)
weights this loss by 1/3 and the two half-chord losses by 2/3.
The corresponding derivative with respect to u is

```text
r² (1 − cos u + 2(1 − cos(u/2))) / 6 ≤ 0.501 c² / 4
```

The ratio to c²/4 is (1 + 1/(2 cos²(u/4)))/3 for u ≤ π/16.
Additional uniform intervals reduce the derivative of the chord
loss. Sum the squared short chords at the two ends. If that sum
is at most 0.076 s W, their combined contribution to the relative
translation error is bounded by 0.501 × 0.076 / 4 = 0.009519.
Height cancels. This estimate concerns the two moving short arcs.
It does not bound unrelated discretization errors, contact,
unresolved micro arcs or topology changes.

The [tessellator](../../crates/vcad-kernel-tessellate/src/paired_chords.rs)
uses [paired stations](mesh-slopes.md#paired-chords) above that
budget. It keeps the existing π/32 shallow rule, minimum sag and
direction guards. It identifies both pieces of the stock wall by
their shared planar support in the split opening construction.
Sampling and capture validation use the same decision. No changes
were needed in Boolean topology, analytic seeds, moment integration
or STEP export.

## Results

All entries below use the same geometry before and after.
Each row gives counts within 1% of the continuous translation
derivative. All 900 radius checks pass on both builds. Translation
has the correct sign throughout.

| Cases | Before | After | Worst translation error after |
| --- | ---: | ---: | ---: |
| [Depth sweep](depth-slopes/after/depth.json.gz) | 304/360 | 360/360 | 0.712% or less |
| [Depth plus 96 seeded and 24 two-ended cases](depth-slopes/after/geometry_deep.json.gz) | 410/480 | 480/480 | 0.871% or less |
| [New split with line at one end](depth-slopes/after/chord_end.json.gz) | 174/210 | 210/210 | 0.527% or less |
| New split with arcs at both ends | 164/210 | 210/210 | 0.799% or less |

The first row is included in the second. The [first set](depth-slopes/deep_cases.py.gz)
uses β from 0.085 to 0.53 radians on the original grid, 48,
128 and 512 requested segments, both windings and short spans
at either end. The random set uses seed 126313, scales 0.35–3.8,
lateral shifts, up to 512 segments and both windings. The final
24 cuts put two short arcs on opposite sides of the opening.
At β = 0.45 with equal sweeps and 48 segments each fan on its
own is within tolerance. Together they caused a 1.155% error.
The [variable split](depth-slopes/chord_end.py.gz) extends β to
0.85 and checks the continuous volume Jacobian too.

On the 480 cases, the geometric rule predicts precisely which
176 rail layouts change. Replacing paired short arcs by uniform
intervals at the same count would pass 458/480 with up to 4.13%
error. The [decomposition](../../scripts/validate_short_strip_slopes.py)
accounts for the measured volume and both derivatives to within
2.7 × 10⁻¹¹ in absolute units. Median translation error fell from
0.1036% to 0.000881%, p95 from 2.794% to 0.410%. Median radius
error rose from 0.0257% to 0.0273%, while its maximum fell from
0.689% to 0.144%. Maximum relative volume error stayed below 0.0043%.

### Independent checks

- All 480 [direct and retained STEP pairs](depth-slopes/after/geometry_deep.json.gz)
  have identical hashes across both builds and paths. OpenCASCADE
  reimported one valid solid per file. Relative volume error was
  below 9 × 10⁻¹⁶. All four continuous moments and their Jacobians
  were unchanged. Complex steps of 10⁻²⁰ times model scale on the
  independent segment integrals gave maximum scaled Jacobian error
  below 2.4 × 10⁻¹², using a denominator floor of one.
- For each [motion test](depth-slopes/after/motion_deep.json.gz),
  probe radius and translation in double precision at ±2, ±1 and
  ±0.5 percent of the smaller of overlap and 10⁻⁵ mm times scale.
  Each build has 2,880 central differences per mode, fresh and
  frozen. All signed probes retained valid geometry and layout.
  Maximum scaled errors were below 7.6 × 10⁻⁸ for forward velocities,
  5.2 × 10⁻⁵ for position pullbacks, 7.3 × 10⁻⁶ for normal
  pullbacks and 5.7 × 10⁻⁸ for volume rates. The latter three use
  a denominator floor of 10⁻⁴. The two extrapolated estimates per
  direction also stay below 10⁻⁴. These mesh comparisons use
  the derivative of the actual triangles.
- All 48 [original transitions](depth-slopes/after/bands.json.gz)
  now pass both slopes, up from 42. The 12 wide-span probes at
  π/32 can replay across the old threshold. The other 36 still
  require recapture. On 48 [new probes](depth-slopes/after/limits.json.gz)
  ±10⁻⁶ radians about the decision, 36 layout changes were
  rejected and 12 stable edits replayed within 10⁻⁸ mm. Tests
  include one and two short ends, both signs, both windings,
  three scales and the shallow transition at a smaller span.

## Regression checks and priorities

[Earlier studies](depth-slopes/review.log.gz) reproduce the
90 initial, 184 extended and 118 short-strip measurements exactly,
including the four larger-step misses per mode in the last study.
All 654 captures, 288 whole meshes, 488 smooth checks, 840 contact
edits and 188 moment Jacobians retain their results. The [STEP
transfer](step-transfer.md) diagnostics are unchanged. There
are still 36 shifted vertices and 18 competing junction cases
that lose curves.

The [slot rerun](depth-slopes/after/pose.json.gz) reproduces
[85 passing pairs](arc-phase.md) out of 160. All 75 remaining
pairs change indexing. The eight tools lose 59 pairs across
all five directions. The eight cuts lose eight angular and eight
mixed pairs. Twelve of those 16 also miss at least one available
frozen or adjoint check. They are the two step sizes for angle
and mixed directions on cuts 9, 12 and 13, all at zero degrees.
The maximum error is 0.0174533. The 512 junction velocities
agree with rigid motion within 1.6 × 10⁻¹⁶.

The [per-vertex diagnostic](depth-slopes/after/angular.json.gz)
compares native angle velocities with frozen central differences
at 10⁻⁵ and 5 × 10⁻⁶ degrees on all 16 nominal programs.
At a threshold of 10⁻⁶ mm per degree, discrepancies occur at
4, 2 and 8 rim vertices respectively on cuts 9, 12 and 13.
All 14 are at line junctions or shared arc endpoints, and the
native velocities there agree with rigid rotation within
1.4 × 10⁻¹⁷. For example, the tip at local (4, 0) on cut 12
moves in y at 0.0698132 mm per degree with native differentiation
and 0.0610865 on replay. Investigate the two signed edits
separately and trace ownership of each sampled endpoint. Other
trim stations can slide tangentially on a fixed grid. Compare
their velocities with replay before attributing an error.

All [160 STEP imports](depth-slopes/after/edits.json.gz)
pass, but 13 of 80 edited meshes have a spurious angular volume
slope above 10⁻⁷ mm³ per degree.

The [previous binary](depth-slopes/updatedOld.log.gz) failed 18
of the final 48 mesh slope tests. The [new build](depth-slopes/updated.log.gz)
passed those 48 plus four cylinder fan tests. The [Python suite](depth-slopes/suite.log.gz)
passed 905 tests with 18 skips before the final two symmetric
cases were added. The [optional joined build](depth-slopes/joined.log.gz)
passed 25. [Rust](depth-slopes/rust.log.gz) passed 1,224 with
four ignored. The existing unreachable pattern warning remains
in `seam_conformity.rs`. GPU behavior and external parity remain
unverified.
## CPU cost

[Paired workers](depth-slopes/paired.py.gz) measured both builds
in alternating order with shuffled cases, one warmup per input and
nine measured repetitions. The [original 90](depth-slopes/original.py.gz)
ran separately. Values are median and p95 milliseconds per
call. The final column uses the median of individual after/before
ratios. It can differ from the ratio of aggregate medians.

| Inputs | Phase | Before | After | Median ratio |
| --- | --- | ---: | ---: | ---: |
| 480 | Capture | 1.138 / 3.780 | 1.149 / 3.827 | 1.013 |
| 480 | Reverse | 0.941 / 2.406 | 0.977 / 2.629 | 1.056 |
| 480 | Replay | 0.222 / 0.507 | 0.223 / 0.525 | 1.004 |
| 90 | Capture | 2.130 / 4.247 | 2.148 / 4.145 | 0.982 |
| 90 | Reverse | 1.476 / 2.655 | 1.446 / 2.552 | 0.969 |
| 90 | Replay | 0.330 / 0.584 | 0.328 / 0.574 | 0.999 |

On the 480 inputs median vertex count rose from 230 to 231 and
peak worker RSS from 705.8 to 706.0 MiB. The 90 controls kept
a median of 561 vertices and RSS near 701 MiB. This single
shared CPU run measures Python calls including Torch. The
[results](depth-slopes/final.log.gz) show a cost for reverse
mode on the deeper cuts. Repeat before inferring a speedup
on the control set.

## Reproduction

Use `7cdaba019` or the accompanying documentation commit. The
[manifest](depth-slopes/manifest.json) records hashes, versions and
nonzero experiments. To check the published measurements, run

```bash
PYTHONPATH=tests python scripts/validate_depth_slopes.py docs/results/depth-slopes
```

For fresh collection, build `a47d82725` and `4300e7000` in separate
activated worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each complete `python/dcad` directory with its compiled extension
to the corresponding folder below. Run from the repository root.
The commands below collect the verified comparisons.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review126
mkdir -p "$t"/{before,after,prior,controls/after,removed,retained,transfer}
for group in thin-stock local-mesh junction-crossings retained-junctions step-transfer depth-slopes; do
    case "$group" in
        thin-stock) dest="$t/prior" ;;
        local-mesh|junction-crossings) dest="$t/removed" ;;
        retained-junctions) dest="$t/retained" ;;
        step-transfer) dest="$t/transfer" ;;
        depth-slopes) dest="$t" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$dest/$(basename "$f" .gz)"
    done
done
# Populate before/dcad and after/dcad as described above.
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    for f in bands depth limits geometry_deep motion_deep chord_end; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
done
for f in resolution neighbors short strips chord differences high angular; do python "$t/$f.py" "$t/after/$f.json"; done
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
python scripts/probe_slot_pose.py "$t/after/pose.json"
python scripts/validate_arc_seeding.py "$t/after" --collect
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
python "$t/original.py" "$t"
PYTHONPATH=tests python scripts/validate_depth_slopes.py "$t"
```
