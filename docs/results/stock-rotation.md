# A blind cut that stays put when the blank spins

Turning a circular blank about its own axis leaves the cut unchanged.
The opt-in `stock.blind_drill(tool)` now preserves mesh correspondence
through that motion. A rotation of the cutter about the stock axis
moves the samples with the hole. This distinction matters when a loss
acts on individual points or normals.

## Two ways to build the same part

Use the 48 [inclined tip placements](inclined-tips.md) at fixed
dimensions. In the seam test, rotate only the stock by θ. In the
grid test, rotate the tool by −θ before cutting and the result by θ.
The latter moves a world-aligned grid relative to the opening. The
[protocol](../kernel-targets.md#circular-stock-rotation-invariance)
sets θ to zero and both signs of five nonzero angles for each
construction. All 1,056 builds use f64 at 48 circle and one height
segment. The [raw runs](stock-rotation/manifest.json) include failures.

| Construction | Build refusals | Wrong mesh and failed backward | Good mesh with changed layout | Original layout |
| --- | ---: | ---: | ---: | ---: |
| Seam before | 193 | 26 | 261 | 48 |
| Grid before | 0 | 0 | 420 | 108 |
| Seam after | 0 | 0 | 0 | 528 |
| Grid after | 0 | 0 | 0 | 528 |

At ±10⁻⁶ degrees all 96 seam attempts originally failed construction.
The 26 wrong meshes at larger angles had paired edges, but some
triangle normals disagreed with the surface and the signed volume
error reached 4.41%. Backward failed with an out-of-range node
recipe. For example, row 9 at −10⁻⁴ degrees returned 9,765 vertices
and two wrong-facing triangles. Three of the 26 wrong meshes fell
in the STEP screen. Their B-reps passed both STEP routes. Either
closure or STEP alone would miss the mesh defect.

## Geometry and rates

A primitive cylinder's longitudinal seam is arbitrary. Previously it
could land just beside a world-frame cap station. The tiny interval
changed the pitch passed to the [wall splitter](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs).
The new path checks the two-vertex blank, wall and end planes, then
uses the projected drill direction as the seam. It chooses the sign
by the dominant coordinate of the initial projection and retains that
choice across edits when the program has an initial guide. The same
guide now measures its lateral envelope in this frame. Both ends
share material circle samples with the wall. The tool floor keeps
its own spin.

The [first attempt](stock-rotation/earlygrid.json.gz) fixed the seam
test on three cuts but still refused 3/33 grid builds and changed
21 layouts. A later [partial-arc pass](../../crates/vcad-kernel-booleans/src/freeze.rs)
was replacing the full refined rings. It runs when the opposite
operand's vertex bounds overlap on all three axes by more than
10⁻⁶ mm. Even a tiny turn can give a two-vertex tool seam that much
extent along a previously constant coordinate. The fixed cut already
has shared rings on both operands, so it skips this second sampling
pass. Ordinary subtraction keeps its original policy.

For unit stock and tool axes z and u, write y = z × u. The spin of
the normalized projected direction around z is

`ω = y · (du − dz (z · u)) / (y · y)`.

This follows by differentiating u − z(z · u) and retaining its
component perpendicular to both axes. The transverse classifier
excludes parallel axes. The [native seed](../../crates/dcad-core/src/seed.rs)
keeps changes to the stock axis, replaces its axial spin by ω and
applies the same rate to the seam and intermediate stations.
Subsequent rigid transforms still act on the result. The support
lookup allows a changed cylinder reference direction only for the
certified blank at this operation. No captured state used local
numerical seeding or full fallback.

## Independent checks

The mesh volume error against stock chord integration was 0.0129%
at the median and at most 0.0150%. The largest sampled stock, tool
or floor residual was 9.09 × 10⁻¹⁴ mm or less. The checker bounds
the axial reach of the rim using the stock radius R, drill radius r
and inclination α as (r + R |sin α|)/cos α. It checks both end
planes, shared circular loops, positive triangle area, orientation,
paired directed edges and the sign of the opening.

At ±10⁻⁶ and ±19 degrees, each route independently reimports STEP
in OpenCASCADE. The original seam sweep returned 192 valid imports
and refused 96 direct builds. The same 96 cases lacked captures.
All 384 grid imports passed. After the repair all 768/768 imports
passed, with relative volume error ≤5.70 × 10⁻¹³ and sampled trim
and opening residuals ≤3.22 × 10⁻¹⁰ mm. Checks include the floor
disk and its center, area and normal. These are sampled checks.

Across the full development grid, maximum changes in corresponding
positions and normals were 5.64 × 10⁻¹⁴ mm and 3.45 × 10⁻¹⁴.
Peak absolute mesh volume rate fell from 0.00345 and 0.01191 mm³
per degree (rounded up, returned rates only) to zero and
2.71 × 10⁻²⁰ respectively. The continuous rate is zero in both tests.

At zero, test the native position velocity, a random position
contraction and a separate split-normal contraction. Compare central
differences at 10⁻⁶ and 10⁻⁴ degrees on 96 programs. Each route
covers 192 pairs. Maximum discrepancies follow.

| Route | Vertex speed (mm/degree) | Position contraction | Normal contraction |
| --- | ---: | ---: | ---: |
| Fresh | 1.96 × 10⁻⁸ | 4.97 × 10⁻¹¹ | 1.58 × 10⁻¹¹ |
| Frozen | 1.96 × 10⁻⁸ | 5.99 × 10⁻¹¹ | 1.58 × 10⁻¹¹ |

The previous [simultaneous lateral and rotation controls](inclined-tips.md#moving-the-grid)
now pass 48/48 seam and 48/48 grid pairs, alongside the 48 fixed
controls. Peak velocity mismatch was below 1.05 × 10⁻⁹. Separate
[regressions](../../tests/test_blind_drill.py) rotate the whole
construction into a tilted frame and back, move only one axis,
cross 90 degrees and compare four physical cutter turns against
the rigid velocity field at every vertex plus reverse products for
positions and normals. This guards against erasing real motion.

## Cost

Median vertices for returned meshes and median capture milliseconds
for all attempts, grouped by absolute angle. Each nonzero group has
96 attempts, zero has 48. The sweep timings include concurrent jobs
with different loads. Use the isolated repeat below for comparison.

| Degrees | Seam before | Grid before | Seam after | Grid after |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 6382 / 157 | 6382 / 157 | 6382 / 203 | 6382 / 204 |
| 0.000001 | none / 103 | 6367 / 156 | 6382 / 198 | 6382 / 200 |
| 0.0001 | 7967.5 / 110 | 1357 / 73 | 6382 / 199 | 6382 / 202 |
| 0.01 | 6338 / 152 | 1357 / 73 | 6382 / 202 | 6382 / 202 |
| 1 | 5894.5 / 155 | 1357 / 73 | 6382 / 203 | 6382 / 205 |
| 19 | 6378 / 157 | 1357 / 73 | 6382 / 207 | 6382 / 202 |

For an isolated comparison, rerun the first cut in two successive
processes with one warmup sweep and three measured sweeps per
policy. At 19° the median grid capture took 72 ms before and 157 ms
after. The old 1,379-vertex mesh had lost the refined grid. Keeping
6,540 vertices costs about 2.2 times as much on that input. At zero
the grid measurement was 157 ms before and 155 ms after. The
repaired seam medians were 160–166 ms across angles. Process peak
RSS was 718,308 KiB before and 720,288 KiB after, including imports.
See [baseline](stock-rotation/oldtime.json.gz) and
[repeat](stock-rotation/time.json.gz). These small CPU samples
cover one part.

## Reserved rotations and regressions

After the [development verifier](stock-rotation/development.log.gz)
passed, draw 24 additional parts with Python 3.12 Random(903113)
and their angles with Random(903117). Both policies preserved all
48/48 pairs including the zero-angle controls, 96 captures in
total. Peak differences were below 3.56 × 10⁻¹⁴ mm for positions
and 2.56 × 10⁻¹⁴ for normals. Maximum absolute mesh volume rate
was 2.67 × 10⁻²⁰ mm³ per degree or less. All 96 STEP imports at
the new angles passed. Mesh and STEP relative volume errors
were at most 0.0147% and 3.91 × 10⁻¹³ respectively. Maximum
sampled STEP residual was below 3.20 × 10⁻¹⁰ mm. Median vertex
count was 6,444 throughout. Median zero and nonzero capture
times were 161 and 171 ms for the seam, 160 and 164 ms for
the grid. The two-size central differences above apply to
development only. Both seeds are now regression data.

All 824 existing local pairs passed, including 384 tip pairs.
Across 192 separate margin decisions the inner 96 kept their
layout. Outside the margin 47 retained it and 49 changed.
All 49 rejected stale replay of both positions and normals.
The 96 sizes, 84 alignment cases, 48 boundary pairs and
[revolved controls](stock-rotation/revolved.json.gz) passed.
The latter include 30 solids and 42 derivative comparisons.

The [Rust suite](stock-rotation/rust.log.gz) passed 1,196
tests with four ignored and an existing unreachable pattern
warning in the seam conformity test. The [Python suite](stock-rotation/suite.log.gz)
passed 592 with 13 optional joined-bore and five CUDA checks
skipped. The [focused run](stock-rotation/blind.log.gz) passed
all 49 blind-drill tests. The two earlier evidence verifiers
also passed on their archived inputs.

The fixed path requires an intact cylindrical blank and a
certified transverse cut with an interior disk. No claim here
covers general trimmed stock, clipped floors, near-parallel
intersections or preservation of a single layout across size
thresholds. Without an initial guide a newly chosen sign can
switch as the dominant component changes. Check the signature
and `same_mesh_layout` before reusing a plan.

## Combining plate finishes

The next gap is composition of previously verified operations.
In a [16-history screen](stock-rotation/plate.json.gz), drill a
20 × 15 × 10 mm plate and finish both the upper front edge and
the top rim of its through hole. Choose chamfer or fillet
independently and reverse their order. Use both sharp sides and
four vertical rounds with 1.5 mm radius. The two treatments
are well separated. The sum of [outer](drilled-chain.md) and
[inner](paired-finishes.md) volume losses gives an independent
reference. All 16 separate OCCT builds produced one valid solid
with the expected volume.

| Stock | First finish | dcad built | Direct and captured STEP | Continuous mass |
| --- | --- | ---: | ---: | ---: |
| Sharp | Outside | 4/4 | 8/8 | 0/4 |
| Sharp | Rim | 0/4 | 0/8 | unavailable |
| Rounded | Outside | 0/4 | 0/8 | unavailable |
| Rounded | Rim | 0/4 | 0/8 | unavailable |

For the four built parts both STEP routes preserve volume, centroid
and surface kinds. Mesh volume and all three nonzero mesh rates
pass 1% relative error with analytic seeding. `plate_moments`
rejects the history. For the other twelve, direct construction
and capture both fail to certify the distance to a curved
boundary. No captured exports were possible for those twelve.
This is a construction and selection issue before differentiation.
The [next protocol](../kernel-targets.md#combining-an-outside-finish-and-a-bore-rim)
keeps the same examples and adds bottom caps, edits, placement,
web limits and new cases. Do not use an edge chord to bypass the
[distance check](../../crates/vcad-kernel-fillet/src/near.rs).

## Reproduction

Run from the repository root in the activated CPU environment.
Use a separate directory per build. The [manifest](stock-rotation/manifest.json)
records the loaded extension hashes. Results were collected while
commits were being prepared, so use the hash to identify each
binary. To repeat the comparison, use the scripts at `61b7739a`
for all three builds. In separate worktrees build each revision
with the command below and copy its complete `python/dcad`
directory to a distinct package parent. Select the desired parent
with `PYTHONPATH`. The baseline is `b55fe907`,
the first attempt is `f7f865b1` and the final native change is
`085ff22a`. The Python documentation change and extra tests at
`61b7739a` do not change native code. Rebuild with
`maturin develop --release --locked --uv` and use a new Python
process after changing binaries. Confirm `dcad._dcad.__file__`
and its SHA-256 before measuring.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/round90
mkdir -p "$t"
# Use the baseline package for these commands.
for k in seam grid; do
    python scripts/probe_stock_rotation.py "$t/old$k.json" "$k"
done
# Use the first attempt here.
for k in seam grid; do
    python scripts/probe_stock_rotation.py "$t/early$k.json" "$k" --slice 0 3
done
# Use the final package for the development runs.
for k in seam grid; do
    python scripts/probe_stock_rotation.py "$t/$k.json" "$k"
    python scripts/validate_inclined_tips.py "$t/combined-$k.json" "--$k"
done
python scripts/validate_inclined_tips.py "$t/anchor.json"
python scripts/probe_tip_limits.py "$t/limits.json"
python scripts/probe_floor_sampling.py "$t/sizes.json" --fixed
python scripts/probe_shallow_alignment.py "$t/aligned.json" --fixed
for k in original steps neighbors reserved smaller lateral tips confirmation; do
    python scripts/probe_blind_sampling.py "$t/$k.json" "$k"
done
python scripts/probe_plate_finishes.py "$t/plate.json"
python scripts/check_stock_rotation.py "$t" --development
# Run these after passing the development checks.
for k in seam grid; do
    python scripts/probe_stock_rotation.py "$t/reserved-$k.json" "$k" --reserved
done
python scripts/validate_revolved_solids.py "$t/revolved.json"
python scripts/check_inclined_tips.py docs/results/inclined-tips
python scripts/check_blind_sampling.py docs/results/blind-sampling
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
# Set OLD_PACKAGE to the parent of the saved baseline dcad package.
PYTHONPATH="$OLD_PACKAGE" python scripts/time_stock_rotation.py "$t/oldtime.json"
python scripts/time_stock_rotation.py "$t/time.json"
python scripts/check_stock_rotation.py "$t"
# Verify the published evidence independently of running new benchmarks.
python scripts/check_stock_rotation.py docs/results/stock-rotation
```
