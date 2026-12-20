# Replaying short edges on a planar cap

Round 111 restores unedited position and normal replay
on all eight [previous failures](weld-corners.md#unedited-replay).
The original 448 captures and 96 additional controls now
replay at their capture parameters. The eight also recover
all 96 position edits and 32 normal edits. A new whole-mesh
check finds an independent derivative problem in 114 programs
with short cylindrical walls. These are development data.

## Choosing the right vertex

A planar cap can be divided into faces on the same plane.
A vertex on that partition can sit less than 0.001 mm from a
real trim corner. [Before the change](cap-replay/beforeTrace.log.gz)
a mesh node could keep either vertex depending on traversal
order. On replay both vertices were close enough to match.
The ambiguity check rejected even an edit of size zero.

The [frozen plan](../../crates/vcad-kernel-tessellate/src/frozen.rs)
now distinguishes two cases using short edges with reciprocal
twins and the set of incident surfaces at each endpoint.

- If a weld combines a point supported by the cap alone
  with a corner on the cap, a second plane and a cylinder,
  keep the corner. Require both points on the cap, just the
  corner on the second plane, cylinder residual below 10⁻⁸ mm
  at the corner and absolute determinant of the three unit
  normals above 10⁻⁶.
- A planar wall subdivision already absorbed by a three-plane
  corner can lie close to a separate cap point. Register the
  short link only if both surviving nodes are present, the
  absorbed subdivision has no node, the planes intersect
  transversely and the link is unique.

[On replay](cap-replay/afterTrace.log.gz), require the same
canonical vertex pair, supporting surfaces and short edge.
The retained vertex must be uniquely nearest. A competing
third candidate still blocks replay. Match and weld radii
stay at 0.001 mm. The test for a lost edge and the unrelated
close-square ambiguity test still pass. This rule relies on
stable topology and support indices.

[Eight Python regressions](cap-replay/oldReplay.log.gz) failed
before and [all pass](cap-replay/newReplay.log.gz) after.
On rows 30 and 32, one far chord endpoint was displaced by
0.000752212 mm. Both ends of the extrusion now keep the
analytical point. Four additional [near-wall controls](cap-replay/after/tips.json.gz)
had displaced tips on one cap in either winding. Worst
distance falls from 0.000590 mm to below 10⁻⁸ mm. Native
forward and reverse rates pass at 10⁻⁷ and fresh and frozen
central differences pass at 10⁻⁶. These six changes affect
the tessellation. Continuous solid values and STEP checks
are unchanged.

## Endpoint checks

Keep the [Round 110 protocol](weld-corners.md#motion-and-export).
Add [96 cases](cap-replay/adjacent.py.gz) with development
seed 111313. Cross scale factors 0.48, 0.76, 1.2 and 1.56
with rotations −32.98°, −32.998°, −33° and −33.02°,
both windings and radial clearances at 0.4, 1.1 and 1.45
times the incidence tolerance. All 96 already passed
unedited replay. Four change layout on at least one edit.

| Smooth cuts | Inputs | Native motion | Endpoint checks before → after |
| --- | ---: | ---: | ---: |
| Five earlier groups | 392 | 375 | 349 → 357 |
| Nearby rotations | 96 | 96 | 92 → 92 |
| Total | 488 | 471 | 441 → 449 |

The [checker](cap-replay/checkReplay.log.gz) requires both
cap endpoints, forward and reverse motion, three central
difference steps, continuous volume slopes, stable layout,
signature and indexing for an endpoint pass. Fourteen smooth
cuts refuse capture, three refuse motion, 11 lose frozen
matches and 11 others change layout. All 70 exact contacts
still refuse a mesh derivative while retaining continuous
volume slopes.

All 362 planar normal pullbacks pass. Of 1,448 edits,
1,432 frozen and 1,424 layout-compatible fresh normal probes
pass. The remaining 16 frozen probes refuse and 24 fresh edits
change layout. The prior 175 full solid Jacobians and 350
STEP checks pass. On the 544 current captures the direct
and retained STEP paths each pass the relative volume
target on 540, with the same four short-span misses.

## Whole-mesh motion

The [whole-mesh probe](cap-replay/full.py.gz) covers the
last two groups of 96 smooth cuts. For both parameters,
compare the entire position velocity field with central
differences at 5 × 10⁻⁷ times the scale. Use 10⁻⁶ absolute
Euclidean error per node. Test the far chord endpoint
against its analytical velocity separately.

- Frozen comparisons increase from 353 to 369 out of 384.
  All returned results agree within 1.64 × 10⁻⁸. The other
  15 refuse.
- Fresh layout is stable on 365 parameter probes. Of 192
  programs, 181 have two stable probes. Only 67 pass both
  whole-mesh comparisons. The same 114 programs miss on
  both builds. Each has one discrepant vertex on a short
  cylindrical face. Worst fresh error is 1.10.

### Moving the center of a triangle fan

The [diagnostic](cap-replay/centers.py.gz) examines all 120
programs within 0.1° of −33°. It selects a vertex at half
height with no neighboring vertices at that height. Six
larger cuts lack this pattern. In all 114 remaining programs
the point is the center of a fan of six or eight triangles.
The [small-arc tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
averages the boundary positions. Its mesh rounds the mean
to f32 before the frozen plan projects it onto the cylinder.
Reproducing those steps places the center within 10⁻⁸ mm.
The frozen plan holds the captured angle fixed. A fresh
mesh changes that angle with the boundary.

For an upright cylinder let q be the mean of the adjacent
points in the horizontal plane, c the axis location and
u = (q − c)/‖q − c‖. Write t for the positive unit tangent.
Differentiating the projected mean gives angular speed
t · (q′ − c′)/‖q − c‖ and tangential speed t · c′ plus
radius times angular speed. The inward normal's tangential
rate is minus the angular speed.

In the [center study](cap-replay/after/centers.json.gz),
the center matches the worst vertex from the whole-mesh
check in all 114 programs. At three step sizes, all 684
frozen position and normal projections agree with native
rates within 10⁻⁶. Four fresh pairs change layout. Of 680
remaining comparisons, 668 miss for position and 668 for
normal. Differentiating the projected f64 mean agrees with
its own central differences to within 1.05 × 10⁻⁸. This is
a candidate motion rule. The current native rate differs
from that candidate in all 228 parameter directions. A
fix must address both f32 rounding and the missing angular
motion, including normal and reverse derivatives.

## Cost and tests

[Paired CPU workers](cap-replay/costReplay.log.gz) ran 30
unchanged cuts and eight repaired cuts in shuffled order.
One warmup and 16 timed repetitions give 480 control pairs.
Median capture moved from 10.67 to 10.87 ms. Median paired
ratios were 1.006 for capture, 1.012 for inference, 1.011
for both velocity calls and 1.006 for replay. Peak worker
RSS including libraries was 713468 KiB before and 713184 KiB
after. On 128 repaired samples, replay took 8.13 ms median
and 12.81 ms p95. The baseline refused those replays.
These results cover this CPU and workload only.

[Rust](cap-replay/rustReplay.log.gz) passed 1,210 with
four ignored. A [separate regression](cap-replay/guardReplay.log.gz)
added during that run moves a partition point off the cap
by 10⁻⁵ mm while retaining connectivity. Replay refuses the
invalidated match for both windings. The [void check](cap-replay/voidReplay.log.gz)
passed. [Python](cap-replay/suiteReplay.log.gz) passed
752 with 18 skipped, and the [optional build](cap-replay/joinedReplay.log.gz)
passed 24 joined tests. GPU checks remain open.

## Reproduction

See the [manifest](cap-replay/manifest.json) for source
revisions, packages and binary hashes. Check the archive with
`PYTHONPATH=tests:scripts python scripts/validate_cap_replay.py docs/results/cap-replay`.
Build `d88fe68dc` in a separate worktree using the release
command below and copy its `python/dcad` including the
extension into `$t/before/dcad`. Use the following drivers
from `5334454ba`. The full Rust command on that revision
also includes the added regression. The earlier trace uses
the same instrumented matcher with `planar_corners` in place
of `vertex_pairs` and `planar_junctions` in place of
`short_edges` in the logging script.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review111
mkdir -p "$t"/{before,after}
for f in docs/results/cap-replay/*.{py,sh,rs}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra stations threshold more adjacent repairs finer new; do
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
    python "$t/motion111.py" "$t/$k" adjacent
    python "$t/full.py" "$t/$k" more
    python "$t/adjfull.py" "$t/$k" adjacent
    for f in normals step108 planes singular planar110 planar111 self adjself tips; do python "$t/$f.py" "$t/$k"; done
done
python "$t/centers.py" "$t/after"
python scripts/validate_cap_replay.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
cargo test --release --locked --test cap_replay -j 2
python "$t/cluster.py" "$t"
python "$t/neighbors.py" "$t"
python "$t/frozen.py" "$t"
bash "$t/frozen/trace.sh" "$t/frozen"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
