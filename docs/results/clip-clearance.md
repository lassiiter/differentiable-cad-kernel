# Fine edits near an intersection endpoint

Round 134 resolves all 26 open meshes in the [280 fine edits](arc-contact.md#smaller-edits),
including six that returned gradients. All 280 now have both
mesh volume slopes within target. Checked STEP succeeds on 256.
The other 24 have a real clipped edge shorter than the default
Open CASCADE reader can reliably transfer. dcad reports the
edge length and refuses those exports. These are development
results on circular sketch prisms through rectangular stock.

| Original grid | Before | Verified |
| --- | ---: | ---: |
| Closed, oriented mesh | 254/280 | 280/280 |
| Gradient on an open mesh | 6/280 | 0/280 |
| Closed with both slopes passing | 202/280 | 280/280 |
| STEP volume within 10⁻⁶ relative | 192/280 | 256/280 |
| Rejected replay across contact | 280/280 | 280/280 |

The [original data](clip-clearance/before/micro.json.gz) match
Round 133 by row. The [new results](clip-clearance/verified/micro.json.gz)
use the same 14 placements, both parameters and both signs of
2 × 10⁻⁶, 9 × 10⁻⁷, 2 × 10⁻⁷, 2 × 10⁻⁸ and 2 × 10⁻⁹ mm.
The [expanded set](clip-clearance/verified/stations134.json.gz)
adds reflections and operand swaps for 1,120 total. The
intersection is unchanged by swapping the tool and stock.

| Profile in expanded set | Closed and both slopes passing | STEP passes on both paths | Short edge refusal |
| --- | ---: | ---: | ---: |
| Fully inside | 320/320 | 320/320 | 0 |
| Wall cuts closing line | 560/560 | 512/560 | 48 |
| Full circular segment removed | 240/240 | 192/240 | 48 |

## Why boundaries failed

The [Boolean builder](../../crates/vcad-kernel-booleans/src/arc_opening.rs)
previously sent many placements to general sewing when a sketch
endpoint came within 10⁻⁶ mm of the stock wall. A small radial
gap can coexist with well separated stations along a circle.
The paired construction now determines the sign of the gap
with an allowance of 10⁻⁹ mm plus 64 times machine epsilon
times the sum of center norm, radius and wall distance.
It checks the surviving wall width separately. The existing
roundoff test for true endpoint contact runs first. An uncertain
sign in the tested single-endpoint cases returns an uncertified
intersection error. The [exact mode guard](../../crates/vcad-kernel-booleans/src/api.rs)
also checks for a mesh defect together with unpaired boundary
uses on sketch intersections, for either operand order.

In the [first trial](clip-clearance/after/micro.json.gz) four
meshes still failed. Matching vertices within 10⁻⁸ mm erased
short but real intervals. The [frozen mesh](../../crates/vcad-kernel-tessellate/src/frozen.rs)
now uses 10⁻¹⁰ mm when the stock clipping wall is known. The
paired cap and upright share double precision stations. Other
tessellations retain their existing tolerances.

A [separate screen](clip-clearance/verified/sub.json.gz) includes
560 smaller perturbations at 1.01, 0.8, 0.4, 0.2 and 0.05 times
10⁻⁹ mm in both operand orders. Of these, 464 stop before
capture because the side of the wall is uncertain. The other
96 produce closed meshes with both slopes passing. Direct STEP
succeeds on 72 and refuses 24 short edges. These refusal counts
remain limitations.

## Geometry and derivative checks

Use the [contact reference](arc-contact.md#one-sided-motion)
and the [segment and chord driver](clip-clearance/stations134.py.gz).
For a clipped diameter the area loss is
`(r² (β − α) − d w) / 2`. Here `α` is the sketch endpoint
angle, `d` the wall distance, `β = acos(d/r)` and
`w = sqrt(r² − d²) − d tan α` the retained wall width.
A full segment removes `r² β − d sqrt(r² − d²)`. Integrate
the corresponding first moments and extrude through the stock.
For retained area `A` and height `h` use `h (2A − dw) / r` and
`−hw` as the continuous volume rates, using the full width for
segment removal and zero width for an enclosed profile.

The 48-segment requests use float64. Check directed edge pairing,
positive volume and agreement of triangle orientation with every
split normal. Match distinct cap stations on both ends, including
the sketch junction. Differentiate the sketch, circle and line
intersections analytically. Compare native forward velocities and
a weighted reverse pass against those rates. Scale each error by
`max(1, |reference|)`. All 1,120 use analytical seeding without
local probes or whole-program fallback. The exact event itself
retains the [mesh derivative refusal](arc-contact.md#one-sided-motion).

| Maximum error on expanded grid | Value |
| --- | ---: |
| Position in mm | 4.45 × 10⁻¹⁵ |
| Scaled forward velocity | 2.68 × 10⁻¹² |
| Scaled position pullback | 2.68 × 10⁻¹² |
| Same-state position or normal replay | 3.56 × 10⁻¹⁵ |
| Mesh volume slope for radius, relative | 0.152% |
| Nonzero center slope, relative | 2.13 × 10⁻⁶ |
| Zero center slope, absolute in mm² | 4.27 × 10⁻¹⁴ |

The [first central differences](clip-clearance/verified/motion134.json.gz)
vary both parameters at each of the original 280 edited states.
The first probe uses the smaller of 20% of edit magnitude and
1% of absolute penetration with a floor of 2 × 10⁻¹⁰ mm on the
second term. Of 560 directions, 56 cross a sampling boundary
and eight exceed 10⁻⁴ scaled error at grazing contact. The
[smaller probes](clip-clearance/verified/bounded134.json.gz)
use 10%, 0.1% and 2 × 10⁻¹¹ mm respectively. All 512 comparable
pairs pass. The other 48 explicitly request recapture.

The [adaptive rerun](clip-clearance/verified/adaptive134.json.gz)
reduces the step tenfold only on that sampling diagnostic, with
up to four retries. All 48 needed just one retry. All 560 pairs
keep the same layout at accepted steps between 2 × 10⁻¹¹ and
2 × 10⁻⁷ mm. Both fresh and frozen station rates pass with a
maximum scaled discrepancy below 7.23 × 10⁻⁵. This is a validation
procedure. The kernel still reports the original sampling changes.
An [early detached capture](clip-clearance/motion.log.gz)
used a probe-based seeding path and hit a topology change.
Use a gradient-enabled capture for the analytical path.

## STEP transfer

The first trial returned 24 files that CadQuery 2.8.0 with
cadquery-ocp 7.9.3.1.1 classified as valid shapes containing
**zero solids**. [Changing file uncertainty](clip-clearance/after/precision134.json.gz)
to 10⁻¹⁰ or 10⁻¹² mm recovered none. The [checked writer](../../crates/vcad-kernel-step/src/writer.rs)
now refuses a marked clip wall or circular rail whose endpoints
are separated by at most 10⁻⁷ mm. The underlying unchecked Rust
writer remains available. This threshold is a compatibility
decision based on the tested reader.

A second issue survived the volume checks. In 176 of the 192
exportable full-segment removals the [intermediate build](clip-clearance/fine/stations134.json.gz)
gave four circular edges instead of six. Short intervals passed
a straight-line fit. The [writer](../../crates/vcad-kernel-step/src/writer/sketch.rs)
recovers a complete marked rail only when the cap plane and
cylindrical support agree on every interval with a consistent
turn. It also distinguishes the direction of a short single
interval from the larger tolerance for fitting points.

All 1,024 successful direct and retained exports agree byte for
byte. Every reimport is a valid single solid with the expected
plane and cylinder counts, line and circle counts, edge lengths
and three incident ends per vertex. Maximum relative volume
error is below 3.11 × 10⁻¹⁵, centroid error below 8.51 × 10⁻¹³ mm
and endpoint and interval errors below 1.12 × 10⁻¹⁴ mm.

The [reader boundary study](clip-clearance/verified/threshold134.json.gz)
targets edge lengths at 80%, 99%, 101%, 120% and 200% of the
threshold with three angles, both clipping configurations, mirrors
and both windings. All 72 above the threshold transfer. The 48
below it return explicit export errors. [Rebuilding](clip-clearance/verified/scale134.json.gz)
the 96 refused expanded profiles at 1,000 times their dimensions
recovers all 96 in both paths with maximum centroid error below
8.49 × 10⁻¹⁰ mm. These are different physical dimensions. Transfer
at the original size remains open.

## Larger edits

An early guard rejected every unpaired half-edge on an exact
sketch intersection. That [rejected 24](clip-clearance/final/cross134.json.gz)
of 156 large translations even though the [baseline](clip-clearance/before/cross134.json.gz)
had 156 closed meshes and 144 accurate STEP volumes. The
verified construction also handles profiles farther inside the
stock using the closest lateral plane. [All 156](clip-clearance/verified/cross134.json.gz)
close, pass both slope gates and reject reuse of the earlier
clipped plan. All volumes now pass with relative errors below
2.34 × 10⁻¹⁵.

## Cost and regressions

Two processes alternate order with seed 134790, one warmup and
four timed repetitions per case. Keep the 184 paired placements
where the baseline mesh closed, its volume passed, backward
returned and both builds completed export. Some baseline gradients
were inaccurate. The 736 paired timings per operation overlap
other CPU work. Peak worker RSS was 723,144 KiB before and
718,716 KiB after.

| Milliseconds | Median before → after | p95 before → after |
| --- | ---: | ---: |
| Capture | 0.820 → 0.741 | 10.909 → 1.111 |
| Mesh and normals | 0.943 → 0.841 | 15.833 → 4.853 |
| Volume backward | 0.913 → 0.855 | 5.642 → 6.222 |
| Direct STEP | 0.689 → 0.639 | 11.452 → 1.128 |
| Retained STEP | 0.325 → 0.314 | 0.447 → 0.456 |

Twenty-four earlier profile studies and 56 stock files match by
row, including 654 cuts and 188 moment Jacobians. On the 336
one-sided edits, only STEP results and their derived secants
change on 72 segment clips. The maximum absolute discrepancy
from the reference secant decreases from 6.74 × 10⁻⁵ to
4.57 × 10⁻⁸ mm². Python passed 1,071 tests with 18 skipped.
The optional extension passed 81 tests. Rust passed 1,230 with
four ignored. GPU checks and broader external comparisons
remain open.

## Continuous moments

The [screen](clip-clearance/verified/integrals134.json.gz) records
the original parameters, analytic target and unsupported
`plate_moments` call for 168 exact contacts and 1,120 neighboring
intersections. The [existing through-cut integration](../../crates/dcad-core/src/seed/plate/trimmed.rs)
requires a difference node. The native volume and first-moment
Jacobian for intersections remains open. Keep pointwise motion
and integral derivatives separate at exact contact.

## Reproduction

The [manifest](clip-clearance/manifest.json) identifies native
extensions and hashes. Some jobs used saved packages or ran before
commit. The binary hash identifies the actual implementation.

| Folder | Revision | Contents |
| --- | --- | --- |
| `before` | `1c1190dc4` | Baseline |
| `after` | `1c1190dc4` with [trial patch](clip-clearance/trial.patch.gz) | First clearance and guard trial |
| `fine` | `0525e7919` | Tighter vertex matching and checked export |
| `final` | `8ac3e0ac8` | Short circle reconstruction |
| `verified` | `a45e9c054` | Released implementation including enclosed profiles |

Replay the [complete validation](clip-clearance/validated.log.gz)
with `PYTHONPATH=tests python scripts/validate_clip_clearance.py docs/results/clip-clearance`.
To regenerate the data, use separate activated worktrees for
the five builds. Apply the decompressed patch to a clean copy
of the baseline for `after`. Run
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`
in each worktree. Copy the complete `python/dcad` package including
its extension to the corresponding folder below. Run the drivers
on the checkout containing this report.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review134
mkdir -p "$t"/{before,after,fine,final,verified,prior,removed,retained,verified-controls/after}
for group in thin-stock local-mesh junction-crossings retained-junctions step-notches intersection-volumes chord-intersections arc-contact clip-clearance; do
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
# Copy the five packages into their corresponding subfolders.
for k in before after fine final verified; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python "$t/micro.py" "$t/$k/micro.json"
    if [ "$k" != before ]; then python "$t/sub.py" "$t/$k/sub.json"; fi
    case "$k" in
        before|final|verified) python "$t/cross134.py" "$t/$k/cross134.json" ;;
        after) python "$t/precision134.py" "$t/$k/precision134.json" ;;
    esac
    case "$k" in
        fine|final|verified) python "$t/stations134.py" "$t/$k/stations134.json" ;;
    esac
done
for f in limits contact sides station133 chord uncoupled sections motion132 boundary132 intervals132;do python "$t/$f.py" "$t/verified/$f.json";done
for f in threshold134 scale134 motion134 bounded134 adaptive134 integrals134; do
    python "$t/$f.py" "$t/verified/$f.json"
done
python scripts/validate_clip_clearance.py "$t" --focus
for f in double offsets imports audit;do python "$t/$f.py" "$t/verified/$f.json";done
for f in frames motion;do python "$t/removed/$f.py" "$t/verified/$f.json";done
for f in near randomized;do python "$t/removed/$f.py" "$t/verified";done
for f in retained randomized export;do python "$t/retained/$f.py" "$t/verified";done
for f in screen refine stations segments; do dest=$f;case "$f" in screen)dest=study;;refine)dest=refined;;esac;python "$t/$f.py" "$t/verified/$dest.json";done
for group in crossings layout moments checks; do python "$t/prior/collect.py" "$t/verified-controls/after" "$group"; done
for name in partition many axis_partition tangent near; do python "$t/prior/$name.py" "$t/verified-controls/after"; done
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/verifiedWheels"
python -m zipfile -e "$t"/verifiedWheels/*.whl "$t/verifiedOptional"
sha256sum "$t/verifiedOptional"/dcad/*.so
PYTHONPATH="$t/verifiedOptional" python -c 'from dcad import _dcad;print(_dcad.__file__)'
PYTHONPATH="$t/verifiedOptional" python -m pytest -q -rs tests/test_joined_*.py tests/test_clip_clearance.py
python "$t/timing134.py" "$t"
PYTHONPATH=tests python scripts/validate_clip_clearance.py "$t"
```

The initial 44 regressions failed 40 times on the old binary.
That run originally used the existing `test_arc_clearance.py`
filename. I restored the previous file, moved the new tests to
`test_clip_clearance.py` and repeated the baseline. The first
suite overlapped the rename. Intermediate suite and optional
build logs retain the 16 short-arc failures and two large-edit
failures as the tests expanded. An early Rust compilation
overlapped insertion of the writer helper. Use the complete
[Python](clip-clearance/verifySuite.log.gz),
[optional](clip-clearance/verifyJoined.log.gz) and
[Rust](clip-clearance/verifyRust.log.gz) runs for release counts.
To reproduce the detached diagnostic, run `detached134.py` on
the verified package with a sibling `stations134.json` as input.
It stops on a topology change during probe-based seeding.
