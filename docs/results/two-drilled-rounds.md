# Two through-holes in rounded stock

Round 44 tests two independent, sequential differences through the
same planar caps, followed by placement. The [protocol](../kernel-targets.md#two-bores-after-rounding)
covers one vertical fillet, four vertical fillets and all twelve
edges. All 66 clear cuts passed at 48 segments, including the
30 programs reserved until after the first candidate commit.
The [near-contact sweep](#contact-with-a-side-blend) also found
a pre-existing error where a small part of a bore enters a fillet.
A STEP validity check and even the volume gate can miss this error.

## What changed

The [three-part pilot](two-drilled-rounds/pilot-before.json)
reproduced all 31 layout changes and four position discrepancies
from [Round 43](drilled-rounds.md#second-through-hole). The new
[development data](two-drilled-rounds/static-before.json) exposed
two further problems. Four programs with 2.5 mm whole-box fillets
stopped at an uncertified sphere and cylinder intersection.
Four with 0.25 mm whole-box fillets missed the continuous slope
gate. The [earlier motion results](two-drilled-rounds/motion-before.json)
include 420 layout changes and 32 position errors in 3,072 attempted
signed edits, with 20 edits in both groups. The 384 remaining
edits were unavailable because eight captures failed. Another
12 central pairs passed endpoint checks and missed the derivative
threshold. The largest position error was 1.10e−7 mm and the
worst derivative discrepancy was 0.02163, rounded up.

- **Surviving faces.** In `c983978d` the [classification after a cut](../../crates/vcad-kernel-booleans/src/rounded_bore.rs)
  checks unchanged stock support frames, outer rings and all
  previous tool frames. Each independent inner cylinder must
  account for one loop on each of two common, opposite planes.
  All ring samples must lie on their cylinder and cap with
  reciprocal incidence to the correct tool. The original supports
  retain material spin and midpoint velocity. Tools remain
  independent, including in seeding synthesis. The angular and
  large-radius tests passed, while all four layout tests still
  failed. This classification does not certify an arbitrary
  pattern of cuts.
- **Moving caps.** In `a8d9583f` the [two-loop triangulator](../../crates/vcad-kernel-tessellate/src/convex_ring.rs)
  finds the two external supporting lines between convex holes.
  Starting along the line between mean points, it updates both
  support vertices until their connecting direction selects the
  same pair, for at most 16 iterations. Merge exposed arcs and
  bridges into a ring for the outer sweep. Advance the two
  facing arcs by fractional index to fill the gap. Near a parallel
  tie, prefer the edge on the outer envelope within 1e−4 radians.
  Only ordering uses this convention. No vertex is displaced or
  inserted. Strictly positive signed triangle areas are required.
  Invalid turns, nonconvergence or a failed winding check keep
  the previous path. The construction takes linear storage and,
  with bounded bridge iterations, linear time. A change of support
  away from the tested neighborhood can still change indices.
- **Clearance.** A full sphere may intersect the drill while its
  trimmed corner is clear. The first version tested only the
  corner octant. After the boundary experiment below, `d06b3e95`
  requires [clearance from all four sides](../../crates/vcad-kernel-booleans/src/bbox.rs)
  before skipping an uncertified pair in exact mode. Two planes
  must be normal to the drill and four parallel. The center of
  the corner sphere defines the inside of each support plane.
  The cylinder must stay inward by more than the fillet radius,
  allowing for the bore radius, numerical margin and axial drift
  across the sphere. A true corner point lies within the fillet
  radius of two incident side walls. This proves separation with
  the drill, leaving ambiguous cases on the existing path.

## Geometry and differentiation

Use [the 36 development parts](two-drilled-rounds/static.json) and
[the 30 reserved parts](two-drilled-rounds/static-reserved.json).
The development set repeats two poses of 12 × 10 × 8 mm stock at
r = 0.25, 1.25 and 2.5 mm. The first bore is centered at (4, 5)
with radius 1 mm. The second is either equal at (8, 5) or 0.8 mm
at (7.75, 5.5). Both tools have 48 input segments, overrun both
caps by 1 mm and cut along local Z. The second export increases
only the second radius by 0.01 mm.

| Check | Baseline development | Repaired development | Reserved |
|---|---:|---:|---:|
| Native STEP in OCCT | 64/72 | 72/72 | 60/60 |
| Independent OCCT fillet and cuts | 72/72 | 72/72 | 60/60 |
| Analytical mesh gradients | 64/72 | 72/72 | 60/60 |
| Within 1% at 24 | 24/36 | 24/36 | 20/30 |
| Within 1% at 48 | 28/36 | 36/36 | 30/30 |
| Captures passing all edits | 24/72 | 72/72 | 60/60 |
| Passing two-sided probes | 1,234/1,728 | 1,728/1,728 | 1,440/1,440 |
| Median largest scaled slope error at 48, measured parts | 0.464% | 0.342% | 0.432% |
| Worst fillet slope error at 48, measured parts | 1.0295% | 0.7760% | 0.7696% |

Subtract each cylindrical volume πb²z and its first moment at
(u, v, z/2) before transforming the centroid. For both the
independent CadQuery builds and native reimports require one
valid solid with the original contacts and exact support counts,
including four complete rims. Match each radius to the nearest
expected rim center. Worst relative volume error was below 2e−14.
Placement, local bounds, stock vertices, centers, radii and arc
lengths agreed within 3e−14 mm. Tangency and axis discrepancies
were below 3e−14. No constraint is imposed on seam azimuth.

Mesh volume must agree within 1%. Each slope error is divided
by max(1, |reference|). In the fine results, worst volume error
was 0.132%, dimension errors at most 0.055% and bore radius
errors at most 0.253%. At 24 segments all 22 whole-box rounds
missed the 1% gate with worst fillet error 3.056%. Coarse
accuracy remains open.

The [development](two-drilled-rounds/motion.json) and
[reserved](two-drilled-rounds/motion-reserved.json) captures
use native dcad in float64 with zero local probes and zero full
fallback. Test the three sides, fillet radius, both bore radii
and centers, pitch and yaw at ±5e−6 and ±1e−6 mm or degrees
with fixed translation. Check fresh versus frozen positions and
normals, signatures, index layout, oriented closure and positive
orientation after float32 coordinate rounding. Compare forward
velocities and separate reverse position and split-normal losses
against both central differences. Use the same fixed random
weights and tolerances as the one-hole study.

| Maximum error over 3,168 pairs, rounded up | Fresh | Frozen |
|---|---:|---:|
| Forward velocity | 8.78e−9 | 7.93e−9 |
| Reverse positions | 3.72e−10 | 1.77e−10 |
| Reverse normals | 1.49e−10 | 9.59e−11 |

Maximum position adjoint error was below 7e−17. Over 6,336 signed
edits, fresh and frozen positions agreed within 2.14e−14 mm
and normals within 2.73e−14. Seed 372911 is now regression data.
The complete result rows for the pilot, static and motion runs
matched after tightening the clearance test. The [suite record](two-drilled-rounds/suites.json)
retains hashes of the first candidate rows to verify this equality.
No additional independent sample is claimed.

## Contact with a side blend

For a 1 mm radius bore centered at (3.5+g, W/2) mm in a
12 × W × 8 mm fully rounded box with r = 2.5 mm, g is the
gap to the boundary of the planar cap. The
[clearance probe](../../scripts/probe_rounded_clearance.py)
uses 16 offsets from +0.5 to −1 mm. For penetration d = −g > 0
the height loss at each end of a drilled column a distance u
from its leftmost point, 0 ≤ u ≤ d, is
(r − √(r² − (d−u)²)). Multiply by the width 2√(2bu−u²),
integrate and double for the two ends. Add that volume back
to the full-height bore subtraction. Use u = dt² and 64-point
Gauss–Legendre quadrature. OCCT builds agree within 7e−8 mm³
at both widths.

For W = 10 mm the [old build](two-drilled-rounds/clearance-before.json)
refused all 16. The [initial candidate](two-drilled-rounds/clearance-candidate.json)
restored all four positive gaps including 1e−5 mm, but accepted
two tiny overlaps. Its volume discrepancy at g = −0.001 mm was
0.000159 mm³. The [revised kernel](two-drilled-rounds/clearance.json)
restores all four clear cuts and refuses the contact and 11
overlaps on both capture and export. Those refusals count as
missing modeling coverage.

For W = 16 mm the [baseline](two-drilled-rounds/wide-before.json)
and [revised kernel](two-drilled-rounds/wide.json) give identical
records. Both import two incorrect cuts as valid single solids.
The drill is farther from the corners and the new sphere test
cannot guard the cylindrical intersection itself.

| Penetration | Native volume error, mm³ | Native trim midpoint error, mm | OCCT volume error, mm³ |
|---|---:|---:|---:|
| 0.0001 mm | 5.03e−6 | 0.0001 | 1.14e−12 |
| 0.001 mm | 1.59e−4 | 0.001 | 2.73e−12 |

The [incident curves](two-drilled-rounds/wide-edges.json) identify
the discrepancy. Each shared bore-to-fillet edge is a straight
line at x = 2.5 mm. OCCT constructs two B-splines whose midpoints
are on both cylinders within 1e−14 mm. Even the smaller penetration,
which passes the volume gate, violates geometric fidelity.
The [next protocol](../kernel-targets.md#bores-meeting-cylindrical-blends)
requires checking both supports over each trim and refusing
uncertifiable results. This study does not establish reliable
modeling or derivatives across contact.

## Cost

Release builds on a four-vCPU AMD EPYC 9V74 with Rust 1.100.1,
Python 3.12.14, PyTorch 2.16.0 CPU and CadQuery 2.8.0. Set Rayon
to two threads and OpenMP and OpenBLAS to one. Take six trials
per development case at 48 segments, dropping the first, then
use the median of five. Build and plan are components of capture.
Replay evaluates positions and normals after a 1e−6 mm fillet
radius decrease. Reverse uses fixed random weights for both.
Compare [before](two-drilled-rounds/cost-before.json) and
[after](two-drilled-rounds/cost.json), then repeat with the
[saved baseline](two-drilled-rounds/repeat-before.json) and
[revised kernel](two-drilled-rounds/repeat.json).

Medians in ms over the 32 parts that built on both versions follow.
Median vertex count increased from 622 to 626, triangle count
from 1,248 to 1,256. The four new captures had no baseline
timings and took median 44.16 and 49.64 ms in the two runs.

| Measure | Previous | Repaired | Previous repeat | Repaired repeat |
|---|---:|---:|---:|---:|
| Build | 19.348 | 19.053 | 19.786 | 19.112 |
| Plan | 2.377 | 1.898 | 2.422 | 1.883 |
| Capture | 22.306 | 20.941 | 22.350 | 21.178 |
| Replay | 41.556 | 38.760 | 40.074 | 38.339 |
| Reverse | 1.732 | 1.682 | 1.699 | 1.698 |

Taking ratios within each matched pair before computing the
median gives 0.949 and 0.952 for capture. Plan time fell in both
runs. Reverse ratios were 0.991 and 1.021. The largest reverse
increases moved from program 15 (+12.8%) to program 4 (+34.0%).
No measure on the same part slowed by over 10% in both runs.
These measurements cover warm CPU calls on this workload.
Cold build cost, peak memory and general performance parity
remain unverified.

## Regression checks

All 15 [regression files](two-drilled-rounds/controls) matched
the Round 43 result rows exactly. The runs include the
one-hole development study (36 STEP imports and 1,296 signed
edits), the selective and all-edge chamfer and fillet studies
(324 imports and 11,664 signed edits), the 18 initial blends,
single-hole pilots, 24 bore arrays and ten refusal cases. The
[focused tests](../../tests/test_two_drilled_rounds.py) exercise
both resolutions, rotation, a formerly uncertified clear drill
and four refusals at and beyond contact. The Rust release suite
passed 1,162 tests with four ignored. Python passed 343 with five
CUDA and nvdiffrast skips. No GPU or renderer result is claimed.
This study covers fixed correspondence in a regular neighborhood.
It leaves more than two bores, tilted cuts, topology transitions
and high-order derivatives through these cuts unverified.

## Reproduction

Run `python scripts/check_two_drilled_rounds.py docs/results/two-drilled-rounds`
to audit the archive, including all unavailable captures, failed
trims and timing denominators. The same rows are stored once
when they match across revisions. The candidate fingerprints
hash Python's sorted-key JSON serialization of each full row
list, including failures. The JSON revision reports the
current checkout, even when loading a saved extension.
Use the extension hashes in [suites.json](two-drilled-rounds/suites.json)
for binary provenance. The kernel revisions are `891fd86c`,
`a8d9583f` and `d06b3e95` respectively. Use this checkpoint's
scripts with a clean output folder and the CPU environment.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=$(mktemp -d)
q="$d/controls"
first="$d/candidate"
mkdir -p "$q" "$first" "$d/saved" "$d/initial"
for version in 891fd86c a8d9583f; do
  git worktree add --detach "$d/$version" "$version"
  (cd "$d/$version" && maturin develop --release --locked --uv)
done
cp -R "$d/891fd86c/python/dcad" "$d/saved/"
cp -R "$d/a8d9583f/python/dcad" "$d/initial/"
maturin develop --release --locked --uv

(
  export PYTHONPATH="$d/saved"
  for mode in static motion cost; do
    python scripts/validate_drilled_rounds.py "$d/$mode-before.json" --double --mode "$mode" || test $? = 1
  done
  python scripts/probe_double_drilled_rounds.py "$d/pilot-before.json" || test $? = 1
  python scripts/probe_rounded_clearance.py "$d/clearance-before.json" || test $? = 1
  python scripts/probe_rounded_clearance.py "$d/wide-before.json" --wide || test $? = 1
)
(
  export PYTHONPATH="$d/initial"
  python scripts/probe_rounded_clearance.py "$d/clearance-candidate.json" || test $? = 1
  python scripts/probe_double_drilled_rounds.py "$first/pilot.json"
  for mode in static motion; do
    python scripts/validate_drilled_rounds.py "$first/$mode.json" --double --mode "$mode"
    python scripts/validate_drilled_rounds.py "$first/$mode-reserved.json" --double --mode "$mode" --reserved
  done
)
python scripts/probe_rounded_clearance.py "$d/clearance.json"
python scripts/probe_rounded_clearance.py "$d/wide.json" --wide || test $? = 1
python scripts/probe_rounded_trim_edges.py "$d/wide-edges.json"
python scripts/probe_double_drilled_rounds.py "$d/pilot.json"
for mode in static motion; do
  python scripts/validate_drilled_rounds.py "$d/$mode.json" --double --mode "$mode"
  python scripts/validate_drilled_rounds.py "$d/$mode-reserved.json" --double --mode "$mode" --reserved
  python scripts/validate_drilled_rounds.py "$q/single-$mode.json" --mode "$mode"
  for pair in "box_fillets round" "all_chamfers all" "selective_chamfers selective" "selective_fillets fillet"; do
    set -- $pair
    python "scripts/validate_$1.py" "$q/$2-$mode.json" --mode "$mode"
  done
done
python scripts/validate_bore_arrays.py "$q/arrays.json" --mode static
python scripts/validate_bore_arrays.py "$q/refusals.json" --mode controls
python scripts/probe_drilled_fillets.py "$q/drilled.json"
python scripts/probe_drilled_motion.py "$q/motion.json"
python scripts/probe_box_blends.py "$q/blends.json"
python scripts/validate_drilled_rounds.py "$d/cost.json" --double --mode cost
PYTHONPATH="$d/saved" python scripts/validate_drilled_rounds.py "$d/repeat-before.json" --double --mode cost || test $? = 1
python scripts/validate_drilled_rounds.py "$d/repeat.json" --double --mode cost
python scripts/check_two_drilled_rounds.py "$d" --candidate "$first"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The original runs also used `python -m pytest -q tests/test_two_drilled_rounds.py`
on the baseline, the frame-only build, the first candidate and the
final build. The four side-contact cases were added after the first
candidate exposed the two incorrect overlaps. Exit one is expected
on the original negative screens, including the final wide-stock test.
