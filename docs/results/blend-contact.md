# Drilling next to a cylindrical blend

Round 45 repairs two silent geometry errors and four wrong
velocity fields in the [side-blend study](../kernel-targets.md#bores-meeting-cylindrical-blends).
Exact capture and export now agree on all 56 programs. Each of the
20 clear drills succeeds. The two tangencies and 34 crossings
produce explicit unsupported-intersection errors. Modeling a bore
through the blend itself remains open.

| Programs | Clear STEP | Native gradients | Signed edits | Refusals | Bad solids accepted |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Baseline](blend-contact/static-before.json), 32 | 8/8 | 16/16 | 576 | 22 | 2 |
| [Candidate](blend-contact/static.json), same 32 | 8/8 | 16/16 | 576 | 24 | 0 |
| [Reserved](blend-contact/static-reserved.json), 24 | 12/12 | 24/24 | 864 | 12 | 0 |

The gradient column counts analytical seeding and valid nominal
meshes. A separate derivative test below caught errors in the
baseline despite those nominal results. Each signed edit checks
both a fresh build and replay. No derivatives are claimed at
tangency or for a refused intersection.

## How a bad trim survived export

The stock measures 12 × W × 8 mm. Its twelve edges have radius r.
A vertical drill of radius b at (r+b+g, W/2) just clears the
cylindrical fillet for positive g. The development sweep uses
W in {10, 16} mm, r = 2.5 mm and b = 1 mm. The reserved cases
vary width, radii, gap and final rigid placement. They were drawn
after committing `315cb3ae` with seed 596213 and are now regression
data. Placement comes after both features. The Rust tests also
rotate the operands before intersection and reverse their order.

At W = 16 mm, g = −0.0001 and −0.001 mm, the [old STEP files](blend-contact/edges-before.json)
imported as valid solids with two straight lines joining cap
intersections. Both chords lie on a fillet generator at x = 2.5.
Their midpoints miss the bore by the entire penetration depth.
The respective volume errors, 5.03e−6 and 1.59e−4 mm³, show why the
1e−8 relative mass gate misses the first example. The independent
OCCT cuts use two spline trims there.

The [direct Rust probe](../../crates/vcad-kernel/examples/inspect_blend_contact.rs)
finds one shared topological edge for each span before writing
STEP, with no degradation event. The [original endpoints and
chord residuals](blend-contact/trim-before.json) match the bad
exported spans. A pair of sampled loops represents the untrimmed
intersection of these perpendicular cylinders. At radius 1 mm the
71 intervals are about 5.07° apart. The affected angle
2 acos(1−|g|/b) is only 1.62° or 5.13°. A membership test visiting
every fourth sample can miss the entire part inside the fillet.
An unsplit face can survive into the result. Checking the endpoints
alone cannot certify the curve.

The [Boolean guard](../../crates/vcad-kernel-booleans/src/rounded_bore.rs)
runs before that membership filter in exact mode, in either operand
order. For a recognized rounded-stock strip and simple cylindrical
tool it clips each straight generator to the finite tool axis range.
On that interval the squared distance to the axis is convex.
The minimum occurs at the clamped projection and the maximum at
an endpoint. If the tool radius lies in the resulting range within
a scale-dependent tolerance, the splitter cannot certify the trim.
The kernel returns `Uncertified` before building the wrong body.
An internal tool with the same projected center that reaches neither
generator still builds. See the [new direct probe](blend-contact/trim.json)
and [STEP outcomes](blend-contact/edges.json).

This test applies to the two-sampled-loop path. It does not
certify arbitrary trimmed faces or change best-effort mode.
The guard deliberately treats an unresolved tolerance interval
as unsafe. The study distinguishes the known signs of g. It has
no positive case closer than 1e−5 mm and no separate ambiguous
floating-point input. The error message does not classify tangency.

## Independent geometry and derivatives

The [validator](../../scripts/validate_blend_contact.py) integrates
the drilled volume with 64-point Gauss–Legendre quadrature on
the portion that cuts into the fillet. It accounts for the height
lost at both ends of the column. All 56 independent OCCT solids
were valid with worst relative mass error 8.15e−11 or less.
For every imported and independently constructed edge, the
validator checks 17 equally spaced fractions including both ends
on each incident support. It records each maximum. The worst
distance was 5.40e−8 mm in OCCT and 1.16e−14 mm in the 20 accepted
dcad imports. Each clear solid has six planes, 13 cylinders, eight
spheres, 25 lines, 26 circles, a cylindrical seam and 48 tangency
checks. The audit also checks bounds, center of mass, rims, axes,
radii, normals and corner positions. The sample test cannot prove
a continuous bound between samples.

On the old build, a clear rim near a blend could lie within
the incidence tolerance of the extension of the cylinder. This
extra constraint moved a fixed bore when only the fillet radius
changed. At W = 16 and g = 0.001 mm, for instance, the point
(2.501979, 8.044233, 0) had velocity (1, 22.58525, 0) instead of
zero. The [seam code](../../crates/vcad-kernel-diff/src/seam.rs)
now trusts paired half-edges on verified bore rims and excludes
unrelated drill constraints at stock vertices. This relies on
the intact stock and paired rim checks introduced for independent
drills.

We varied all three dimensions, both radii, both center coordinates
and two rotation angles. Translation stays fixed. At 24 and 48
segments use central differences of 5e−6 and 1e−6 in each parameter's
units, scaling both together to keep the larger at most g/10.
The smallest step was 2e−7. Neither original step crosses a contact
in the positive cases. Checks include fresh and frozen vertex
velocities, position and split-normal pullbacks, the adjoint
identity, mesh layout, topology signature, closure, orientation
and orientation after rounding positions to f32.

| Motion | Pairs passing 1e−6 | Worst velocity error | Worst normal pullback error |
| --- | ---: | ---: | ---: |
| [Before](blend-contact/motion-before.json) | 240/288 | 22.59 | 0.0774 |
| [After](blend-contact/motion.json) | 288/288 | 1.08e−8 | 6.00e−11 |
| [Reserved](blend-contact/motion-reserved.json) | 432/432 | 6.32e−9 | 5.65e−11 |

All 48 misses involve changes to r, b or the X center at gaps
0.001 or 0.00001 mm, both widths and resolutions. Every signed
endpoint already agreed on layout. The new maximum replay
discrepancies were 1.07e−14 mm in position and 6.03e−15 in normals.
There were zero local probe steps or full fallback parameters.
Continuous volume slopes use the analytic rounded stock less the
full drilled cylinder. The largest component error per program
is scaled by max(1, absolute reference component). At 48 segments
the median is 0.773% and worst 0.777%, with worst relative volume
error 0.138%. At 24 segments all 20 miss the 1% slope gate,
reaching 3.06%. Correct mesh derivatives still depend on resolution
for continuous accuracy.

## Web between two bores

A separate [pilot](blend-contact/web.json) tests a second drill
with a signed web g between two parallel 1 mm radius bores. The
[probe](../../scripts/probe_bore_web.py) uses the rounded volume
less two cylinders plus the disk overlap area times height. The
six positive gaps on fully rounded stock pass STEP, nominal mesh
and 96 signed edits of the radii and X centers at 48 segments.

The seven other gaps give the same pattern on plain, one-edge,
four-vertical-edge and fully rounded stock. All 28 captures
returned. The 21 independent rounded-stock OCCT cuts passed
validity and mass checks. At tangency a valid consumer status
alone does not settle whether the boundary is manifold.

| g in mm | Behavior on each of four stocks |
| --- | --- |
| 0, −0.00001, −0.0001 | Invalid STEP solid. The mesh still has the triangle count of two separate holes. |
| −0.001, −0.1 | Display mesh fails the closure or orientation check. STEP rejects an open shell after capture succeeded. |
| −0.01 | Valid import and correct mass. Trim support and derivatives still need checking. |
| −0.5 | Valid import but relative volume error up to 6.02e−7. |

This affects plain boxes too. The [parallel cylinder routine](../../crates/vcad-kernel-booleans/src/ssi.rs)
returns an empty intersection when penetration is below 0.001
times the smaller radius. That includes real overlaps. The
larger failures need an independent trace through splitting and
sewing. The [next protocol](../kernel-targets.md#web-between-parallel-through-bores)
prioritizes these silent failures over expanding blend coverage.

## Regression and timing checks

All 17 [control series](blend-contact/controls.json) match their
archived rows exactly. These include one and two clear drills
(228 STEP imports, 9,792 signed edits), undrilled selective and
all-edge chamfers and fillets (324 imports, 11,664 signed edits)
and the 18 initial blends. The manifest retains each new header
and identifies the complete row data by source path relative to
`docs/results` and SHA-256 of sorted-key JSON. The eight
[focused tests](../../tests/test_blend_contact.py) went from
eight failures to eight passes. Rust passed 1,164 tests with
four ignored. Python passed 351 with five CUDA and nvdiffrast skips.

Capture includes a 48-segment build. STEP is a separate export
to a temporary file. Each value below is the median of program
medians in ms, dropping the first of six consecutive trials per
program. The last column uses the median of paired candidate to
baseline ratios. The two former wrong acceptances change outcome
and are excluded from like-for-like costs.

| Run | Group | Capture before → after | STEP before → after | Paired capture / STEP |
| --- | --- | ---: | ---: | ---: |
| [First](blend-contact/cost.json) | 8 clear | 23.07 → 26.27 | 21.38 → 23.45 | 1.148 / 1.095 |
| First | 22 refused | 3.71 → 3.47 | 4.39 → 3.54 | 0.941 / 0.833 |
| [Repeat](blend-contact/repeat.json) | 8 clear | 24.10 → 23.57 | 21.48 → 22.14 | 0.986 / 1.029 |
| Repeat | 22 refused | 3.93 → 3.17 | 6.32 → 3.27 | 0.842 / 0.581 |
| [Reversed](blend-contact/reverse.json) | 8 clear | 22.67 → 24.55 | 21.14 → 22.23 | 1.043 / 1.046 |
| Reversed | 22 refused | 3.90 → 3.10 | 5.54 → 3.23 | 0.851 / 0.704 |

The first comparison exceeded the 10% investigation threshold for
clear capture. We repeated it back to back with the saved baseline
module, then reversed the build order. Neither repeat
reproduced a median regression over 10%. The reversed run still
had a 21% capture increase for an individual clear program. This
timing variation precludes a precise overhead estimate.
On [reserved programs](blend-contact/cost-reserved.json) the medians
were 23.96 and 22.40 ms for clear capture and export, 3.41 and
3.41 ms for refusals. These are shared CPU timings. They exclude
OCCT validation and give no comparison with other kernels.

## Reproduction

[Builds and suite counts](blend-contact/suites.json) record the
extension digests. Tests used Python 3.12.14, CadQuery 2.8.0,
Rust 1.100.1 and CPU PyTorch on an AMD EPYC 9V74. The old
extension was the Round 44 build installed at `c1a76cc0`.
The study scripts and failing tests landed in `7d24cece`,
the native changes in `315cb3ae`. The later evidence commit adds
the web pilot and auditor. Use the latter to audit the archive.

```bash
python scripts/check_blend_contact.py docs/results/blend-contact
```

Use fresh destinations for new measurements. At the evidence
commit, retain the scripts while separately building the desired
native revisions in clean worktrees. Activate the corresponding
extension for each run and check its digest in the JSON. For
baseline files add `-before` to each development filename.
The old wide sweep, focused tests, static, motion and timing
runs are expected to return nonzero. The baseline Rust probe
requires copying the example from `7d24cece`. The archived
repeats use the saved old module from the candidate checkout,
so those old runs have the new Git revision and old module hash.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
CARGO_BUILD_JOBS=3 maturin develop --release --locked --uv
d=$(mktemp -d)
q="$d/controls"
mkdir "$q"
python -m pytest -q tests/test_blend_contact.py
python scripts/probe_rounded_clearance.py "$d/short.json"
python scripts/probe_rounded_clearance.py "$d/wide.json" --wide
python scripts/probe_rounded_trim_edges.py "$d/edges.json"
cargo run --release --locked -p vcad-kernel --example inspect_blend_contact > "$d/trim.json"
for mode in static motion cost; do
  python scripts/validate_blend_contact.py "$d/$mode.json" --mode "$mode"
  python scripts/validate_blend_contact.py "$d/$mode-reserved.json" --mode "$mode" --reserved
done
python scripts/probe_bore_web.py "$d/web.json"
for mode in static motion; do
  for pair in "box_fillets round" "all_chamfers all" "selective_chamfers selective" "selective_fillets fillet"; do
    set -- $pair
    python "scripts/validate_$1.py" "$q/$2-$mode.json" --mode "$mode"
  done
  for kind in single double; do
    flags=()
    if [ "$kind" = double ]; then flags=(--double); fi
    python scripts/validate_drilled_rounds.py "$q/$kind-$mode.json" --mode "$mode" "${flags[@]}"
    python scripts/validate_drilled_rounds.py "$q/$kind-reserved-$mode.json" --mode "$mode" "${flags[@]}" --reserved
  done
done
python scripts/probe_box_blends.py "$q/blends.json"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

For repeat timings use `--mode cost` with fresh filenames,
baseline followed by candidate for `repeat`, candidate followed
by baseline for `reverse`. To compare fresh control rows
and settings with the archive, run the following from the evidence checkout.

```bash
python scripts/check_blend_contact.py docs/results/blend-contact --rerun-controls "$q"
```

CUDA, renderer integration, peak memory, optimization recovery
and commercial kernel comparisons remain unverified in this round.
