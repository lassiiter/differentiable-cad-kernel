# Finishing a drilled plate in either order

Round 91 follows the [mixed plate protocol](../kernel-targets.md#combining-an-outside-finish-and-a-bore-rim)
from `9d55b9da`. One chamfer or fillet treats a full bore opening.
A second treats the outside of the same cap. On sharp stock that means
one straight edge. On stock with rounded vertical corners the treatment
continues around all eight tangent sections. The sizes stay editable
independently. This study uses a single through hole on a flat plate.

## What changed

[Before](plate-finishes/base.json.gz), 12 of 16 histories refused the
second pick. The remaining four exported the right shape but lost
continuous mass information. OCCT built all 16. Three separate issues
affected the result.

* **Which edge is closest?** The selector now measures the two actual
  circular rails on an existing bore transition, even when looking
  for a planar edge. For an outside chain it uses the bounded quarter
  arc, including the endpoints. Straight generators can also beat the
  requested edge. An ambiguous pick still fails.
* **Which feature changed?** Replacing an inner loop preserves the
  outside treatment and vice versa. The index of the newly appended
  support distinguishes the last edit during seeding. The plate
  integral sees both independent material losses.
* **Which samples move?** The first candidate restored both operations,
  but 128 of 384 derivative pairs failed. Fixing stock rotation left
  [32 failures](plate-finishes/motion2.json.gz) in sharp plates with
  rounded rims. Spinning a cylindrical cutter through 17° isolated a
  seam that moved differently from the remaining grid. Finished through
  bores now use equal angles in the cutter frame on both complete rings,
  keeping the seam, counts and shared edge identities. This changes
  sample positions for off-grid seams. The analytic circles are unchanged.
  The [spin check](plate-finishes/spin3.log.gz) agrees with fresh and
  replayed vertex speeds within 2.5 × 10⁻¹⁰ mm per degree. Additional
  tests cover split normals and rigid yaw. See the
  [Python tests](../../tests/test_plate_finishes.py) and
  [Rust controls](../../crates/vcad-kernel/tests/bore_rims.rs).

## Shape and derivative checks

The development plate measures 20 × 15 × 10 mm. The bore has radius
2 mm at (8,7), the outside setback is 0.5 mm and the lip setback is
0.375 mm. Vertical rounds use 1.5 mm. Cross both caps, both orders
and both kinds of finish independently on each stock. For each history,
rebuild the original and six ±2% edits, changing one dimension at a
time. The [verifier](../../scripts/check_plate_finishes.py) compares
the two orders for 112 matching edits. Continuous volume, first moments,
volume rates, mesh slopes, surface kinds and exported centroids agree
within the stated gates.

The reference cuts an independent OCCT box and applies both treatments.
Check direct STEP and STEP from the retained handle separately. Import
each, require one valid solid and compare face types, sorted surface
areas, all three circular profiles, the two outer rails, volume and
centroid. For the volume check subtract πc²(2ra + bc) from the existing
[exterior formula](../../scripts/probe_drilled_edges.py), with bore
radius r and lip setback c. For a chamfer (a,b) = (½,⅓). For a fillet
(a,b) = (1−π/4, 5/3−π/2). Differentiate both losses independently.
The 48-segment mesh has its own signed-volume and slope gates.

Use central differences at 10⁻⁵ and 5 × 10⁻⁶ for bore radius, outside
size, lip size, yaw in degrees, X shift and a mixed direction. Compare
vertex velocities and separate position and split-normal contractions
against fresh builds and frozen replay. Require matching signatures,
mesh layout and triangles locally. Check the volume and first-moment
contraction against native and OCCT endpoints. All these runs use
float64 with analytic seeding and no local probes or full fallback.

| Mixed cases | Development | Reserved |
| --- | ---: | ---: |
| Histories | 32/32 | 16/16 |
| Builds | 224/224 | 112/112 |
| Valid STEP reimports | 448/448 | 224/224 |
| Directional pairs | 384/384 | 192/192 |
| Maximum STEP relative volume error | 2.23 × 10⁻¹⁶ | 8.89 × 10⁻¹⁶ |
| Maximum STEP centroid error, mm | 9.32 × 10⁻¹⁵ | 8.98 × 10⁻¹⁵ |
| Largest nonzero mesh slope error | 0.790% | 0.802% |
| Maximum scaled continuous volume slope error | 8.81 × 10⁻¹⁶ | 1.11 × 10⁻¹⁴ |
| Maximum motion error | 8.22 × 10⁻¹⁰ | 9.30 × 10⁻¹⁰ |
| Maximum scaled moment contraction error | 3.48 × 10⁻⁸ | 7.57 × 10⁻⁸ |

Values are rounded upward. Each order passed 112 development builds
and 56 reserved builds, with zero failed directional pairs in either
group. The reserved programs used the prespecified Python 3.12 seed
913007 after the [development check](plate-finishes/development.log.gz).
That seed is now regression data. See the [geometry](plate-finishes/geometry.json.gz),
[motion](plate-finishes/motion.json.gz), [reserved shapes](plate-finishes/reserved.json.gz)
and [reserved directions](plate-finishes/rmotion.json.gz). These
controlled cases do not establish parity on customer models.

## Contact and recapture

At the straight wall, 96 positive webs passed and 96 ambiguous or
interfering requests failed explicitly on both paths. At a rounded
corner the early implementation [accepted six invalid requests](plate-finishes/corner3.json.gz)
and missed 16 positive webs. Testing only the straight sides overlooked
how far a finished opening extends into the inset arc. Even valid
analytic boundaries could intersect in the mesh when a chord cut
through the opening.

The check now includes the enlarged radius at corners. Bisect angular
intervals whose inward chord half-plane fails to contain the full lip.
Share the resulting stations across both rails, the upright and the
opposite cap. The [40-case screen](plate-finishes/corner.json.gz)
passed for all eight combinations of order and treatment at 0.1,
0.001, 0.00001, 0 and −0.01 mm. Of these, 24 exported and 16
refused. The smallest tested gap is specific to this geometry and
resolution. Subdivision is limited to 16 levels.

A fixed B-rep signature does not guarantee a reusable mesh. Starting
at 0.001 mm, the [previous replay](plate-finishes/replay4.json.gz)
returned old-size buffers for 24 edits that required more samples.
The new plan compares all angular subdivisions at the original base
resolution. For both positions and normals, 16 small edits agree with
fresh builds and those 24 now require recapture. Another eight edits
to a wider 0.002 mm gap already exceeded the [node matching tolerance](plate-finishes/reasons.json.gz)
despite matching layout. They still require recapture. All 48 fresh builds
passed. See the [paired records](plate-finishes/replay.json.gz).

## Regression coverage and cost

The final binary passed all earlier cohorts rerun here.

| Regression | Geometry builds | Directional pairs | Other checks |
| --- | ---: | ---: | --- |
| Single opening | 120 | 144 | Three groups of 40 builds |
| Two finished openings | 576 | 896 | 224 moving-pick pairs and 168 web decisions |
| Sharp exterior | 240 | 480 | 112 web decisions |
| Rounded exterior | 336 | 576 | 112 web decisions |

The continuous recovery check repeated 32 fits with 64 STEP checks.
The largest relative error on any of the three dimensions was below
2.02 × 10⁻¹¹. These fits reuse exact measurements and known stock
and pose. They do not evaluate noisy recovery. The [revolution
regression](plate-finishes/revolved.json.gz) also passed.
Rust passed 1,197 tests with four ignored. Python passed 602 tests
with 13 optional joined-bore and five GPU checks skipped.

[Warm timings](plate-finishes/time.json.gz) use one initial run per
program followed by eight shuffled passes. Each row has 64 CPU runs.
Times in milliseconds include capture with normals, differentiation of
mesh volume and STEP serialization from the retained handle. They
exclude compilation, reference evaluation, STEP import and continuous
mass computation. Percentiles use the nearest rank.

| Stock | First finish | Capture median | Gradient median | STEP median | Total median | Total p95 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Sharp | Outside | 14.70 | 2.42 | 0.67 | 17.59 | 20.58 |
| Sharp | Rim | 18.60 | 2.91 | 0.67 | 22.17 | 32.00 |
| Rounded | Outside | 18.45 | 3.22 | 0.84 | 22.52 | 27.07 |
| Rounded | Rim | 22.17 | 3.26 | 0.84 | 26.38 | 30.91 |

Peak process RSS was 702 MiB including Python, Torch and OCCT.
The larger accuracy sweeps overlapped compilation or other studies.
Their individual elapsed times are recorded for reproducibility.
This measures only dcad on this CPU environment. External speed
comparisons and GPU performance remain unverified.

## Three-hole pattern

On the same stock, cut radii 1.5, 1.25 and 1 mm at (5,5), (15,5)
and (10,10). Pick one opening and apply a 0.35 mm round or bevel.
The [screen](plate-finishes/pattern.json.gz) gets 12 valid OCCT
references and 12 explicit dcad refusals on capture and direct export.
The [rim construction](../../crates/vcad-kernel-fillet/src/bore.rs)
limits its input to two walls and the topology stores only two
finish records. Check cap triangulation and correspondence before
relaxing those limits. These results motivate the
[next protocol](../kernel-targets.md#selecting-a-rim-in-a-three-hole-pattern).
They leave general edge networks, intersecting treatments and
arbitrary curved Boolean operations open.

## Reproduction

Use CPython 3.12 with the [recorded versions and hashes](plate-finishes/manifest.json).
Run from the activated repository root. Each numbered historical run
uses the corresponding separately built editable package. Use the
scripts at `fd3be255` throughout. Set `B0` through `B4` to the parent
directories of the historical `dcad` packages with their respective
extensions. Build with `maturin develop --release --locked --uv`
and save the whole package each time. The native code for the final
measurements is `5a32c35a`. Raw HEAD values can precede a commit.
Identify the binaries by SHA-256 in the manifest.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/plate-check
mkdir -p "$t/paired"
# 9d55b9da
PYTHONPATH="$B0" python scripts/probe_plate_finishes.py "$t/base.json"
# 84c61cee
PYTHONPATH="$B1" python scripts/probe_plate_finishes.py "$t/pilot.json"
PYTHONPATH="$B1" python scripts/validate_plate_finishes.py "$t/nominal1.json" nominal
PYTHONPATH="$B1" python scripts/validate_plate_finishes.py "$t/motion1.json" motion
# 15197c5d
PYTHONPATH="$B2" python scripts/validate_plate_finishes.py "$t/geometry2.json" geometry
PYTHONPATH="$B2" python scripts/validate_plate_finishes.py "$t/motion2.json" motion
PYTHONPATH="$B2" python scripts/probe_plate_web.py "$t/web2.json"
# c582fd48
PYTHONPATH="$B3" python scripts/validate_plate_finishes.py "$t/nominal3.json" nominal
PYTHONPATH="$B3" python scripts/validate_plate_finishes.py "$t/motion3.json" motion
PYTHONPATH="$B3" python scripts/probe_plate_corners.py "$t/corner3.json"
gzip -dc docs/results/plate-finishes/spin.py.gz > "$t/spin.py"
PYTHONPATH="$B2:scripts" python "$t/spin.py"
PYTHONPATH="$B3:scripts" python "$t/spin.py"
# b73bec57
PYTHONPATH="$B4" python scripts/probe_corner_replay.py "$t/replay4.json"
# Run the next five mixed geometry and replay commands on this build
# as well, appending 4 to each output stem, for the intermediate data.

maturin develop --release --locked --uv
sha256sum python/dcad/*.so
python scripts/validate_plate_finishes.py "$t/geometry.json" geometry
python scripts/validate_plate_finishes.py "$t/motion.json" motion
python scripts/probe_plate_web.py "$t/web.json"
python scripts/probe_plate_corners.py "$t/corner.json"
python scripts/probe_corner_replay.py "$t/replay.json"
python scripts/probe_pattern_rims.py "$t/pattern.json"
python -m pytest -q tests/test_plate_finishes.py
python scripts/validate_revolved_solids.py "$t/revolved.json"

mkdir -p "$t/single"
python scripts/check_bore_geometry.py "$t/single/geometry.json"
python scripts/check_bore_geometry.py "$t/single/displaced.json" --seed 811303
python scripts/check_bore_geometry.py "$t/single/reserved.json" --seed 821097
python scripts/probe_bore_finish.py "$t/single/motion.json"
python scripts/probe_bore_finish.py "$t/single/moved.json" --seed 811303
python scripts/probe_bore_finish.py "$t/single/independent.json" --seed 821097

mkdir -p "$t/fit"
python scripts/probe_plate_moments.py "$t/fit/dev.json"
python scripts/probe_plate_moments.py "$t/fit/grad.json" --grad
python scripts/probe_plate_moments.py "$t/fit/reserved.json" --reserved
python scripts/probe_plate_moments.py "$t/fit/rgrad.json" --reserved --grad
u="$t/paired"
python scripts/probe_paired_finishes.py "$u/geometry.json" --edits
python scripts/probe_paired_finishes.py "$u/reserved.json" --edits --reserved
python scripts/probe_paired_web.py "$u/web.json"
python scripts/probe_paired_motion.py "$u/motion.json"
python scripts/probe_paired_motion.py "$u/rmotion.json" --reserved
python scripts/probe_paired_motion.py "$u/moving.json" --reserved --moving
for group in sharp rounded; do
    u="$t/$group"
    mkdir -p "$u"
    opts=()
    if [ "$group" = rounded ]; then opts=(--chain); fi
    python scripts/probe_drilled_edges.py "$u/geometry.json" geometry "${opts[@]}"
    python scripts/probe_drilled_edges.py "$u/motion.json" motion "${opts[@]}"
    python scripts/probe_drilled_edges.py "$u/reserved.json" geometry --reserved "${opts[@]}"
    python scripts/probe_drilled_edges.py "$u/rmotion.json" motion --reserved "${opts[@]}"
    python scripts/probe_drilled_edge_web.py "$u/web.json" "${opts[@]}"
done
python scripts/check_plate_finishes.py "$t" --development
# Only after development passes
python scripts/validate_plate_finishes.py "$t/reserved.json" geometry --reserved
python scripts/validate_plate_finishes.py "$t/rmotion.json" motion --reserved
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
python scripts/time_plate_finishes.py "$t/time.json"
python scripts/check_plate_finishes.py "$t"
python scripts/check_plate_finishes.py docs/results/plate-finishes
```

The development check used the initial paired, sharp and rounded
regression runs under `preguard/` from `b73bec57`. The last command
uses the new runs from the final binary. Earlier reserved seeds in
the regression commands were already public. Only the mixed plate
seed was new to this study.
