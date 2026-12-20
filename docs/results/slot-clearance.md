# Slot motion close to a stock wall

The [16 original gaps](../kernel-targets.md#slot-clearance-at-a-lateral-wall)
now give 16 native volume gradients, up from eight. All 160
derivative pairs pass and all 32 STEP reimports preserve the
wall. This is a local result for a verified convex line-and-arc
profile passing completely through rectangular stock.

| Original clearance test | Before | Final |
| --- | ---: | ---: |
| Successful volume pullbacks | 8/16 | 16/16 |
| Small signed shifts retaining indices | 21/32 | 32/32 |
| Edits across 10⁻⁶ mm retaining the same plan | 0/16 | 16/16 |
| Valid direct and retained STEP imports | 32/32 | 32/32 |
| World-space f32 display requests accepted | 16/16 | 8/16 |

The display change is intentional. At x = 20 mm the spacing of
adjacent f32 positions is about 1.91 × 10⁻⁶ mm. At 0.5 and
0.8 × 10⁻⁶ mm, rounding the closest point to the wall would
collapse a cap triangle. The existing conversion check now
rejects eight fresh outputs and the same eight replays with
guidance to use double precision or a local coordinate frame.
Use `mesh_dtype=torch.float64` for these cases. The previous
mesh accepted these conversions without protecting that gap.

## Source of the false constraint

For a split slot of radius 1 mm at 0.5 × 10⁻⁶ mm clearance,
the [original trace](slot-clearance/incidenceOld.log.gz)
places the bottom tip at (19.9999995, 7.5, 0). Its three
adjacent surfaces are the bottom plane and two trims on the
same cylinder. The generic incidence search adds the x = 20
stock plane. A unit change of radius now requires x velocity
one on the cylinder and zero on the plane. The resulting
inconsistent constraint has residual one. The same conflict
occurs at 0.8 × 10⁻⁶ mm. Above the old 10⁻⁶ mm clearance
threshold the cut already uses explicit paired edges.

[The revised construction](../../crates/solidgrad-booleans/src/arc_opening/tangent.rs)
keeps the two contours separate. For each lateral stock plane,
a line has an extremum at an endpoint. On a circular arc,
also check the point whose outward radius is the plane normal
when that direction lies in the swept interval. This avoids
classifying a point on the extension of a trimmed arc as contact.
The profile still needs consistent tangents, a full 2π turn,
paired topology and opposite caps beyond the stock. The
[new trace](slot-clearance/incidence.log.gz) has just three
surface constraints at the same point. No global incidence,
sewing or solver tolerances changed.

The exclusion is 10⁻⁸ mm plus 32 times f64 machine epsilon
times the largest absolute stock vertex coordinate, with a
minimum scale of 1 mm. This pads subtraction and projection
near the existing single-chord tangency exclusion. It is an
engineering margin. A formal bound for arbitrary scales remains open.
Within this profile check, contact and shallow overlaps down
to −10⁻⁶ mm now return an uncertified plane–cylinder error.
Deeper overlaps can still reach other Boolean paths. On
[the previous build](slot-clearance/before/contacts.json.gz)
a crossing of 10⁻⁸ mm in either split returned a gradient on
a mesh failing the orientation and closure gate. Both are now
[refused](slot-clearance/final/contacts.json.gz).

## Native seeds and motion

The [first candidate](slot-clearance/after/motion.json.gz)
passed all four-parameter checks. Four [new two-parameter
tests](../../tests/test_slot_incidence.py) still used one local
probe. They close the arc with `-1 * radius` and start with
`-radius`. Writing both as `-radius` removed that step in a
[controlled run](slot-clearance/closing.log.gz).
[Native sketch seeding](../../crates/solidgrad-core/src/seed/extrude/arc.rs)
now compares the sign and expression remaining after peeling
negation and multiplication by exactly ±1. Distinct parameters
remain distinct even at coincident values. Other expression
identities can still take the numerical path.

The [final data](slot-clearance/final/motion.json.gz) use
48 segments, radii 1 and 2 mm, span 6 mm and both split choices
at 0.5, 0.8, 1.2 and 1.5 × 10⁻⁶ mm. For each program, test
radius, span, angle, shift and the established mixed direction
at both signs, with steps equal to 5% and 2.5% of the nominal
gap in the respective coordinate units. Check all rim stations
and the eight stock nodes against their analytical velocities.

| Maximum error | Value |
| --- | ---: |
| Analytical velocity discrepancy | 4.13 × 10⁻¹⁵ |
| Fresh versus retained positions and normals | 7.11 × 10⁻¹⁵ |
| Seven derivative checks at the larger step | 1.68 × 10⁻⁷ |
| Seven derivative checks at the smaller step | 3.56 × 10⁻⁷ |
| Relative nonzero mesh volume slope | 0.146% |
| STEP volume relative to closed form or OCCT | 3.34 × 10⁻¹⁶ |
| Centroid distance to closed form or OCCT | 1.07 × 10⁻¹² mm |

Halving the step increases cancellation in the speed difference.
The worst discrepancy remains below the original 10⁻⁶ gate.
Both signed moves through the previous construction boundary
can now keep the same plan. Starting from each of the 16 slots,
a gap of 1.01 × 10⁻⁸ mm admits capture and both replays.
All 80 moves to 0.99 × 10⁻⁸ mm, zero and three negative gaps
refused fresh capture and both position and normal replay.

## Boundary and regression checks

[The neighbor study](slot-clearance/final/boundary.json.gz)
scales stock and tool by one and four, moves the center off
the midline, rotates by 0°, 19° and −26° and tries both splits.
Check adjacent representable x positions around the previous
and current thresholds, plus seven fixed gaps. All 72 cases
above the guard had native gradients and valid retained STEP
solids. The maximum gap error measured from imported cylinder
centers and radii was below 4.87 × 10⁻¹⁵ mm. Twenty display
requests were refused. A rotated mesh can miss the extremum
between samples, so a successful display conversion alone
cannot establish the exact clearance. All 60 cases at contact,
below the guard or crossing slightly were rejected. A
[tilted stock test](../../crates/solidgrad/tests/tangent_opening.rs)
also checks the interior maximum of a quarter arc.

The [previous study](cap-indexing.md) reproduced all 496
development pairs, 160 reserve pairs, 1,416 mesh quality records,
24 polygon programs, 24 tilt checks, 900 depth cases and 96
transitions. The independent reference centroid of one edited
slot varied by about 1.8 × 10⁻¹⁵ mm. All dcad edit results match.

Separate STEP checks still show [36 vertex discrepancies](slot-clearance/final/offsets.json.gz)
among 232 programs at the 10⁻⁸ mm limit. Disabling notch repair
in a diagnostic copy removes those misses. On [24 competing
junctions](slot-clearance/final/double.json.gz), 18 default
imports retain six of eight circles. The other six retain all
eight. All 24 files contain eight circles and import as one
valid solid. Keep the default importer as the acceptance test.

## Cost and coverage

Median CPU time in milliseconds across 128 calls per cell.
The first run uses seed 129313, the repeat 129314, with opposite
worker order. Shuffle the 16 models, alternate workers on each
pair and omit one warmup per model. Each worker retains the
compiled programs. Capture includes mesh and split normals.
Backward includes the volume loss.

| Clearance and call | Before | Final | Repeat before | Repeat final |
| --- | ---: | ---: | ---: | ---: |
| Smaller, capture | 11.262 | 0.887 | 11.744 | 0.916 |
| Smaller, replay | 10.469 | 0.208 | 10.530 | 0.207 |
| Smaller, backward | refused | 0.842 | refused | 0.831 |
| Larger, capture | 0.784 | 0.820 | 0.838 | 0.837 |
| Larger, replay | 0.203 | 0.207 | 0.207 | 0.206 |
| Larger, backward | 0.724 | 0.780 | 0.779 | 0.740 |

The eight smaller gaps now use the same direct assembly of cap
and wall edges as the larger gaps. This avoids the general
Boolean construction during capture and replay. The old failed
backward requests are recorded separately. For the larger gaps
the first run's median paired backward ratio was 1.082 and p95
went from 0.931 to 1.286 ms. On repeat the ratio was 0.970 and
p95 went from 1.188 to 1.092 ms. Peak worker RSS changed from
714,008 to 711,060 KiB and 713,936 to 710,816 KiB. See the
[validation log](slot-clearance/verified.log.gz) for p95 values
and paired ratios. These timings cover this slot cohort only.

The [Rust suite](slot-clearance/rustFinal.log.gz) passed 1,229
with four ignored, including two diagnostics, a fixture check
and a long optimization. The [Python suite](slot-clearance/suite.log.gz)
passed 923 with 13 optional and five GPU skips. All 25 tests on
the [optional build](slot-clearance/joined.log.gz) passed.
CUDA and the broader independent evaluation remain unverified.
The archive retains the two earlier focused failures and an
initial validator run before collecting the baseline limits
file. The final validator checks the complete data.

## Reproduction

The [manifest](slot-clearance/manifest.json) records the hardware,
versions, binary hashes, sources and archived files. Some runs
precede the source commits. Verify the published results with

```bash
PYTHONPATH=tests python scripts/validate_slot_clearance.py docs/results/slot-clearance
```

Use `6b3e5dbeb` for `before`, `2906987e9` for `after` and
`823061a14` for `final`. In separate activated worktrees run
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`
and copy each complete `python/dcad` package under its stage.
Run the [driver](../../scripts/probe_slot_clearance.py) and
validator from `a0c66d452` or the documentation revision.
For a native trace, use the matching worktree after building
release tests, put `incidence.rs` in a separate output directory
for each build and pass that path to `bash incidence.sh`.
The script compiles a diagnostic copy of the seam code with the
local release libraries.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review129
mkdir -p "$t"/{before,after,final,depth,transfer}
for group in slot-clearance depth-slopes step-transfer; do
    case "$group" in
        slot-clearance) out="$t" ;;
        depth-slopes) out="$t/depth" ;;
        step-transfer) out="$t/transfer" ;;
    esac
    for f in docs/results/"$group"/*.py.gz; do
        gzip -dc "$f" > "$out/$(basename "$f" .gz)"
    done
done
# Populate the three extension folders as described above.
for k in before after final; do
    u="$t/$k"
    export PYTHONPATH="$u:tests:scripts"
    for f in contacts clearance; do python "$t/$f.py" "$u/$f.json"; done
    python scripts/probe_slot_clearance.py "$u/motion.json"
    if test "$k" = before; then
        python "$t/limits_tangent.py" "$u/limits_tangent.json"
        continue
    fi
    python scripts/probe_slot_pose.py "$u/pose.json"
    python scripts/validate_arc_seeding.py "$u" --collect
    python scripts/localize_slot_velocity.py "$u/sweep.json" --sweep
    python scripts/localize_slot_velocity.py "$u/local.json"
    python scripts/probe_obround_slots.py "$u/slot.json"
    python scripts/probe_obround_slots.py "$u/smotion.json" --motion
    for run in near micro edited time; do
        python scripts/validate_slot_incidence.py "$u" --run "$run"
    done
    for study in rectangle index detached; do
        python scripts/probe_tangent_openings.py "$u" --study "$study"
    done
    for f in angular tilt; do python "$t/$f.py" "$u/$f.json"; done
    for f in depth chord_end geometry_deep bands limits; do
        python "$t/depth/$f.py" "$u/$f.json"
    done
done
for f in quality boundary; do python "$t/$f.py" "$t/final/$f.json"; done
for f in offsets double; do python "$t/transfer/$f.py" "$t/final/$f.json"; done
python scripts/validate_polygon_extrusion.py "$t/final/polygon.json"
python -c "from validate_cap_indexing import evaluate; from pathlib import Path; evaluate(Path('$t/reserve'))"
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
python "$t/repeat.py" "$t"
PYTHONPATH=tests python scripts/validate_slot_clearance.py "$t"
```
