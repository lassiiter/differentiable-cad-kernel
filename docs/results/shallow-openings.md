# Openings close to tangency

Round 117 restores the [six missing through cuts](chord-wall.md#near-tangent-failures).
All **84 overlaps** in the extended study and **188 supported
moment inputs out of 200** pass. The eight exact tangencies
and four insufficient-depth controls still refuse the requested
operation. All **48 positive penetrations** in the clearance sweep
pass in both sketch directions, up from 27. A new study across
the other side of the wall exposes open meshes with a thin web
of material remaining.

## Separation of the intersections

For a circle of radius `r` and center distance `d` from a stock
wall, penetration is `ε = r − d`. For `0 < ε < r` the two points
on the wall are separated by `2s` where `s = √(ε(r+d))`. At
5 × 10⁻⁷ mm penetration, the spacing ranges from 0.00184 to
0.00452 mm across the three scales. The former clearance check
compared penetration itself with a 10⁻⁶ mm weld distance.
It sent these cuts to general splitting and sewing. A cap could
still span the gap and exact mode refused the open boundary.

The [paired construction](../../crates/solidgrad-booleans/src/arc_opening.rs)
now also handles an opening with total angular width at most
π/16. Evaluate the half angle as `atan2(s,d)` for this narrow
opening. The product for `s²` avoids subtracting nearly equal
squares or first rounding `d/r` near one. Keep the 10⁻⁶ mm
clearance on the half width and sketch junctions. Require
penetration greater than 10⁻⁸ mm, consistent with the separate
[tangency check](../../crates/solidgrad-core/src/seed/plate/trimmed.rs)
on continuous moments. Wider openings keep the previous selection
and angle calculation. The shape still needs a box, a single
through extrusion with a chord and circular arc chain, intact
sketch provenance and just one wall crossing the circle.

No global tolerance or frozen matcher changed. The [display test](../../crates/solidgrad/tests/split_arc.rs)
checks both f32 generators on both ends of the solid, opposite
edge pairs and the left and right walls. Removing one rail marker
forces general splitting and still produces an explicit open-boundary
error on the right. The [original Python expectation](shallow-openings/initial.log.gz)
of rejection for the fully marked cut failed after the repair.
The [new tests](../../tests/test_rim_clearance.py) retain those
inputs and require closed oriented triangles, no stock triangle
covering the opening, positions and normals on both caps,
forward and reverse motion and refusal of incompatible reuse.
The [old binary](shallow-openings/oldTests.log.gz) failed 15 of
18 cases. The [new binary](shallow-openings/focused.log.gz)
passed all 18.

## Independent checks

The [driver](shallow-openings/near.py.gz) repeats 48 openings at
scales 0.5, 1 and 3 and absolute penetrations of 0.25, 0.5, 0.75,
1, 1.25, 1.5, 2 and 3 times 10⁻⁶ mm. Seed 117313 adds 16 random
placements in both windings. Scale is uniform from 0.35 to 3.8,
clockwise rotation from 12° to 69°, transverse shift within
±0.9 times scale and penetration log-uniform from 10⁻⁷ to
10⁻⁴ mm. The old build completed 27/48 and 24/32 respectively.
The new build completes **80/80**, including 1,280 small edits
with unchanged layout. Incompatible reuse across the wall
returned 79 topology changes and one build error. None succeeded.

Both STEP paths reimported all 80 placed shapes as one valid
OCCT solid. The maximum relative volume error was 6.22e−15
against the analytic section. Maximum centroid distance to a
separate OCCT Boolean was 2.35e−11 mm. The eight parameters are
radius, two coordinates of the cutter center, cutter rotation,
stock width, stock height, final tilt and translation. The
[complex-step reference](shallow-openings/section_ref.py.gz)
agrees after rounding to double at 48 and 72 decimal digits.
The eight-parameter moment Jacobian and a weighted reverse
check use volume and all three first moments. Fine resolution
uses 128 circle segments. The main capture uses 48 and float64.
No local seeding probe or full parameter fallback was recorded.

For the two-parameter checks, the lower and upper endpoint rates
along the wall are `±(r/s,d/s)` for radius and center respectively.
The cylindrical normals point into the cut, with components
`(−d/r, ∓s/r, 0)`. Compare analytical derivatives with native
forward positions and weighted reverse positions and normals.
Scale component errors by the greater of one and the absolute
reference. Values below give the maximum across components per
case, then quantiles over cases.

| Comparison | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| Moment Jacobian | 2.14e−13 | 2.17e−11 | 2.66e−10 |
| Moment pullback | 1.67e−15 | 6.94e−13 | 1.04e−12 |
| Endpoint velocity | 1.08e−13 | 9.17e−11 | 2.67e−10 |
| Position pullback | 1.08e−13 | 9.17e−11 | 2.67e−10 |
| Normal pullback | 1.08e−13 | 9.17e−11 | 2.67e−10 |

### Conditioning of numerical probes

Use both signs for each parameter and divide by the actual
representable change. All 160 columns at each step are included
for each of fresh and frozen evaluations. Their maximum errors
and counts agree. The [audit](shallow-openings/audit.log.gz)
preserves every step, including misses.

| Step as fraction of penetration | Max position error | Max normal error | Position / normal misses above 10⁻⁶ |
| ---: | ---: | ---: | ---: |
| 0.02 | 5.01e−5 | 5.01e−5 | 160 / 160 |
| 0.005 | 3.13e−6 | 3.13e−6 | 160 / 160 |
| 0.00125 | 1.96e−7 | 3.11e−7 | 0 / 0 |
| 0.0003125 | 1.47e−8 | 3.30e−6 | 0 / 2 |

The first two reductions track the expected quadratic decrease
for central differences of a square root. The last normal misses
are rows 76 and 77, the same placement in both windings. A radius
step of 3.19e−11 mm gives 0.262214 for the x derivative of a
normal component close to −1, versus 0.2622173 analytically.
Subtraction at this step magnifies rounding. Exact tangency
has singular endpoint motion.

## Earlier studies and remaining failures

All 188 supported Jacobians have scaled error at most 2.96e−10
against the higher precision reference. Both STEP paths pass
for each of them. All 654 previous chord cases, 488 smooth
endpoint comparisons, 288 whole-mesh checks, 70 incompatible
contact derivatives and 840 one-sided rebuilds remain covered.
The two earlier arc study outputs match their archived rows.

Moving each of the 80 tools inward by twice its penetration
leaves a thin wall between the cutter and exterior. The
[fresh-build study](shallow-openings/inside.py.gz) gave identical
rows on the old and new binaries. Of 80 fresh edits, 51 meshes
closed, 28 were open and one build refused. All 28 open meshes
also refused continuous moments. Recreating the placed,
eight-parameter programs separately gave 49 Jacobians.
Rows 19 and 27 at 10⁻⁶ mm clearance returned volume on the
two-parameter edit but failed in the placed study.

The [separate export probe](shallow-openings/clear_step.py.gz)
attempts both STEP paths even on failure of the moment check.
Both paths passed 65/80 and refused the other 15. **Fourteen
open meshes had valid STEP results.** Inspecting the exported
solid alone would hide those failures. These positive clearances
are the next geometry target. Keep the 80 penetrations and
exact contact tests as controls. The broader held-out evaluation,
GPU checks and production-kernel comparison remain open.

## CPU measurements

[Paired processes](shallow-openings/paired.py.gz) alternated
the two release binaries in shuffled order with seed 117314.
Use one warm-up per case and nine measured repetitions. Of
48 inputs, 27 completed on both builds, giving 243 paired
measurements. All 432 calls completed on the new build.
The [raw timings](shallow-openings/paired.log.gz) include
the prior refusals in the [before data](shallow-openings/before/paired.json.gz).

| Shared inputs, milliseconds | Old median | New median | Old p95 | New p95 |
| --- | ---: | ---: | ---: | ---: |
| Capture | 12.634 | 0.744 | 26.269 | 1.669 |
| Retained STEP | 0.666 | 0.361 | 1.372 | 0.804 |
| Radius velocity | 0.439 | 0.157 | 0.960 | 0.493 |
| Unedited replay | 11.593 | 0.153 | 25.666 | 0.420 |

Peak RSS including imports was 717420 KiB before and 720284
KiB after. On all 48 inputs median new capture time was 0.739 ms.
Paired construction avoids general splitting. It also changes
mesh density at fixed resolution. Across the 51 shared builds
in the 80-case study, median triangle count fell from 494 to 218.
These measurements are local to the CPU and workload in the
[manifest](shallow-openings/manifest.json). No speed comparison
with other kernels is implied.

## Reproduction

Use `PYTHONPATH=tests python scripts/validate_shallow_openings.py docs/results/shallow-openings`
to replay the saved results. Keep `docs/results/chord-wall/after`
in place. The [Rust suite](shallow-openings/rust.log.gz)
passed 1,219 with four ignored. The [focused rerun](shallow-openings/display.log.gz)
also checked the final partial-provenance assertion. The
[Python suite](shallow-openings/suite.log.gz) passed 809 with
18 skipped. The [optional joined build](shallow-openings/joined.log.gz)
passed 24. Separate [void](shallow-openings/void.log.gz) and
[revolution](shallow-openings/revolved.log.gz) checks passed.
CUDA and nvdiffrast were unavailable.

For fresh measurements build `5f7e42610` and `0f64365a3` in
separate worktrees with
`CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2`.
Copy each `python/dcad` directory including the extension into
the matching `before` or `after` subdirectory. Use the drivers at
the report revision and the validator from `458b4ac5c`. Headers
can precede local commits. The manifest records loaded hashes.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review117
mkdir -p "$t"/{before,after}
for f in docs/results/shallow-openings/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
# Populate both dcad/ directories as described above.
cp docs/results/chord-wall/after/extended.json.gz "$t/before/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python -c 'from dcad import _dcad; print(_dcad.__file__)'
    if [ "$k" = after ]; then
        for group in crossings layout moments checks; do
            python "$t/collect.py" "$t/after" "$group"
        done
        for f in partition many axis_partition; do python "$t/$f.py" "$t/after"; done
    fi
    for f in tangent near inside; do python "$t/$f.py" "$t/$k"; done
done
python "$t/clear_step.py" "$t/after"
python scripts/validate_shallow_openings.py "$t"
python scripts/validate_revolved_solids.py "$t/revolved.json"
python -m pytest -q -rs tests
unset PYTHONPATH
cargo test --release --locked --no-fail-fast -j 2
cargo test --release --locked -p vcad-kernel --test split_arc -j 2
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
python "$t/paired.py" "$t"
```
