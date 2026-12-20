# Moving centers on narrow cylindrical walls

Round 112 compares `df4476f57` with `d8ccf09c3` on CPU.
The [previous study](cap-replay.md) found 114 cuts where just
one vertex moved incorrectly. Frozen differences agreed with
the native gradient. Rebuilding exposed the error.

| Whole mesh, two parameters | Before | After | Changed layout on at least one axis |
| --- | ---: | ---: | ---: |
| [First sweep](cylinder-fans/after/full.json.gz) | 67/96 | 85/96 | 11 |
| [Adjacent angles](cylinder-fans/after/adjfull.json.gz) | 0/96 | 96/96 | 0 |
| [New cutoff sweep](cylinder-fans/after/cutfull.json.gz) | 52/96 | 96/96 | 0 |
| Total | 119/288 | 277/288 | 11 |

Each pass requires both radius and lateral translation to
agree on **every vertex** with frozen and rebuilt centered
differences at 5 × 10⁻⁷ k mm. Here k scales the part.
The tolerance is 10⁻⁶ on the Euclidean velocity error.
Among 576 directions, 557 fresh comparisons have stable
indexing and 561 allow frozen replay. Both maxima are
1.69 × 10⁻⁸ after the change. The other 19 fresh and
15 frozen comparisons stay incomplete. Neither these
local edits nor matching layouts establish global
correspondence through larger changes.

## How the center moves

[Small cylindrical strips](../../crates/vcad-kernel-tessellate/src/lib.rs)
can triangulate as a fan when the angular span is at most
π/16. The old center came from a mean rounded to f32 and
then projected onto the wall. Replay kept the surface
coordinates fixed. A moving rim changes the azimuth even
on a stationary cylinder. Merely removing the rounding
would leave this angular velocity missing.

Capture now marks this construction explicitly and keeps
its f64 points. After welding, only an interior sample
owned by the same face can become a
[`NodeRecipe::CylinderFan`](../../crates/vcad-kernel-tessellate/src/frozen.rs).
External Rust code matching all variants must handle the
new variant. The Python interface is unchanged.

For mean m of the ordered rim and unit axis z through c,
let f = c + z(z·(m − c)), r = ‖m − f‖, n = (m − f)/r.
Evaluate q = f + Rn on the moving cylinder of radius R.
A short regular arc has r ≥ R cos(π/16). Reject a radial
length at or below R/2 before normalizing, check rim
dependencies and retain displacement checks on replay.
The stored UV still participates in face matching.

[Native differentiation](../../crates/vcad-kernel-diff/src/fan.rs)
runs the projection on dual numbers and nested duals
after the boundary moves. In reverse, take t = z × n.
For output weight w, send g = z(z·w) + (R/r)t(t·w)
equally to the rim. The wall takes n·w for radius,
w − g for translation and (q − c) × w − (m − c) × g
for rotation about c. These last two follow by requiring
joint rigid motion of wall and mean to move q rigidly.
No probe or extra build is needed for these derivatives.

## Independent checks

[Seed 112313](cylinder-fans/cutoff.py.gz) adds 96 cuts
at scales 0.4, 0.95 and 1.6, eight rotations from −29°
to −36° including close samples around −30.875°, two
incidence offsets and both windings. Of these 96, 44
use a fan. The [prior](cylinder-fans/after/centers.json.gz)
and [new](cylinder-fans/after/cutcenters.json.gz) drivers
find the fan by connectivity and reproject its neighboring
vertices in PyTorch. Six of the prior 120 angle matches
and 52 new cases lack that node. All remain in the
whole-mesh benchmark.

Across the 158 fans, the center agrees with the projected
mean to 4.1 × 10⁻¹⁵ mm. Native tangential velocity and the
inward normal pullback agree with differentiation of that
mean within 1.6 × 10⁻¹⁵. The [checker](../../scripts/validate_cylinder_fans.py)
also verifies the radial direction and the position pullback.
At steps k times 10⁻⁶, 5 × 10⁻⁷ and 2.5 × 10⁻⁷ mm,
all 948 frozen comparisons passed on **both** builds.
Four fresh pairs changed layout. Of the other 944 pairs,
928 formerly exceeded 10⁻⁶ for each of position and
normal tangential rates. Now all pass, with worst errors
6.91 × 10⁻⁹ and 7.44 × 10⁻⁹ respectively.

[Eight placements](cylinder-fans/after/posed.json.gz)
cross two sizes with tilt 0° or 23° and both windings.
All eight parameters per part use analytical seeds. The
steps are 10⁻⁵ degrees and 5 × 10⁻⁷ k mm. For the full
center velocity and weighted position and split-normal
pullbacks, 2/64 fresh and 16/64 independently reprojected
comparisons passed before. All 64 now pass each check
within 3.14 × 10⁻⁹. All 128 signed edits preserve the
topology signature, center triangles and normal slot.
Seven change global layout on both builds.

The four [Python regressions](../../tests/test_cylinder_fan.py)
[failed initially](cylinder-fans/oldFan.log.gz). The
[first patched run](cylinder-fans/newFan.log.gz) had one
remaining failure on whole-layout equality for a −10⁻⁵°
tilt from zero. The regression checks fan connectivity
and split-normal indexing directly, retaining the global
check except when perturbing tilt at zero. The broader
probe above counts every layout change. [Rust](cylinder-fans/secondFan.log.gz)
compares center acceleration against fresh radius edits
of the native velocity at two steps and in both windings.
Unit tests cover inclined-wall transposition and the
acceleration of the projected mean.

## Short arcs in STEP

All 640 captured solids replay unedited vertices and split
normals within 8 × 10⁻¹⁵. The analytic volume and slope
checks pass on all 96 new cuts. The earlier endpoint gate
remains 449/488, including 14 build refusals, three native
motion refusals, 11 frozen failures and 11 layout or
geometry changes. Seventy exact contacts still refuse mesh
motion. The 175 continuous moment Jacobians, weighted
reverse derivatives and 350 corresponding STEP reimports
pass. Across 640 captured cuts the largest relative change
in signed mesh volume is 8.67 × 10⁻¹². The comparison measures the
effect of the patch. Absolute faceting error remains open.

Both STEP paths return a single valid solid on all 640
captured inputs. **620/640 pass the 10⁻⁶ relative volume
gate on each path**, unchanged between builds. The four
[prior failures](chord-motion.md#short-spans-in-step)
are joined by [cutoff rows 4–19](cylinder-fans/after/cutoff.json.gz)
at scale 0.4. They retain 1.218 to 1.315 ppm too much
material. The centroid errors on the 96 new imports
stay below 3 × 10⁻⁶ mm.

[Reimporting all 32 small cases](cylinder-fans/after/rims112.json.gz)
on the direct path isolates the horizontal trims of the
cylindrical wall, excluding interior edges shared by
coplanar cap pieces. On each end, rows 0–3 have no
straight spans there, 4–15 have three, 16–27 have two
and 28–31 have one. Even twelve passing inputs have
straight edges in place of arcs. For chord length l and
radius R, set φ = 2 asin(l/(2R)). Summing R²(φ − sin φ)/2
over those edges explains each excess cap area to within
9 × 10⁻¹⁵ mm². Wall area divided by height still matches
arc length within 10⁻¹⁰ mm. Tightening OCCT volume
integration from 10⁻¹⁰ to 10⁻¹² changes the answer by
less than 10⁻¹⁰ mm³. Preserve the circle from its adjacent
analytic surfaces when ownership is unambiguous. A
short chain alone can also be a genuine polygon.

## Cost and regression suites

[Two CPU workers](cylinder-fans/costFan.log.gz) alternated
the binaries in shuffled order on 30 prior controls and
eight affected cuts. One warmup and 16 measured repetitions
per case give 480 control pairs and 128 affected pairs.
The table reports median milliseconds. The ratio column
is the median of matched after/before times on the controls.

| Operation | Controls before | After | Ratio | Affected before | After |
| --- | ---: | ---: | ---: | ---: | ---: |
| Capture | 10.95 | 10.88 | 0.989 | 8.90 | 8.69 |
| Inference | 10.56 | 10.51 | 0.991 | 8.48 | 8.49 |
| Both velocity calls | 0.697 | 0.690 | 0.991 | 0.536 | 0.520 |
| Replay | 10.01 | 9.70 | 0.982 | 7.98 | 7.90 |

Peak worker RSS was 714,316 and 716,772 KiB respectively.
These small differences are consistent with run-to-run
variation. The timings cover just these two-parameter cuts.

[Rust](cylinder-fans/rustFan.log.gz) passed 1,213 with four
ignored. The separate acceleration regression was added
during the run. [Python](cylinder-fans/suiteFan.log.gz)
passed 756 with 18 skipped. The [optional build](cylinder-fans/joinedFan.log.gz)
passed 24 joined tests. The [separate void test](cylinder-fans/voidFan.log.gz)
passed with OCCT fixtures. CUDA and nvdiffrast remain untested.
These are development measurements. Seed 973417 remains
sealed. General freeform derivatives, noisy inverse recovery
and comparative production performance remain open.

## Reproduction

The [manifest](cylinder-fans/manifest.json) records source
revisions, packages, builds and checksums. Check the saved
measurements with
`PYTHONPATH=tests:scripts python scripts/validate_cylinder_fans.py docs/results/cylinder-fans`.
To rebuild, use `df4476f57` in a separate worktree with
the same release command. Save its `python/dcad` directory
including the extension under `$t/before/dcad` before
starting the loop. Run these commands on `d8ccf09c3`
with the archived drivers from this report. A fresh full
Rust run also includes the separate acceleration test.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review112
mkdir -p "$t"/{before,after}
for f in docs/results/cylinder-fans/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra stations threshold more adjacent cutoff repairs finer new; do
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
    python "$t/cutfull.py" "$t/$k" cutoff
    for f in normals step108 planes singular planar110 planar111 self adjself cutself tips centers cutcenters posed step112 rims112; do python "$t/$f.py" "$t/$k"; done
done
python scripts/validate_cylinder_fans.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
cargo test --release --locked -p vcad-kernel-diff --test cylinder_fan -j 2
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
