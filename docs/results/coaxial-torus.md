# Coaxial cylinder and ring torus intersections

**dcad built all 20 development cases and all 48 reserved evaluations.**
The [baseline at `20604be8`](coaxial-torus/before.json) explicitly rejected
every development case. Two orders of the same operands count as two calls.
The reserved set contains 24 independently drawn shapes. A separate inverse
experiment recovered a hidden cylinder radius from volume on 12 new shapes.

## Supported geometry

An intact cylinder of radius C and a regular ring torus with major radius R
and tube radius r must share an axis. Both cylinder ends must clear the
entire torus. Both axis directions are supported. The existing regression
with R = 5, r = 2, C = 3.23 mm and cylinder height 6 mm now checks the
volume and its radius derivative at two scales in both argument orders.

[Tool recognition](../../crates/vcad-kernel-booleans/src/torus_clip.rs)
checks the primitive loops, outward end planes and full axial clearance.
The [material band](../../crates/vcad-kernel-primitives/src/torus_band.rs)
requires |C−R| < r and R > r, each with clearance exceeding 1e-8 max(R, 1)
in mm. Axis cross product and lateral distance tolerances are respectively
64 machine epsilons and 128 machine epsilons times max(R, 1). End clearance
must exceed 1e-9 max(R, 1) mm. A three-face cylinder and a one-face torus
are required. These bounds have limited validation at large world offsets.

The result has two faces and four edges. The toroidal wall and cylinder
share both circular rims. Their seams join the same vertices, one by a
circular arc and one by a straight generator. [STEP export](../../crates/vcad-kernel-step/src/writer.rs)
uses the owning face to distinguish them. The
[mesh grid](../../crates/vcad-kernel-tessellate/src/axial_grid.rs)
uses the torus material frame for both walls and splits normals at the rims.
In this round only intersection used this construction. A [later round](coaxial-difference.md) adds torus minus cylinder. The general
torus–cylinder surface query still falls back to a sampled method outside
exact mode. Short cylinders, off-axis crossings, union and reverse
subtraction remain outside this builder.

## Why the derivative changes

Put u = C−R, d = √(r²−u²), and α = acos(−u/r). The retained arc spans
π−α through π+α in the tube section. The rims sit at axial coordinates
±d with radius C. The inner circular segment area A and solid volume V are

    A = r²α + ud
    V = 2π(RA − 2d³/3)
    ∂V/∂C = 4πCd

Integrating the radial first moment adds the term −2d³/3. Neglecting it
would place the segment centroid on the tube centerline. The volume
derivative equals the area of the exposed cylindrical wall. In the
[analytical motion](../../crates/vcad-kernel-diff/src/band.rs),
α′ = (C′−R′−ur′/r)/d. It contributes to forward velocities, reverse
cotangents and second derivatives. Independent tool spin and axial travel
leave the solid unchanged. A relative tilt or transverse displacement
changes the curve family. The program rejects those derivative directions
even at an aligned base pose.

For a meridian polygon with M intervals, the derivative error relative to
the continuous first moment is bounded by
((R+r)/C) [α/(M sin α)]² before azimuthal discretization. The grid uses
this factor to refine the rows near tangency. At 64 azimuth columns it
targets a meridian error at most (5.6/64)², leaving room for the azimuthal
factor sin(2π/64)/(2π/64). Changing refinement level requires recapture.

## Independent evaluation

[Validation code](../../scripts/validate_coaxial_torus.py) and acceptance
conditions were frozen at `83a0fa01` before implementation. The tested
kernel is `c2563504`. Python 3.12 seed 204769 draws r in [0.5, 8] mm, R/r
in [1.4, 6], u/r in [−0.9, 0.8], two common X then Y angles in [−80°, 80°],
axial shift in [−0.8r, 0.8r] and tool spin in [−150°, 150°]. The tool has
height 6r. The benchmark uses the same inputs for native builds, exported
STEP reimport and direct Open CASCADE construction through CadQuery 2.8.0
and cadquery-ocp 7.9.3.1.1.

| Inputs | dcad geometry and gradients | Independent OCCT geometry |
| --- | ---: | ---: |
| [Development](coaxial-torus/dev.json) | 20/20 | 20/20 |
| [Reserved](coaxial-torus/held.json) | 48/48 | 48/48 |

Require one valid solid, rim length, cylinder area and volume within 1e-6
relative error and bounds and center within 1e-5 r/2 mm for r expressed in
mm. Volume integration tolerance is 1e-9. Count arcs on the two section
circles because independent seam angles can split them. Native STEP must
also contain both complete circular rims. Native 64-column meshes must be
connected, pair each directed edge with one reverse and match volume to 1%.

| Reserved absolute discrepancy | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| Native STEP volume, relative | 6.38e-13 | 2.66e-12 | 3.61e-12 |
| OCCT Boolean volume, relative | 8.33e-16 | 3.18e-15 | 4.06e-14 |
| STEP center, mm | 6.66e-15 | 4.39e-14 | 6.82e-14 |
| STEP bounds, mm | 4.88e-15 | 1.00e-7 | 1.00e-7 |
| Cylinder area, relative | 3.89e-16 | 8.88e-16 | 1.67e-15 |
| Mesh volume, relative | 0.00204 | 0.00238 | 0.00241 |
| dV/dC at 32 columns, relative | 0.00931 | 0.0186 | 0.0203 |
| dV/dC at 64 columns, relative | 0.00234 | 0.00467 | 0.00511 |
| Forward vs fresh differences | 6.57e-10 | 1.61e-9 | 1.73e-9 |
| Reverse vs fresh differences | 8.36e-12 | 3.05e-11 | 3.15e-11 |

The final two rows take the maximum per input over seven parameters and
both central steps of 1e-5 and 5e-6 mm or degrees. Reverse projections
include split normals and positions. Frozen differences agreed exactly
with fresh differences in these probes. Both use the same material law.
An independent Torch polygon moment reference gave maximum absolute
volume-gradient discrepancy below 6.24e-11 on the reserved set. In the
shared JSON format `dh_rel` records relative error against 4πCd. All
64-column values improved over 32 columns. The direct velocity and reverse
gates are 1e-6 and the 64-column continuous derivative gate is 1%.

[Contact stress](coaxial-torus/limits.json) varies C from each of 3 and
7 mm toward the interior by gaps of 1 down to 1e-8 mm by decades and zero
at R = 5, r = 2. Across both orders, 24/40 passed, 16/40 were explicitly
refused and no accepted mesh missed either 1% gate. The smallest accepted
inner gap was 1e-7 mm. On the outer side, 0.001 mm required 2,048 meridian
intervals. Eight closer outer cases exceeded the capture budget. The eight
remaining refusals were at contact or inside the construction clearance.
The worst accepted dV/dC relative discrepancy was below 0.557%.

## Radius recovery

A [calibrated inverse test](../../scripts/recover_coaxial_radius.py) uses
known R, r, pose, tool offset and spin. The only observation is exact
volume from the continuous formula. Start at C = R and bracket C between
R−0.95r and R+0.85r. Newton steps use dcad autograd and revert to bisection
outside the bracket. Stop at relative residual 1e-10 or 16 evaluations.
The withheld radius is used only to generate the observation and score
the result. Require |C fitted − C true| < 1e-4 r and valid fitted and
edited STEP solids. The edit adds 0.05r to the fitted cylinder radius.
These are synthetic volume measurements with known scale and pose. They
do not measure inverse rendering or single-image reconstruction.

The 64-column mesh underestimates continuous volume. A solver can therefore
match the observation while returning an oversized cylinder. The second
method estimates volume as (4 V64 − V32)/3 and differentiates both terms.
This cancels the leading quadratic discretization error on these smooth
grids. It is a benchmark experiment with extra evaluation cost.

| Method | [Development](coaxial-torus/recovery.json) | [Reserved](coaxial-torus/recovery-held.json) | Median reserved radius error / r | Maximum |
| --- | ---: | ---: | ---: | ---: |
| 64 columns | 0/5 | 0/12 | 7.11e-4 | 0.00323 |
| 32 and 64 columns | 5/5 | 12/12 | 1.88e-6 | 1.10e-5 |

Seed 352631 and the solver were frozen at `43228da4`. All 24 reserved
fits reached the residual threshold within four to six evaluations. All
48 fitted and edited exports passed the geometry checks against their
programs. Against the intended edited dimensions, maximum relative volume
error fell from 0.00207 to 7.08e-6. Median solve time rose from 35.9 to
41.5 ms. The one-grid method ran first, and timing overlapped other tests.
The records include the full iteration histories and both error measures.

## CPU cost and regression checks

The Linux x86-64 runner used an AMD EPYC 9V74 with four CPU equivalents,
Rust 1.100.1 release, Python 3.12.14 and CPU PyTorch 2.16.0. Rayon used two
threads. OpenMP and OpenBLAS used one each. Each geometry row records
the median of five warm Python forward calls. The median development
case changed from 3.43 ms for an eventual refusal to 0.824 ms for a valid
mesh. The specialized check bypasses generic candidate handling. The
baseline produced no equivalent solid. Process peak RSS including the
reference libraries went from 679,804 to 703,524 KiB. Reserved inputs
measured 0.773 ms median, 0.906 ms p95 and peak RSS 703,088 KiB. Other
tests ran during these measurements.

A repeated stage profile found extra derivative work on the existing
[plane clip](torus-difference/cost.json). At 64 columns the forward
velocity time increased from 0.699 ms in round 3 to 0.837 ms across
three launches ([first](coaxial-torus/axial-cost.json),
[second](coaxial-torus/axial-cost-2.json), [third](coaxial-torus/axial-cost-3.json)). The code resolved the same
two supporting surfaces and material frame for every node. Revision
`9ffe7b14` does this once per forward, reverse or second-order evaluation.
The frame is local to one call, so it cannot persist across edits.

For the same 64-column plane clip the optimized median was **0.470 ms**
across three process launches ([first](coaxial-torus/optimized-axial-1.json),
[second](coaxial-torus/optimized-axial-2.json),
[third](coaxial-torus/optimized-axial-3.json)). Each timing uses the
median of five warm measurements after one initial call. The median of
the three 128-column position replay times increased from 0.876 to
1.022 ms. This code path does not use the new derivative frame.
[Repeating only replay](coaxial-torus/replay-128.json) on one 128-column
handle for ten batches of six calls, excluding the first call per batch,
gave 0.885 ms median and 1.208 ms p95. The variation warrants monitoring.

The independent [initial](coaxial-torus/coaxial-cost.json) and
[optimized](coaxial-torus/optimized-coaxial.json) cylinder profiles use
a tilted seven-parameter shape, one launch per version. At 64 columns
the forward radius derivative changed from 0.900 to 0.491 ms and reverse
time from 6.78 to 6.09 ms. These are measured costs for one CPU workload.
The optimized warm medians below are in ms.

| Columns | Build and STEP | Build and capture | Position replay | Normal replay | C velocity | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.048 | 0.059 | 0.031 | 0.057 | 0.037 | 0.395 |
| 32 | 0.045 | 0.167 | 0.070 | 0.161 | 0.125 | 1.51 |
| 64 | 0.046 | 0.608 | 0.233 | 0.615 | 0.491 | 6.09 |
| 128 | 0.043 | 2.26 | 0.875 | 2.38 | 1.90 | 23.7 |

Both builds passed 1,126 Rust tests with four ignored and 92 Python
tests with five CUDA plus nvdiffrast skips. All 15 optimized rechecks
matched the earlier numerical results, including the single-grid fit
failures, with timing, memory and revision fields stored separately.

The [initial](coaxial-torus/regressions.json) and
[optimized](coaxial-torus/optimized-results.json) regression records
store the extension hashes, test counts, ignored checks and comparison
data. To reconstruct each JSON recheck, load its source relative to the
record, replace the top-level fields in `header`, and apply the recorded
per-row `forward_ms` or `ms` values in order when present. Each reconstructed
object matched the corresponding run. File hashes refer to the original
serialization.

The CPU suites exercise both cap directions, invalid relative motion,
short and oblique tools, contact, edited STEP and zero lateral offset.
The six-parameter Rust test observed six analytical Boolean propagations
with zero local probes. The second-order test varied all three radii along
a common parameter at three settings, comparing volume acceleration to
fresh central differences of velocity with a 1e-5 step and 1e-6 limit.
Higher derivatives under arbitrary transforms, generic curved SSI,
float32 near contact, simulation consumers, GPU recovery and other
commercial CAD kernel comparisons remain unverified.

## Reproduce

Use the [CPU setup](../../README.md#cpu-quick-start). To measure the
original refusal, run the generator from `83a0fa01` against the `20604be8`
checkout and extension. That command saves the failures and exits 1.
For the pre-optimization results use `43228da4`, which has the same
kernel as `c2563504`. For the optimized run use `9ffe7b14`. Rebuild the
extension in each checkout. Run timing-sensitive suites separately.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/coaxial-review
mkdir -p "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/validate_coaxial_torus.py "$out/dev.json"
python scripts/validate_coaxial_torus.py "$out/held.json" --held-out
python scripts/stress_coaxial_limits.py "$out/limits.json"
python scripts/recover_coaxial_radius.py "$out/recovery.json"
python scripts/recover_coaxial_radius.py "$out/recovery-held.json" --reserved
python scripts/profile_axial_torus.py "$out/coaxial-cost.json" --coaxial
for i in 1 2 3
do
    python scripts/profile_axial_torus.py "$out/axial-cost-$i.json"
done
python scripts/validate_revolved_solids.py "$out/revolved.json"
python scripts/validate_torus_planes.py "$out/planes.json"
python scripts/check_axial_edits.py "$out/edits.json"
python scripts/stress_axial_limits.py "$out/stress.json"
python scripts/validate_axial_torus.py "$out/dev-intersection.json"
python scripts/validate_axial_torus.py "$out/held-intersection.json" --held-out
python scripts/validate_axial_gradients.py "$out/dev-grad.json"
python scripts/validate_axial_gradients.py "$out/held-grad.json" --held-out
python scripts/validate_torus_difference.py "$out/dev-difference.json"
python scripts/validate_torus_difference.py "$out/held-difference.json" --held-out
```
