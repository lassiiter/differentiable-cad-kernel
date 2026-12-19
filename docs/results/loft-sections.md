# Ruled lofts with collapsed sections

**The kernel now rejects all six original collapsed lofts and preserves
the six regular controls.** In a separate reserved evaluation, all 24
regular cases passed and all 24 collapsed cases failed explicitly.
A rejected invalid input counts toward safety only.

## Original failure

dcad previously built all six invalid lofts without reporting a problem.
The six regular controls passed. This [baseline](loft-sections/before.json)
uses `31e418e3` with the native extension from `383c7b0b`. All twelve
examples have rectangular sections on parallel planes and the same
eight input points within each scale. Only the ordering differs.

## Unit-scale example

Connect the vertices of a 6 × 4 mm rectangle at z = 0 to the same
rectangle at z = 10 mm. Traverse the first section counterclockwise
from (−3, −2). The second section uses the indicated permutation of
the first. Straight generators join like indices.

| Top order | Section at z = 5 | Mesh volume, mm³ | Imported STEP volume, mm³ | OCCT valid | dV/dheight, mm² |
| --- | --- | ---: | ---: | --- | ---: |
| 0,1,2,3 | Rectangle | 240 | 240 | Yes | 24 |
| 1,2,3,0 | Regular | 160 | 160 | Yes | 16 |
| 0,3,2,1 | Line | −1.42e-14 | 7.11e-15 | Yes | 2.00e-15 |
| 2,3,0,1 | Point | 80 | 56.30 | No | Inconsistent implicit vertex system |

The reversed section changes the sign of the area. The half-turn
collapses the entire section at one height and reopens. A positive
integrated volume or a valid STEP flag alone misses these defects.
For both regular orders, area is quadratic in normalized height. Use
Simpson integration to determine volume and its derivative with respect
to height. The same failure classes repeated at 0.25× and 10×.

Originally the [loft builder](../../crates/vcad-kernel-sweep/src/loft.rs) oriented
the stack using its first section. The ruled construction then assumed
the given correspondence stays regular throughout the stack. Changing
individual vertex order would change the requested geometry.

## Checking the full interval

For parallel planes at distinct heights, the ruled side at each
intermediate height is the line segment between the interpolated
vertices. The [section validator](../../crates/vcad-kernel-sweep/src/loft/sections.rs)
runs before topology construction for each parallel pair in an open
stack. It preserves the user's correspondence.

1. Subtract a moving vertex from every section. Each relative position
   is affine in height fraction t, so every oriented area is quadratic.
   Calculate the minimum signed double area in the starting winding
   direction, including a possible interior extremum. This catches a
   double root even when the sign stays unchanged.
2. Check every consecutive edge turn the same way. Strict turns with
   consistent winding and one revolution of the edge directions give
   a convex loop. Its turning number cannot change along a regular
   interpolation with strict turns. This path takes linear time.
3. For other loops, check proper crossings at the start and test for
   a first contact between each edge AB and a nonincident vertex P.
   A contact requires zero oriented area and (P−A)·(P−B) ≤ 0 at
   the same time. Use the convex hull of the quadratic Bernstein
   coefficients to exclude intervals. Bisect unresolved intervals by
   de Casteljau subdivision, refusing any still ambiguous at depth 52.
   This path examines a quadratic number of vertex and edge pairs.

The Rust regression includes convex endpoints with a crossing at
mid-height and positive total signed area throughout, plus a regular
concave loop with collinear edges. Other tests cover an off-center
collapse in a later interval, tilted planes and closed loft construction.
The [Python edit tests](../../tests/test_loft_sections.py) check opposite
stack directions, moving vertices and rejection of a pinched edit on
rebuild, frozen replay and export.

A translation test exposed another failure. At x = y = 1e10 mm,
multiplying coordinates by 1e9 and casting to signed 64-bit integers
saturated several keys. The 2 × 2 × 8 mm example had three paired edges
instead of twelve. The [builder](../../crates/vcad-kernel-sweep/src/loft.rs)
now pairs the actual vertex IDs and computes winding using relative
coordinates. The test requires twelve edges, all twins and an outward
end cap. Large-world STEP precision was not tested.

## Results

The [original controls](loft-sections/controls.json) passed 12/12 at
`d703a72a`. The [interval generator](../../scripts/validate_loft_intervals.py)
and thresholds were frozen at `6df421db`. A regular n-gon scaled
by 3s and 2s along local axes has area A = 3ns² sin(2π/n). Its upper
section scales by r, rotates by θ and translates. Intermediate area
is A times the determinant of (1−t)I + trR(θ). Integrating gives

    V = H A (1 + r² + r cos θ) / 3
    dV/dH = V/H

A half-turn has a double root at 1/(1+r). A scaled reflection has
a simple root there. Use the structural case label for the 180° limit
because evaluating sin(π) in binary64 leaves a small residual.

| Inputs | Regular geometry and height derivative | Rejected collapses |
| --- | ---: | ---: |
| [Development before](loft-sections/intervals-before.json) | 9/9 | 0/6 |
| [Development after](loft-sections/intervals.json) | 9/9 | 6/6 |
| [Reserved](loft-sections/reserved.json) | 24/24 | 24/24 |

Each reserved draw gives four evaluations, with a general twist, a
near-half-turn in [166°,178°], a half-turn and a reflection. Python
seed 961075 draws n from 3 to 8, s log-uniformly from 10^(−0.6) to 10,
r in [0.3,2.5], translations along each axis up to 4s and common
rotations up to 60°. JSON inputs are [n,s,r,θ,ax,ay,dx,dy] with null
θ for a reflection. The initial height is 10s mm. Reserved collapses
fell between 30.63% and 54.71% of the stack height.

Regular meshes and height derivatives must agree within 1%. Each
STEP reimport must give one valid solid and volume within 1e-6 relative
error. The interval test also checks an edit increasing height by
12.5% with the original topology signature. Collapsed cases must fail
during the initial build and both exports. These tests use float64,
32 circle segments and OCCT volume integration tolerance 1e-9.

| Reserved regular relative error | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| Mesh volume | 2.22e-16 | 9.49e-16 | 1.12e-15 |
| Height derivative | 4.44e-16 | 1.84e-15 | 2.67e-15 |
| STEP volume | 3.33e-16 | 6.49e-16 | 6.67e-16 |
| Edited STEP volume | 2.22e-16 | 6.66e-16 | 6.67e-16 |

The largest development interval error was 5.34e-9 in dV/dH. These
are measurements against analytical volumes. Open CASCADE served as
a reader and integrator. Its native loft operation was not compared.

## Remaining limitations

The parallel test uses an axis cross product tolerance of 128 machine
epsilons. The area and contact tolerances use 128 epsilons times the
largest squared distance to the moving origin at either endpoint, with
an additional factor n on total double area. These are conservative
floating-point tests. They do not certify nonparallel lofts, coplanar
stacks, intersections between nonadjacent slabs, closed stacks or
smooth interpolants. The test concerns straight edges between the
vertices used by the ruled builder.

The [motion probe](../../scripts/probe_loft_motion.py) found a distinct
gradient limitation. It varies signed scale r and twist coefficient k
on an upper rectangle with map (rx−ky, kx+ry). With base area 24 mm²
the volume is 8H(1+r+r²+k²). [Raw results](loft-sections/probes.json)
cover 16 geometries at three local probe sizes. In 48 calls, 27 met
a 1e-6 maximum absolute volume gradient error gate, six exceeded it,
five raised topology errors and ten raised build errors.

- Nine build errors came from the initial geometry at r = −2 and
  k in {0, 1e-7, 1e-6}. Only k = 0 is exactly singular. The two tiny
  positive twists illustrate the conservative rejection zone.
- At r = −2 and k = 1e-4 the base shape builds. A backward probe
  of 1e-4 lands on k = 0 and fails. A smaller step succeeds.
- At r = 2 and k = 0 the sides are planar. Changing k introduces
  bilinear sides. All three probes reported a signature change.
  Two additional topology errors came from perturbing a nonzero k
  exactly onto zero. All six accuracy misses used the 1e-8 step.

At this revision the [seeding path](../../crates/dcad-core/src/seed.rs)
probed an isolated loft node. The [follow-up study](loft-motion.md)
checks analytical derivatives and the policy at representation changes.

## Cost and regressions

[Matched CPU measurements](../../scripts/profile_loft.py) used a 1.3×
upper section and 32 capture segments. Each entry is the median of
three process medians, seven warm calls after one initial call, in ms.
All matched vertex counts were unchanged. Raw process runs are
[before 1](loft-sections/before1.json), [2](loft-sections/before2.json),
[3](loft-sections/before3.json) and [after 1](loft-sections/after1.json),
[2](loft-sections/after2.json), [3](loft-sections/after3.json).

| Sides | Twist | Build and STEP before | After | Build and capture before | After |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0° | 0.0838 | 0.0826 | 0.0394 | 0.0388 |
| 4 | 75° | 0.0872 | 0.0835 | 0.590 | 0.582 |
| 16 | 0° | 0.342 | 0.290 | 0.147 | 0.138 |
| 16 | 75° | 0.360 | 0.305 | 2.47 | 2.44 |
| 64 | 0° | 1.13 | 1.04 | 0.577 | 0.554 |
| 64 | 75° | 1.20 | 1.16 | 10.25 | 9.82 |

None increased. The 16-sided STEP medians decreased by 15.3%, but
the original untwisted process medians spanned 0.297 to 0.394 ms.
Pairing by vertex ID removed coordinate conversions and a second
hash set. This measurement does not isolate that change or bound
cost for large concave loops. Peak process RSS, including dependencies,
was 677,072 KiB before and 678,348 KiB after on AMD EPYC 9V74.

The [regression record](loft-sections/regressions.json) reports 1,136
Rust tests passed, four ignored, 113 Python tests passed and five skipped
for CUDA plus nvdiffrast. All 25 prior validation reports matched after
updating the recorded metadata and timing fields. Reconstructed file
hashes matched using the [same procedure](coaxial-torus.md#cpu-cost-and-regression-checks).
This preserves the previous failure classifications as well as successes.

## Reproduce

Use the [CPU setup](../../README.md#cpu-quick-start) and a clean build
per revision. The new validators were frozen in `6df421db` with the
original `e1544a2d` kernel. Use them on that earlier checkout to produce
the before reports. The two safety scripts exit 1 on the old silent
successes. Use `d703a72a` for the corrected run and the motion probe
from this report's commit. All outputs record the revision and binary
hash where applicable. Python 3.12.14, PyTorch 2.16.0+cpu, CadQuery 2.8.0,
cadquery-ocp 7.9.3.1.1 and Rust 1.100.1 ran on Linux. Execute timing
tests separately from compilation. The [spline reproduction](spline-scales.md#reproduce)
includes the five spline checks and links to the twenty earlier rechecks.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=target/loft-review
mkdir -p "$out"
maturin develop --release --locked --uv
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/validate_loft_sections.py "$out/controls.json"
python scripts/validate_loft_intervals.py "$out/intervals.json"
python scripts/validate_loft_intervals.py "$out/reserved.json" --reserved
python scripts/probe_loft_motion.py "$out/probes.json"
for i in 1 2 3
do
    python scripts/profile_loft.py "$out/cost-$i.json"
done
```
