# Axial sections of ring tori

See [round 3](torus-difference.md) for subsequent subtraction support, adaptive sampling and limits near tangency. This report describes round 2.

**The intersection now returns an editable, closed solid in 20/20 development
cases, up from 0/20.** The [old path](axial-torus/baseline.json) explicitly
refused them. All 24 reserved geometries passed in both operand orders on
`cbb43772`, including derivatives and STEP reimport. This result covers one
kind of cut. General torus Booleans remain open.

## Construction and limits

Intersect an intact ring torus with a convex box. Exactly one outward face
must cross the tube transversely with its normal parallel or antiparallel
to the axis. The other five face half-spaces must strictly contain the whole
torus. [Recognition](../../crates/vcad-kernel-booleans/src/torus_plane.rs)
checks the support extent, plane distances and box topology. The axis cross
product must be at most 64 double-precision machine epsilons. Clearance from
tangency and from the horn-torus limit must exceed 1e-8 max(R, 1) in mm.

Let R and r be major and tube radii, n the outward cap normal, and h the
plane offset from the torus center along n. With d = √(r²−h²) and
α = acos(−h/r), the retained segment area is A = r²α + hd. Its centroid is
−2d³/(3A) along n. Rotation about the torus axis gives V = 2πRA by symmetry.
The [chart](../../crates/vcad-kernel-primitives/src/axial_torus.rs) joins
the wall and annular cap on two circles of radii R ± d. One meridian seam
runs in both directions on the wall. STEP carries all three circular edge
supports. A shortest-arc reconstruction would remove the wrong material
when h > 0. Instead the retained meridian runs through the point opposite n.
The cap and wall share the same sampling along both rims.

The [54-case safety screen](axial-torus/planes.json) now has 18 axial volume
matches, 18 explicitly uncertified oblique cuts and 18 unchanged controls.
See [round 1](torus-planes.md) for the previous outcomes. Slabs, oblique
sections, relative tilt derivatives, union and subtraction remain unsupported
by this builder. [Tests](../../tests/test_boolean_intersections.py) cover both
cap orientations, tilted tools, independent spin and translation of the
torus and rejection of stale topology when the clip disappears. They do
not establish safety across every combination of scales or subsequent edits.

## Independent checks

The [generator](../../scripts/validate_axial_torus.py) was frozen in
`5bc76b7f` before implementation. Python 3.12 seed 681934 draws r in
[0.5, 8] mm, R/r in [1.3, 6], h/r in [−0.85, 0.85], and two common
rotations in [−70°, 70°] about X then Y. Box dimensions are 6(R+r).
The reserved inputs were evaluated after the implementation commit.
Each row counts a shape and an operand order. Reversing arguments doubles
the number of calls, with 24 independent shapes.

| Evaluation | Development | Held out |
| --- | --- | --- |
| Native mesh and STEP imported into Open CASCADE | [20/20](axial-torus/dev.json) | [48/48](axial-torus/held.json) |
| Independent Open CASCADE Boolean | [20/20](axial-torus/dev-occt.json) | [48/48](axial-torus/held-occt.json) |
| Five parameters at both difference steps | [20/20](axial-torus/dev-grad.json) | [48/48](axial-torus/held-grad.json) |

Both constructions require one valid solid, both cap radii within 1e-6
relative error, relative volume error below 1e-6 and center error below
1e-5 r/2 mm for r expressed in mm. Volume integration uses tolerance 1e-9.
The native mesh must also be connected, pair every directed edge with its
reverse exactly once and match volume to 1% at 64 segments. [Edited
exports](axial-torus/edits.json) passed 20/20 after increasing R by 3%,
r by 2%, h by 0.05 times the original r, and changing both angles. Maximum
bounding coordinate error was 1.21e-7 mm or less. The largest relative cap
area discrepancy was below 1.2e-15.

The first [OCCT development check](axial-torus/occt-all-circles.json)
flagged 8/20 because it counted every closed circle in the solid. OCCT
splits the wall at its outer equator on these positive-height cuts.
The [corrected comparison](../../scripts/reference_axial_torus.py) records
every circle and checks the two on the planar face. All original solids
were valid. The native acceptance conditions and all numerical tolerances
were unchanged. CadQuery 2.8.0 with cadquery-ocp 7.9.3.1.1 serves as an
independent construction and STEP reader. These checks do not rank kernels.

| Held-out absolute discrepancy | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| STEP volume, relative | 1.05e-15 | 4.88e-15 | 1.33e-14 |
| STEP center, mm | 3.90e-15 | 1.65e-14 | 1.66e-14 |
| OCCT Boolean volume, relative | 1.33e-15 | 3.33e-15 | 4.44e-15 |
| Mesh volume, relative | 0.00208 | 0.00237 | 0.00243 |
| Mesh dV/dh vs continuous, 32 segments, relative | 0.00987 | 0.0181 | 0.0217 |
| Mesh dV/dh vs continuous, 64 segments, relative | 0.00247 | 0.00454 | 0.00545 |

## Derivatives

The [frozen plan](../../crates/vcad-kernel-tessellate/src/frozen.rs) stores
a signed fraction of the retained half angle. Its [motion](../../crates/vcad-kernel-diff/src/band.rs)
includes α′ = (h′ − hr′/r)/d. This term also contributes to the reverse
pullback and acceleration. Conditioning deteriorates as d approaches zero.
Independent plane tilt changes the intersection family. The program rejects
a seed with relative tilt even if the current pose passes the axial test.

[Validation](../../scripts/validate_axial_gradients.py) used float64 central
differences at 1e-5 and 5e-6 mm or degrees. It checks signatures and triangle
indices before comparing each of R, r, h and two common angles. At 32
segments the largest held-out component differences were below 5.74e-9
for forward velocities against fresh positions, 6.89e-9 for frozen against
fresh position derivatives and 6.61e-10 for split normal derivatives.
Reverse products with fixed random weights on positions and normals agreed
with fresh and frozen differences within 1.35e-10. Each gate was 1e-6.
Rows include maxima over parameters at each step.

For N segments in each direction, polygonal area times the discrete sweep
factor gives the mesh volume

    V_N = N sin(2π/N) R r² [N sin(2α/N) − sin(2α)] / 2.

The largest absolute error against its analytical gradient was below 1e-10
on the held-out set at both resolutions. The continuous target is
dV/dh = 4πRd. All 48 errors decreased at 64 segments and fell below 1%.
A separate [second-order test](../../crates/vcad-kernel-diff/tests/m10_second_order.rs)
moves the cap and tube radius together at three heights and checks volume
acceleration against fresh differences of the first derivative to 1e-6.
General second-order coverage remains open.

## CPU cost and regression checks

Linux x86-64, AMD EPYC 9V74, four CPU equivalents on a shared runner.
Release Rust 1.100.1, Python 3.12.14 and CPU PyTorch 2.16.0. Rayon used two
threads. OpenMP and OpenBLAS used one each. [Stage measurements](axial-torus/cost.json)
give the first call and five warm samples for a tilted five-parameter case.
The table gives warm medians in ms. Capture includes construction and
tessellation. Reverse uses both position and split normal weights.

| Segments | Build and STEP | Build and capture | Position replay | Normal replay | h velocity | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.064 | 0.479 | 0.045 | 0.068 | 0.051 | 0.439 |
| 32 | 0.055 | 1.723 | 0.083 | 0.184 | 0.185 | 1.658 |
| 64 | 0.056 | 6.097 | 0.253 | 0.598 | 0.727 | 6.044 |
| 128 | 0.062 | 24.621 | 1.044 | 2.437 | 3.072 | 25.320 |

At 64 segments warm capture ranged up to 6.22 ms and reverse to 6.74 ms.
The full Python forward medians across development cases went from 0.0345 ms
for refusals to 6.77 ms for working meshes. Peak process RSS including
imports went from 675,468 to 696,852 KiB. Held-out forward calls measured
8.01 ms median and 9.44 ms p95 with peak RSS 696,792 KiB. Concurrent tests
and library loading affect these numbers. The baseline produced no
comparable solids. Isolated construction time, memory per solid and
competitive performance remain unmeasured.

[Regression record](axial-torus/regressions.json) shows 1,120 Rust passes,
four ignored, 66 Python passes and five CUDA plus nvdiffrast skips. The
[revolution suite](revolved-c3ef2c0d.json) reproduced all 30 geometry checks
and 42 derivative rows. Only the extension hash changed. Live rendering,
simulation consumers, inverse recovery and other kernels remain unverified
for this operation.

## Reproduce

Use the [CPU setup](../../README.md#cpu-quick-start) and revision `cbb43772`.
For the historical baseline use the generator from `5bc76b7f` with the
`a3320ef3` checkout and extension. It writes the failures before exiting 1.
The original OCCT counter can be reproduced by applying the two-circle
condition to `all_circles` in the development reference.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/axial-review
mkdir -p "$out"
python scripts/validate_torus_planes.py "$out/planes.json"
python scripts/validate_axial_torus.py "$out/dev.json"
python scripts/reference_axial_torus.py "$out/dev.json" "$out/dev-occt.json"
python scripts/validate_axial_gradients.py "$out/dev-grad.json"
python scripts/check_axial_edits.py "$out/edits.json"
python scripts/validate_axial_torus.py "$out/held.json" --held-out
python scripts/reference_axial_torus.py "$out/held.json" "$out/held-occt.json"
python scripts/validate_axial_gradients.py "$out/held-grad.json" --held-out
python scripts/profile_axial_torus.py "$out/cost.json"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/validate_revolved_solids.py "$out/revolved.json"
```
