# Perpendicular drilling through round stock

Round 62 tested code `933f9e7f` against `54bea921` with the default
CPU extension. The [v1.61 STEP gates](../kernel-targets.md#perpendicular-hole-through-round-stock)
now pass on all four original cuts. Two other issues remain open.
A very thin ligament can defeat the Boolean before export, and the
native derivative moves vertices differently from a fresh build.

## Original failures

The [baseline](joined-volume/cross.json) reproduced exactly apart from
the recorded revision. All four STEP files passed OpenCASCADE validity
both before and after the change. The trim column is maximum distance
to any adjacent support in mm at 17 fractions of each edge. Volume
is absolute relative error against the integral of the solid.

| Drill Y (mm) | Old trim | New trim | Old volume | New volume |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 9.78e-4 | 2.04e-14 | 1.73e-5 | 2.81e-12 |
| 0.35 | 9.78e-4 | 2.70e-12 | 1.73e-5 | 2.80e-12 |
| 1.5 | 9.78e-4 | 7.37e-11 | 1.65e-5 | 2.59e-12 |
| 3.4 | 9.78e-4 | 8.55e-11 | 1.28e-5 | 4.01e-13 |

### What changed

- The [intersection routine](../../crates/vcad-kernel-booleans/src/ssi.rs)
  samples the two analytic branches around the drill. Its old 87-step
  grid missed the bottom seam. Interpolating the drill profile there
  placed vertices up to 0.000546 mm off the stock. Round this grid up
  to a multiple of four and include the actual drill seam even when
  its reference frame is rotated. This changes the mesh. For example
  the 0.35 mm case went from 780 vertices to 492.
- For stock radius R, drill radius r and signed offset d, the
  [STEP reconstruction](../../crates/vcad-kernel-step/src/reconstruct/transverse.rs)
  uses coordinates `y = d + r sin(t)`, `z = r cos(t)` and
  `x = ±sqrt((R-y)(R+y))` relative to the stock axis at drill height.
  Adjacent surfaces identify the pair. The ordered vertices must stay
  on one branch, progress monotonically and cover at most one turn.
  The writer shares a spline between both loops using the existing
  vertices. A split that leaves an isolated edge gets the same checks.
- A second error survived a fix to the intersection alone. The
  [stock patch splitter](../../crates/vcad-kernel-booleans/src/cyl_band.rs)
  joins the extremes of a loop to existing cap samples. Straight
  lines in the unrolled wall are helices in space unless they follow
  a generator or a parallel. Reconstruct the diagonal partitions
  touching the ring on a common stock surface. Preserve the straight
  seam and the four aligned generators at Y = 1.5 mm.
- The writer matches position and two derivatives at the ends of
  each quintic Bézier span, bisecting in angle when necessary. For
  each cylinder it forms all degree-ten Bernstein coefficients of
  squared radial distance minus radius squared. Bounding their
  magnitudes by radius times 1e−9 mm bounds radial error throughout
  the span in exact arithmetic. The branch sign must also hold over
  the control hull. These are floating-point tests before STEP
  serialization. They do not certify topology, importer behavior
  or a global Hausdorff bound. Failure to verify a recognized ring
  yields an export error. The method covers paired perpendicular
  through intersections with strict clearance. Skew cylinders,
  partial overlaps, arbitrary orphan chains and exact tangency are
  outside this result.

## Expanded development set

[34 configurations](cross-drill/cases.json.gz) use a 5 mm radius,
16 mm tall stock and a 14 mm long drill centered at Z = 8 mm.
Both X directions use Y = 0 and ±0.35, ±1.5, ±3.4, ±3.49,
±3.4999 and ±7 mm. Eight more cases spin the drill seam 19°
at Y = 0.35 and −3.4 mm, before and after a radius edit from
1.5 to 1.38 mm. Inputs are deterministic development cases.

| Check | Passed / attempted | Details |
| --- | ---: | --- |
| Direct STEP | 30 / 34 | 26 cuts and 4 separated controls |
| Capture STEP | 60 / 68 | 24 and 48 segments, height segments 1 |
| Mesh volume within 1% | 56 / 68 | 52 cuts pass, 4 coarse separated failures and 8 refusals |
| Independent OCCT cut | 32 / 34 | All valid, two off-support trims |
| Existing blend and parallel controls | 172 / 172 | 76 clear accepted, 96 contacts or overlaps refused as expected |

Every accepted state gave byte-identical STEP on all three routes.
The raw entity check requires cyclic vertex references, opposite
uses of every edge and one repeated seam. All 90 reimports passed
the solid, surface, volume and trim gates. On 30 direct exports
the median and maximum trim distances were 7.37e−11 and 3.14e−10 mm.
Relative volume error was 4.01e−13 median and 2.88e−12 maximum.
Each cut also covered a full turn on each sign, checking the intended
stock and drill equations at 65 fractions per intersection edge
(maximum 3.15e−10 mm). Mesh volume error reached 0.0208% on cuts.
For separated controls it remained 1.1384% at 24 segments and
0.2853% at 48.

All four cases at |Y| = 3.4999 mm reached `WatertightnessSwap` and
were refused by exact mode on all routes. At −3.4999 mm, both
independent OCCT cuts exceeded the 1e−6 mm trim limit, reaching
5.04e−5 mm. The comparison is with these constructions only.
The reference subtracts the integral of the product of the two
chord lengths. Direct quadrature warned of roundoff near the
thinnest wall. Substituting `y = d + r sin(t)` changed the reference
by at most 8.09e−9 mm³ there and 2.28e−13 mm³ elsewhere.
All OCCT volumes agree within 1.52e−10 relative.

Single observations under concurrent compilation gave median and
maximum direct export times of 18.2 and 26.9 ms. Capture plus export
took 19.2 and 45.2 ms at 24 and 19.3 and 48.5 ms at 48. These include
Python and file or buffer handling. The median file size was
148,706 bytes. No speed comparison or isolated memory claim.

## Radius motion

The [motion screen](cross-drill/slope.json.gz) uses the same programs
at both resolutions. All 60 accepted base meshes were closed with
positive corner orientation. The mesh volume derivative passed all
60 comparisons with the integral of negative stock chord length
over the drill circumference. Worst error was 0.378% relative on
cuts and zero on separated stock. Central differences of the solid
integral agreed with that reference within 9.82e−8 mm². The native
position adjoint agreed with forward contraction within 5.56e−17.

Vertex motion fails a stronger check. Of 120 central stencils
at steps 5e−6 and 1e−6 mm, 16 stationary controls passed. At
|Y| = 1.5 mm all 16 stencils encountered a changed layout or failed
build. Across 240 signed edits, 208 retained layout, 12 changed
layout while retaining the signature, 16 triggered a topology
error on replay and 4 failed the fresh build. In the other 88
cut stencils both frozen and fresh differences disagree with
native velocity. Maximum component error ranges from 0.0273 to
6.67 mm/mm. Seeded position and normal pullbacks missed by up to
0.112 and 0.0263 respectively for the chosen random weights.

Both cylinder constraint rows hold to 4.18e−14 on the base trims.
The [implicit solver](../../crates/vcad-kernel-diff/src/implicit.rs)
leaves the remaining tangential motion at minimum norm. The
intersection builder keeps angle fixed under a radius edit. Thus
`dy/dr = sin(t)`, `dz/dr = cos(t)` and `dx/dr = -y sin(t)/x`.
That independent prediction agrees with fresh differences within
4.94e−7 on all 88 comparable cut stencils. A material-angle rule
needs explicit scope, forward and reverse support, and tests for
the seam and changes in sampling. This checkpoint does not fix
that derivative.

## Reproduction

Use the default CPU environment and the [suite manifest](cross-drill/suites.json).
Run the historical screen on `54bea921`, then use the implementation
at `933f9e7f` with the motion and audit scripts from this report's
commit. Write to a fresh results directory. The audit accepts
uncompressed JSON there or the compressed archive in this repository.

```sh
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/cross-drill
mkdir -p "$out"
python scripts/probe_cross_drill.py "$out/screen.json"
python scripts/validate_cross_drill.py "$out/cases.json"
python scripts/probe_cross_drill_motion.py "$out/slope.json"
python scripts/validate_blend_contact.py "$out/blend.json" --mode static
python scripts/validate_blend_contact.py "$out/blend-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard.json" --mode static
python scripts/validate_bore_web.py "$out/guard-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard-confirm.json" --mode static --confirm
python scripts/check_cross_drill.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The default build passed 116 STEP tests and 1,167 tests in the
full Rust run (4 ignored). Python passed 369 with 18 skipped,
including 13 optional joined-path tests and 5 CUDA/nvdiffrast
checks. This run did not evaluate those paths.
