# Stable helix caps and accurate mesh volume derivatives

The [clearance study](helix-clearance.md) left 50 changed
layouts on 96 signed edits and seven inaccurate volume slopes
on four valid tubes. [Reproduction](helix-layout/base.json.gz)
at `5de18907` matches all four archived records exactly.

The [v1.79 helix evaluation](../kernel-targets.md#helical-sweep-cap-stability-and-volume-derivatives)
reserved seed 801483 before tuning. The [new cases](helix-layout/draw.json.gz)
ran after committing native candidate `dc5a54b2`. The later
operation sample has a separate protocol. Both draws are now
regression data.

## Two distinct causes

The planar fan heuristic ranked corners by angle and adjacent
chord lengths. On a circle, mathematically equivalent corners
changed rank under roundoff. A [tube panel](../../crates/solidgrad-sweep/src/helical_tube.rs)
now carries its identity through sewing. Adding an inner loop
clears the intact panel flag. If a planar cap has no holes
and all of its edges are cross sections of intact panels, the
[tessellator](../../crates/solidgrad-tessellate/src/lib.rs)
starts the fan at the first loop station. The existing winding
and coverage checks still apply. Rust code constructing a
`Face` literal directly must supply the new `helical_panel`
field. Ordinary face creation initializes it to false.

Those planar diagonals did not explain the poor height
derivatives. To isolate curvature effects, an [independent
grid experiment](../../scripts/probe_helix_grid.py) samples
the exact helix and normal disk formula directly in PyTorch.
It varies section and path subdivisions separately at all four
clear settings, then differentiates signed tetrahedral volume.
There are 15 grids and four connectivity choices per setting.
The [measurements](helix-layout/grid.json.gz) give these
worst relative errors at 48 section samples.

| Path steps per panel | Diagonals | Volume | Height derivative | Turns derivative |
| ---: | --- | ---: | ---: | ---: |
| 6 | Fixed | 0.527% | 7.957% | 1.031% |
| 6 | Alternating by row | 0.537% | 0.537% | 1.048% |
| 8 | Fixed | 0.419% | 5.943% | 0.703% |
| 8 | Alternating by row | 0.427% | 0.427% | 0.715% |
| 18 | Fixed | 0.310% | 2.516% | 0.366% |

Neighboring section rings are rotated relative to one another.
Using the same diagonal on every nonplanar cell biases volume
sensitivity to rise. Alternating pairs of rows cancels most of
the bias. With six steps, turns still misses the 1% target.
The implemented rule takes at least the circle setting divided
by six, rounds up to an even path count and respects the path
minimum. This gives eight intervals instead of six at 48.
The reference grid and native meshes for the old and new rules
agree within 1.25e−10 relative on the 40 volume and derivative
values. The ordinary mesh, shared edges and differentiable
capture use the same sampling policy.

## Native results

| 48 segments | Previous four | [Same four](helix-layout/dev.json.gz) | [Six reserved](helix-layout/draw.json.gz) |
| --- | ---: | ---: | ---: |
| Signed edits retaining layout | 46/96 | 96/96 | 144/144 |
| Fresh and frozen directional passes | 20/48 | 48/48 | 72/72 |
| Maximum relative mesh volume error | 0.527% | 0.428% | 0.430% |
| Maximum relative height slope error | 7.958% | 0.428% | 0.430% |
| Maximum relative turns slope error | 1.032% | 0.715% | 0.720% |

Both radii pass the 1% gate throughout. The compatibility pitch
derivative stays zero. All accepted directions use native seeds.
Positions and split normals agree exactly between fresh builds
and frozen replay. The maximum velocity error is 4.33e−8, the
maximum contraction error is 2.60e−10 and the largest position
adjoint discrepancy is 1.73e−15. Steps are 10⁻⁵ and 5 × 10⁻⁶
for the five direct and one mixed direction. A change in the
number of spline panels still requires a fresh capture.

The [original](helix-layout/original.json.gz) and [previously
reserved](helix-layout/reserved.json.gz) clearance tests still
refuse all 14 overlaps at capture and export. All ten clear
controls and [six new solids](helix-layout/layout.json.gz)
pass STEP reimport with no OCCT self-intersections. Maximum
relative STEP volume error is 3.12e−11. The [display test](helix-layout/display.log.gz)
compares both triangle counts and volumes on straight, circular,
positive and negative turn cases, including odd minimum counts.

## CPU cost

The extra path rows increase the common two-turn mesh from
4,944 to 6,576 vertices. The [old](helix-layout/old-time.json.gz)
and [new](helix-layout/time.json.gz) runs at 48 segments use one
warmup and five repeats on each original program. The 20
clear measurements give the following medians in milliseconds.

| Operation | Previous | Paired rows |
| --- | ---: | ---: |
| Build | 0.285 | 0.289 |
| Capture | 38.14 | 48.60 |
| Forward including capture | 38.98 | 49.50 |
| Volume reverse | 10.81 | 13.50 |

**Forward costs 27% more and reverse 25% more.** Both exceed
the investigation threshold. Solid construction is essentially
unchanged. The 33% increase in samples and corresponding
triangles adds work in capture and the pullback. The six-row
control in the grid experiment quantifies why retaining that
density falls short. Reducing this overhead remains open. Peak
RSS including imports rose from 729,760 to 731,236 KiB.

## Operation survey

The [survey](../../validation/occt_inner/operations.py) includes
the missing bicubic roof. An independent OCCT Bézier face is
sewn to five planar faces. Integrating a single interior
Bernstein basis over the 12 × 10 mm base gives a slope of
7.5 mm². The measured mesh value is 7.49908 mm². STEP volume
is 1222.5 mm³, matching the independent reference.

All [28 examples](helix-layout/survey.json.gz) and all
[56 scalar variations](helix-layout/sample.json.gz) passed
the existing 128-segment geometry, STEP, frozen, fresh and
OCCT gates. The [variation protocol](../kernel-targets.md#operation-survey-beyond-the-original-dimensions)
was committed as `ac63051a` before running seed 807024.
For each varied example take the largest derivative error
relative to its allowed tolerance over the ten observables
and both step sizes. For OCCT the median, p95 and maximum
ratios were 0.0000246, 0.469 and 0.526. The corresponding
maxima were 0.00221 for frozen and 0.000462 for rebuilt
differences. This is limited to the same feature programs
with one scalar changed in each. Multi-feature histories
need separate testing.

## Finishing a bore after drilling

The [multi-feature screen](helix-layout/rims.json.gz) drills
a radius 2 mm hole at (8, 7) in a 20 × 15 × 10 mm plate.
Optionally round all four vertical edges by 1.5 mm first.
Request a 0.25 or 1 mm chamfer or fillet near (10, 7, 10),
a point on the upper circular rim. OCCT selects that circle
by length and height. The analytic chamfer removes
π(rc² + c³/3) for bore radius r and setback c. Integrating
the quarter-circle fillet profile gives a loss of
π[2rc²(1−π/4) + c³(5/3−π/2)].

Both unfinished controls agree with the analytic volumes.
All four finishes on the rounded plate refuse. On the plain
plate **four valid STEP files have the wrong geometry**.
For example, the 1 mm chamfer removes 10 mm³ instead of
7.33038 mm³. Its mesh reports −20 mm² for the size slope
instead of −15.708 mm². Each plain finish has 1,542 planes
and one cylinder. The intended chamfer adds a cone and the
intended fillet adds a torus. The [near selector](../../crates/solidgrad-core/src/program.rs)
resolves a planar edge whenever it finds one before considering
curved rims. This is a safety issue for the next milestone.

## Checks and reproduction

The [Rust suite](helix-layout/rust.log.gz) passed 1,190 tests
with four ignored. The display integration test ran separately.
The [first Python run](helix-layout/python.log.gz) passed 503
and missed the mug timing gate during compilation, 29.13 ms
against 25 ms. The [three focused reruns](helix-layout/mug.log.gz)
and [idle suite](helix-layout/idle.log.gz) passed with unchanged
limits. The idle suite passed 504 tests, skipping 13 optional
joined-build and five GPU tests. No GPU benchmark was run.

See the [manifest](helix-layout/manifest.json) and
[audit](helix-layout/audit.log.gz). Build `5de18907` first
in a separate checkout and point `old` to its absolute `python`
directory. Build the current checkout last with the same
command. Native changes are in `dc5a54b2`. Use the final
scripts for all runs. Run timings alone.

```bash
t=target/recheck80
mkdir -p "$t"
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
sha256sum "$old"/dcad/*.so python/dcad/*.so
cargo test --release --locked --no-fail-fast -j 2
cargo test --release --locked -p vcad-kernel-sweep --test helix_layout
python -m pytest -q tests/test_helix_clearance.py
python -m pytest -q -rs tests
PYTHONPATH="$old" python scripts/probe_helix_motion.py "$t/base.json"
python scripts/probe_helix_grid.py "$t/grid.json"
python scripts/probe_helix_motion.py "$t/dev.json"
python scripts/probe_helix_motion.py "$t/draw.json" --layout
python scripts/probe_helix_clearance.py "$t/original.json"
python scripts/probe_helix_clearance.py "$t/reserved.json" --reserved
python scripts/probe_helix_clearance.py "$t/layout.json" --layout
python validation/occt_inner/operations.py "$t/survey.json" --frozen-steps 1e-5 5e-6
python validation/occt_inner/operation_sample.py "$t/sample.json"
python scripts/probe_bore_rims.py "$t/rims.json"
PYTHONPATH="$old" python scripts/probe_helix_motion.py "$t/old-time.json" --time
python scripts/probe_helix_motion.py "$t/time.json" --time
python scripts/check_helix_layout.py "$t"
python scripts/check_helix_layout.py docs/results/helix-layout
```
