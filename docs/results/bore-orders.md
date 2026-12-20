# Round 83 · Finish a rim before or after an independent cut

Two parallel through holes on a rectangular or vertically
rounded plate can now be drilled in either order, with a
constant chamfer or fillet on either end of one hole.
The [prior release](bore-orders/base.json.gz) refused eight
of twelve programs. It accepted the four programs that
finished the first hole before the second cut, but the two
fillet size slopes missed the 1% target at 1.0285% error.
All twelve now pass.

## Results

A is the treated opening, B the other opening and F the
finish on A. Each set includes ABF, BAF and AFB with sharp
or rounded exterior corners and either finish. The
[reserved protocol](../kernel-targets.md#independent-through-bores-and-operation-order)
was committed at `3fee8dbd` before implementation. The
additional twelve programs draw new centers, radii and
setbacks, drill downward, treat a lower rim and rotate and
translate the finished part. Seed 836927 was first evaluated
after the development checks passed with native `3ffd79ea`
and driver `324cf856`.

| Cohort | Nominal and edited builds | Direct and retained STEP | Direction pairs | Density checks |
| --- | ---: | ---: | ---: | ---: |
| Original | [84/84](bore-orders/geometry.json.gz) | 168/168 | [96/96](bore-orders/motion.json.gz) | [48/48](bore-orders/density.json.gz) |
| Reserved | [84/84](bore-orders/reserved-geometry.json.gz) | 168/168 | [96/96](bore-orders/reserved-motion.json.gz) | [48/48](bore-orders/reserved-density.json.gz) |

At each base and on separate ±2% edits to each of three
dimensions, both STEP paths produced one valid solid with
the expected surface inventory and full circumferences on
the correct cylinders and transition. Reserved imports are
moved back into the reference frame for inspection. The
independent CadQuery 2.8.0 reference always finishes A
before cutting B. Maximum relative export volume discrepancy
was below 7 × 10⁻¹⁶ and centroid distance was below 10⁻¹⁴ mm
at these dimensions. Both sides use OCCT to integrate
the solids. This measures agreement in this study.

At 48 segments, the maximum mesh volume error was 0.006%.
The largest relative volume slope errors were 0.079% for
A, 0.114% for B and 0.557% for F. All builds used native
seeding. On nominal dimensions the [motion checks](../../scripts/probe_bore_orders.py)
cover three coordinate directions and (2,−1,2)/3 at 10⁻⁵ and
5 × 10⁻⁶ mm. Fresh and frozen layouts, point velocities
and contractions of positions and normals passed with
worst error below 8.6 × 10⁻¹⁰. All meshes closed with
positive orientation at 24, 48, 128 and 256 segments.
The [audit](bore-orders/fullcheck.log.gz) also verifies
the earlier 120 single-hole builds and 144 directional pairs.

## What changed

The [rim selector](../../crates/solidgrad-fillet/src/bore.rs)
uses each loop's twin to identify the correct wall, compares
all four rims and checks expansion against the perimeter
and the other opening. The frozen signature identifies the
chosen wall so switching between equal holes requires a new
capture. The [native seed](../../crates/solidgrad-core/src/seed/bore.rs)
can follow either tool. Only one finish is supported.

The [original failing test](bore-orders/first.log.gz) found
3,200 triangles on the fillet before the next cut, 2,400
after it. Losing the finish record reduced the quarter-arc
subdivision count from 16 to 12. The [Boolean checks](../../crates/solidgrad-booleans/src/rounded_bore.rs)
now compare the existing analytic frames and oriented loops
after sewing. Only an intact finish with a new, separate
cylinder touching both caps receives the same sampling rule.
The second tool's wall stays separate from the exterior
rounded stock frames.

The [initial web screen](bore-orders/web.json.gz) still
refused AFB for 16 positive gaps. The infinite cone or torus
can intersect the cylindrical tool outside the finite band.
For an intact band, bound the distance to the drill axis by
subtracting the maximum rail radius and the maximum axial
offset times the sine of the axis angle from the distance of
the bore origin to that line. Require the result to exceed
the drill radius plus a tolerance and roundoff margin.
The [retest](bore-orders/contact.json.gz) at the original plate
dimensions and 48 segments passes all 48 direct STEP and
mesh checks at 10⁻⁷, 10⁻⁵, 0.001 and 0.01 mm gaps. The
other 60 trials refuse on both paths, including 36 contacts
or overlaps and 24 positive gaps of 5 × 10⁻¹⁰ or 5 × 10⁻⁹ mm.
The smallest accepted gap is a numerical test case. No
manufacturing tolerance is implied.

## Recovering dimensions from mass properties

[Eight synthetic fits](bore-orders/recovery-complete.json.gz)
use known plate and feature placement. The three inputs to
the solver are volume and first volume moments about x=8 and
z=5 mm from the OCCT reference. The target dimensions are
(2, 1.5, 0.5) mm and the common starting point is
(1.8, 1.65, 0.4) mm. [Newton iterations](../../scripts/probe_bore_fit.py)
use fresh mesh autograd Jacobians and a maximum coordinate
step of 0.2 mm. All eight solves reached the numerical
residual goal in five evaluations even though mesh counts
changed. This controlled test is independent of the renderer.

| Method | All three dimensions within 10⁻⁴ relative | Worst relative dimension error | STEP meets intended volume and centroid |
| --- | ---: | ---: | ---: |
| 48 segments | 0/4 | 0.2768% | 0/8 |
| 128 segments | 1/4 | 0.0695% | 0/8 |
| Two-resolution estimate | 4/4 | 0.00473% | 4/8 |

Every fitted and edited STEP preserves the parameters
actually supplied. Each entry includes a +0.05 mm finish
edit. The last column checks the **intended** dimensions,
with limits of 10⁻⁶ relative volume and 10⁻⁵ mm centroid
distance. A post-hoc estimate (4q₁₂₈−q₄₈)/3 reduces bias
on these four development parts. The effective sampling
density need not double on every surface. Both rounded
plates still miss the intended volume gate. The next study
will compare continuous mass properties with mesh losses
before drawing broader conclusions about recovery.

## Reproduction

Python 3.12.14, CPU Torch 2.16.0, Rust 1.100.1. The
[manifest](bore-orders/manifest.json) records both binaries,
revisions and compressed file hashes. For the old timings
save the package built at `d9c16698` in `$prior/dcad`. The
baseline uses that revision's driver. The diagnostic web
screen used an intermediate working tree before adding
the separation bound. The final drivers and checker ship
with this report.

```bash
source /workspace/activate.sh
cd /workspace/differentiable-cad-kernel
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/check-orders
mkdir -p "$t/single"
maturin develop --release --locked --uv
for mode in geometry motion density; do
    python scripts/probe_bore_orders.py "$t/$mode.json" "$mode"
done
python scripts/probe_finish_web.py "$t/contact.json"
python scripts/check_bore_orders.py "$t" --development
for mode in geometry motion density; do
    python scripts/probe_bore_orders.py "$t/reserved-$mode.json" "$mode" --reserved
done
python scripts/check_bore_geometry.py "$t/single/geometry.json"
python scripts/check_bore_geometry.py "$t/single/displaced.json" --seed 811303
python scripts/check_bore_geometry.py "$t/single/reserved.json" --seed 821097
python scripts/probe_bore_finish.py "$t/single/motion.json"
python scripts/probe_bore_finish.py "$t/single/moved.json" --seed 811303
python scripts/probe_bore_finish.py "$t/single/independent.json" --seed 821097
python scripts/probe_bore_density.py "$t/single/density.json"
python scripts/probe_bore_rims.py "$t/single/original.json"
python scripts/probe_bore_rims.py "$t/single/outer.json" --outside
python scripts/probe_bore_fit.py "$t/recovery-complete.json"
python scripts/check_bore_orders.py "$t"
python scripts/check_bore_orders.py docs/results/bore-orders
python -m pytest -q tests/test_bore_orders.py tests/test_bore_rim_selection.py
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
PYTHONPATH="$prior" python scripts/time_bore_orders.py "$t/previous.json" --early-finish-only
python scripts/time_bore_orders.py "$t/time.json"
```

The [focused run](bore-orders/foc2.log.gz) passed 40 tests.
[Python](bore-orders/python.log.gz) passed 544 with 13 optional
joined-study skips and five GPU skips. This study does not
verify arbitrary oblique cuts, more than two openings with
a finish, multiple finishes, noisy metrology or comparative
performance against commercial systems.
[Rust](bore-orders/rust.log.gz) passed 1,195 tests with four
ignored.

## CPU cost

The [prior](bore-orders/previous.json.gz) and
[current](bore-orders/time.json.gz) measurements use separate
processes after the regression suites finished. Each column
gives median forward and reverse milliseconds from 12 shuffled
repeats after warmup. Forward includes construction, capture,
positions and normals. Reverse differentiates the volume with
respect to all three dimensions. Only AFB succeeded before.

| Plate and finish | Previous AFB | AFB | ABF | BAF |
| --- | ---: | ---: | ---: | ---: |
| Sharp chamfer | 26.75 / 2.10 | 27.19 / 1.89 | 25.46 / 1.88 | 26.34 / 1.99 |
| Sharp fillet | 39.77 / 3.42 | 36.84 / 3.42 | 29.53 / 3.44 | 30.48 / 3.49 |
| Rounded chamfer | 32.43 / 2.67 | 31.39 / 2.44 | 31.08 / 2.54 | 30.62 / 2.39 |
| Rounded fillet | 49.61 / 4.27 | 44.42 / 4.01 | 34.91 / 3.90 | 36.57 / 3.99 |

The restored AFB fillet adds 400 vertices on sharp stock and
404 on rounded stock. The two early fillet builds still take
longer than finishing after both cuts in this sample. The
prior comparison includes changes to both the cap mesh and
the fillet. This small timing run cannot isolate their costs.
