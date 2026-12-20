# Analytical motion of polygon extrusions

All **72 polygon programs** now pass the [analytical motion
criteria](../kernel-targets.md#polygon-extrusion-and-cap-closure)
at all three probe settings. The same tests used 630 local node
probes per setting before the change. Every signed edit, mesh and
STEP measurement in the three cohorts was preserved.

An additional [sliding test](#lost-motion-on-nearly-straight-walls)
found a pre-existing derivative error. A vertex can move along a
wall with little or no change to the planes. The analytical
surface derivatives alone cannot recover this motion.

## Implementation

The [old build](polygon-caps.md) at `1716dbfb` estimated the change
of extrusion surfaces from two perturbed builds for each relevant
parameter. The [new path](../../crates/solidgrad-core/src/seed/extrude.rs)
at `a446a7f6` evaluates the sketch basis, origin, points and
extrusion vector with dual numbers. It shares the normalized
line-profile evaluation with lofts. For a side from A to B with
extrusion D, the unit normal is the normalized cross product
(B − A) × D. The reference point moves with A. Caps use the
oriented frame normal and the first outer point, translated by D
for the far cap. Both use angular velocity n × dn for the unit
normal n. Spin about n has no effect on the plane constraint.

The sketch builders insert bottom and top vertices in pairs
and create the planes of each loop before the caps. Match the
second bottom point to determine whether each loop is reversed
around its first corner. Verify *every* position, surface type,
reference point, oriented normal and count before accepting the
derivatives. The bottom cap can start its traversal at a different
vertex from its plane reference point. No B-rep or tessellation
changes are needed. The work per active parameter is linear in
the number of line segments plus expression evaluation.

Curved profiles, structurally discontinuous line expressions,
ambiguous or unmatched vertices, ill-conditioned directions and
unsupported expressions retain the existing probe path. The
normal depth guard is 1e-10 mm, and the vertex and plane checks
use absolute distances below 1e-10 mm and normal differences below
1e-10. This can decline analytically tractable large-coordinate
inputs. The study uses captures with retained build history.
Captures without it can use full numerical rebuilds.

## Geometry and derivatives

The [protocol](../../scripts/validate_polygon_extrusion.py) and
[tests](../../tests/test_prism_motion.py) at `a838e762` preceded
the kernel change. The 24 development programs and seed 921463
were already regression data. Seed 134259 was evaluated only
after committing the kernel candidate. The previous extension
then evaluated the same 24 confirmation programs. All three are
now regression data.

| Cohort | Previous gradient passes at 1e-4 / 1e-6 / 1e-8 | Final passes | Worst absolute component error after |
| --- | ---: | ---: | ---: |
| [Development](prism-motion/edits.json) | 14 / 24 / 2 | 24 / 24 / 24 | 3.06e-13 |
| [921463](prism-motion/independent.json) | 11 / 24 / 0 | 24 / 24 / 24 | 2.56e-13 |
| [134259](prism-motion/confirmation.json) | 8 / 24 / 0 | 24 / 24 / 24 | 4.55e-13 |

The [development](polygon-caps/edits.json), [previous randomized
sample](polygon-caps/independent.json) and [confirmation](prism-motion/confirmation-before.json)
baselines all pass at the default 1e-6 probe. The largest error
at 1e-8 fell from 1.68e-5 to below 4.55e-13. The final gradient
vectors are identical at the three settings. Each program must
match the volume integral and every gradient component to absolute
error below 1e-6, with zero local probes and full fallback
parameters. The median maximum component error is 7.11e-14 in
the corresponding parameter units. The reference uses signed
rectangles, the tilted frame, oblique depth and a complex step
of 1e-20. Maximum mesh volume error was 4.55e-13 mm³.

All 774 parameter directions retained the same signature and
indices at ±1e-5 and ±5e-6 in parameter units. Fresh and frozen
positions and normals agreed exactly over 3,096 edits. All
144 STEP files reimported in OpenCASCADE as one valid solid with
the expected hole counts. Maximum relative volume error was
1.12e-15 and centroid error was 5.20e-15 mm. The ordinary f32
meshes passed all 3,168 base and edited calls and 648 additional
[scaled controls](prism-motion/extra-native.json). The two ordinary
entry points produced identical buffers throughout.

[Direct motion](prism-motion/directions.json) and [confirmation](prism-motion/confirmation-directions.json)
checks independently evaluate corners, then use the captured
connectivity for split normals. Base discrepancies were below
6.22e-15 mm and 9.55e-15 respectively. Use one random normalized
direction and independent position and normal loads per program
from seed 9071 plus the case ID. Compare with forward velocities
and the two reverse projections separately. The maximum position
adjoint discrepancy was 4.45e-16.

| Reference | Position velocity | Position pullback | Normal pullback |
| --- | ---: | ---: | ---: |
| Complex step, all settings | 1.07e-14 | 1.78e-15 | 7.55e-14 |
| Fresh or frozen, coordinate directions | 6.79e-10 | 1.76e-10 | 9.04e-12 |
| Fresh or frozen, mixed directions | 6.75e-10 | 1.77e-10 | 1.06e-11 |

Numbers are upper bounds on measured absolute errors. Central
differences use the two edit sizes with the default probe setting.
Coordinate test medians across programs and steps were 4.18e-10,
5.08e-11 and 2.05e-12 respectively.

## Lost motion on nearly straight walls

[Slide a station](../../scripts/probe_prism_slide.py) at (x, y)
between (0, 0) and (10, 0) along X on an 8 mm extrusion. At
x = 4 mm, the mean X of the two endpoints must have derivative
one. On both the [old](prism-motion/slide-before.json) and
[new](prism-motion/slide.json) builds this derivative is nearly
zero for all six sampled offsets from 0 through 2e-6 mm.
The five larger offsets starting at 5e-6 mm pass. Both central
differences match the explicit velocity within 3.79e-11 on
all 11 parts, with unchanged layout.

The two wall normals differ by about (1/4 + 1/6) × |y| for small
offsets in mm. At 2e-6 mm the independent component is about
8.33e-7. At 5e-6 mm it is about 2.08e-6. This straddles the
[implicit solver's](../../crates/solidgrad-diff/src/implicit.rs)
1e-6 dependence threshold. The [seam](../../crates/solidgrad-diff/src/seam.rs)
adds no material constraint for these planar walls. At zero offset
even an exact plane intersection leaves the tangential velocity
undetermined. Lowering a global tolerance would leave that case open.

[Additional variants](prism-motion/stations.json) cross outer or
inner loops, vertical or sheared and rotated parts, forward or
reversed loop and depth, and three scales (0.1, 1 and 100).
All 24 cases at each of zero and 1e-6 times the scale fail.
All 24 at 1e-4 times the scale pass. No layout changed. Fresh
and frozen velocity errors against the independent moving point
are below 3.20e-9 and projected normal errors below 2.19e-12.
Forward and reverse agree within 4.45e-16 even when both are wrong.
These extra cases remain open under the [sliding vertex
protocol](../kernel-targets.md#sliding-sketch-vertices).

## Cost on the three measured programs

One unmeasured capture precedes each timed derivative call.
The velocity parameter is shear Y. The combined reverse call
uses positions and split normals with loads from seed 237. The
replay edit is +1e-5 mm in shear Y. Use 32 circle segments and
two height intervals. Each [process](../../scripts/inspect_polygon_caps.py)
records an initial call and five warm calls per stage. The table
shows the median of the three warm medians in ms, before → after.

| ID | STEP build | Capture | Replay | Normal replay | Velocity | Reverse |
| --- | --- | --- | --- | --- | --- | --- |
| 14 | 0.214 → 0.214 | 0.125 → 0.133 | 0.054 → 0.053 | 0.057 → 0.056 | 0.210 → 0.034 | 0.603 → 0.161 |
| 18 | 0.302 → 0.300 | 0.192 → 0.182 | 0.073 → 0.075 | 0.082 → 0.080 | 0.223 → 0.048 | 0.789 → 0.184 |
| 20 | 0.284 → 0.281 | 0.176 → 0.179 | 0.075 → 0.069 | 0.074 → 0.074 | 0.247 → 0.050 | 0.785 → 0.198 |

Peak process RSS including Python was 655.8–659.4 MiB before and
654.8–656.4 MiB after. A [paired follow-up](prism-motion/paired.json)
alternated worker order for 12 batches per program. The median
ratios of new to old warm times for velocity were 0.165, 0.200
and 0.208 respectively. For reverse they were 0.279, 0.263 and
0.284. All 36 batches improved on both derivative measures.
Individual velocity ratios ranged from 0.139 to 0.247 and reverse
ratios from 0.191 to 0.600. Removing the two perturbed builds per
active extrusion parameter affects these calls directly. Other
stages had median ratios between 0.923 and 1.010. These timings
cover only three small line profiles on this CPU.

## Regressions and reproduction

The [feature screen](prism-motion/features.json) matches all 13
previous results. Of 39 [derivative checks](prism-motion/feature-seeds.json),
only the three extrusion records changed. Each reports one
analytical step, zero local probes and a 612 mm² volume derivative
on the L profile. Three new tests failed on the original extension.
The candidate passed all five, including the arc fallback,
invalid depth and incompatible capture checks.

The [web](prism-motion/web.json), [single](prism-motion/single.json),
[mixed](prism-motion/mixed.json), [square](prism-motion/squares.json)
and [bore](prism-motion/bores.json) comparisons reproduce 23 prior
reports after accounting for metadata and timings. This includes
the ten flat-base changes among 3,216 web edits. The [audit](prism-motion/audit-failures.json)
retains the 40 earlier stock 7 changes. The two [historical
differences](polygon-caps.md#regression-checks) still trigger the
older equality checks. Their [gradient](prism-motion/paired-control.json)
and [native counts](prism-motion/native-control.json) match round 30
exactly. [Suite record](prism-motion/suites.json) covers the
revisions, hashes, ignored tests and skips. Rust passed 1,155 tests
with four ignored. Python passed 232 with five CUDA and nvdiffrast skips.

The CPU release host used four AMD EPYC 9V74 vCPUs, Linux x86-64,
Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0 CPU, CadQuery 2.8.0
and cadquery-ocp 7.9.3.1.1. Installed extension path
`python/dcad/_dcad.abi3.so`, SHA-256 prefixes `017f7457` and
`aa56e56a`. A report's Git revision is HEAD when run. Archived
extensions are identified separately by hash. Rebuilds elsewhere
may produce different hashes. The native example was rebuilt
by the test suite. Both builds produced identical rows on the
2,112 development and seed 921463 checks. Use the scripts at this checkpoint
and a fresh directory. Run timings without concurrent jobs.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review-prism
d=$t/results
mkdir -p "$d" "$t/rows" "$t/src" "$t/wheels"
git archive 1716dbfb Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$t/src"
(cd "$t/src" && maturin build --release --locked --compatibility linux -j 2 --out ../wheels)
python -m zipfile -e "$t"/wheels/*.whl "$t/oldpkg"
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_prism --example inspect_square_pair
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The old extension fails the new analytical requirement. The two
slide runs and the additional station test also exit 1. Run in
Bash with automatic exit on error disabled to keep all evidence.

```bash
(
    export PYTHONPATH="$PWD/$t/oldpkg"
    python -m pytest -q tests/test_prism_motion.py
    python scripts/validate_polygon_extrusion.py "$d/confirmation-before.json" --confirmation
    python scripts/probe_prism_slide.py "$d/slide-before.json"
    for i in 1 2 3; do
        python scripts/inspect_polygon_caps.py "$d/before-$i.json" --mode cost
    done
)
python scripts/validate_polygon_extrusion.py "$d/edits.json"
python scripts/validate_polygon_extrusion.py "$d/independent.json" --reserved
python scripts/validate_polygon_extrusion.py "$d/confirmation.json" --confirmation
python scripts/validate_prism_directions.py "$d/directions.json"
python scripts/validate_prism_directions.py "$d/confirmation-directions.json" --confirmation
for mode in dev reserved extra confirmation; do
    python scripts/inspect_polygon_caps.py "$d/$mode-native.json" --mode "$mode"
done
python scripts/probe_prism_slide.py "$d/slide.json"
python scripts/validate_prism_stations.py "$d/stations.json"
python scripts/probe_kernel_features.py "$d/features.json"
python scripts/probe_feature_seeds.py "$d/feature-seeds.json"
for i in 1 2 3; do
    python scripts/inspect_polygon_caps.py "$d/after-$i.json" --mode cost
done
python scripts/profile_polygon_caps.py "$d/paired.json" "$t/oldpkg"
python scripts/check_prism_motion.py "$d" --motion-only
```

Run the opening regressions. The paired and bore scripts return
nonzero on the two documented historical differences after
writing their outputs. The last command verifies both differences
against the cap checkpoint and inventories the separate negative
station results.

```bash
bash scripts/recheck_web_edits.sh "$t/web"
bash scripts/recheck_paired.sh "$t/mixed"
bash scripts/recheck_bores.sh "$t/bores"
cp docs/results/bore-costs/audit.json "$t/rows/"
python scripts/probe_unequal_replay.py --failures --group audit "$t/rows/audit-failures.json"
cp "$t/rows/audit-failures.json" "$d/"
python scripts/validate_bore_rows.py "$t/rows/dev.json"
python scripts/validate_bore_rows.py "$t/rows/reserved.json" --reserved
python scripts/probe_flat_bore.py "$t/rows/flat.json"
python scripts/check_bore_rows.py "$t/rows" --probe target/release/examples/inspect_square_pair
python scripts/record_cap_rechecks.py "$t" "$d"
python scripts/check_prism_motion.py "$d"
```
