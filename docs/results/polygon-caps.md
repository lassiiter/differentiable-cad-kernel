# Closed polygon caps through edits

All **2,064 signed edits** on 48 extrusions now retain closed meshes
and matching indices, up from 1,214. No earlier edit pass was lost.
Both ordinary f32 entry points also agree on all 2,760 calls tested.
The [closure and correspondence gates](../kernel-targets.md#polygon-extrusion-and-cap-closure)
pass for this family. The third gate, analytical motion, stays open.
The kernel still probes the extrusion node numerically.

## Failure and repair

The [baseline](polygon-extrusion-baseline.md) showed two parts with
correct volumes and eight exposed directed edges each. An edge on
each flat cap crossed two intermediate stations along aligned
square holes. The wall and adjacent cap triangles used three short
edges. The cap opposite them used a single long edge. A post-weld
display repair could hide the opening. The legacy entry point and
differentiable capture retained it.

| Stage | Development edits | Extra controls with open legacy mesh | Extra controls with wrong display winding |
| --- | ---: | ---: | ---: |
| Baseline `b29cdeb8` | 629/1,032 | 130/648 | 2/648 |
| [Collinear chains](polygon-caps/chain/) `2c4044b0` | 701/1,032 | 13/648 | 7/648 |
| [Boundary order](polygon-caps/front/) `aa3f862b` | 1,032/1,032 | 0/648 | 0/648 |
| [Final](polygon-caps/) `b47a1c7c` | 1,032/1,032 | 0/648 | 0/648 |

The first repair generalized [conform_planar_bridges](../../crates/solidgrad-tessellate/src/lib.rs).
Order all collinear stations by projected distance on the long
edge. Require one exposed edge on each consecutive interval, no
previous use of the proposed spokes, consistent winding and room
in the expected triangle count. This closed the 93 original open
meshes, including edits. But triangulation still changed on 331
edits, and seven rotated controls gave nonpositive signed areas
in f32. This repair alone was insufficient.

The [second approach](../../crates/solidgrad-tessellate/src/planar_cap.rs)
advances from directed boundary edges. Material lies to the left.
Choose the first outstanding edge and then the first feasible third
corner by station index. This choice is independent of the order of
nearby coordinates in world space. Require an empty triangle,
including its edges, positive orientation in the chart and after
f32 storage, and no intersection with ring constraints or previously
added diagonals. Consume each directed edge once and add the reverse
of each new diagonal to the outstanding set. Only accept the result
if all rings are consumed and the triangle count and summed area
match the polygon with its holes.

The search costs up to cubic time and uses one 64-bit adjacency
mask per station. It applies to holed planar caps with at most
64 boundary stations after the existing specialized ring path.
Other caps and failed candidates retain the general
[Earcut](https://github.com/mapbox/earcut) path with the chain
repair. The directed-edge construction is related to the
[advancing front technique](https://doi.org/10.1002/nme.1620250103).
It uses existing vertices only. The projected tolerance is 1e-12
times squared chart span measured from the first point. Flattening
the input, moving through a visibility transition, large coordinates
or larger contours may still cause a layout change or numerical
failure. There is no general stability guarantee.

After the second approach all meshes in the study closed, yet
the two ordinary buffers differed on 98 development and 324 extra
calls. The display path inserts centroids into large triangles on
planes with multiple holes. The legacy path had restricted this
refinement to trimmed graph blocks. Both ordinary paths now use
the same multi-hole rule. This can add triangles to intermediate
meshes used by other operations. Frozen captures continue to use
the original stations. The B-rep, STEP exporter and derivative
implementation are unchanged.

## Evidence

The [edit generator](../../scripts/validate_polygon_extrusion.py)
and thresholds were in `b29cdeb8`. The [native controls](../../scripts/inspect_polygon_caps.py)
and [face checks](../../crates/solidgrad-core/examples/inspect_prism.rs)
were added at `c909f640` and `7d232295`, before the repair.
The independent set uses seed 921463, first evaluated after
`b47a1c7c`. The old extension was then rerun on the same sample.
Treat both sets as regression data from now on.

| Check | Development before | Development final | Independent before | Independent final |
| --- | ---: | ---: | ---: | ---: |
| Closed bases | 22/24 | 24/24 | 24/24 | 24/24 |
| Valid fresh edits | 941/1,032 | 1,032/1,032 | 1,025/1,032 | 1,032/1,032 |
| Valid replays | 936/1,032 | 1,032/1,032 | 1,032/1,032 | 1,032/1,032 |
| Layout changes | 323 | 0 | 447 | 0 |
| All edit checks | 629/1,032 | 1,032/1,032 | 585/1,032 | 1,032/1,032 |
| Both ordinary paths | 963/1,056 | 1,056/1,056 | 1,049/1,056 | 1,056/1,056 |
| Valid STEP imports | 48/48 | 48/48 | 48/48 | 48/48 |

See the [original](polygon-caps/before.json), [repaired](polygon-caps/edits.json),
[additional baseline](polygon-caps/independent-before.json) and
[confirmation](polygon-caps/independent.json). Each group has six
rectangles, six notched profiles and six notched profiles each with
one or two holes. Dimensions, frame, pose and shear provide 258
parameter directions per group. Use ±1e-5 and ±5e-6 in parameter
units. Require positive signed volume and triangle agreement with
the corner normals, unique opposite directed edges, identical
signature and layout, and position and normal replay errors below
1e-7. The two arrays matched exactly on all final signed edits.
For the 96 exports, including edits to width and absolute depth,
OpenCASCADE returned one valid solid with the expected wire counts.
Maximum relative volume error versus the independent rectangle
integral was 8.89e-16 and centroid error was 5.20e-15 mm.

The [extra controls](polygon-caps/extra.json) combine scales of
0.1, 1 and 100, two, three or five holes, aligned or staggered,
and four variants of profile, orientation and pose. Each of the
72 stocks has a base and eight radius or depth edits. The f32
probe requires exact vertex and index agreement between
`tessellate_brep_with` and `tessellate_solid`, consistent directed
edge pairing and positive projected area against the owning
B-rep plane. It finds the f32 position of every B-rep edge endpoint
and checks each side's face ID. All 184,320 directed constraints
across the three groups passed. The extra f64 capture and f32
volume errors were below 8.89e-16 and 6.76e-8 respectively.
The smallest signed display area on the extra controls increased
from −0.00305 to 0.00124 mm². Median minimum area fell from
1.09 to 0.45 mm² across the three scales. Ordering prioritizes
stable indices and permits unequal triangle sizes.

## Motion limits

[Direct checks](../../scripts/validate_prism_directions.py) compute
the sketch corners, normalize the tilted axis, extrude and apply
both rotations independently. Match the base vertices one to one
before using the captured triangles to evaluate planar split normals.
This checks corner motion independently of the kernel, with shared
connectivity for the normal calculation. Complex steps of 1e-20
give position and normal derivatives. Across 48 programs, base
position and normal errors were below 3.56e-15 mm and 2.53e-15.
Take random position and normal loads and one normalized mixed
direction per program using seed 9071 plus the stock ID.

| Local probe | Worst velocity | Worst position pullback | Worst normal pullback | Volume gradient passes |
| ---: | ---: | ---: | ---: | ---: |
| 1e-4 | 6.14e-8 | 2.33e-8 | 8.29e-10 | 25/48 |
| 1e-6 | 1.70e-9 | 9.26e-10 | 5.17e-12 | 48/48 |
| 1e-8 | 2.08e-7 | 8.53e-8 | 6.22e-10 | 2/48 |

See [directions](polygon-caps/directions.json). The maximum position
adjoint difference was 4.45e-16. At the default probe, compare
fresh and frozen central differences with two step sizes in all 516
coordinate directions. Worst errors were 1.95e-9 for velocities,
3.04e-10 for position pullbacks and 8.95e-12 for normal pullbacks.
The mixed test reached 1.01e-9, 2.12e-10 and 7.28e-12 respectively.

All three probe settings needed 420 local node probes across
48 programs per setting, with no full fallback parameters. The
gradient of the volume integral is a separate check with an
absolute threshold of 1e-6 per component. At 1e-4, all 23 misses
involve the sketch tilt. At 1e-8 the largest error is 1.69e-5.
The default maximum was 1.63e-7. The next target is to differentiate
the planes from the moving line profiles and direction, including
hole loops, and verify that the probe dependence disappears.

## Cost

Use 32 segments and two height intervals. Each process times one
initial call and five warm calls per stage. The table gives the
median of three process medians in milliseconds, before → final.
The replay edit is +1e-5 mm on shear Y, also the velocity parameter.
Velocity and combined reverse use fresh captures prepared outside
the timer. Reverse loads come from seed 237. STEP includes build.

| ID | STEP | Capture | Replay | Normal replay | Velocity | Reverse |
| --- | --- | --- | --- | --- | --- | --- |
| 14 | .214 → .215 | .127 → .125 | .055 → .056 | .056 → .057 | .200 → .200 | .704 → .626 |
| 18 | .344 → .357 | .184 → .203 | .074 → .073 | .080 → .096 | .312 → .289 | .955 → .737 |
| 20 | .300 → .324 | .177 → .181 | .067 → .069 | .076 → .076 | .310 → .274 | .815 → .847 |

Peak process RSS ranged from 658.1 to 658.8 MiB before and 656.5
to 658.8 MiB after, including the Python runtime. For stock 18 the
old cap was open. Repair adds four triangles. Capture and normal
replay medians rose by 10.4% and 20.4%. Reverse medians fell by
11% on 14 and 23% on 18. Velocity fell by 12% on 20.

To investigate these changes, alternate two persistent workers
over [12 paired batches](polygon-caps/paired.json) per stock.
Compute the ratio of warm medians within each batch. On stock 18
the median ratios for capture and normal replay were 0.998 and
1.003, with ranges 0.56–1.41 and 0.83–1.06. Reverse ratios for
14 and 18 were 1.005 and 0.987. Velocity on 20 gave 0.922.
Across all 18 comparisons the median ratios ranged from 0.922 to
1.079. No change above 10% repeated in the paired medians. These
short calls are noisy. The study does not bound cost near the
64-station limit. Exclude exploratory timings under `front/` taken
during other tests.

## Regression checks

The [web reports](polygon-caps/web.json) reproduce 3,206/3,216
successful edits and all 112 motion comparisons. The ten known
flat-base index changes remain. The [older single-bore audit](polygon-caps/audit-failures.json)
still has 40 layout changes on stock 7. The 13 feature cases
and 39 derivative probes reproduce their previous rows exactly.

Of 19 earlier opening reports, 17 match every evaluated field
after excluding build metadata and recorded timings. See
[single](polygon-caps/single.json), [mixed](polygon-caps/mixed.json),
[squares](polygon-caps/squares.json) and [bores](polygon-caps/bores.json).
Two historical equality checks **fail**. The original checkers are
unchanged. The [cap checker](../../scripts/check_polygon_caps.py)
requires exactly the following differences and compares every
other row field.

- In the [two-square control](polygon-caps/paired-control.json)
  on a box, the height derivative changes by one floating-point
  step from 104.74999999999999 to 104.75 mm² at 24 and 48 segments.
  The latter equals 12 × 10 − 3² − 2.5². The reported relative
  difference against the numerical reference decreases from
  7.77e-16 to 6.66e-16.
- In [ordinary square meshes](polygon-caps/native-control.json),
  diagonal spacing row 10 gains one vertex and two triangles at
  each resolution, consistent with one additional centroid split.
  Both entry points still agree, edges pair, roof orientation
  checks pass and the minimum projected roof areas are unchanged.
  The separate f64 signed mesh volumes and STEP measurements are
  identical to the previous spacing report. Ordinary f32 volume
  is not recorded by this square probe.

[CPU suites](polygon-caps/suites.json) passed 1,155 Rust tests
with four ignored and 227 Python tests with five CUDA and
nvdiffrast skips. No GPU result or general kernel ranking follows.

## Reproduce

The host had four AMD EPYC 9V74 vCPUs, Linux x86-64, Rust 1.100.1,
Python 3.12.14, PyTorch 2.16.0 CPU, CadQuery 2.8.0 and cadquery-ocp
7.9.3.1.1. Use this checkpoint's scripts. Reports include the Git
revision at execution and hashes of the loaded artifacts. Archived
packages may be loaded while HEAD points to a later commit.
Rebuilds can have different hashes. The two final native binaries
(`702162bd` and `6a3a2585`) produced identical rows on all 2,760
checks. Five of the six new Python tests failed on the old extension.
All six pass after the repair. Run timings with no other jobs.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=$PWD
t=target/review-caps
d=$t/results
mkdir -p "$d"/{chain,front} "$t/rows"
build_package() {
    local name=$1 rev=$2
    local work="$root/$t/$name"
    mkdir -p "$work"/{src,wheels}
    git archive "$rev" Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$work/src"
    (cd "$work/src" && maturin build --release --locked --compatibility linux -j 2 --out "$work/wheels" &&
        cargo build --release --locked -p dcad-core --example inspect_prism)
    python -m zipfile -e "$work"/wheels/*.whl "$work/pkg"
}
build_package baseline 7d232295
build_package chain 2c4044b0
build_package front aa3f862b
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_prism --example inspect_square_pair --example inspect_opening_mesh
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

Run in Bash without automatic exit on nonzero status. The original
extrusion tests exit 1 on all four builds due to numerical probes.
The native checks include failures on earlier builds. The two
historical failures described above end the paired and bore scripts
after their reports are written.

```bash
for phase in baseline chain front final; do (
    args=()
    out=$d
    suffix=
    if [[ $phase != final ]]; then
        export PYTHONPATH="$root/$t/$phase/pkg"
        args=(--binary "$t/$phase/src/target/release/examples/inspect_prism")
    fi
    if [[ $phase == chain || $phase == front ]]; then
        out=$d/$phase
    elif [[ $phase == baseline ]]; then
        suffix=-before
    fi
    for mode in dev extra; do
        python scripts/inspect_polygon_caps.py "$out/$mode$suffix.json" --mode "$mode" "${args[@]}"
    done
    if [[ $phase == baseline ]]; then
        python scripts/validate_polygon_extrusion.py "$d/before.json"
    else
        python scripts/validate_polygon_extrusion.py "$out/edits.json"
    fi
    if [[ $phase == baseline || $phase == final ]]; then
        python scripts/inspect_polygon_caps.py "$d/reserved$suffix.json" --mode reserved "${args[@]}"
        python scripts/validate_polygon_extrusion.py "$d/independent$suffix.json" --reserved
        python scripts/probe_kernel_features.py "$d/features$suffix.json"
        python scripts/probe_feature_seeds.py "$d/feature-seeds$suffix.json"
        tag=after
        if [[ $phase == baseline ]]; then tag=before; fi
        for i in 1 2 3; do
            python scripts/inspect_polygon_caps.py "$d/$tag-$i.json" --mode cost
        done
    fi
); done
python scripts/profile_polygon_caps.py "$d/paired.json" "$t/baseline/pkg"
python scripts/validate_prism_directions.py "$d/directions.json"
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
python scripts/check_polygon_extrusion.py "$d/edits.json"
python scripts/check_polygon_extrusion.py "$d/independent.json"
python scripts/check_polygon_caps.py "$d"
```
