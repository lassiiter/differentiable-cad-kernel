# Stability of two-bore volume derivatives

The projected triangle cost in `07587a11` removes the observed
rounding jumps. All 180 radius cases now pass, up from 72.
The worst fresh volume derivative error fell from 11.33% to 0.13%.
The new mesh also improves the minimum quality of the changed
triangles in all 200 affected comparisons.

**Fresh index stability remains open.** Both versions pass 100
of 102 ordered motion tests, with different failures. The new
cost resolves the published cases and introduces a regression
on one previously unseen stock. Frozen replay remained valid
throughout. Use the same captured plan to differentiate a local
edit and check the layout before comparing fresh arrays by index.

## Starting point

On kernel `a7707845` the [radius probe](../../scripts/probe_bore_cost_boundary.py)
reproduced all 180 [previous cases](bore-rows/boundary.json) exactly,
including the four signed edits in each case. Only 72/180 cases passed.
The 216 index changes left valid triangles, but a change of diagonal
on a curved graph changed the sampled volume. A fresh central
difference includes that discrete jump divided by twice the step.
On the two small-bore layouts, 144/240 central differences missed the
integrated derivative by more than 1%, with a worst error of 11.33%.
The fixed-layout native derivatives remained within 0.13%.

The [criteria](../kernel-targets.md#discrete-costs-during-a-smooth-edit)
and the [earlier definitions](bore-rows.md#a-separate-radius-boundary)
cover the model, two scales of perturbations, three stock scales,
two orientations, both cutting orders and five offsets. The strict
[checker](../../scripts/check_bore_cost_boundary.py) at `1db3299d`
also requires the same index hashes across all offsets and rigid
placements at each ordering. Keep both previous correspondence seeds
as regressions. The independent seed 627841 uses the same
[generator and tests](../../scripts/validate_bore_correspondence.py)
as seeds 516293 and 934817.

## What changes the choice of diagonal

The [strip solver](../../crates/solidgrad-tessellate/src/opening.rs)
walks two facing arcs one station at a time. The path may start and
end at different pairs of stations if the adjacent corner fans are
visible. The previous objective summed squared edge lengths using
rounded radii, centers and corners. A tiny change to just one radius
could displace an entire rim in that calculation.

The following alternatives all keep the positive orientation
predicate and the [rim clearance preference](bore-diagonals.md#clearance-measured-against-the-curved-rim).
The probes use the same 24-segment grid. A layout check compares
the topology signature and both sets of indices for each of 13
parameters with two signed edits of 1e-5 mm or degrees, using one
cutting order per stock. The additional diagnostic for stock 8
uses both orders and both step sizes.

- [Unrounded projected lengths](bore-costs/trials/projected.patch)
  passed all [416 extra layout checks](bore-costs/trials/t1extra.json)
  on seed 74109. On [stock 8](bore-costs/trials/stock8.json) of seed
  934817, only 70/104 edits retained the triangle indices.
- [A wider tie tolerance](bore-costs/trials/tie.patch) used twice
  the nominal product of one rim's chord length and the other's
  sagitta. The nominal angular interval is π divided by twice the
  station count per quarter. The new threshold moved the instability
  to [stocks 7 and 9](bore-costs/trials/t2extra.json) and
  [stock 5](bore-costs/trials/t2prior.json), with 405/416 and
  406/416 matching layouts on seeds 74109 and 516293.
- [Tangential projection](bore-costs/trials/tangent.patch) minimized
  displacement perpendicular to the line of centers for the bridge.
  It kept the full projected length for the fans. Each of the
  [extra](bore-costs/trials/t3extra.json) and [earlier
  reserved](bore-costs/trials/t3prior.json) sets retained 408/416
  layouts. Edits to the center coordinates still changed the tangent.
- [Virtual contact](bore-costs/trials/contact.patch) subtracted the
  radial gap from bridge lengths along the center axis. It passed
  [416/416](bore-costs/trials/t4extra.json) on seed 74109 but still
  changed the layout of [stock 8](bore-costs/trials/t4conf.json).

## A cost for the triangles themselves

Candidate `07587a11` minimizes a sum of inverse mean ratios.
For a projected triangle of area *A* and side lengths *a*, *b*, *c*,
use the dimensionless quality

```text
Q = 4√3 A / (a² + b² + c²)
```

An equilateral triangle has Q = 1. As the triangle flattens, Q goes
to zero. The code uses the equivalent cost √3/Q, computed from
the dot products and determinant of two edge vectors in the stock
plane. This is the triangle mean ratio measure, related to the
condition number of the map from an ideal simplex. See P. Knupp,
[Algebraic mesh quality metrics](https://doi.org/10.1137/S1064827500371499),
SIAM Journal on Scientific Computing 23 (2001).

The path search includes the triangles of the two starting fans,
the first connecting triangle, each triangle added by advancing one
arc, the final connecting triangle and the two finishing fans. All
costs are nonnegative. This permits skipping a predecessor whose
partial cost already exceeds the current best. A relative tie
allowance of 64 times machine epsilon times the arc interval count
preserves traversal order for roundoff-level differences. The time
and storage bounds remain quadratic in the number of arc intervals.
The search still retries strict visibility alone when it cannot
find a complete path satisfying the stronger clearance preference.
There is no continuous relaxation of the face indices.

[Four regression tests](../../tests/test_bicubic_cuts.py) cross the
old radius thresholds in both orders. All four failed on the previous
extension. The candidate passed all 59 tests in that file.

### Triangle quality

The [comparison](../../scripts/compare_bore_triangle_quality.py) uses
both orders of 51 stocks at 24 and 48 segments. It sorts positions
without rounding, then cyclically reorders triangle indices to
remove differences in enumeration while preserving winding.
The [204 mesh pairs](bore-costs/quality.json) had identical sets of
distinct positions and identical triangle counts. Four meshes
for stock 9 of seed 516293 had unchanged triangles. Across the
other 200 meshes, 28,990 triangles were replaced. The new triangles
include 15,570 on the roof and 13,420 on the base.

The following comparisons use the set difference on each mesh,
excluding unchanged triangles on both builds. Repeated orderings
and resolutions describe related geometries. The ratio column
uses paired measurements for each mesh.

| Projected metric | Previous median | Candidate median | Median ratio |
| --- | ---: | ---: | ---: |
| Minimum Q | 0.000638 | 0.003362 | 5.188 |
| Minimum area (mm²) | 2.42e-5 | 5.58e-5 | 2.320 |
| Sum of 1/Q | 6,779 | 2,817 | 0.420 |

The minimum Q and area both increased on **200/200** changed
meshes. The smallest Q in the changed sets rose from 1.01e-5 to
9.01e-4. These values still include very slender triangles.
The measurements do not imply a lower bound on angle or suitability
for finite element analysis.

### Radius and motion

All [180 radius cases](bore-costs/boundary.json) passed.
The 720 signed edits preserved indices and topology, including
both sets of corner indices. The worst absolute replay error
across position and normal components was 1.07e-14. Each stock
and order used just one layout across offsets, scales and poses.

| Radius probe | Complete cases before → after | Worst fresh derivative error before → after |
| --- | ---: | ---: |
| Large | 24 → 60 of 60 | 0.1293% → 0.1293% |
| Small, +45° | 24 → 60 of 60 | 11.3301% → 0.0575% |
| Small, −45° | 24 → 60 of 60 | 11.3301% → 0.0575% |

Errors are relative to the derivative of the integrated solid
volume. The largest discrepancy between either fresh or frozen
central differences and the native volume gradient was 1.08e-9
times the absolute reference derivative. This distinguishes
discretization error from differentiating the mesh itself.
The [two earlier neighborhoods](bore-costs/sweep.json) retained
all 256 matching replay directions.

The cost now varies continuously on any fixed, valid path. The
choice among paths can still change when costs cross or a triangle
loses visibility. These results describe the sampled neighborhoods.
The kernel still checks local orientation and can require recapture.

## Narrow-gap evaluation

Use the [earlier motion protocol](bore-correspondence.md#evaluation).
Each stock is built in both cutting orders. At 24 segments perturb
all 13 parameters in both directions at two step sizes. This gives
52 signed edits per ordered stock. Verify the rim coordinates,
connectivity, normal indices and velocities against the moving
material stations, fresh captures and frozen plans. At 48 segments
compare volume and scaled derivatives with independent polynomial
integration. Reimport STEP at the initial parameters and after
shrinking the second bore by 0.1 mm.

| Stocks | Complete ordered tests | Valid signed edits | Aligned layouts | STEP |
| --- | ---: | ---: | ---: | ---: |
| [Development](bore-costs/dev.json) | 6/6 | 312/312 | 312/312 | 12/12 |
| [Seed 516293](bore-costs/reserved.json) | 32/32 | 1,664/1,664 | 1,664/1,664 | 64/64 |
| [Seed 934817](bore-costs/confirmation.json) | 32/32 | 1,664/1,664 | 1,664/1,664 | 64/64 |
| [Independent seed 627841](bore-costs/audit.json) | 30/32 | 1,664/1,664 | 1,624/1,664 | 64/64 |

The two orders share a geometry and are correlated. Seed 627841
was first run after committing the candidate. The
[extra layout checks](bore-costs/layouts.json) passed 416/416.
The [transition probes](bore-costs/transitions.json) passed all
12 rotation and 12 radius changes, up from 12 and eight.

The entries below give median / worst over ordered cases. Motion
includes fresh and frozen comparisons of velocities and reverse
projections. The two interrupted cases count in every static
summary but have no complete motion score.

| Set | Relative mesh volume | Maximum scaled shape error | Motion discrepancy |
| --- | ---: | ---: | ---: |
| Development | 8.34e-5 / 8.57e-5 | 0.00190 / 0.00195 | 8.91e-10 / 9.22e-10 |
| 516293 | 1.75e-5 / 5.11e-5 | 0.00200 / 0.00217 | 7.88e-10 / 1.04e-9 |
| 934817 | 2.01e-5 / 8.59e-5 | 0.00199 / 0.00226 | 7.98e-10 / 9.85e-10 |
| 627841 | 8.73e-6 / 6.68e-5 | 0.00213 / 0.00277 | 7.93e-10 / 9.22e-10 |

All 204 STEP imports returned one valid solid with the expected
inner loops. The maximum relative volume and centroid errors
were below 1.08e-14 and 1.01e-11 mm respectively. Absolute pose
gradients stayed below 5.05e-14 mm³/degree. Worst station discrepancy
was below 9e-15 mm.

### What remains open

**Stock 7 of seed 627841 fails the strict motion gate in both
orders.** Repeating all signed edits in the [diagnostic](bore-costs/audit-failures.json)
allows the [summary](bore-costs/audit-summary.json) to replace both
interrupted sequences with their full 52 edits. The former prefixes
are counted only once. Each of these orders has 32 matching edits
and 20 layout changes. Center edits change four triangles, and a
decrease in the larger radius or increase in the smaller radius
changes eight. All signed edits keep the same topology signature,
correct rim stations and valid fresh and frozen meshes.

Across the 24 affected central differences the volume discrepancy
between fresh and frozen evaluation on one side reached 7.71e-9 mm³.
Scale center derivatives by twice stock height times the corresponding
radius, and radius derivatives by the magnitude of their reference
value. On this scale, discrepancies with the native mesh derivative
reached 3.74e-5 for fresh differences and 2.49e-9 for frozen
differences. Against the integrated solid, the maximum scaled
errors were 0.00191 and 0.00192 respectively. A valid local
derivative does not imply unchanged fresh sampling.

On that same independent set, [the previous kernel](bore-costs/previous/audit.json)
passed [all 32 orders and 1,664 edits](bore-costs/previous/summary.json).
Combined with the [earlier tests](bore-diagonals.md), the number
of aligned edits fell from 5,300 to 5,264 of 5,304. Four switches
disappeared on stock 4 of seed 934817 and 40 appeared on stock 7
of seed 627841. This is a regression for callers comparing fresh
index arrays. Retain the new cost for its improvement to triangle
quality and to the large derivative jumps at the radius boundary.
Keep the motion target open and retain the failing stock in the
next evaluation. The strict command still exits nonzero.

## Regression checks

The [native diagnostic](bore-costs/native.json) passed 204/204
checks on 102 ordered cases at two resolutions. Every mesh had
paired edges, identical buffers between the two construction
paths, no winding disagreements, no local probes and no fallback.
The minimum area exceeded 1.00e-6 mm².

The [diagonal reports](bore-costs/diagonal/) retain all 38 ordered
cases, 42 angles, eight crossing edits, 20 spacing outcomes including
expected refusals, 40 stress and 32 independent checks. The six
unequal-radius motion tests passed with all 312 edits. Seven of
11 reports reproduced every prior row. Mesh or derivative measurements
changed in six of six motion rows, 24/40 stress rows, 28/32 independent
stress rows and 13/82 ordinary mesh rows. These reports are stored
in full. The same geometry, validity and accuracy gates still apply.

All 71 reports across the following manifests matched the earlier
measurements after accounting for build metadata, memory and timing.
Each entry records the source and reconstructed SHA-256 hashes.

| Checks | Reports |
| --- | ---: |
| [Single bore](bore-costs/single.json) | 4 |
| [Axis-separated bores](bore-costs/bores.json) | 6 |
| [Mixed openings](bore-costs/mixed.json) | 4 |
| [Two squares](bore-costs/squares.json) | 5 |
| [Rotated meshes](bore-costs/rotated.json) | 3 |
| [Historical suite](bore-costs/regressions.json) | 49 |

Rust passed 1,149 tests with four ignored. Python passed 188 tests
with five skips requiring CUDA and nvdiffrast.

## Development screen for the next modeling task

The [feature screen](../../scripts/probe_kernel_features.py) tries
one public program in each of 13 configurations. These are small
development inputs, with no random or hidden cases. Each varies
one dimension, initially 1.5 mm. Compare signed mesh volume and
its reverse derivative to a separate formula and a complex-step
derivative of that formula. Run 48 and 96 segments. Require a
closed oriented mesh and both relative errors below 1% at 96.
Reimport STEP at 1.5 and 1.6 mm with Open CASCADE and require one
valid solid and relative volume error below 1e-6. These checks
do not establish general feature coverage or analytical seed
propagation for each program.

[Ten of 13](bore-costs/features.json) passed. The L-section
extrusion, sleeve revolution, square frustum loft, torus,
two-turn helical tube, chamfer, closed shell and drilled chamfer
also passed the coarse mesh limits. The rounded box and its
drilled version had 1.0024% radius derivative error on the coarse
mesh and 0.2508% at 96 segments. The analytical volumes include
the spherical octants of the rounded box and eight planar corner
cuts of the chamfered box. The helix uses disk area times centerline
length. The three-hole volume subtracts the three separate integrals
from a full bicubic block.

The third disjoint through cut under a bicubic roof returned an
uncertified intersection on build and export. The current
[block recognition](../../crates/solidgrad-booleans/src/roof.rs)
recognizes at most one prior opening and the [mesh grid](../../crates/solidgrad-tessellate/src/opening.rs)
supports at most two. The other two refusals occurred at the first
open shell operation, before either a mesh or the optional drill.

A [selector comparison](bore-costs/selectors.json) isolates the
failure to the reference to the top face of a 30 × 24 × 12 mm box.
Each result covers both a plain shell and one drilled through its
base, using the same mesh and STEP checks.

| Top face reference | Passed | Observation |
| --- | ---: | --- |
| Outward normal (0, 0, 1) | 0/2 | Accepted by Python, then rejected as empty |
| `cube:top` | 0/2 | Python example is outside the compiled node namespace |
| Point (15, 12, 12) | 2/2 | Correct cavity and volume derivative |
| Point and normal | 2/2 | Same result |
| `n0:top` | 2/2 | Uses the scoped name assigned during program evaluation |

The [Rust resolver](../../crates/solidgrad/src/lib.rs) expects a
point if a unique name is unavailable. The [DAG](../../crates/solidgrad-core/src/program.rs)
uses node scopes to avoid collisions between primitives.
Keep that distinction. A single normal can select a unique flat
support on a box, but a stepped block can have several faces with
the same normal. A selector must detect that ambiguity. In addition,
[seed propagation](../../crates/solidgrad-core/src/seed.rs) uses local
probes for shells. Measure this directly before claiming analytical
shell motion.

The [six-face comparison](bore-costs/shell-before.json) tests each
side without rotation and with rotations of 27° about X then −43°
about Z. A normal alone failed to resolve all 12 faces. Scoped names
and point-plus-normal references passed all 24 static volume and
gradient tests and 48 STEP imports including edits. Only 14/24
completed the motion checks. Five rotated openings changed index
arrays under both selection methods.

A separate [scoped-name replay](bore-costs/shell-motion-before.json)
compares the 16 corners with the outer box and the offset cavity.
All 192 signed edits preserved topology signatures, valid fresh and
frozen geometry, positions and normals within tolerance. Corner
position and velocity errors stayed below 7.2e-15 mm and 1.2e-9
respectively. Triangle and split-normal indices agreed in only
172/192 edits. Resolving the requested face and maintaining its
tessellation through an edit are distinct problems. Seed 683971
has been reserved for the first shell candidate.

## CPU cost

Each table cell gives previous → candidate milliseconds, taking
the median of three process medians after one warm-up and five
measurements per stage. The runs alternated build order. Use the
45° development pair with 0.001 mm clearance. The 24 and 48 segment
meshes have 2,934 and 4,563 vertices, and 4,578 and 6,303 split
normals. Capture includes building the plan. Position and normal
replays edit one lift by 1e-5 mm. Velocity covers one direction.
Reverse includes both pullbacks. Neither includes capture.

| First radius (mm) | Segments | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 24 | 5.73 → 5.79 | 17.74 → 18.04 | 2.68 → 2.52 | 8.86 → 9.06 | 10.04 → 10.17 | 35.49 → 36.41 |
| 0.6 | 24 | 5.85 → 6.21 | 18.70 → 18.36 | 2.71 → 2.62 | 9.39 → 9.38 | 10.66 → 10.45 | 36.12 → 35.47 |
| 2 | 48 | 5.83 → 5.70 | 26.56 → 26.47 | 4.55 → 4.67 | 12.75 → 12.38 | 11.11 → 11.00 | 39.98 → 39.53 |
| 0.6 | 48 | 6.28 → 6.48 | 27.24 → 26.96 | 4.74 → 4.48 | 12.49 → 12.72 | 11.81 → 10.82 | 39.62 → 39.38 |

Peak process RSS including Python dependencies was 689,012 KiB
on the previous build ([1](bore-costs/previous-1.json),
[2](bore-costs/previous-2.json), [3](bore-costs/previous-3.json))
and 689,568 KiB on the candidate ([1](bore-costs/cost-1.json),
[2](bore-costs/cost-2.json), [3](bore-costs/cost-3.json)).
These meshes have different triangles.

The [axis-separated control](bore-costs/control.json) required
identical hashes for positions, normals, indices, replay, velocity
and reverse results at 48 segments. Over six alternating batches
per order, median paired time ratios ranged from 0.956 to 1.072.
One position replay batch reached 3.75×. A [repeat](bore-costs/replay-control.json)
with 12 batches per order gave median ratios of 1.030 and 1.058,
with individual ratios from 0.784 to 2.049. All stage medians
stayed inside 10%. The outliers limit conclusions about latency.

## Reproduce

Run the scripts from this checkpoint with kernel `07587a11`.
The Linux x86-64 CPU environment used four AMD EPYC 9V74 vCPUs,
Rust 1.100.1, Python 3.12.14, PyTorch 2.16.0, CadQuery 2.8.0 and
cadquery-ocp 7.9.3.1.1. The SHA-256 prefixes of the installed
`python/dcad/_dcad.abi3.so` were `ed5a8c7fbd4c` at `a7707845` and
`ed706a49998e` on the candidate. The native diagnostic had prefix
`636b5d4d3a09`. Reports identify the script checkout and binary
separately. The original experiment saved the old installed package
before rebuilding. Reconstruct it in a separate directory as follows.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=$PWD
d=target/review-costs
p=docs/results/bore-costs
mkdir -p "$d"/{old,previous,rows,rotated}
git archive a7707845 Cargo.lock Cargo.toml crates python pyproject.toml LICENSE README.md | tar -x -C "$d/old"
(cd "$d/old" && maturin build --release --locked --compatibility linux --out "$root/$d/wheels")
python -m zipfile -e "$d"/wheels/*.whl "$d/oldpkg"
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
PYTHONPATH="$root/$d/oldpkg" python scripts/validate_bore_correspondence.py "$d/previous/audit.json" --audit
python scripts/summarize_bore_motion.py "$d/previous" "$d/previous/summary.json"
PYTHONPATH="$root/$d/oldpkg" python scripts/compare_bore_triangle_quality.py "$d/meshes"
python scripts/compare_bore_triangle_quality.py "$d/meshes" --compare "$d/quality.json"
PYTHONPATH="$root/$d/oldpkg" python scripts/probe_bore_cost_boundary.py "$d/before.json"
```

The last command exits nonzero with 72 passes. For each discarded
trial apply its patch to a separate checkout at `1db3299d` with
`git apply`, build its wheel as above and run this checkpoint's
`python scripts/probe_rim_layouts.py OUTPUT` with that wheel on
`PYTHONPATH`. Repeat with `--seed 516293` for the tie and tangent
variants or `--seed 934817` for virtual contact. For the first
trial also run the following with the projected build loaded.

```bash
PYTHONPATH="$PROJECTED_PACKAGE:$root/scripts" python - <<'PY'
import json
from probe_unequal_replay import check
with open("docs/results/bore-diagonals/confirmation.json") as source:
    for r in json.load(source)["rows"]:
        if r["id"] == 8:
            print(json.dumps(dict(id=8, reverse=r["reverse"], x=r["x"],
                                  edits=list(check(r, True, volumes=True)))))
PY
```

The following commands group the independent candidate runs.
Use a fresh output directory. Set `BEFORE` to the native diagnostic
from `47222ad2` as in the [rotation study](rotated-mesh.md#reproduce).

```bash
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/validate_bore_rows.py "$d/rows/dev.json"
python scripts/validate_bore_rows.py "$d/rows/reserved.json" --reserved
python scripts/probe_flat_bore.py "$d/rows/flat.json"
python scripts/check_bore_rows.py "$d/rows" --probe target/release/examples/inspect_square_pair
bash scripts/recheck_openings.sh "$d/verified"
bash scripts/recheck_paired.sh "$d/mixed"
bash scripts/recheck_bores.sh "$d/bores"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --reserved --previous "$BEFORE"
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
python scripts/verify_kernel_rechecks.py "$p/single.json" --compare "$d/rows"
python scripts/verify_kernel_rechecks.py "$p/regressions.json" --compare "$d/verified"
python scripts/verify_kernel_rechecks.py "$p/squares.json" --compare "$d/mixed/squares"
for g in bores mixed rotated; do
    python scripts/verify_kernel_rechecks.py "$p/$g.json" --compare "$d/$g"
done
python scripts/check_bore_cost_boundary.py "$p/boundary.json"
bash scripts/recheck_bore_correspondence.sh "$d/narrow" --audit
```

The last command should stop on the two stock 7 orders. The four
development screens below also return nonzero. Check each report
individually against the failures above.

```bash
python scripts/probe_kernel_features.py "$d/features.json"
python scripts/probe_kernel_features.py "$d/selectors.json" --selectors
python scripts/validate_shell_faces.py "$d/shell-before.json"
python scripts/probe_shell_replay.py "$d/shell-motion-before.json"
```

Time the two builds with no other study jobs active.

```bash
for i in 1 2 3; do
    if test "$i" = 2; then python scripts/profile_paired_squares.py --narrow "$d/cost-$i.json"; fi
    PYTHONPATH="$PWD/$d/oldpkg" python scripts/profile_paired_squares.py --narrow "$d/previous-$i.json"
    if test "$i" != 2; then python scripts/profile_paired_squares.py --narrow "$d/cost-$i.json"; fi
done
python scripts/profile_bore_replay.py --full "$d/control.json" "$d/oldpkg" "$(git rev-parse a7707845)"

python scripts/profile_bore_replay.py "$d/replay-control.json" "$d/oldpkg" "$(git rev-parse a7707845)"
```
