# Two diagonal bores on a bicubic roof

The [previous angle sweep](two-bores/angles.json) rejected eight
physically disjoint pairs. For example, with radii 1.5 and 1.25 mm
and a 0.5 mm wall gap, the axes are 3.25 mm apart. At 45° each
coordinate difference is only 2.30 mm. Both bounding intervals
overlap, even though the bores have half a millimeter of clearance.

## How to use it

Use the [two-bore model](two-bores.md#using-the-feature) with a center
for each drill. The snippet below parameterizes the physical gap.
Raise or lower the control heights, drill both through holes in the
stock frame and apply any rigid transform to the result.

```python
import dcad as dc
import math

m = dc.Model()
gap = m.param("web", 0.5)
delta = (gap + 2.75) * (0.5 / math.sqrt(2))
part = m.bicubic_block(12., 10., 8., [2.] * 4)
for radius, offset in ((1.5, -delta), (1.25, delta)):
    tool = m.cylinder(radius, 30.).translate(6. + offset, 5. + offset, -5.)
    part = part.difference(tool)
program = m.compile(part)
```

Both drills must be parallel to the stock normal and extend through
the whole control hull. Retain more than 1e-5 mm clearance from the
sides and between cylindrical walls. This is a construction margin.
Near contact, confirm mesh quality separately. Pairs involving a
square still require a separating stock axis. Intersecting bores,
blind holes and a third through cut are outside this construction.

## Construction and mesh

The [cylinder check](../../crates/vcad-kernel-booleans/src/roof/bore.rs)
verifies the first wall, its axis and radius, and the adjacency of both
complete rims. In the orthonormal stock frame the distance between
parallel axes is the planar center distance. Subtracting the radii
bounds the clearance along the full height. The Boolean retains
both cylindrical walls and their rational roof intersections.
Neither the grid nor the chord approximation determines admission.

The [mesher](../../crates/vcad-kernel-tessellate/src/opening.rs)
removes the union of two overlapping rectangular grid windows.
After a quarter-turn reindexing, regard one center as southwest of
the other. The union has two inward corners. Each joins the facing
quadrants of the two disks. Each outside grid run joins the
corresponding support point of its disk. The base uses the same
construction with coincident windows and four outer corners.

The connecting strip starts at opposite stations closest to the
line of centers. Two passes meet at that edge and search for a
strip width leaving visible fans to the two corners. All projected
triangles must be positive. Each rim has 384 shared stations. No
new moving interior nodes are needed. Existing fixed surface
coordinates, moving topological vertices and wall interpolation
supply their velocities. Local derivatives assume fixed connectivity.
Changes in grid windows, the nearest angular station or visibility
can require a new capture.

## Edits across the old boundary

A [development trial](diagonal-bores/crossing-trial.json) switched
to the new layout only when no separating axis remained. It
failed all eight crossings. A narrow grid strip in a tiny positive
projected gap lost orientation even with ample physical clearance.
The trial used an uncommitted build after protocol `d1b2de55`.
The report records the extension hash. To reproduce the mechanism,
disable the positive-gap extension in the grid and base choices and
run the crossing probe.

Kernel `78a190f7` extends the diagonal layout into small positive
projected gaps where the other center offset exceeds both radii.
The transition width is the smaller radius divided by the number
of stations per quadrant. This keeps the grid from introducing a
nearly collapsed strip as an axis first separates the projections.

In [eight tests](diagonal-bores/crossing.json) the X offset moves
by ±2e-5 mm around the old threshold of 2.75001 mm. The Y offset is
±2 mm. Both orders at 24 and 48 segments kept their indices, topology
signatures and positive orientation. Across 16 replay directions,
fresh and frozen positions agreed within 5.33e-15 mm, and split normals
within 2.95e-15.

## Main evaluation

The [matrix](../kernel-targets.md#diagonal-bore-separation) and
[protocol](../../scripts/validate_diagonal_bores.py) at `d1b2de55`
predeclared the evaluation. The [baseline](diagonal-bores/before.json)
refused all six development orders. The [development set](diagonal-bores/dev.json)
includes a raised roof, equal radii on a flat roof and a rotated
asymmetric roof. The [independent set](diagonal-bores/reserved.json)
uses seed 864259, first evaluated after commit `78a190f7`. It varies
stock height, four lifts, both radii, the midpoint, pose, center
distance and angle. Both orders on all 16 stocks passed. The original
inputs are now regression cases.

Use the [two-bore checks](two-bores.md#ordered-evaluation). Compare
76 STEP imports before and after increasing the second tool radius
by 0.2 mm. Each had one valid solid and two inner wires on each cap.
Against independent polar quadrature, the largest relative volume
error was below 8.22e-15 and the largest centroid error below
4.31e-12 mm. OCCT validated the exported B-rep. This comparison
does not measure OCCT construction time or feature editing.

The table shows median, 95th percentile and maximum over ordered
inputs. The first three metrics use 48 segments. The last takes
the worst error in point velocities, split normals, frozen and
fresh differences and reverse projections across 13 parameters
at 24 segments with steps of 1e-5 and 5e-6. See the
[motion definitions](../kernel-targets.md#through-cut-motion-protocol).

| Metric | Development | Independent |
| --- | ---: | ---: |
| Relative mesh volume error | 1.28e-5 / 6.31e-5 / 6.31e-5 | 1.89e-5 / 5.59e-5 / 5.70e-5 |
| Scaled volume gradient error | 1.19e-3 / 1.42e-3 / 1.42e-3 | 1.28e-3 / 1.62e-3 / 1.68e-3 |
| Absolute pose derivative | 1.45e-14 / 2.70e-14 / 3.04e-14 | 1.72e-14 / 3.02e-14 / 4.12e-14 |
| Motion error | 9.17e-10 / 9.17e-10 / 9.17e-10 | 7.56e-10 / 9.29e-10 / 9.74e-10 |

At 48 segments, reversing the cut order changed relative mesh volume
error by at most 4.45e-16. The largest absolute change in a volume
gradient component was below 2.82e-14.

The [native inspection](diagonal-bores/native.json) checked both
ordinary mesh entry points on all 38 ordered cases at both
resolutions. Vertex and index buffers agreed, directed edges paired
uniquely and all roof triangles faced their analytical normals.
The smallest projected triangle area exceeded 4.99e-4 mm². The
roof shared 864 or 960 vertices with its neighbors. The Rust tests
check the two periodic seams and preservation of the first rim.
All 76 captures used 38 analytical and 19 Boolean provenance steps
with no local numerical probes or whole-parameter fallback.

The [original angle sweep](diagonal-bores/angles.json) improved
from 34 to 42 valid STEP and differentiable mesh results out of 42.
The [ordinary meshes](diagonal-bores/ordinary.json) passed on all
42 as well. The [spacing probe](diagonal-bores/spacing.json) tested
both diagonal signs in both orders. Overlap, contact and a 5e-6 mm
gap all failed explicitly in construction and STEP. The eight
positive controls at 2e-5 mm and 0.1 mm passed.

## Unequal radii and thin webs

An additional [stress test](diagonal-bores/stress-trial.json)
varied the center line from 15° through 75° in 15° steps, used
radii of 1.5 and 1.25 mm or 2 and 0.6 mm, and tested physical gaps
of 2e-5, 0.001, 0.01 and 0.1 mm. Rotate the stock by 24° around
X and −37° around Z. On `78a190f7`, all 40 STEP imports were valid.
Only 23 passed all checks. The [ordinary mesh diagnostic](diagonal-bores/ordinary-trial.json)
alone found three failures. A check on the actual differentiable
outputs revealed 15 open meshes and two explicit orientation
refusals. The two paths can weld different vertices when a
specialized grid fails and a generic face tessellation takes over.

The first construction advances facing arcs by the same number of
stations around the center line. With unequal radii a step along the
larger circle can be several times longer. A connecting diagonal may
cross a tangent, leaving no positive strip in that restricted family.
An [intermediate trial](diagonal-bores/fixed-endpoint-trial.json)
allowed a shortest path between unequal rim arcs but still required
the same central edge. Only 38/40 ordinary mesh checks passed.
The native binary was an uncommitted build after `d4bb3199`.
The trial report records the calling checkout and binary hash.

The [second implementation](../../crates/vcad-kernel-tessellate/src/opening.rs)
at `2bac525d` retains the fixed fractions when they give an oriented
strip. Otherwise it uses dynamic programming on pairs of facing rim
indices. Each step advances one index and tests the new triangle's
projected area. The two endpoint fans can start and end at different
stations. Prefix and suffix tables encode visibility from each grid
corner. Among admissible paths the search minimizes the sum of squared
edge lengths for the strip and fan spokes. Its worst-case cost is
quadratic in the number of stations per quadrant. Only connectivity
changes, so vertices retain their existing motion rules.

Close to an axis separation the final layout also uses the diagonal
path if the gap is below twice the smaller radius divided by 96 and
the perpendicular offset exceeds the smaller radius, provided the
padded windows overlap on the roof. The [capture check](../../crates/vcad-kernel-tessellate/src/frozen.rs)
now rejects a missing material grid on paired openings. This prevents
freezing a generic face mesh after the conforming layout fails.

The final [40 stress cases](diagonal-bores/stress.json) passed in
both precision paths at both resolutions. The [additional protocol](../../scripts/check_bore_stress.py)
at `d4bb3199` reserved seed 429831. With `2bac525d` committed,
the [independent stress test](diagonal-bores/stress-independent.json)
drew 16 new stocks with radii in [1.8, 2.1] and [0.5, 0.7] mm, angles
of 35° to 55° on alternating diagonals and log-uniform gaps in
[2e-5, 0.1] mm. All 32 ordered cases passed. Across both sets,
relative STEP volume errors were below 1.14e-14, centroid errors
below 7.79e-12 mm and all observed projected roof areas positive.
The minimum cosine between a stress triangle and its corner normals
was only 0.00379, so orientation has little margin in the worst
case. These stress results cover static geometry, orientation,
seeding and exchange. They do not establish a smooth regime for
every edit.

## Motion at a 0.001 mm gap

For radii 2 and 0.6 mm, [additional motion checks](diagonal-bores/unequal-motion.json)
passed in both orders at 60°. At 30° and 45° the full check failed
in both orders. These probes are separate from the main study. The
[diagnostic](diagonal-bores/unequal-replay.json) isolates each signed
edit for all 13 parameters and both step sizes at 24 segments.

| Angle | Valid fresh meshes | Same face and normal indices | Valid frozen edits |
| --- | ---: | ---: | ---: |
| 30° | 104/104 | 102/104 | 104/104 |
| 45° | 104/104 | 104/104 | 8/104 |
| 60° | 104/104 | 104/104 | 104/104 |

All 312 fresh meshes retained the topology signature. At 30°,
a +5e-6 degree edit to the final Z rotation changed indices in
both orders. The frozen meshes stayed valid. At 45° the closest
stations align exactly along the center line. The 0.001 mm gap
matches the [vertex lookup tolerance](../../crates/vcad-kernel-tessellate/src/frozen.rs).
The ambiguity check rejects a second distinct vertex within the
search radius. All 96 refusals reported a distance between 0.00099
and 0.001 mm. That diagnostic can show the second candidate's
distance even though its wording refers to the nearest candidate.
Only the X pose edits replayed in both orders at 45°. Of all 312
edits, 214 returned frozen meshes with matching fresh indices.
Maximum position and normal differences there were below 5.33e-15
mm and 6.36e-15. No comparison by index is claimed for the
remaining edits.

Do not treat an unchanged B-rep signature as a guarantee of stable
mesh correspondence. For an ambiguous match, stop the local
derivative step and rebuild. The [next target](../kernel-targets.md#correspondence-at-small-feature-separations)
requires unambiguous ownership of each rim and pose-stable
connectivity. Thin axial webs and the [single-bore row change](mixed-openings.md#edits-on-a-flat-roof)
remain separate issues.


## Regression coverage

All six main reports from [the first candidate](diagonal-bores/first/)
are preserved. Computation order changed slightly when the second
implementation grouped the two sets of exterior fans before the
facing strip. Recheck the final reports against the originals by
comparing every row, ignoring run metadata. All categorical results,
integer counts and motion outcomes agree. The largest numeric
difference was 4.16e-13 in the reverse normal comparison.

The [square](diagonal-bores/squares.json), [mixed](diagonal-bores/mixed.json)
and [axis-separated bore](diagonal-bores/bores.json) checks include
all previous development and independent cases. The two-bore angle
sweep is recorded separately because eight results changed. Both
the [120 rotated checks](diagonal-bores/rotated.json) and the
[49 historical rechecks](diagonal-bores/regressions.json) matched
their sources outside of run metadata and timings. Rust passed 1,148
tests with four ignored. Python passed 168 with five GPU skips.
CUDA behavior, whole-kernel performance and parity with external
modelers remain unverified.

## Cost

The [profiler](../../scripts/profile_paired_squares.py) uses the
rotated development stock with 1.1 and 1.4 mm radii, a 0.25 mm
gap and a −41° center line. Each process records one initial and five warm calls per operation.
See [run 1](diagonal-bores/cost-1.json), [run 2](diagonal-bores/cost-2.json)
and [run 3](diagonal-bores/cost-3.json). The table uses medians of warm medians in
milliseconds. Build includes STEP serialization. Position and normal
replay change one roof lift by 1e-5 mm. Velocity uses one direction.
Reverse includes position and split-normal pullbacks. Neither
derivative time includes capture.

| First bore | Segments | Vertices | Split normals | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Left | 24 | 2,959 | 4,603 | 6.11 | 20.04 | 3.61 | 11.36 | 11.72 | 42.81 |
| Right | 24 | 2,959 | 4,603 | 6.18 | 20.61 | 4.01 | 11.61 | 12.60 | 43.77 |
| Left | 48 | 4,642 | 6,382 | 6.08 | 29.63 | 5.87 | 14.80 | 12.06 | 44.87 |
| Right | 48 | 4,642 | 6,382 | 5.94 | 28.62 | 5.92 | 16.05 | 12.29 | 48.62 |

At 48 segments, capture medians ranged from 26.67 to 30.52 ms
and reverse medians from 44.15 to 49.37 ms across both orders and
all runs. Peak process RSS was 689,824 KiB including libraries.

The [first](diagonal-bores/axis-1.json), [second](diagonal-bores/axis-2.json)
and [third](diagonal-bores/axis-3.json) control runs use the unchanged
[axis-separated workload](two-bores.md#cost). One of 24 median times
rose by more than 10%. For left-first position replay at 48 segments
the median rose 13.5%, from 5.47 to 6.21 ms. Individual new process
medians were 5.56, 6.21 and 7.80 ms.

An [alternating comparison](diagonal-bores/replay-cost.json)
loaded the previous and current release extensions in separate
processes and verified byte-identical position buffers. For each
order, alternate which build runs first across 12 paired batches.
Discard the first call of ten per batch. The median of batch medians
for left-first replay went from 5.68 to 5.49 ms, and for right-first
from 5.62 to 5.72 ms. Median paired time ratios were 0.982 and
0.992 respectively, with individual ratios ranging from 0.908 to
1.505. The initial increase did not repeat. This variability
precludes a speedup claim.

## Reproduce

Use Linux x86-64, Rust 1.100.1, Python 3.12.14, CPU PyTorch 2.16.0,
CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1. The host has four
AMD EPYC 9V74 vCPUs. The loaded `python/dcad/_dcad.abi3.so` had
SHA-256 prefix `43b46eb013b8` before and `1b5dc4bbc358` after.
Use the scripts at this checkpoint with kernel `2bac525d`.
The [study script](../../scripts/recheck_diagonal_bores.sh) writes the inputs
and results under a new directory. Set `BEFORE` to the absolute path
of the older native diagnostic from `47222ad2`, following the
[rotated mesh instructions](rotated-mesh.md#reproduce).

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
d=target/review-diagonal
bash scripts/recheck_diagonal_bores.sh "$d"
python scripts/probe_diagonal_mesh.py "$d/ordinary.json"
python scripts/check_bore_stress.py "$d/stress.json"
python scripts/check_bore_stress.py "$d/stress-independent.json" --reserved
python scripts/probe_unequal_motion.py "$d/unequal-motion.json"
python scripts/probe_unequal_replay.py "$d/unequal-replay.json"
python scripts/check_diagonal_bores.py --stress "$d"
bash scripts/recheck_bores.sh "$d/bores"
python scripts/verify_kernel_rechecks.py docs/results/diagonal-bores/bores.json --compare "$d/bores"
bash scripts/recheck_paired.sh "$d/mixed"
python scripts/verify_kernel_rechecks.py docs/results/diagonal-bores/mixed.json --compare "$d/mixed"
python scripts/verify_kernel_rechecks.py docs/results/diagonal-bores/squares.json --compare "$d/mixed/squares"
mkdir "$d/rotated"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --previous "$BEFORE" --reserved
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
python scripts/verify_kernel_rechecks.py docs/results/diagonal-bores/rotated.json --compare "$d/rotated"
bash scripts/recheck_openings.sh "$d/verified"
python scripts/verify_kernel_rechecks.py docs/results/diagonal-bores/regressions.json --compare "$d/verified"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for i in 1 2 3
do
    python scripts/profile_paired_squares.py --diagonal "$d/cost-$i.json"
    python scripts/profile_paired_squares.py --bores "$d/axis-$i.json"
done
```

For the baseline use a separate checkout at `d1b2de55`. Build the
extension there and run `python scripts/validate_diagonal_bores.py target/before.json`.
That command exits nonzero after writing all six failures.

To reproduce the stress baseline, use the study scripts with the
release extension and native diagnostic built at `78a190f7`.
Run the angle sweep before the ordinary and stress probes.
Run the full main study there to regenerate the first-candidate
directory. The older rotated diagnostic is only used for the
rotated mesh comparison. Keep its path separate from both
`inspect_square_pair` binaries.

For the replay comparison set `OLD` to a separate checkout at
`d20eb550`. Use the same environment and thread counts. The
[comparison script](../../scripts/profile_bore_replay.py) checks
the extension and replay buffer hashes before timing.

```bash
root=$PWD
(cd "$OLD" && maturin build --release --locked --compatibility linux --out "$root/$d/wheels")
python -m zipfile -e "$d"/wheels/*.whl "$d/previous"
python scripts/profile_bore_replay.py "$d/replay-cost.json" "$d/previous" "$(git rev-parse d20eb550)"
```
