# Editing the radius of a drill beside a thin wall

Round 66 tests `9c095a2d` and the initial candidate `2420237f` against [round 65](cross-wall.md),
checkpoint `ef576dee`. The [predeclared tests](../kernel-targets.md#correspondence-on-a-thin-transverse-wall)
separate the identity of mesh samples from the accuracy of a numerical
difference quotient. The native model is a single perpendicular
through-drill. The stock radius is 5 mm, the tool radius 1.5 mm and
the wall clearance g ranges from 0.01 to 0.0001 mm before scaling.

## Failure analysis

The old [wall sweep](cross-wall/wall.json.gz) lost 40 of 960 signed
edits. In 32 cases, fresh and frozen triangles had different indices
even though both B-reps had the same topology signature. A decreasing
radius moved the midpoint of a curved interval across the midpoint
of a cap interval. Both diagonals connected the same four vertices,
but the selected triangles changed. At 17° a larger positive edit
moved the opening past a partition anchor and changed the signature
in eight tests.

The [scaled screen](cross-wall/scaled.json.gz) has three independent
checks on each edit. The signature matched in 52/64, triangle layout
matched in 32/64 and 16/64 both matched and replayed. Among 40 replay
failures, 12 changed the signature and 28 failed spatial matching.
The latter include two different effects.

- At quarter scale, distinct rim points can be less than 0.001 mm
  apart. A second candidate inside the matching radius caused
  ambiguity. The same tolerance in capture also reduced the 476
  topological vertices to 460 mesh vertices.
- At two and four times scale, a real tip can move farther than
  0.001 mm. Its speed along the tool axis has magnitude
  `(R − g)/sqrt(g(2 R − g))`, approximately 158 at the minimum
  relative clearance. A radius change of 0.000020 mm can therefore
  move it over 0.003 mm.

## Preserving material identity

The [capture and replay code](../../crates/vcad-kernel-tessellate/src/frozen.rs)
uses the existing verified transverse-drill tag. All faces of this
cut share double-precision stations. Capture uses the existing 1e−8 mm
coincidence test for precise grids. The usual weld can still handle
unrelated geometry.

For every tool vertex the plan records the sign of its axial
coordinate about the stock axis and the two components of its unit
radial vector in the stock frame. The extra seam is identified in the
tool frame because a spin rotates it independently. Replay still
requires the full topology signature. It then checks each canonical
slot for the same branch, seam ownership, fixed phase to 1e−9 on
the regular grid and agreement of the point projected perpendicular
to the drill axis within 0.001 mm. These checks determine the axial
root even when proximity in 3D would be ambiguous. Stock cap points
retain the usual spatial checks.

The [Rust regression](../../crates/vcad-kernel-diff/tests/transverse_drill.rs)
reverses the tool reference meridian while keeping the topology and
support unchanged. The old plan is rejected. The [Python regressions](../../tests/test_cross_motion.py)
check changed sampling density as well as signed edits, triangle
orientation, positions and split normals. No finite difference
replaces a native derivative.

## Selecting partitions and diagonals

Let p be the smallest angular interval of the refined cap. The
[dyadic cap rule](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
ordinarily puts the nearest extremum between 4p and 8p from the
thin section. The [angular guide](../../crates/vcad-kernel-geom/src/transverse.rs)
uses a reference radius to order samples for discrete decisions.
For actual radius r, lateral center offset d, stock radius R and
stock angle u relative to the lateral direction, a point has lateral
coordinate `R cos(u)`. At the same tool angle on a reference drill
of radius q that coordinate is `d + (q/r)(R cos(u) − d)`. Use the sign
of sin(u) to recover the same branch and preserve the unwrapped turn.

- [Partitioning](../../crates/vcad-kernel-booleans/src/cyl_band.rs)
  takes the wider of the real opening and the one with the nearest
  tip at 4p, then keeps the existing quarter-pitch margin. This
  chooses an existing cap station outside the actual opening.
- [Triangulation](../../crates/vcad-kernel-tessellate/src/lib.rs)
  compares interval midpoints. The first candidate used 6p
  throughout the level. The final version uses 5p when the actual
  tip angle is below 6p and 7p otherwise. This halves the maximum
  tip offset from two cap intervals to one inside the normal
  refinement range. A nonpositive reference radius leaves the real
  angles in use. All actual points, area checks, cylinders and STEP
  curves use the requested dimensions.
- Above the drill the first cap station can extend beyond the last
  curved station. Splitting the loop at the angular reversal then
  attached that cap station to the curved rail. When the partition
  stood several pitches away from the tip, three cap points could
  form a triangle on the cylindrical wall. Its normal was perpendicular
  to the local surface normal. The corrected split keeps the entire
  flat run together.

These rules apply to simple verified stock and tool cylinders. At
a change of sampling level a fresh capture can still be necessary.
The derivative of the mesh on one side of such a change cannot
predict the discrete change in triangles.

## Candidate comparisons

The following are development diagnostics on local variants of
`ef576dee`. Each archive records the parent commit and the loaded
extension hash. All use native analytical motion. A signature or
layout match alone does not imply a successful derivative check.

1. The first guide chose the largest power of two at most g/R
   as the reference relative clearance, using the corresponding
   radius for both decisions. With [precise capture](cross-correspondence/guide.json.gz),
   all 64 scaled edits matched layout but spatial matching still
   refused 32. Adding [material station checks](cross-correspondence/station.json.gz)
   restored all 64 replays.
2. The [neighbor driver](../../scripts/validate_cross_correspondence.py)
   uses seed 674210. Twelve cases sit on three powers of two,
   with random azimuth and spin. Another twelve sample clearances
   log-uniformly from 10^−4.2 to 10^−2 mm. Across 192 edits, the
   [power-of-two guide](cross-correspondence/neighbor-trial.json.gz)
   changed 55 signatures, including 48 at the new boundaries.
   Introducing another independent set of thresholds made
   arbitrarily small edits unstable.
3. The [cap-pitch guide](cross-correspondence/pitch-neighbors.json.gz)
   left only six changes and all six changed vertex count. But
   15/24 nominal neighbor meshes failed orientation. In the
   [60-wall screen](cross-correspondence/pitch-screen.json.gz)
   only 24/60 passed. [Doubling the local cap density](cross-correspondence/fine-screen.json.gz)
   increased the mesh size from 554–652 to 618–764 vertices and
   reduced orientation passes to 12/60. This experiment used
   eight widths in the refinement predicate and reference angles
   8p and 12p. It was rejected.
4. Keeping the entire flat rail together restored the original
   orientation checks without increasing cap sampling. In the
   [final neighbors](cross-correspondence/neighbors.json.gz),
   all 24 nominal meshes and all 192 fresh edits passed orientation.
   Of these edits 186 matched and replayed. The other six produced
   explicit topology errors, with the following actual sampling
   changes. Signed steps are in mm. Indices start at zero.

| Case | g in mm | Radius edits | Before | After |
| ---: | ---: | --- | ---: | ---: |
| 12 | 0.0000649162 | +5e−6 | 654 | 670 |
| 15 | 0.00382070 | −5e−6 | 590 | 574 |
| 22 | 0.000988180 | −5e−6, −1e−6, −5e−7, −2.5e−7 | 606 | 590 |

The smaller-step extrapolation passed 23/24 neighbor cases. Case 22
lost one side at every step. These neighbors include deliberately
selected thresholds and are separate from the original matrix.

## Scaled checks

The [scale screen](cross-correspondence/scaled.json.gz) keeps
the original two steps and all 16 nominal programs. It scales all
lengths by 0.25, 0.5, 2 or 4. The [weighted recheck](cross-correspondence/weighted.json.gz)
uses physical radius for differentiation and the same steps
multiplied by the length scale. Divide coordinates by this scale
in the trim reference and multiply the volume derivative reference
by its square. No adjustment is made to the velocity tolerance.

All 64 original signed edits and 128 weighted edits preserve
signature, triangles and replay. The 64 edits are included in the
128. All 32 original raw stencils remain over the velocity tolerance
even after restoring the 28 previously unavailable comparisons.
Both central steps sample substantial curvature at this clearance.
The 16/16 small-step extrapolations pass on fresh and replayed
positions and split normals. Worst errors were 3.39e−7 in velocity,
1.95e−9 for weighted positions and 6.42e−10 for weighted normals.
The maximum fixed-angle velocity error was 4.62e−12 and maximum
adjoint discrepancy was 2.23e−15. The largest relative error in
the volume derivative was 0.4344%.

## Two outlying mesh slopes

After freezing the first candidate, a separate [placement screen](../../scripts/screen_cross_clearance.py)
drew 128 new cases with seed 930416, azimuth uniform from −180°
to 180° and g log-uniform from 0.0001 to 0.01 mm. Both directions
and both signs occur equally. These are static 48-segment
measurements with zero spin. This is an independent diagnostic on
one family of operations. It cannot establish held-out CAD parity.

All [128 initial meshes](cross-correspondence/initial-placement.json.gz) were closed,
positively oriented, within 2% on centerline thickness and used
analytical seeds. Two exceeded the 1% limit for the radius derivative
of volume. In the [initial rechecks](cross-correspondence/initial-outliers.json.gz)
all six STEP routes passed, including topology, volume and support.
Both independent OCCT cuts passed too. At 24 and 48 segments the
frozen boundaries dominated the resolution and gave the same
volume slopes. All 32 edits retained layout and replay. Analytical
tip velocities agreed within 5.26e−13 mm/mm on the intersection
grid. For every step from 5e−6 through 2.5e−7 mm, the fresh and
replayed central differences of mesh volume agreed with the
native derivative within 2e−7 mm².

For a closed oriented mesh the derivative of volume equals the
integral of normal velocity. On a triangle this is its oriented
area vector dotted with the mean velocity of its three vertices.
Using the analytical split normals to assign triangles to each
surface gives these contributions in mm². Their sum reproduces
the native volume derivative. The continuous reference integrates
the complete axial chord along the drill circumference.

| Zero-based case | g in mm | Drill | Stock side | Caps | Mesh total | Continuous | Relative error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 61 | 0.0043431124 | −58.86448 | −0.72280 | 0 | −59.58728 | −58.92009 | 1.1324% |
| 96 | 0.0042774432 | −58.86148 | −0.65670 | 0 | −59.51819 | −58.91710 | 1.0202% |

The physical stock wall has zero normal velocity. The sliding
trim samples are tangent to the cylinder but their velocities
can have a normal component on the planar facets connecting
them to fixed cap stations. Those facets dominate the discrepancy.
Dropping their contribution would no longer differentiate the
actual mesh. Rebuilding the [previous checkpoint](cross-correspondence/baseline.json.gz)
in a separate worktree reproduced its original binary hash and
passed all 128 placements. The two misses were regressions. This
motivated the two narrower angular ranges in the final candidate.
An additional angular boundary can change diagonals during an
edit, so the final tests exercise this boundary directly.

## Final placement results

The [revised guide](../../crates/vcad-kernel-geom/src/transverse.rs)
keeps the 4p partition envelope and chooses the diagonal reference
in the nearer half of the refinement level. This limits the mismatch
at the tip to one pitch in the usual 4p–8p range. The second screen
uses the same 128 inputs as the first. Relative errors below refer
to the mesh volume derivative against the continuous reference.

| Version | Complete passes | Median | p95 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| [Round 65](cross-correspondence/baseline.json.gz) | 128/128 | 0.250% | 0.510% | 0.591% |
| [One reference per level](cross-correspondence/initial-placement.json.gz) | 126/128 | 0.404% | 0.887% | 1.132% |
| [Two references per level](cross-correspondence/placement.json.gz) | 128/128 | 0.311% | 0.612% | 0.828% |

The final version restores the two passes. The median and worst
slope errors remain higher than round 65. On the [follow-up cuts](cross-correspondence/outliers.json.gz),
the stock contribution fell in magnitude to 0.32211 and 0.28723 mm².
The drill and cap contributions stayed unchanged. The relative
errors fell to 0.452% and 0.393%. All six STEP imports, 32 signed
radius edits and four extrapolated motion checks passed.

All 128 [confirmation placements](cross-correspondence/confirmation.json.gz)
passed with seed 714283, drawn once after freezing the second
candidate. Relative slope error had median 0.264%, p95 0.710%
and maximum 0.830%. Maximum centerline thickness error was 1.39%.
These two sets now belong to the regression suite. The confirmation
set measures nominal mesh geometry and slope. It does not measure
signed edit stability or STEP fidelity.

## A remaining diagonal switch

The [boundary tests](cross-correspondence/transitions.json.gz)
deliberately place the nominal model at the new 6p decision.
Use `p = 2π/(158 × 2^j)`, `g = 5 (1 − cos(6p))` mm for j from
2 through 5 and azimuths 0°, 180°/158 and 17°. All 12 nominal
meshes pass with worst relative slope error 0.944%. All 96 signed
edits retain the B-rep signature, mesh orientation and valid
frozen replay. Only 48 preserve the triangle indices. The other
48 cross between the two diagonal references.

Every central stencil loses one side for fresh comparison at this
boundary. The 12 frozen extrapolations pass with maximum error
2.89e−7. The frozen derivative belongs to that capture. Using
it as the derivative of a fresh mesh indexed the same way would
silently pair different triangles. An optimizer that needs a
fixed layout must check both the signature and `same_mesh_layout`.
The [next target](../kernel-targets.md#diagonal-transitions-in-a-refined-strip)
keeps these cases separate from the six genuine changes of
sampling density above.

## Original checks on the final candidate

The [full sweep](cross-correspondence/wall.json.gz) passes all
60 positive-clearance constructions, 180 STEP imports and 120
nominal mesh checks. At exact internal contact all 36 routes
remain unsupported. Maximum STEP support error was 3.14e−10 mm
and maximum relative volume error 8.88e−13. Of 60 independent
OCCT cuts, all were valid and 36 passed the separate support
check. As in the [previous study](cross-wall.md#clearance-sweep-results),
24 exceeded that tolerance, reaching 5.04e−5 mm.

| Test | Round 65 | First candidate | Final candidate |
| --- | ---: | ---: | ---: |
| Matched and replayed wall edits | 920/960 | 960/960 | 960/960 |
| Worst absolute relative mesh slope error | 0.545% | 0.972% | 0.8302% |
| Wall stencils at the two original steps | 72/240 | 72/240 | 72/240 |
| Missing pairs in those stencils | 32 | 0 | 0 |
| Smaller-step extrapolations | 120/120 | 120/120 | 120/120 |

In the 120 wall states every nominal mesh was oriented and
closed. Maximum relative mesh volume error was 0.0196%. The
minimum centerline thickness was 98.676% of the request. Worst
relative slope errors at g = 0.01, 0.003, 0.001, 0.0003 and
0.0001 mm were 0.4274%, 0.7196%, 0.8302%, 0.4110% and 0.5801%.

The fixed-angle analytical velocity error has median 1.38e−12,
p95 2.80e−11 and maximum 3.43e−11. Maximum discrepancy between
the weighted forward and reverse position contractions was
1.00e−15. No local probes or fallback parameters were used.
At steps 5e−6 and 1e−6 mm there were 96 and 72 numerical misses.
Even the exact central secant differs from the tip velocity
at these steps. Across all four step sizes the maximum velocity
error differed from the [predicted bias](cross-wall.md#how-the-derivative-was-checked)
by at most 2.37e−7. The two-step Richardson comparison at
5e−7 and 2.5e−7 mm had worst errors 3.53e−7 in velocity,
2.96e−9 for weighted positions and 4.13e−10 for weighted normals.
This comparison supplements the raw results.

The [original radius cohort](cross-correspondence/slope.json.gz)
kept all 120 prior passes and now has both sides for all 16
remaining numerical misses. All 102 STEP imports from the
[original cases](cross-correspondence/cases.json.gz) passed.
The four coarse separated mesh volume failures remain. The
512 mixed probes, 96 cap-alignment stencils, 360 associated
imports, 16 scaled alignment programs and 172 parallel and
blend controls passed. These groups overlap.

## Reproduction

Use the complete checkpoint for the audit scripts and archived
measurements. The [manifest](cross-correspondence/suites.json)
records native revisions, extension paths and hashes, software,
test outcomes and file digests. The drivers record the current
commit and the loaded extension. For a source rerun, use a fresh
output folder and keep the native build fixed throughout.

```sh
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/cross-correspondence
mkdir -p "$out"
python -m pytest -q tests/test_cross_motion.py
python scripts/probe_cross_wall.py "$out/screen.json"
python scripts/validate_cross_wall.py "$out/wall.json"
python scripts/validate_cross_layout.py "$out/aligned.json"
python scripts/probe_cross_layout.py "$out/layout.json"
python scripts/probe_cross_scale.py "$out/scale.json"
python scripts/probe_cross_scale.py "$out/scaled.json" --thin
python scripts/probe_cross_drill_motion.py "$out/slope.json"
python scripts/validate_cross_drill.py "$out/cases.json"
python scripts/validate_cross_motion.py "$out/development.json"
python scripts/validate_cross_motion.py "$out/reserved.json" --reserved
python scripts/validate_blend_contact.py "$out/blend.json" --mode static
python scripts/validate_blend_contact.py "$out/blend-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard.json" --mode static
python scripts/validate_bore_web.py "$out/guard-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard-confirm.json" --mode static --confirm
python scripts/validate_cross_correspondence.py "$out/weighted.json"
python scripts/validate_cross_correspondence.py "$out/neighbors.json" --neighbors
python scripts/validate_cross_correspondence.py "$out/transitions.json" --transitions
python scripts/screen_cross_clearance.py "$out/placement.json"
python scripts/screen_cross_clearance.py "$out/confirmation.json" --reserved
cp docs/results/cross-correspondence/{baseline,initial-placement}.json.gz "$out/"
python scripts/screen_cross_clearance.py "$out/outliers.json" --inspect "$out/initial-placement.json.gz"
python scripts/check_cross_correspondence.py "$out" --placements
python scripts/check_cross_correspondence.py docs/results/cross-correspondence --placements
python scripts/check_cross_wall.py docs/results/cross-wall
python scripts/check_cross_layout.py docs/results/cross-layout
python scripts/check_cross_motion.py docs/results/cross-motion
python scripts/check_cross_drill.py docs/results/cross-drill
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_cross_motion.py "$out/time.json"
```

For the two earlier placement runs, execute the current
`screen_cross_clearance.py` from worktrees of `ef576dee` and
`2420237f` using the extension built from the respective worktree.
Use the first argument alone to produce the 128 rows. The second
run supplies the input to `--inspect` at both native revisions
`2420237f` and `9c095a2d`. The initial code also passed 1,172
release Rust tests and 384 default Python tests. The extra
placement test exposed the two misses after those gates were set.

## CPU checks and cost

Default release Rust passed 1,172 tests with four ignored.
The default Python suite reported 386 passed, 18 skipped in 47.99s.
The [suite record](cross-correspondence/suites.json) lists the optional
joined-bore and CUDA/nvdiffrast skips. No GPU checks ran.

The [CPU run](cross-correspondence/time.json) used the same four seven-input
programs and settings as [round 65](cross-wall.md#cpu-checks-and-cost).
The AMD EPYC 9V74 host allowed four CPUs. Rayon used two threads,
with one each for OpenMP and OpenBLAS.
Each program had one warmup followed by ten timed calls at 48
segments and one height segment. Reverse includes the gradient of
the sum of mean squared positions and mean split normals. The
measurements are separate runs on the shared CPU host.

| Operation | Previous median ms | Median ms | p95 ms | Max ms |
| --- | ---: | ---: | ---: | ---: |
| Forward with capture | 17.71 | 17.52 | 21.27 | 22.27 |
| Reverse | 1.89 | 1.82 | 2.37 | 7.89 |
| Retained STEP | 1.75 | 1.70 | 2.01 | 2.37 |

Peak process RSS of 724,668 KiB includes the Python runtime,
PyTorch and CAD libraries. The measurements do not isolate kernel
allocation or establish a speed advantage.

The slowest reverse call took 7.89 ms on the fourth program in
repeat zero. A [second run](cross-correspondence/repeat.json)
with the same command measured 2.01 ms median, 2.54 ms p95 and
6.10 ms maximum for reverse. The fourth program again accounted
for the maximum, this time on repeat seven. It is a 494-vertex
model at −0.35 mm offset, outside the thin-wall refinement region.
This timing variation remains unexplained.
