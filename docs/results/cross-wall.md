# Transverse drilling near internal tangency

Round 65 tested `f26f882f` on `6f0ca7b3` against the
[thin-wall targets](../kernel-targets.md#thin-walls-on-a-transverse-drill).
The stock radius is 5 mm, its height 16 mm and the drill radius
1.5 mm. The 14 mm through-drill crosses at height 8 mm. Its
center is offset by ±(3.5 − g) mm from the stock axis where g
is the radial clearance. Use both drill directions at azimuths
0°, 180°/158 and 17°. The first two differ by half a cap interval.
Repeat for five positive clearances and exact contact. This is
development data. It does not establish general CAD kernel parity.

## What broke

The [baseline](cross-wall/baseline.json.gz) built 52/60 cuts at
48 segments. All eight positive-clearance refusals occurred at
zero azimuth with g = 0.0003 or 0.0001 mm. The stock opening
extrema occur at angular offsets ±θ from the thinnest section,
where `θ = acos(1 − g/R)`. At g = 0.0001 mm the entire gap spans
0.01265 radians. The unrefined rim pitch is 2π/158 or 0.03977
radians. At zero azimuth no existing vertex lies between the two
extrema, so the partitions can consume the side needed for the
other branch. The exact path refused with `WatertightnessSwap`.

At g = 0.001 mm the two nearest stock stations just fit. The mesh
then has a wall only 0.00001165 mm thick at the centerline because
the stock chord cuts almost all the way to the drill. Positive
signed volume and consistent incidence alone miss this error.
An early diagnostic incorrectly applied triangle subareas to
the preceding barycentric coordinate. Comparing the two triangles
sharing the axial edge exposed the indexing mistake. The archived
baseline reruns all 72 configurations with the corrected measurement.

## Implementation and experiments

- [Stock caps](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
  use the simple perpendicular through-drill eligibility test.
  Refine both circular boundaries before splitting. Halve a rim
  interval while four times its width exceeds both θ and the
  angular distance of its midpoint from the thin section. Each
  normalized midpoint depends on the stock endpoints. The
  [freezer](../../crates/vcad-kernel-booleans/src/freeze.rs) shares
  the resulting vertices with both faces of each rim. A cap with
  a fine interval below three quarters of its mean pitch reserves
  a quarter of that fine interval outside each extremum. Uniform
  caps retain the chord sag rule.
- [Cylinder intersection](../../crates/vcad-kernel-booleans/src/ssi.rs)
  evaluates both branches at the same angles. Near the drill's
  closest approach, the axial half-chord behaves locally like
  `sqrt(2 R (g + r δ²/2))` where δ measures angle from the
  extremum. Resolve the scale `sqrt(2 g/r)` with the same dyadic
  rule, then insert the tool seam once. No existing analytic
  sample is displaced. This sampling change applies to the
  unequal perpendicular cylinder formula. Only the verified
  through-cut gets the specialized stock and derivative paths.
  Both refinements stop at depth eight.
- [Tessellation](../../crates/vcad-kernel-tessellate/src/lib.rs)
  checks the range mismatch against the largest actual interval
  on a tagged stock. Previously, refinement at one end reduced
  the mean enough to divert the other end into general trimming,
  adding 332 vertices on one rotated cut. Existing density and
  winding checks still apply. For a flat rail with adjacent
  intervals differing by a factor greater than 4/3, compare
  interval midpoints when choosing diagonals. Uniform caps
  retain the prior terminal-interval rule.

Cap refinement alone built all 60 positive cases. The worst
relative volume slope error increased from 4.89% on the 52 built
cases to 5.80%. Refining the drill angles too brought the worst
error to 0.573%. The smaller diagnostics below used the positive
offset, forward direction and 48 segments across the 15 gap and
azimuth pairs. Each compares four signed edits at the original
steps, giving 60 opportunities for a correspondence change.

| Diagnostic | Same layout | Changed layout with same signature | Changed signature |
| --- | ---: | ---: | ---: |
| [Both grids, mean-pitch sag](cross-wall/bothmotion.json.gz) | 42 | 11 | 7 |
| [Finest-pitch sag](cross-wall/fine.json.gz) | 44 | 13 | 3 |
| [Range check and fine setback](cross-wall/range.json.gz) | 47 | 12 | 1 |
| [Midpoint order on graded caps](cross-wall/graded.json.gz) | 55 | 4 | 1 |

The [cap-only](cross-wall/refine.json.gz) and [both-grid](cross-wall/both.json.gz)
screens and the exploratory motion files record parent revision
`6f0ca7b3` and their own binary hashes. The motion diagnostics
used the original quadrature, which showed roundoff warnings at
small gaps. The final driver squares the integration variable
starting at each endpoint separately and cross-checks the result
using an independent sine substitution. This change concerns
only reference integration. Native gradients still come from dcad.

## Thickness and solid checks

Measure in a frame with the drill along X and positive Y pointing
toward the thin wall. The line through X = 0 and Z = 8 should have
four intersections at −5, 2 − g, 5 − g and 5 mm. The [driver](../../scripts/validate_cross_wall.py)
uses OCCT's line intersector on the retained 48-segment STEP after
reimport. Direct export and the two capture routes must produce
the same bytes. The [mesh measurement](../../scripts/probe_cross_wall.py)
intersects the same line with the actual double-precision triangles
at each resolution and merges duplicate edge hits within 1e−9 mm.
The measurement tests the narrowest radial section of the analytic
model. It cannot certify the absence of every mesh self-intersection.

The [original STEP group](cross-wall/cases.json.gz) improved from
90/102 accepted imports to 102/102. At 24 segments four separated
controls still miss the 1% mesh volume limit. The [original radius
group](cross-wall/slope.json.gz) keeps all 120 passing stencils.
Of the 16 newly admitted thin-wall checks, eight lack a matching
fresh layout and eight exceed the velocity threshold. Thus 120/136
meet the complete original motion gate. All 68 nominal mesh volume
derivatives pass, with worst relative error 0.300%.

## How the derivative was checked

At a drill extremum let `b = R − g` and
`x(b) = sqrt((R − b)(R + b))`. The two ring tips lie at ±x(b).
For an increase in drill radius, the positive tip has velocity
`−b / x(b)`. Its exact central secant at step h has velocity
`−2 b / (x(b + h) + x(b − h))`. At g = 0.0001 mm the two differ
even with exact arithmetic. The true derivative grows to about
158 mm/mm in magnitude. A central secant at h = 1e−6 mm has an
absolute error of about 0.00198 mm/mm before numerical roundoff.
A fixed 1e−6 absolute velocity criterion therefore rejects this
comparison even when the velocity is correct.

The [motion driver](../../scripts/probe_cross_drill_motion.py)
retains both original steps. It additionally records h = 5e−7
and 2.5e−7 mm and evaluates `(4 D(h) − D(2h))/3` on each compatible
pair of central differences. The extrapolation is a diagnostic.
It does not replace failed raw comparisons. For each step the
[audit](../../scripts/check_cross_wall.py) compares the maximum
fresh component error to the exact secant bias projected onto
the largest Cartesian component of the rotated drill direction.
It checks the native velocity against the fixed-angle formula on
every identified intersection vertex separately.

## Clearance sweep results

The [final sweep](cross-wall/wall.json.gz) built every positive
clearance. The [48-segment screen](cross-wall/screen.json.gz)
agrees. Each row below covers 12 programs and 24 motion states.
A raw stencil passes only if both signs preserve signature,
layout and orientation and all fresh and frozen comparisons pass.

| Clearance mm | Baseline builds | STEP imports | Minimum mesh thickness as % of requested | Worst slope error | Passing original stencils |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 12/12 | 36/36 | 99.68% | 0.183% | 48/48 |
| 0.003 | 12/12 | 36/36 | 99.56% | 0.409% | 24/48 |
| 0.001 | 12/12 | 36/36 | 98.68% | 0.444% | 0/48 |
| 0.0003 | 8/12 | 36/36 | 98.79% | 0.420% | 0/48 |
| 0.0001 | 8/12 | 36/36 | 99.29% | 0.545% | 0/48 |

All 180 STEP imports yielded a valid single solid with two
complete intersection rings and shared, oppositely oriented edges.
Maximum sampled trim residual was 3.14e−10 mm and maximum relative
volume error 8.88e−13. The largest centerline thickness error
measured on the STEP cylinders was 8.21e−15 mm. This is an
axis-specific numerical check, not a bound on machining accuracy.
The 120 nominal meshes were closed and positively oriented, with
maximum relative volume error 0.0195%. Mesh size rose from
492–493 vertices on accepted baseline configurations to 554–652.

All 60 independent OCCT cuts were valid and within the volume
limit. On 24 of them the 17-point per-edge support check exceeded
1e−6 mm, reaching 5.04e−5 mm. These were both signs at 0.001 mm
and negative offsets at 0.003 and 0.0001 mm. At exact internal
contact OCCT returned valid solids for all 12 cases. The kernel
refused the uncertified intersection on all 36 routes. These
remain unsupported and earn no modeling coverage.

| Central step mm | Raw passes | Numeric misses | Missing corresponding pairs | Largest fresh velocity error |
| --- | ---: | ---: | ---: | ---: |
| 5e−6 | 24 | 72 | 24 | 3.18e−3 |
| 1e−6 | 48 | 64 | 8 | 1.98e−3 |
| 5e−7 | 48 | 72 | 0 | 4.95e−4 |
| 2.5e−7 | 72 | 48 | 0 | 1.24e−4 |

Of 960 signed edits, 920 matched, 32 changed mesh indices with
an unchanged signature and eight triggered topology rejection on
replay. All fresh meshes were valid. All 40 correspondence losses
occurred at g = 0.0001 mm. Decreasing the drill radius by 5e−6 mm
changed layout at every azimuth. At 17°, increasing the radius by
1e−6 mm changed layout, and an increase of 5e−6 mm changed the
signature. Each combination covers both signs of the offset, both
directions and two resolutions. These are the next reproducers.

At the original steps, 72/240 central stencils passed. Where
fresh and nominal meshes corresponded, the maximum fresh velocity
error differed from the predicted tip bias by at most 6.43e−8.
At the two smallest steps the combined Richardson check passed
120/120 states. The worst errors across fresh and replayed
comparisons were 3.53e−7 in velocity, 2.96e−9 for the position
pullback and 4.02e−10 for the normal pullback. The independent
fixed-angle velocity error had median 1.38e−12, p95 2.80e−11
and maximum 3.43e−11. Both cylinder constraint residuals were
below 7.30e−12. No local or full fallback parameters were used.

All 512 prior combined direction checks, 64 associated STEP
imports, 96 cap alignment stencils, 360 alignment imports, 16
scaled programs and 172 parallel and blend controls passed.
The 48 signed alignment STEP routes also passed. These regression
groups overlap. No final held-out comparison was performed.
Exact contact, more general orientations and nearly equal
cylinder radii require separate study.

## Scaling exposed an export defect

The [supplemental screen](cross-wall/scaled.json.gz) scales the
0.0001 mm case at zero azimuth, including both dimensions and
central steps, by 0.25, 0.5, 2 and 4. It uses the retained
48-segment handle and both signs and directions. This is a
separate group of 16 nominal imports. Its section coordinates
are divided by the scale before comparison.

[The first implementation](cross-wall/coarse.json.gz), `7e44707a`,
built valid-looking solids at the two smaller scales but exported
straight chords in place of the cylinder intersection. OCCT
accepted the files. All eight missed shared edge, support and
volume checks, with maximum residual 0.000904 mm and relative
volume error 2.12e−5. The first release run also exposed a stale
test expecting 88 stations per branch at 0.01 mm clearance.
The [velocity and acceleration test](../../crates/vcad-kernel-diff/tests/transverse_drill.rs)
now checks all 104 refined stations and the 128 stations at
0.0001 mm, without changing the derivative thresholds.

The [sewing diagnostic](cross-wall/sewing.json) counted active
half-edges lacking a twin on the quarter and half scale Rust
solids. Reproduce with `cut` in the derivative test, scaling all
lengths at offset 3.4999, spin zero, and positive tool direction.
Count `topology.half_edges.values().filter(|e| e.next.is_some() && e.twin.is_none()).count()`
at `7e44707a`. There were 408 and 432 orphans, respectively.
Setting `VCAD_NO_WELD2=1` in that diagnostic removed both sets.
The coarse 0.0015 mm weld merged distinct stations while their
edges still had matching traversal directions. Reversing the
drill traversal later could no longer pair the rims.

[The final sewing path](../../crates/vcad-kernel-booleans/src/sew.rs)
at `f26f882f` uses fine repair on the identified through-drill.
The reversed cutter still goes through the normal orientation
and pairing checks. Exact mode rejects an unverified cut. Every
outer-loop edge must have a reciprocal twin traversing the same
endpoints in reverse, and the analytic intersection samples must
survive. [The STEP regression](../../crates/vcad-kernel-step/tests/circle_reconstruction.rs)
checks the scaled topology and resulting curve types. The final
validation used the default weld settings.

All 16 scaled STEP imports now pass. The worst support residual
is 3.23e−10 mm, worst relative volume error 7.27e−13 and worst
mesh slope error 0.507%. The 32 additional raw position velocity
stencils still miss. Of those, 28 lack a comparable pair and
four exceed the derivative tolerance. The scaled screen does
not include smaller-step extrapolation or weighted pullbacks.


## Reproduction

Use this checkpoint for the complete audit. The [manifest](cross-wall/suites.json)
identifies the tested native revision, Python extension, runtime
versions, suite results and SHA-256 hashes of the archived data.
Use a new directory. The wall driver writes one row atomically
after each program and resumes when the revision, binary and
completed case IDs still match. To repeat the baseline screen,
use the new `scripts/probe_cross_wall.py` with a checkout and
release extension of `6f0ca7b3`. For the initial scale comparison
run `scripts/probe_cross_scale.py` with `--thin` at `7e44707a`.
Use the current script in both cases. In the final run the default
tests, screen and timings use the same native source revision.
An intermediate Rust rerun after fixing the sample count passed
the derivative test but two doctest targets lost a shared library
during another build. The final run used a separate build window.

```sh
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/cross-wall
mkdir -p "$out"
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
python scripts/check_cross_wall.py "$out"
python scripts/check_cross_wall.py docs/results/cross-wall
python scripts/check_cross_layout.py docs/results/cross-layout
python scripts/check_cross_motion.py docs/results/cross-motion
python scripts/check_cross_drill.py docs/results/cross-drill
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_cross_motion.py "$out/time.json"
```

## CPU checks and cost

Default release Rust passed 1,171 tests with four ignored.
The default Python suite reported 379 passed, 18 skipped in 45.05s.
The [suite record](cross-wall/suites.json) lists the optional
joined-bore and CUDA/nvdiffrast skips. No GPU checks ran.

The [CPU run](cross-wall/time.json) used the same four seven-input
programs and settings as [round 64](cross-layout.md#cpu-checks-and-cost).
The AMD EPYC 9V74 host allowed four CPUs. Rayon used two threads,
with one each for OpenMP and OpenBLAS.
Each program had one warmup followed by ten timed calls at 48
segments and one height segment. Reverse includes the gradient of
the sum of mean squared positions and mean split normals. The
measurements are separate runs on the shared CPU host.

| Operation | Previous median ms | Median ms | p95 ms | Max ms |
| --- | ---: | ---: | ---: | ---: |
| Forward with capture | 17.20 | 17.71 | 23.75 | 26.91 |
| Reverse | 1.84 | 1.89 | 3.09 | 3.45 |
| Retained STEP | 1.73 | 1.75 | 2.18 | 2.30 |

Peak process RSS of 725,260 KiB includes the Python runtime,
PyTorch and CAD libraries. The measurements do not isolate kernel
allocation or establish a speed advantage.

The 0.01 mm wall at offset 3.49 mm grew from 494 to 556 vertices.
Its median forward time rose from 17.10 to 19.08 ms. A
[repeat](cross-wall/repeat.json) with the same command in a fresh
process measured 18.92 ms, about 11% above the previous round.
The other three programs kept 494 vertices and their repeat
forward medians remained within 0.2 ms of the previous round.
The additional work on the thin model is a cost of refinement.
Across all four programs repeat p95 times were 21.08, 2.54 and
2.05 ms for capture, reverse and STEP respectively. Both runs
show higher tail latency than the previous round, with substantial
variation between runs.
