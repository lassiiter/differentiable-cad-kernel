# Volume derivatives on shallow cylindrical cuts

Round 72 tests `822f5628` against [round 71](blind-clearance.md)
at `4052072b`. The shallow penetration screen went from 87
to 96 passing radius derivatives out of 96. The largest
relative error dropped from 1.731% to 0.553%. All 96 meshes
closed on both builds. This is a mesh derivative test on
a restricted family of solids. The reference is the
independent integral for the continuous solid.

Two issues needed different repairs. The stock surface
contributed a spurious rate to the mesh volume. Separately,
a small angular separation between the opening and the
stock partition could cause a large change in tessellated
volume and a refused edit. The [target](../kernel-targets.md#shallow-penetration-and-sampling-changes)
also asks for stable sampling. The measured changes of
layout at the sampling thresholds remain open.

## Where the derivative came from

For the perpendicular tool, let R be stock radius, r tool
radius, d lateral offset and L the signed axial location
of the floor, negative on the entrance side. Along the
cutter circumference the depth of the hole varies with
angle. The rate of remaining volume with respect to r is

```text
−r ∫₀²π [sqrt(R² − (d + r sin φ)²) + L] dφ.
```

Only the cutter wall has nonzero normal motion under this
edit. For each triangle with oriented vertices a, b and c,
compute the flux of the interpolated vertex velocity by

```text
((b − a) × (c − a)) · (a′ + b′ + c′) / 6.
```

The [flux driver](../../scripts/probe_shallow_flux.py)
classifies the triangles by their split normals and support
coordinates after undoing the pose. It records the two
caps together, floor, stock wall and cutter wall. Summed
over the closed mesh, these terms must reproduce the native
reverse derivative of the tetrahedral volume to 10⁻⁹ mm².
The contribution of a patch is its normal flux. Taking
a derivative of the open patch's tetrahedral sum alone
would introduce contributions along its edges.

For the centered 1 mm cutter on 4 mm stock the reference
was −0.406927 mm². The cutter contributed −0.406798 mm².
The [previous stock triangles](shallow-motion/old-flux.json.gz)
contributed +0.006913 mm² even though the stock radius was
fixed. With the [new triangles](shallow-motion/flux.json.gz)
that term was +0.002118 mm². The caps and floor contributed
less than 10⁻⁹ mm² on every case. Dividing absolute errors
by the magnitude of the reference rate gives the following
distribution over the 96 development inputs. Columns use
median / nearest-rank p95 / maximum.

| Measurement | Previous | Current |
| --- | ---: | ---: |
| Absolute stock flux / reference | 0.002642 / 0.01334 / 0.01699 | 0.000929 / 0.004276 / 0.005204 |
| Cutter rate relative error | 0.000273 / 0.000531 / 0.000624 | 0.000273 / 0.000531 / 0.000624 |
| Total rate relative error | 0.002423 / 0.01306 / 0.01731 | 0.000784 / 0.004062 / 0.005522 |
| Vertices | 759 / 845 / 861 | 1,089 / 1,242 / 1,260 |

## Sample the cylindrical wall

A point sliding on a cylinder has zero normal velocity on
that surface. The normal of a long triangle incident to
that point can point slightly away from the cylinder normal.
That discrepancy matters when the continuous volume rate
is small. The [new construction](../../crates/vcad-kernel-tessellate/src/lib.rs)
bisects interior edges from the cap rail to the opening on
the shallow stock strips. It projects each chord midpoint
radially onto the stock. Equivalently, the new point has
the mean axial height and the midpoint of the shorter
angular interval. It uses the same [helical interpolation](../../crates/vcad-kernel-tessellate/src/frozen.rs)
as the [graded thin wall](cross-diagonals.md). The plan
differentiates both endpoints in forward and reverse modes.

Each adjacent triangle uses the same midpoint. The first
and last edges and the two boundary rails remain intact.
When the winding test requires the visibility fallback
near a stock end, discard the proposed interior samples
and recipes before triangulating from the original rails.
The [sewn result](../../crates/vcad-kernel-booleans/src/pipeline.rs)
records whether the shallow opening grid was used.
Topology edits that clear the verified cylinder pair also
clear this marker. Through cuts and ordinary blind holes
retain their prior sampling rule.

The [first experiment](shallow-motion/mid.patch.gz)
applied bisection more broadly. It [passed all 96 rates](shallow-motion/mid-grid.json.gz)
but [failed two captures of the larger mixed edit](shallow-motion/midnine.json.gz)
on size input 83. Both were the same physical cut at
different resolutions. The smaller local signed steps
passed. We kept that failure and narrowed the scope of
the midpoint rule in `f1cdd1d1`.

## A real angular interval was treated as zero

At input 83 the lower angular tip of the opening falls
close to a cap station. The minimum setback for the
partition was about 4.14 microradians. The two-chain
tessellator treated steps up to 10 microradians as vertical
to accommodate vertices inserted by neighboring faces.
When the tip lay between these two limits, the two stages
disagreed about which rail contained the tip. The native
Boolean diagnostic reported approximately 1,991 mm³
instead of 2,232 mm³ on the edited stock and correctly
refused the result.

On the verified shallow stock keep angular direction down
to the ordinary 10⁻⁹ radian run tolerance when assigning
rails. Other faces retain their allowance for chord error.
The Boolean volume guard is unchanged.

The [alignment test](../../scripts/probe_shallow_alignment.py)
uses eleven mixed increments and ten prescribed tip offsets,
both entrance directions and both cutter orientations.
It includes the interval around the old 10 microradian
decision. Compare the [previous](shallow-motion/old-alignment.json.gz)
and [current](shallow-motion/alignment.json.gz) records.

| Cases | Previous verified geometry | Current verified geometry |
| --- | ---: | ---: |
| Mixed edits | 30/44 | 44/44 |
| Prescribed tip offsets | 31/40 | 40/40 |

All 23 previous refusals reported volume disagreement.
Each current cut has a closed oriented mesh, a radius
derivative within 1% and a retained STEP export passing
the independent import, trim and floor checks.

## Motion of the opening, wall and floor

The nine development inputs use both cutter orientations
and two tessellation settings. The [independent set](../../scripts/validate_shallow_motion.py)
uses seed 721946 with 16 variable radii, offsets, depths,
inclinations, spins and poses. Its ranges were fixed before
the run. Use the [round 71 protocol](blind-clearance.md#edited-geometry-and-derivatives)
with ten coordinate directions, a mixed direction, two
probe sizes and a larger mixed edit for STEP reimport.
The checker additionally distinguishes interior stock
points from trim and floor samples and verifies their
support residuals. These comparisons do not constitute
a held-out evaluation of the entire kernel.

### Directional results

All values are median / nearest-rank p95 / maximum unless
a count is specified. Volume and nonzero slope errors are
relative. Each motion error uses the larger of the fresh
and frozen discrepancies on that stencil.

| Check | [Nine](shallow-motion/nine.json.gz) | [Reversed](shallow-motion/nine-reverse.json.gz) | [721946](shallow-motion/draw-new.json.gz) | [721946 reversed](shallow-motion/draw-new-reverse.json.gz) |
| --- | ---: | ---: | ---: | ---: |
| Meshes | 18 | 18 | 32 | 32 |
| OCCT cuts | 9 | 9 | 16 | 16 |
| STEP imports | 45 | 45 | 80 | 80 |
| Directional checks | 396 | 396 | 704 | 704 |
| Signed edits | 792 | 792 | 1,408 | 1,408 |
| Vertices | 1024 / 1096 / 1096 | 1024 / 1096 / 1096 | 1056 / 1220 / 1220 | 1056 / 1220 / 1220 |
| Interior stock samples | 287 / 335 / 335 | 287 / 335 / 335 | 305 / 411 / 411 | 305 / 411 / 411 |
| Interior stock residual mm | 1.776e-15 / 1.776e-15 / 1.776e-15 | 1.776e-15 / 1.776e-15 / 1.776e-15 | 2.665e-15 / 2.665e-15 / 2.665e-15 | 2.665e-15 / 2.665e-15 / 2.665e-15 |
| OCCT volume | 1.156e-11 / 1.528e-11 / 1.528e-11 | 1.156e-11 / 1.528e-11 / 1.528e-11 | 5.814e-12 / 3.39e-11 / 3.39e-11 | 5.814e-12 / 3.39e-11 / 3.39e-11 |
| STEP volume | 4.885e-14 / 1.756e-13 / 1.756e-13 | 4.885e-14 / 1.761e-13 / 1.761e-13 | 7.139e-14 / 4.423e-13 / 4.423e-13 | 5.04e-14 / 4.416e-13 / 4.419e-13 |
| STEP support mm | 2.11e-10 / 3.27e-10 / 3.27e-10 | 2.11e-10 / 3.27e-10 / 3.27e-10 | 1.81e-10 / 3.242e-10 / 3.242e-10 | 1.81e-10 / 3.244e-10 / 3.244e-10 |
| Opening mm | 2.819e-10 / 3.27e-10 / 3.27e-10 | 2.819e-10 / 3.27e-10 / 3.27e-10 | 3.08e-10 / 3.242e-10 / 3.242e-10 | 3.08e-10 / 3.244e-10 / 3.244e-10 |
| Floor center mm | 1.8e-15 / 3.581e-15 / 3.883e-15 | 9.93e-16 / 2.027e-15 / 2.082e-15 | 1.362e-15 / 2.677e-15 / 3.596e-15 | 1.601e-15 / 3.468e-15 / 3.662e-15 |
| Floor area | 5.551e-16 / 2.22e-15 / 4.552e-15 | 1.332e-15 / 2.665e-15 / 3.109e-15 | 7.216e-16 / 1.776e-15 / 5.44e-15 | 7.772e-16 / 2.665e-15 / 2.998e-15 |
| Floor normal | 6.123e-17 / 1.239e-16 / 1.239e-16 | 6.123e-17 / 6.755e-17 / 1.3e-16 | 1.241e-16 / 1.761e-16 / 2.451e-16 | 1.13e-16 / 2.498e-16 / 2.706e-16 |
| Mesh volume | 0.0001902 / 0.0002964 / 0.0002964 | 0.0001902 / 0.0002964 / 0.0002964 | 0.0002125 / 0.0002588 / 0.0002588 | 0.0002125 / 0.0002588 / 0.0002588 |
| Radius slope | 0.004062 / 0.005522 / 0.005522 | 0.004058 / 0.005528 / 0.005528 | 0.0007071 / 0.004203 / 0.004203 | 0.0006996 / 0.004207 / 0.004207 |
| Floor slope | 0.0005928 / 0.0006847 / 0.0006847 | 0.0005951 / 0.0006884 / 0.0006884 | 0.000547 / 0.0008499 / 0.0008499 | 0.0005498 / 0.00085 / 0.00085 |
| Tilt slope | — | — | 0.0005528 / 0.0008478 / 0.0008478 | 0.0005598 / 0.0008479 / 0.0008479 |
| Rim sag mm | 0.000238 / 0.0002475 / 0.0002475 | 0.000238 / 0.0002475 / 0.0002475 | 0.0002336 / 0.0002498 / 0.0002498 | 0.0002336 / 0.0002498 / 0.0002498 |
| Rim speed | 3.331e-16 / 2.331e-14 / 4.086e-14 | 2.22e-16 / 4.274e-14 / 4.73e-14 | 4.441e-16 / 1.554e-14 / 5.573e-14 | 3.868e-16 / 1.525e-14 / 7.594e-14 |
| Disk sag mm | 0.0009518 / 0.0009898 / 0.0009898 | 0.0009518 / 0.0009898 / 0.0009898 | 0.0009341 / 0.000999 / 0.000999 | 0.0009341 / 0.000999 / 0.000999 |
| Disk speed | 6.043e-17 / 3.941e-15 / 5.44e-15 | 5.966e-17 / 3.886e-15 / 5.107e-15 | 3.331e-16 / 3.22e-15 / 4.441e-15 | 1.665e-16 / 3.664e-15 / 5.44e-15 |
| Velocity | 1.776e-09 / 1.813e-08 / 3.419e-08 | 1.743e-09 / 1.79e-08 / 3.497e-08 | 1.504e-09 / 8.914e-09 / 1.907e-08 | 1.439e-09 / 9.054e-09 / 2.836e-08 |
| Position | 6.944e-12 / 7.635e-11 / 2.44e-10 | 6.759e-12 / 1.111e-10 / 2.783e-10 | 6.89e-12 / 5.704e-11 / 2.278e-10 | 7.623e-12 / 8.503e-11 / 2.271e-10 |
| Normal | 1.414e-12 / 3.983e-11 / 7.528e-11 | 1.116e-12 / 3.838e-11 / 1.232e-10 | 1.874e-12 / 2.042e-11 / 5.939e-11 | 1.574e-12 / 2.526e-11 / 8.087e-11 |
| Adjoint | 3.361e-18 / 4.163e-17 / 9.714e-17 | 3.469e-18 / 4.857e-17 / 8.327e-17 | 3.469e-18 / 3.469e-17 / 7.633e-17 | 3.469e-18 / 2.776e-17 / 6.245e-17 |

All 100 meshes passed the combined direction and
export checks. Maximum zero-tilt slope error was
3.084e-07 mm³/degree. Maximum entrance speed was 0 and
maximum absolute entrance slope was 0 mm².
All 4,400 signed edits retained the layout
and signature. Maximum position and split normal replay
errors for matched layouts were 7.994e-15 mm and 1.471e-15.
The maximum stock-side radial sag was 9.76e-05 mm.

## Sampling thresholds remain

For [these tests](shallow-motion/alignment.json.gz), use
signed steps of 10⁻⁶ and 5×10⁻⁶ mm. Check depth where the
projected penetration reaches half a tool radius. For the
lateral test, solve for the offset where the midpoint of a
chosen stock chord reaches the edge of the refinement
interval. Keep the cut shallow and both floors strictly
interior. Cross each decision in both directions.

| Decision | Pairs changing layout and signature | Max volume change before, mm³ | Max volume change now, mm³ |
| --- | ---: | ---: | ---: |
| Axial depth | 32/32 | 0.022333 | 0.022635 |
| Lateral refinement | 16/16 | 0.0020423 | 0.0020424 |

Every endpoint has a valid mesh and the expected floor
slope within 1%. Position and normal replay raised
`TopologyChangedError` in both directions across every
switch. This is correct rejection of a stale plan. The
underlying solid still has the same topology. The maximum
change of mesh volume across the depth decision grew by
about 1.35%. No gradient through these switches is claimed.

Cylindrical midpoints improve the local derivative within
one grid. They do not keep a fixed circle count when a
program crosses the depth decision, or keep the same set of
refined stock intervals under lateral motion. The next
experiment should distinguish the sampling policy from
the physical topology and the evaluation of derivatives.
A fixed, explicitly selected sampling regime for local
optimization could retain strict rejection on actual
geometry changes. Its cost and domain still need testing.

## Earlier regression sets

The [preceding depth study](blind-clearance.md) covers 72
fixed and 16 variable inputs. All 880 posed STEP imports,
7,744 directional checks and 15,488 signed edits passed.
These counts are separate from the new table. The guard also covers
24 exact contacts and 24 clips, each with fresh capture,
direct export and two attempted replays. These remain
unsupported cuts. A separate ordinary blind-hole suite
covers small tilts, pose, floor motion and reversed tools.
All 252 static and 520 posed STEP imports and 4,576
posed directional checks passed. The finite and inclined
through-cut runs retained all 618 passing STEP imports and
4,696 directional checks. The audit includes earlier failures
as negative controls, including the known coarse volume
and sampling misses. A passing audit preserves those
observations.

## Two separated drills

An additional [history screen](../../scripts/probe_separated_drills.py)
tests a 5 mm radius, 16 mm tall bar with holes at heights
4 and 12 mm. The lower cutter has radius 1.25 mm and
offset +0.25 mm. The upper one has radius 1 mm and offset
−0.3 mm. Both enter from the negative end of their local
X axis. A tool runs through the stock or terminates at
+0.5 mm for the lower cutter and −0.7 mm for the upper.
The upper tool is rotated around Z. Axial spans are disjoint,
so the removed volumes add and each radius derivative is
the corresponding single-hole derivative.

The [old](shallow-motion/old-pairs.json.gz) and
[current](shallow-motion/pairs.json.gz) measurement rows
agree exactly. Independent OCCT cuts passed all 32 cases.

| Program | Direct and retained STEP plus capture | Explicit refusal |
| --- | ---: | ---: |
| Single cutters | 8/8 | 0 |
| Two parallel tools | 0/8 | 8 |
| Two tools at 37° | 8/8 | 0 |
| Two tools at 90° | 8/8 | 0 |

Each paired row includes both orders and all combinations
of through and blind depths. All 40 radius rates on accepted
programs pass, with maximum relative error 0.326%. This is
a single-resolution screen with volume and support checks.
It leaves full motion, trim identity and edited export open.

The parallel failures reported `WatertightnessSwap` at the
second Boolean on both routes. The kernel also logged
unapplied [cylindrical splits](../../crates/vcad-kernel-booleans/src/split.rs).
The [simple drill dispatcher](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
expects an intact cylinder. After the first cut, the second
opening can span the same range of longitudes and encounter
the first wall partition even though the two cutters never
touch. Check that partition and the coverage of the second
trim before changing any fallback or volume guard.
The [next target](../kernel-targets.md#two-separated-transverse-drills)
treats this as a modeling gap.


## Reproduction

Use the scripts at this checkpoint. The [manifest](shallow-motion/suites.json)
records the Python package, CPU, thread settings and
SHA-256 digests. Audit the archived records from the
repository root.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=docs/results/shallow-motion
python scripts/check_shallow_motion.py "$out"
python scripts/check_blind_motion.py "$out"
python scripts/check_separated_drills.py "$out"
python scripts/check_finite_drill.py "$out"
```

To regenerate, use separate clean checkouts with the same
environment. Build each native revision using
`maturin develop --release --locked --uv`. Set `out` to a
new absolute path and copy `python/dcad` including the
extension built at `4052072b` into `$out/old/dcad` before
building the candidate `822f5628`. For the optional historical
midpoint experiment, apply `mid.patch.gz` after decompression
on `4052072b`, build the package and use its parent directory
on `PYTHONPATH` with `probe_floor_sampling.py`,
`probe_shallow_flux.py` and `validate_shallow_motion.py`.
The drivers record checkout HEAD and loaded package hash
separately. Keep the script checkout fixed for the new runs.

```bash
mkdir -p "$out"
PYTHONPATH="$out/old" python scripts/probe_floor_sampling.py "$out/old-grid.json"
PYTHONPATH="$out/old" python scripts/probe_shallow_flux.py "$out/old-flux.json"
PYTHONPATH="$out/old" python scripts/probe_shallow_alignment.py "$out/old-alignment.json"
python scripts/probe_floor_sampling.py "$out/grid.json"
python scripts/probe_shallow_flux.py "$out/flux.json"
python scripts/probe_shallow_alignment.py "$out/alignment.json"
python scripts/validate_shallow_motion.py "$out/nine.json"
python scripts/validate_shallow_motion.py "$out/nine-reverse.json" --reverse
python scripts/check_shallow_motion.py "$out" --development
python scripts/validate_shallow_motion.py "$out/draw-new.json" --reserved
python scripts/validate_shallow_motion.py "$out/draw-new-reverse.json" --reserved --reverse
cp docs/results/blind-clearance/depth-old.json.gz "$out/"
python scripts/probe_blind_limits.py "$out/limits.json"
python scripts/probe_floor_replay.py "$out/replay.json"
python scripts/probe_floor_slopes.py "$out/slopes.json"
python scripts/validate_floor_motion.py "$out/depth.json"
python scripts/validate_floor_motion.py "$out/depth-reverse.json" --reverse
python scripts/validate_floor_motion.py "$out/near.json" --reserved
python scripts/validate_floor_motion.py "$out/near-reverse.json" --reserved --reverse
python scripts/check_shallow_motion.py "$out"
PYTHONPATH="$out/old" python scripts/probe_separated_drills.py "$out/old-pairs.json"
python scripts/probe_separated_drills.py "$out/pairs.json"
python scripts/check_separated_drills.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q tests/test_blind_drill.py tests/test_inclined_drill.py
python -m pytest -q -rs tests
PYTHONPATH="$out/old" python scripts/time_blind_motion.py "$out/old-depth.json" --depth
python scripts/time_blind_motion.py "$out/depth-time.json" --depth
PYTHONPATH="$out/old" python scripts/time_blind_motion.py "$out/old-blind.json"
python scripts/time_blind_motion.py "$out/time-blind.json"
```

For the earlier ordinary blind and through-cut cases follow
[the regression commands](blind-drill.md#reproduction)
from `probe_blind_drill.py` through `check_blind_motion.py`
and the through-drill instructions. Keep their historical
controls separate. The round 71 floor checker expects
nine slope misses. Use the new checker on this build.


## CPU checks and cost

The [suite record](shallow-motion/suites.json) identifies the binary and all skips.
Default release Rust passed 1,181 tests with 4 ignored.
The focused Python run reported 39 passed in 12.99s.
The full Python run reported 430 passed, 18 skipped in 54.76s.
Rust retained the existing unreachable-pattern warning in
`seam_conformity.rs`. The optional joined opening feature
and CUDA/nvdiffrast tests were outside this CPU build.

Timings used an AMD EPYC 9V74 host with four CPUs, two
Rayon threads and one OpenMP and OpenBLAS thread each.
Each program ran once, then five more times in the same
process. Use 48 segments, one height segment and float64.
The [timed calls](../../scripts/time_cross_motion.py) measure fresh
capture with normals, reverse of the sum of mean squared
positions and mean split normals, and retained STEP bytes.
Each depth workload uses 72 physical cuts and both tool
orientations. Ordinary inputs use the 36 round 70 cuts in
both orientations. Times are median /
nearest-rank p95 in milliseconds. RSS includes the full
Python process, PyTorch and the loaded geometry libraries.

| Workload | Calls | Capture | Reverse | STEP | Peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Previous depth first](shallow-motion/old-depth.json) | 144 | 14.14 / 21.70 | 1.91 / 3.63 | 1.29 / 1.84 | 726,168 |
| [Previous depth warm](shallow-motion/old-depth.json) | 720 | 14.11 / 21.87 | 1.90 / 3.04 | 1.27 / 1.79 | 726,168 |
| [Current depth first](shallow-motion/depth-time.json) | 144 | 14.08 / 25.91 | 1.94 / 4.46 | 1.26 / 1.79 | 729,556 |
| [Current depth warm](shallow-motion/depth-time.json) | 720 | 14.18 / 22.62 | 1.92 / 3.76 | 1.28 / 1.72 | 729,556 |
| [Previous ordinary first](shallow-motion/old-blind.json) | 72 | 14.30 / 25.14 | 1.95 / 3.32 | 1.29 / 2.09 | 725,560 |
| [Previous ordinary warm](shallow-motion/old-blind.json) | 360 | 13.88 / 17.90 | 1.87 / 2.31 | 1.27 / 1.55 | 725,560 |
| [Current ordinary first](shallow-motion/time-blind.json) | 72 | 14.07 / 18.48 | 1.86 / 2.34 | 1.27 / 1.80 | 725,224 |
| [Current ordinary warm](shallow-motion/time-blind.json) | 360 | 14.36 / 18.23 | 1.95 / 2.50 | 1.28 / 1.68 | 725,224 |

The vertex count changed on 20 of 144 depth programs.
On this subset the warm capture, reverse and STEP medians
in milliseconds were 20.82 / 2.71 / 1.67 before and
22.36 / 3.65 / 1.68 after. Compare these values separately
from the overall median. Additional stock points require
extra work in both the fresh and derivative paths. The
small sample and shared CPU limit comparisons.

The affected programs have 100 warm calls per build.
Median reverse time rose about 35% as the median vertex
count grew from 781 to 1,140. Median reverse time divided
by vertex count fell from 3.47 to 3.19 microseconds.
That is consistent with the added sample count explaining
the regression, though these aggregate times do not isolate
the contribution of each operation. Reducing the number of
extra points while retaining slope accuracy remains open.
