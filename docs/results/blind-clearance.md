# How close can the floor of a blind hole come to a curved wall?

Round 71 tests `fc31f33b` against `a5555327` on the
[depth cases](blind-drill.md#depth-limits). At the old
revision 32 cuts with strictly positive clearance were
refused. Two exact contacts produced STEP edges almost
0.001 mm away from their supports. The replacement
accepts all 72 clear floors and refuses all 48 contacts
and clipped floors in the [fixed test](../kernel-targets.md#blind-floor-clearance-and-contact).
Contacts and clips still earn zero modeling coverage.

The scope is a difference of two simple, finitely capped
cylinders with separated wall branches and a complete
opening strictly between the stock caps. An arbitrary
trimmed shell or an opening running across a stock end
needs a separate argument.

## Certifying the whole disk

The [finite span checks](finite-drill.md) first establish
clearance from the stock ends and prove that the entrance
end of the tool clears both branches. The [floor check](../../crates/vcad-kernel-geom/src/transverse.rs)
now uses a tighter bound when the rectangle around the
projected disk is too wide.

Divide lengths by the stock radius R. Let r be the normalized
tool radius, d the absolute normalized offset of the axes,
m the absolute cosine of the angle between axes and s its
sine. With signed axial floor distance L from closest approach,
set A = s |L| / R. Choose transverse coordinates so the
squared distance from the stock axis is

```text
F(u,v) = (A + m u)² + (d + v)²,      u² + v² ≤ r².
```

For k > 0, adding (1+k)(r²−u²−v²) can only increase F.
Complete the squares in u and v and maximize over the
whole plane. This gives an upper bound

```text
B(k) = A² + d² + r² + k r² + (m A)²/(k + s²) + d²/k.
```

Every trial must independently satisfy B(k) < (1−guard/R)².
The guard includes 10⁻⁹ R and a coordinate-scale term for
subtraction and axis conditioning. With d = 0 the final term
vanishes even at k = 0. Use k = max(0, m A/r − s²).
Otherwise the derivative is r² − (m A/(k+s²))² − (d/k)².
Its zero lies between 0 and hypot(m A,d)/r. Test up to 48
bisection points. A search that runs out of trials cannot
certify a cut. The floating-point guard is conservative,
without formal interval arithmetic.

For each tool end the [dispatcher](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
checks full exterior separation or strict disk containment.
When the stock span is established but an end remains
uncertain, exact mode returns an uncertified cylinder
intersection. This prevents the ordinary perpendicular
splitter from constructing complete arcs across an
unresolved disk. It preserves existing handling of through
holes and other Boolean operations.

## Clearance and rejection

An [independent angular minimization](../../scripts/probe_blind_limits.py)
sets the limiting depth from the stock half-chord and the
inclination term. It includes both endpoints. Compare
[previous](blind-clearance/depth-old.json.gz), [disk bound only](blind-clearance/initial-limits.json.gz)
and [current](blind-clearance/limits.json.gz) at the same
120 inputs. Each positive case has a separate OCCT cut and
two native exports reimported by OCCT.

| Axial distance inside first contact | Previous verified | Current verified | Current refusals |
| --- | ---: | ---: | ---: |
| 0.5 mm | 24 | 24 | 0 |
| 0.05 mm | 8 | 24 | 0 |
| 0.001 mm | 8 | 24 | 0 |
| Contact | — | — | 24 |
| 0.01 mm past contact | — | — | 24 |

Four previous shallow contacts lacked shared trim
edges. Two of those passed OCCT solid validity despite
support errors of 0.000956 mm. Two partial meshes also
closed before failing export. All 48 controls now refuse
before fresh capture and direct export. Starting from
0.001 mm inside, [both replay calls](blind-clearance/replay.json.gz)
also refuse all 48 moves with `CadBuildError`. No geometry
from the last valid iterate is substituted.

The [span tests](../../crates/vcad-kernel-geom/tests/drill_span.rs)
check both axial limits, both cutter orientations and scales
0.001, 1 and 1,000. These are tests of the classifier.
The [end-to-end cases](../../tests/test_blind_drill.py)
also put the opening within 0.001 mm of a stock end and
check wall and cap orientation, edge pairing, slopes,
contact and replay at millimeter scale.

## The shallow-cut volume derivative

For a full circular floor, the remaining volume is the
average of the intact and through-drilled volumes minus
πr²L, here using physical lengths and positive L toward
the far wall. Its drill-radius derivative is half the
through-cut derivative minus 2πrL. These two terms have
nearly equal magnitudes in a shallow cut. A small absolute
error in a mesh rate can then dominate the relative error.

At `32981619`, [8 of 144](blind-clearance/initial-slopes.json.gz)
radius derivatives exceeded 1% error, with a maximum of
1.609%. They were centered, perpendicular cuts with 0.05
or 0.001 mm of floor clearance. Tripling the opening
samples alone at `11056e40` [passed that test](blind-clearance/rim-slopes.json.gz).
A wider [32-size diagnostic](blind-clearance/rim-switch.json.gz)
found open meshes at R = 4 mm and r = 1.75 mm for both
offsets. We stopped that trial before its independent
evaluation. The partial motion records are retained as
`rim-depth`, `rim-depth-reverse`, `rim-fixed` and
`rim-inclined`. They receive no credit in the final counts.

The final construction compares projected penetration at
the tool axis to half the drill radius. Below this threshold
it doubles the opening samples and divides each facing
stock cap interval into six equal subarcs. The selection
covers the tool width plus two stock pitches on either side.
Within a fixed selection, only stock parameters move the
new cap stations. The floor circle keeps the original material
grid. A thin ligament within four coarse pitches keeps the
earlier graded treatment. The side partition distinguishes
a locally refined opening from a graded thin wall.

These sampling factors are empirical. In exploratory tests
denser grids sometimes triggered volume disagreement on
valid cuts. The [final 144 measurements](blind-clearance/slopes.json.gz)
all pass. Maximum errors are 0.715% for radius, 0.0655%
for the floor and 0.0724% for nonzero tilt.

## Edited geometry and derivatives

Use both cutter orientations and both resolutions from
[round 70](blind-drill.md#ten-input-evaluation), with 72
fixed physical inputs. The [additional 16](../../scripts/validate_floor_motion.py)
use seed 719023 and an extra rotation. Neither sample is a
formal held-out evaluation of the whole kernel. Each base
goes through fresh and frozen motion, with step sizes
5×10⁻⁶ and 10⁻⁶ along ten coordinate directions and a
mixed edit. Also export a mixed edit of size 10⁻⁴. The
[checker](../../scripts/check_floor_motion.py) recomputes
reference volumes and slopes, checks the two loops, tests
face supports and disk orientation and audits each signed
step, including position and normal contractions.

### Directional results

All values are median / nearest-rank p95 / maximum unless
a count is specified. Volume and nonzero slope errors are
relative. Each motion error uses the larger of the fresh
and frozen discrepancies on that stencil.

| Check | [Fixed](blind-clearance/depth.json.gz) | [Reversed](blind-clearance/depth-reverse.json.gz) | [719023](blind-clearance/near.json.gz) | [719023 reversed](blind-clearance/near-reverse.json.gz) |
| --- | ---: | ---: | ---: | ---: |
| Meshes | 144 | 144 | 32 | 32 |
| OCCT cuts | 72 | 72 | 16 | 16 |
| STEP imports | 360 | 360 | 80 | 80 |
| Directional checks | 3,168 | 3,168 | 704 | 704 |
| Signed edits | 6,336 | 6,336 | 1,408 | 1,408 |
| Vertices | 493 / 781 / 781 | 493 / 781 / 781 | 489 / 771 / 771 | 489 / 771 / 771 |
| OCCT volume | 5.507e-12 / 3.761e-11 / 5.589e-11 | 5.507e-12 / 3.761e-11 / 5.589e-11 | 5.033e-12 / 1.811e-11 / 1.811e-11 | 5.033e-12 / 1.811e-11 / 1.811e-11 |
| STEP volume | 4.483e-13 / 7.083e-13 / 7.112e-13 | 4.482e-13 / 7.085e-13 / 7.114e-13 | 3.422e-13 / 6.095e-13 / 6.102e-13 | 2.556e-13 / 6.242e-13 / 6.244e-13 |
| STEP support mm | 1.217e-10 / 3.038e-10 / 3.038e-10 | 1.217e-10 / 3.038e-10 / 3.038e-10 | 1.602e-10 / 3.214e-10 / 3.214e-10 | 1.607e-10 / 3.223e-10 / 3.223e-10 |
| Opening mm | 3.054e-10 / 3.148e-10 / 3.148e-10 | 3.054e-10 / 3.148e-10 / 3.148e-10 | 2.734e-10 / 3.214e-10 / 3.214e-10 | 2.92e-10 / 3.223e-10 / 3.223e-10 |
| Floor center mm | 1.795e-15 / 5.765e-15 / 9.992e-15 | 1.299e-15 / 5.403e-15 / 7.186e-15 | 1.807e-15 / 3.878e-15 / 5.687e-15 | 1.776e-15 / 2.844e-15 / 3.768e-15 |
| Floor area | 1.11e-15 / 3.109e-15 / 4.441e-15 | 5.551e-16 / 2.442e-15 / 3.331e-15 | 9.992e-16 / 3.109e-15 / 7.216e-15 | 6.661e-16 / 2.22e-15 / 2.22e-15 |
| Floor normal | 1.272e-16 / 2.483e-16 / 2.483e-16 | 1.272e-16 / 2.483e-16 / 2.483e-16 | 1.496e-16 / 2.779e-16 / 3.152e-16 | 1.609e-16 / 2.779e-16 / 2.789e-16 |
| Mesh volume | 0.000229 / 0.0002474 / 0.0002477 | 0.0002289 / 0.0002473 / 0.0002477 | 0.0002385 / 0.0002635 / 0.0002635 | 0.0002385 / 0.0002635 / 0.0002635 |
| Radius slope | 0.0006669 / 0.004879 / 0.007149 | 0.0006679 / 0.004877 / 0.007147 | 0.001013 / 0.004725 / 0.004725 | 0.00101 / 0.004741 / 0.004741 |
| Floor slope | 0.0006526 / 0.0006526 / 0.0006526 | 0.0006548 / 0.0006548 / 0.0006548 | 0.0007584 / 0.001007 / 0.001007 | 0.0007611 / 0.001007 / 0.001007 |
| Tilt slope | 0.0007165 / 0.0007224 / 0.0007224 | 0.0007187 / 0.0007233 / 0.0007233 | 0.0008185 / 0.00108 / 0.00108 | 0.0008347 / 0.001081 / 0.001081 |
| Rim sag mm | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009606 / 0.0009989 / 0.0009989 | 0.0009606 / 0.0009989 / 0.0009989 |
| Rim speed | 3.331e-16 / 1.088e-14 / 2.731e-14 | 3.331e-16 / 1.654e-14 / 2.764e-14 | 5.551e-16 / 1.177e-14 / 1.865e-14 | 4.441e-16 / 1.066e-14 / 1.91e-14 |
| Disk sag mm | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009647 / 0.0009989 / 0.0009989 | 0.0009647 / 0.0009989 / 0.0009989 |
| Disk speed | 8.674e-17 / 3.22e-15 / 6.217e-15 | 8.327e-17 / 2.22e-15 / 4.885e-15 | 3.331e-16 / 4.175e-15 / 5.995e-15 | 2.776e-16 / 3.553e-15 / 5.662e-15 |
| Velocity | 9.366e-10 / 8.387e-09 / 2.946e-08 | 1.041e-09 / 8.368e-09 / 2.691e-08 | 1.094e-09 / 7.044e-09 / 1.286e-08 | 9.714e-10 / 7.498e-09 / 1.272e-08 |
| Position | 5.964e-12 / 6.613e-11 / 1.458e-10 | 5.561e-12 / 7.29e-11 / 2.316e-10 | 7.557e-12 / 6.432e-11 / 1.654e-10 | 7.218e-12 / 6.292e-11 / 1.92e-10 |
| Normal | 1.498e-12 / 1.718e-11 / 1.503e-10 | 1.184e-12 / 2.985e-11 / 1.083e-10 | 2.248e-12 / 2.187e-11 / 1.203e-10 | 1.42e-12 / 1.881e-11 / 6.969e-11 |
| Adjoint | 6.939e-18 / 5.551e-17 / 9.714e-17 | 6.072e-18 / 4.857e-17 / 1.249e-16 | 3.469e-18 / 4.163e-17 / 8.327e-17 | 5.204e-18 / 4.163e-17 / 8.327e-17 |

All 352 meshes passed the combined direction and
export checks. Maximum zero-tilt slope error was
7.455e-07 mm³/degree. Maximum entrance speed was 0 and
maximum absolute entrance slope was 0 mm².
All 15,488 signed edits retained the layout
and signature. Maximum position and split normal replay
errors for matched layouts were 0 mm and 0.
The maximum stock-side radial sag was 0.0003231 mm.

## Wider shallow cuts and changes of layout

The [size screen](../../scripts/probe_floor_sampling.py)
uses 0.001 mm of axial clearance at the entrance side.
All tools are perpendicular. First take the product of
stock radii 4, 5, 6 and 7 mm, cutter radii 1, 1.25, 1.5
and 1.75 mm and offsets 0 and 0.35 mm. Next use 64
variable radii and spins with seed 479105. These are
development inputs used in choosing the refinement.

| Measurement | [Before refinement](blind-clearance/grid-first.json.gz) | [Current](blind-clearance/switch.json.gz) |
| --- | ---: | ---: |
| Closed, oriented meshes | 96/96 | 96/96 |
| Grid slope passes | 12/32 | 30/32 |
| Variable slope passes | 19/64 | 57/64 |
| Worst relative radius slope error | 19.436% | 1.731% |

All previous passes remain within budget. Eight of the
nine misses are centered. The worst is a centered 1 mm
drill on 4 mm stock. The other grid miss uses 1.25 mm on
7 mm stock. Zero-based indices over the combined arrays
are 0, 26, 32, 34, 48, 60, 68, 83 and 90. The screen
covers mesh quality and rates in one cutter orientation.
It gives no STEP or motion credit for the wider sizes.

A separate threshold test brackets the sampling decision
by ±10⁻⁶ mm of floor movement. It uses two inclinations,
two offsets, two signs and both axial parameterizations.
All 32 endpoint meshes remain valid and have the expected
floor rate within 1%. **All 16 pairs now change layout and
signature.** Every attempted position and normal replay in
either direction raises `TopologyChangedError`. Rebuild
the capture and refresh any mesh correspondences. The
continuous shape has no topological event here. Across the
two endpoints the maximum absolute change of mesh volume
is 0.02228 mm³, versus 0.00001414 mm³ for the exact
solid. No derivative across a sampling change is claimed.
The lateral selection of local cap intervals introduces
other possible sampling boundaries.

## Regression scope

The [ordinary blind checks](blind-drill.md) again passed
252 static STEP imports, 72 perpendicular speed checks,
520 posed STEP imports and 4,576 directional stencils.
These include very small inclinations, both cutter
orientations and seed 705341. The [through-drill audit](../../scripts/check_finite_drill.py)
includes finite-end clipping, graded thin walls, transitions,
tilt, size and placement controls. The 280 finite-end and
338 inclined STEP imports again passed, as did 2,464 and
2,232 respective directional checks. Continue to count the
earlier [sampling and coarse-mesh limitations](blind-drill.md#through-drill-controls).
The contact guard is scoped to the cylinder difference
described above. General Boolean clipping at a tool end
is still open.

## Reproduction

Use the scripts at the completed checkpoint and the native
revisions in [the manifest](blind-clearance/suites.json).
Audit the archived measurements from the repository root.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=docs/results/blind-clearance
python scripts/check_floor_motion.py "$out"
python scripts/check_blind_motion.py "$out"
python scripts/check_finite_drill.py "$out"
```

For new measurements, set `out` to an empty absolute
directory. Use `maturin develop --release --locked --uv`
for each native revision in a separate clean checkout,
copying its compiled `python/dcad` package into the indicated
directory before rebuilding. Use `old` for `a5555327`,
`first` for `32981619` and `rim` for `11056e40`. Run the
candidate with `fc31f33b`. Drivers record the script checkout
HEAD and the loaded extension hash separately. To audit a
new run, keep the script checkout fixed across all drivers.
The stopped intermediate motion files are historical only.

```bash
PYTHONPATH="$out/old" python scripts/probe_blind_limits.py "$out/depth-old.json"
PYTHONPATH="$out/first" python scripts/probe_blind_limits.py "$out/initial-limits.json"
PYTHONPATH="$out/first" python scripts/probe_floor_slopes.py "$out/initial-slopes.json"
PYTHONPATH="$out/first" python scripts/probe_floor_sampling.py "$out/grid-first.json"
PYTHONPATH="$out/rim" python scripts/probe_blind_limits.py "$out/rim-limits.json"
PYTHONPATH="$out/rim" python scripts/probe_floor_replay.py "$out/rim-replay.json"
PYTHONPATH="$out/rim" python scripts/probe_floor_slopes.py "$out/rim-slopes.json"
PYTHONPATH="$out/rim" python scripts/probe_floor_sampling.py "$out/rim-switch.json" --grid-only
python scripts/probe_blind_limits.py "$out/limits.json"
python scripts/probe_floor_slopes.py "$out/slopes.json"
python scripts/probe_floor_replay.py "$out/replay.json"
python scripts/probe_floor_sampling.py "$out/switch.json"
python scripts/check_floor_motion.py "$out" --static
python scripts/validate_floor_motion.py "$out/depth.json"
python scripts/validate_floor_motion.py "$out/depth-reverse.json" --reverse
python scripts/validate_floor_motion.py "$out/near.json" --reserved
python scripts/validate_floor_motion.py "$out/near-reverse.json" --reserved --reverse
python scripts/check_floor_motion.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q tests/test_blind_drill.py tests/test_inclined_drill.py
python -m pytest -q -rs tests
PYTHONPATH="$out/first" python scripts/time_blind_motion.py "$out/initial-time.json" --depth
python scripts/time_blind_motion.py "$out/depth-time.json" --depth
```

For the regression controls use the [round 70 commands](blind-drill.md#reproduction)
from `probe_blind_drill.py` through `check_blind_motion.py`
and its through-drill instructions. Keep the historical
files for `check_finite_drill.py` separate from the new
runs. The earlier `check_blind_limits.py` audits the previous
contact behavior only. The new floor checker replaces it
for this revision.


## CPU checks and cost

The [suite record](blind-clearance/suites.json) identifies the binary and all skips.
Default release Rust passed 1,181 tests with 4 ignored.
The focused Python run reported 35 passed in 19.79s.
The full Python run reported 426 passed, 18 skipped in 53.95s.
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
orientations. Compare the disk bound alone to the final
refinement. Times are median /
nearest-rank p95 in milliseconds. RSS includes the full
Python process, PyTorch and the loaded geometry libraries.

| Workload | Calls | Capture | Reverse | STEP | Peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Bound only first](blind-clearance/initial-time.json) | 144 | 14.25 / 17.83 | 1.86 / 2.27 | 1.27 / 1.71 | 727,964 |
| [Bound only warm](blind-clearance/initial-time.json) | 720 | 13.95 / 17.60 | 1.89 / 2.35 | 1.26 / 1.53 | 727,964 |
| [Refined first](blind-clearance/depth-time.json) | 144 | 14.15 / 21.88 | 1.89 / 2.96 | 1.27 / 1.77 | 729,572 |
| [Refined warm](blind-clearance/depth-time.json) | 720 | 13.97 / 21.34 | 1.86 / 2.77 | 1.25 / 1.75 | 729,572 |

Only 20 of the 144 programs changed vertex count. Among
their 100 warm calls the median vertex count rose from
493 to 781. Median capture rose from 13.69 to 20.98 ms,
reverse from 1.86 to 2.65 ms and STEP from 1.26 to 1.68 ms.
The small change in the overall median hides this cost.

For the [earlier controls](blind-drill.md#cpu-checks-and-cost), the
following are warm medians in milliseconds in order of capture,
reverse and STEP, each measured in a separate process per workload.

| Programs | Calls | Previous | Current |
| --- | ---: | ---: | ---: |
| [Perpendicular](blind-clearance/time.json) | 40 | 19.47 / 2.07 / 1.88 | 17.51 / 1.91 / 1.75 |
| [Inclined](blind-clearance/oblique-time.json) | 150 | 18.33 / 1.93 / 1.64 | 17.45 / 1.82 / 1.63 |
| [Finite ends](blind-clearance/finite-time.json) | 120 | 20.16 / 1.87 / 1.68 | 19.59 / 1.85 / 1.63 |
| [Ordinary blind](blind-clearance/time-blind.json) | 360 | 13.85 / 1.87 / 1.24 | 13.79 / 1.83 / 1.26 |

The workloads are small and the host is shared. These
observations do not establish a general speed ranking.
