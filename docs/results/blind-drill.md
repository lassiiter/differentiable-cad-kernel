# Blind drilling on round stock

Round 70 tests `4ce9ab0d` against the [round 69 baseline](finite-drill.md#blind-drill-baseline)
at `2de21041`. A smaller cylinder enters a larger cylinder
and terminates at a flat circular floor. The [target](../kernel-targets.md#blind-drills-on-round-stock)
requires geometry, STEP and material derivatives for both
directions and for a floor defined by either tool end.

All 24 previously refused inclined cuts now build. The original
12 perpendicular holes pass all 72 local derivative checks.
A separate [depth sweep](#depth-limits) exposes 32 clear floors
outside the current admission bound and two existing STEP
support failures at exact contact.

## Selecting the entrance

Use the [frame and finite span bound](finite-drill.md#a-joint-bound-for-the-two-cylinders)
for two nonparallel cylinders with stock radius R, tool radius r,
signed offset d, axis dot product μ and cross product length s.
Require |d| + r strictly below R with the existing guard. The
[Boolean pipeline](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
requires a difference of two simple cylinders with perpendicular
end planes. Check the trimmed axial ranges and measured end
planes. Retain both rings for a verified through-cut.

For the [single opening](../../crates/vcad-kernel-geom/src/transverse.rs),
use the same support bound to prove that both stock caps and
the outer tool end clear the overlap of the infinite cylinders.
For the other tool end at station L relative to the nearest
axis point, bound the radial distance of every point of its
disk from the stock axis by

```text
hypot(s |L| + |μ| r, |d| + r)
```

The two terms bound the absolute projections on the projected
tool direction and common normal. Require this upper bound
plus the span guard to lie below R. The disk then lies radially
inside the stock. It belongs to the infinite overlap, which
the stock span proof already placed strictly between the caps.
Both wall and end-plane intervals must identify the same
interior end. This is a sufficient containment test. The two
projection maxima usually occur at different points.

Each line parallel to the tool axis through a point on the
floor circle intersects the stock in one interval. It contains
the floor point strictly, so the segment from the outer end
to the floor crosses exactly one endpoint of this interval.
The lower tool end outside gives the negative projected root.
The upper end outside gives the positive root. Select this
branch of the analytic cylinder intersection. Omitting cap
plane splits is justified here because the finite disks have
no intersection with the other boundary. This avoids
introducing spurious vertices where the infinite floor plane
would meet the stock caps.

Split one stock wall patch, keeping the existing two-patch
path for through-cuts. After sewing require reciprocal edges,
all sampled opening vertices on both walls, and every other
tool wall vertex on one planar disk disjoint from the stock
wall. Check radial distance, floor plane and one angular
turn. An absent or unverified intersection fails in exact
mode. [Frozen evaluation](../../crates/vcad-kernel-tessellate/src/frozen.rs)
checks phase and branch on the vertices shared by the two
cylinders. A floor vertex may pass through zero projected
coordinate while staying on the same disk.

## Sampling and motion

The [first implementation](blind-drill/first.diff.gz)
already passed 108 [nominal STEP imports](blind-drill/first-trial.json.gz).
It used the existing world-aligned circle grid for the floor.
The [tiny tilt run](blind-drill/first-tiny.json.gz) still
lost the 16 cases with L = 0. In the [motion run](blind-drill/first-rates.json.gz)
eight signed floor edits and 16 signed tilt edits failed.
The [canonical arc sampler](../../crates/vcad-kernel-tessellate/src/canonical_arc.rs)
snaps individual coordinates with magnitude below 10⁻⁶ mm
to zero. Near the origin this can move a station off its disk
by more than the 10⁻⁸ mm plane check. A [native reproducer](../../crates/vcad-kernel-booleans/tests/blind_drill.rs)
failed at zero inclination and L = 10⁻⁶ mm. The two operands
had closed post-split meshes and classification kept the
floor. The sewn result failed certification.

The [spin pilot](blind-drill/first-probe.log.gz) also
found differences from fresh and frozen builds. At 19° spin
and a 5e−6 degree step, fixed case 0 had a maximum discrepancy
of 0.02618 mm/degree. The [localized comparison](blind-drill/first-spin.log.gz)
at a forward step of 10⁻⁶ degree found 87 moving native
stations that stayed fixed to numerical precision on rebuild.
Only the seam already followed the material. The discrepancy
approaches the speed of the circumference, rπ/180.

For a verified blind tool, [freeze the circle](../../crates/vcad-kernel-booleans/src/freeze.rs)
once for the two adjacent faces. Take the seam arm and its
perpendicular in the disk as a basis. Use a uniform angular
grid with the usual sag-based count rounded up to a multiple
of four. Both faces share these vertices without world-plane
snapping. The entire disk follows tool spin. On the entrance
ring only the extra seam follows tool spin. The other
intersection stations use the projected stock axis.
The existing native angular and intersection constraints
supply the forward and reverse derivatives.

## Baseline results

The [original driver](../../scripts/probe_blind_drill.py)
uses radius 5 mm, stock length 16 mm, tool radius 1.5 mm,
offsets 0 and 0.35 mm, entrance station −10 mm, both
directions and floor stations −1, 0 and 1 mm. Each input
has a direct export and a retained export at 24 and 48
segments. All calls use one height segment and float64.

| Inputs | Previous STEP passes | Current STEP passes | Current closed oriented meshes |
| --- | ---: | ---: | ---: |
| [Perpendicular and ±30°](blind-drill/blind.json.gz) | 36/108 | 108/108 | 72/72 |
| [±5e−6° and ±1e−6°](blind-drill/blind-near.json.gz) | 96/144 | 144/144 | 96/96 |

All 84 independent OCCT cuts pass. Maximum relative STEP
volume error is 5.74e−13 with maximum sampled support
error 1.03e−10 mm. The maximum relative mesh volume error
is 0.02361%. The maximum floor slope error rose from
0.07161% on the first candidate to 0.08495% on the final
one. On the ordinary inputs the worst radius slope error
rose from 0.04322% to 0.05634% and nonzero tilt slope
error from 0.07816% to 0.09147%. All remain below 1%.
At the tiny angles the worst tilt slope error was
4.86e−11 mm³ per degree, below 0.092% relative error.

The [perpendicular comparison](blind-drill/blind-rates.json.gz)
kept the signature and layout at all 144 signed endpoints.
All 72 comparisons with centered differences from both
fresh and frozen builds pass. The median, nearest-rank p95
and maximum of the larger of the two velocity errors are
8.04e−10, 1.10e−8 and 1.64e−8. The earlier build lost
39 radius layouts and all 48 signed tilt comparisons.
It missed all 24 comparable floor stencils and all three
comparable radius stencils.

## Ten-input evaluation

The [driver](../../scripts/validate_blind_motion.py) uses
the same physical holes under two tool parameterizations.
The usual tool starts outside and ends at the floor. The
reversed tool starts on the floor and ends outside. Compare
the nominal direct STEP with both retained exports and
repeat both retained exports after a mixed 1e−4 edit.
The assembled program is posed. Invert the pose for
direct geometric checks. Require one complete shared
entrance, a circular floor with the expected center,
orientation and area, reciprocal oriented STEP edges
and a single valid solid. Construct the separate OCCT cut
in the local frame. The reference volume, radius, tilt and
floor rates follow from the [half-through integral](finite-drill.md#blind-drill-baseline).

The [matrix](../kernel-targets.md#blind-drills-on-round-stock)
specifies the fixed and independent populations. Names in
order are stock radius, tool radius, lateral offset,
height, spin, X rotation, X translation, tilt, floor and
entrance distance. Use ten coordinate directions and
(0.3, −0.7, 0.4, 0.25, 1.1, −0.8, 0.6, 0.9, −0.35, 0.65)
with centered steps 5e−6 and 1e−6 in mm and degrees.
Check full indexed velocities, weighted position and split
normal derivatives and adjoint consistency as in [round 68](inclined-drill.md#measurement-protocol).
The rim reference uses the [inclined intersection motion](../../scripts/validate_oblique_motion.py).
The disk reference differentiates the tool frame at each
station, including axial floor motion, radius change, spin
and pose. Moving the clear entrance alone should have
zero velocity and volume rate.

### Directional results

All values are median / nearest-rank p95 / maximum unless
a count is specified. Volume and nonzero slope errors are
relative. Each motion error uses the larger of the fresh
and frozen discrepancies on that stencil.

| Check | [Fixed](blind-drill/fixed.json.gz) | [Reversed](blind-drill/reverse.json.gz) | [705341](blind-drill/draw.json.gz) | [705341 reversed](blind-drill/reverse-draw.json.gz) |
| --- | ---: | ---: | ---: | ---: |
| Meshes | 72 | 72 | 32 | 32 |
| OCCT cuts | 36 | 36 | 16 | 16 |
| STEP imports | 180 | 180 | 80 | 80 |
| Directional checks | 1,584 | 1,584 | 704 | 704 |
| Signed edits | 3,168 | 3,168 | 1,408 | 1,408 |
| Vertices | 493 / 493 / 493 | 493 / 493 / 493 | 481 / 507 / 507 | 481 / 507 / 507 |
| OCCT volume | 4.625e-12 / 4.6e-11 / 4.808e-11 | 4.625e-12 / 4.6e-11 / 4.808e-11 | 6.653e-12 / 3.239e-11 / 3.239e-11 | 6.653e-12 / 3.239e-11 / 3.239e-11 |
| STEP volume | 4.738e-13 / 5.822e-13 / 5.842e-13 | 4.74e-13 / 5.822e-13 / 5.84e-13 | 3.134e-13 / 5.009e-13 / 5.014e-13 | 2.891e-13 / 5.382e-13 / 5.387e-13 |
| STEP support mm | 1.217e-10 / 3.038e-10 / 3.038e-10 | 1.217e-10 / 3.038e-10 / 3.038e-10 | 2.743e-10 / 3.054e-10 / 3.054e-10 | 2.644e-10 / 3.059e-10 / 3.059e-10 |
| Opening mm | 3.054e-10 / 3.148e-10 / 3.148e-10 | 3.054e-10 / 3.148e-10 / 3.148e-10 | 2.935e-10 / 3.244e-10 / 3.244e-10 | 2.983e-10 / 3.232e-10 / 3.232e-10 |
| Floor center mm | 1.061e-15 / 2.042e-15 / 2.585e-15 | 8.619e-16 / 2.014e-15 / 2.747e-15 | 1.251e-15 / 2.335e-15 / 3.574e-15 | 1.276e-15 / 2.095e-15 / 2.445e-15 |
| Floor area | 9.992e-16 / 2.665e-15 / 3.997e-15 | 6.661e-16 / 2.22e-15 / 2.22e-15 | 6.661e-16 / 2.776e-15 / 4.219e-15 | 7.772e-16 / 3.109e-15 / 3.442e-15 |
| Floor normal | 1.272e-16 / 2.483e-16 / 2.483e-16 | 1.272e-16 / 2.483e-16 / 2.483e-16 | 1.777e-16 / 3.331e-16 / 3.846e-16 | 1.582e-16 / 2.789e-16 / 4.126e-16 |
| Mesh volume | 0.0002359 / 0.0002404 / 0.0002404 | 0.0002358 / 0.0002403 / 0.0002403 | 0.0002397 / 0.0002636 / 0.0002636 | 0.0002397 / 0.0002636 / 0.0002636 |
| Radius slope | 0.0002781 / 0.000372 / 0.000372 | 0.0002805 / 0.0003738 / 0.0003738 | 0.0009468 / 0.002457 / 0.002457 | 0.0009487 / 0.00246 / 0.00246 |
| Floor slope | 0.0006526 / 0.0006526 / 0.0006526 | 0.0006548 / 0.0006548 / 0.0006548 | 0.0007613 / 0.001037 / 0.001037 | 0.0007634 / 0.001038 / 0.001038 |
| Tilt slope | 0.0007165 / 0.0007224 / 0.0007224 | 0.0007187 / 0.0007233 / 0.0007233 | 0.000827 / 0.001107 / 0.001107 | 0.000828 / 0.00111 / 0.00111 |
| Rim sag mm | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009349 / 0.0009912 / 0.0009912 | 0.0009349 / 0.0009912 / 0.0009912 |
| Rim speed | 3.331e-16 / 9.326e-15 / 1.299e-14 | 3.331e-16 / 1.649e-14 / 2.376e-14 | 5.829e-16 / 1.021e-14 / 1.976e-14 | 5.551e-16 / 1.288e-14 / 2.875e-14 |
| Disk sag mm | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009558 / 0.0009558 / 0.0009558 | 0.0009349 / 0.0009912 / 0.0009912 | 0.0009349 / 0.0009912 / 0.0009912 |
| Disk speed | 8.327e-17 / 2.665e-15 / 4.219e-15 | 8.327e-17 / 1.971e-15 / 2.887e-15 | 3.331e-16 / 3.664e-15 / 4.774e-15 | 2.776e-16 / 2.776e-15 / 3.775e-15 |
| Velocity | 9.562e-10 / 6.728e-09 / 1.609e-08 | 1.041e-09 / 7.73e-09 / 1.701e-08 | 1.012e-09 / 6.479e-09 / 1.13e-08 | 8.017e-10 / 7.166e-09 / 1.671e-08 |
| Position | 6.318e-12 / 6.56e-11 / 1.537e-10 | 4.737e-12 / 6.848e-11 / 1.325e-10 | 7.444e-12 / 6.356e-11 / 1.767e-10 | 4.751e-12 / 6.767e-11 / 1.165e-10 |
| Normal | 1.332e-12 / 1.448e-11 / 3.176e-11 | 1.154e-12 / 2.158e-11 / 6.361e-11 | 2.358e-12 / 1.989e-11 / 7.223e-11 | 1.538e-12 / 1.927e-11 / 7.763e-11 |
| Adjoint | 6.939e-18 / 5.551e-17 / 9.714e-17 | 5.746e-18 / 4.857e-17 / 8.327e-17 | 6.072e-18 / 5.204e-17 / 1.874e-16 | 3.469e-18 / 5.204e-17 / 2.151e-16 |

All 208 meshes passed the combined direction and
export checks. Maximum zero-tilt slope error was
7.455e-07 mm³/degree. Maximum entrance speed was 0 and
maximum absolute entrance slope was 0 mm².
All 9,152 signed edits retained the layout
and signature. Maximum position and split normal replay
errors for matched layouts were 0 mm and 0.
The maximum stock-side radial sag was 0.0003179 mm.

The table represents 52 physical inputs with two tool
parameterizations each. OCCT cuts use the local forward
representation in both groups. All 520 STEP imports and
4,576 [directional checks](../../scripts/check_blind_motion.py)
pass. All 208 base captures used analytical seeding
without local probes or full fallback parameters. All
nominal direct STEP files match both retained versions
byte for byte within each parameterization. The largest
relative nonzero slope error in these cases is 0.246%
for the tool radius on the independent reversed set.

This result covers small local edits at the stated angles
and sample counts. A seam crossing a regular station or
a change of grid density can change correspondence. The
zero-spin controls vary radius, floor and tilt. They do
not establish spin differentiability at exact alignment.
The floor motion checks concern the material disk.
General trimmed-surface motion remains open. The
independent population is now regression data. It is
insufficient to establish general kernel parity.

## Depth limits

The [depth screen](../../scripts/probe_blind_limits.py)
uses both directions, both offsets and all three inclinations
of the baseline. For the maximum magnitude D of a fully
interior floor station, minimize over φ from zero to π/2

```text
D = min [sqrt(R² − (|d| + r sin φ)²) − |μ| r cos φ] / s
```

For given |sin φ|, the lateral sign toward the nearer wall
minimizes the stock half-chord and the other radial component
can take the sign closer to that wall in the projected tool
direction. Reflection of the projected tool and meridian
coordinates interchanges entrance and exit. This gives the
same limit on each side. The screen uses a scalar bounded
minimum and both endpoints as an independent numerical
diagnostic. Exact contact here means nominal zero margin
to this estimate. No numerical minimum is used to authorize
a cut.

Take floor stations ±(D − gap) for gaps 0.5, 0.05, 0.001,
0 and −0.01 mm. Check direct and retained STEP and a
48-segment mesh. A verified interior case needs both STEP
routes with shared edges and a closed oriented mesh. OCCT
built all 72 positive cases within the integral and support
thresholds. The [audit](../../scripts/check_blind_limits.py)
preserves the baseline failures.

| Gap mm | Inputs | [Previous](blind-drill/old-limits.json.gz) | [Current](blind-drill/limits.json.gz) |
| --- | ---: | --- | --- |
| 0.5 | 24 | 8 pass, 16 refused | 24 pass |
| 0.05 | 24 | 8 pass, 16 refused | 8 pass, 16 refused |
| 0.001 | 24 | 4 pass, 4 support misses, 16 refused | 8 pass, 16 refused |
| 0 | 24 | 8 perpendicular exports, 16 refused | Identical |
| −0.01 | 24 | All exports refused | Identical |

The previous four shallow perpendicular STEP misses at
0.001 mm reached 0.0002053 mm support error. The current
40 verified positive cases reach at most 1.03e−10 mm.
The 32 remaining positive refusals all have inclined axes
and close clearance. The rectangular disk bound includes
points outside the projected disk.

**Contact is unsafe on the ordinary perpendicular path.**
The blind certificate excludes contact. The existing
general intersection path can still return a solid at
contact. Of the eight nominal perpendicular contacts, four
deep ones passed the export checks. The four shallow ones
failed the shared-edge diagnostic, which includes a single
periodic seam requirement. Two also missed the support
threshold by reaching 0.0009558 mm. A closed mesh and a
valid OCCT import alone do not resolve these failures.
For two inclined contacts even the independent OCCT
construction missed the reference gate, including one
invalid result. No contact earns coverage here.

Beyond contact, all 24 independent OCCT cuts are valid
and depart from the extrapolated complete-disk volume.
Two perpendicular partial cuts produce closed captures
but fail STEP verification. The other six perpendicular
builds report a watertightness fallback, and the inclined
ones refuse the intersection. The old and new builds
have identical records for all 48 nonpositive cases.

### Next boundary check

A tighter bound can use the actual disk constraint.
With A = s |L| and m = |μ|, maximize
(A + m u)² + (|d| + v)² over u² + v² ≤ r².
For any λ > 1, add λ(r² − u² − v²) and maximize
each independent concave quadratic by completing the square.
This gives the upper bound

```text
A² + d² + λ r² + (m A)² / (λ − m²) + d² / (λ − 1)
```

When d = 0 the last term is zero and λ = 1 can be
handled by continuity. Any trial value with a guarded
upper bound below R² proves radial containment in the
same model. A search should select candidates only.
This derivation still needs implementation, error analysis
and separate checks for exact contact and partial arcs.
Preserve unrelated supported intersections. A failed
sufficient test alone does not establish contact.

## Through-drill controls

The [finite audit](../../scripts/check_finite_drill.py)
repeats the preceding experiments with the new extension.
It checks 280 [finite-end imports](finite-drill.md#finite-motion-results)
and 2,464 directional stencils, as well as the earlier 338
[inclined imports](inclined-drill.md#results) and 2,232
inclined stencils. Each of the three finite-end clipping
routes rejects all 224 edits. In the finite clearance
sweep 64 accepted meshes remain closed. The 104 refusals
include 16 strictly positive gaps inside the safety guard.

The earlier limits persist. In particular, six perpendicular
neighbor edits still cross sampling boundaries. Four coarse
separated meshes miss the volume gate. On thin walls raw
centered differences still miss the velocity threshold on
96 of 120 stencils at 5e−6 and 72 of 120 at 1e−6. Both
smaller-step extrapolations pass on all 120 inputs.

## Reproduction

Use [the complete checkpoint](blind-drill/suites.json) for the
scripts. The manifest records the native commits, extension
hashes, toolchain, CPU settings, suite outcomes and hashes
for every evidence file. All experiments use the default
exact Python path. Drivers record the checkout HEAD and the
hash of the extension they actually load. The first diagnostic
build is identified by its source patch and hash.

To audit the archived records from the repository root, run

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/check_blind_drill.py docs/results/finite-drill
python scripts/check_blind_motion.py docs/results/blind-drill
python scripts/check_blind_limits.py docs/results/blind-drill
python scripts/check_finite_drill.py docs/results/blind-drill
```

To regenerate the blind cases, build the previous release in
a clean checkout of `2de21041` and copy its Python package
with the extension to `$out/old/dcad` before rebuilding the
candidate. Both builds use `maturin develop --release --locked --uv`
in the prepared environment. Set `out` to an absolute path and
use a new directory. The previous and current depth records
use the same scripts, with the old extension selected via
`PYTHONPATH`. Keep all signed steps and use a separate file
for every cohort.

```bash
out="$PWD/target/blind-drill"
mkdir -p "$out"
maturin develop --release --locked --uv
cargo test --release --locked -p vcad-kernel-geom --test drill_span
cargo test --release --locked -p vcad-kernel-booleans --test blind_drill
cargo test --release --locked -p vcad-kernel-booleans --lib pipeline::transverse::
python -m pytest -q tests/test_blind_drill.py tests/test_inclined_drill.py tests/test_cross_motion.py
python scripts/probe_blind_drill.py "$out/blind.json"
python scripts/probe_blind_drill.py "$out/blind-near.json" --near
python scripts/probe_blind_motion.py "$out/blind-rates.json"
python scripts/validate_blind_motion.py "$out/fixed.json"
python scripts/validate_blind_motion.py "$out/reverse.json" --reverse
python scripts/validate_blind_motion.py "$out/draw.json" --reserved
python scripts/validate_blind_motion.py "$out/reverse-draw.json" --reserved --reverse
python scripts/check_blind_motion.py "$out"
PYTHONPATH="$out/old" python scripts/probe_blind_limits.py "$out/old-limits.json"
python scripts/probe_blind_limits.py "$out/limits.json"
python scripts/check_blind_limits.py "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_blind_motion.py "$out/time-blind.json"
PYTHONPATH="$out/old" python scripts/time_blind_motion.py "$out/old-perpendicular.json" --perpendicular
python scripts/time_blind_motion.py "$out/perpendicular.json" --perpendicular
PYTHONPATH="$out/old" python scripts/time_cross_motion.py "$out/old-cross.json"
python scripts/time_cross_motion.py "$out/current-cross.json"
```

For the through-drill regression controls use the
[round 69 recipe](finite-drill.md#reproduction) with the
current extension, from `probe_cross_spin.py` through
`check_finite_drill.py` plus the three through-drill timing
commands. Keep the historical controls from the referenced
directories. Use `check_blind_drill.py` only on the old
records. It verifies the original **failures**.

To reproduce the diagnostic build, apply
`gzip -dc /path/to/first.diff.gz | git apply` to an isolated
checkout of `2de21041` before building that extension.
Use that package with the current scripts for `probe_blind_drill.py`
with and without `--near` and `probe_blind_motion.py` to
regenerate `first-tiny`, `first-trial` and `first-rates`
respectively. The two [motion](blind-drill/probe.py) and
[spin](blind-drill/local.py) diagnostics import the same
drivers. Run them with `PYTHONPATH=/path/to/initial/package-parent:scripts`.
The archived outputs use gzip without file timestamps.

## CPU checks and cost
## CPU checks and cost

The [suite record](blind-drill/suites.json) identifies the binary and all skips.
Default release Rust passed 1,180 tests with 4 ignored.
The focused Python run reported 43 passed in 14.73s.
The full Python run reported 412 passed, 18 skipped in 54.88s.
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
The first two pairs of rows use the same three-input
perpendicular programs. The larger run uses ten inputs
and both axial parameterizations. Times are median /
nearest-rank p95 in milliseconds. RSS includes the full
Python process, PyTorch and the loaded geometry libraries.

| Workload | Calls | Capture | Reverse | STEP | Peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Previous first](blind-drill/old-perpendicular.json) | 12 | 26.24 / 30.55 | 1.97 / 5.01 | 1.28 / 1.98 | 727,112 |
| [Previous warm](blind-drill/old-perpendicular.json) | 60 | 27.69 / 31.01 | 2.14 / 2.57 | 1.32 / 1.63 | 727,112 |
| [Current first](blind-drill/perpendicular.json) | 12 | 13.19 / 15.78 | 1.77 / 3.82 | 1.22 / 1.41 | 726,924 |
| [Current warm](blind-drill/perpendicular.json) | 60 | 13.18 / 14.31 | 1.79 / 2.08 | 1.23 / 1.46 | 726,924 |
| [Posed first](blind-drill/time-blind.json) | 72 | 14.42 / 19.45 | 2.03 / 2.55 | 1.33 / 1.66 | 724,976 |
| [Posed warm](blind-drill/time-blind.json) | 360 | 13.85 / 19.16 | 1.87 / 2.35 | 1.24 / 1.50 | 724,976 |

For the [through-drill controls](finite-drill.md#cpu-checks-and-cost), the
following are warm medians in milliseconds in order of capture,
reverse and STEP, each measured in a separate process per workload.

| Programs | Calls | Previous | Current |
| --- | ---: | ---: | ---: |
| [Perpendicular](blind-drill/time.json) | 40 | 17.42 / 1.83 / 1.72 | 19.47 / 2.07 / 1.88 |
| [Inclined](blind-drill/oblique-time.json) | 150 | 17.63 / 1.84 / 1.63 | 18.33 / 1.93 / 1.64 |
| [Finite ends](blind-drill/finite-time.json) | 120 | 20.07 / 1.89 / 1.68 | 20.16 / 1.87 / 1.68 |

The workloads are small and the host is shared. These
observations do not establish a general speed ranking.

The cross-round change in perpendicular through-capture
time prompted an additional old-then-current comparison
with the same 40-call driver on this host. Warm medians in
ms for capture, reverse and STEP were
[17.21 / 1.88 / 1.75](blind-drill/old-cross.json) before and
[17.71 / 2.02 / 1.82](blind-drill/current-cross.json) after.
Keep this repeat separate from the original runs.
