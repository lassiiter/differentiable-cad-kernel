# Intersecting through holes in a round bar

Round 76 recovers **six regular cuts** and passes **1,064/1,064
directional checks** at the original placements and an additional
independent sample. This applies to two perpendicular through holes
with an interior intersection. Changing the angle by even 0.001°
still exposes a gap in coverage.

The [v1.76 protocol](../kernel-targets.md#intersecting-transverse-drills)
was fixed in `64ccc9fd`. Native code and sample drivers were fixed
in `3101e2ed` before drawing the additional cases. The original
fixtures are development cases. Seed 762164 is now regression data.

## What changed

Subtract cylinders of radii a and b along X and Y from a cylinder
of radius 5 and length 16 mm along Z. The axes are at 8 ± d/2 mm.
All openings stay clear of the end caps. The mutual trim has
two components for d < a−b, one for a−b < d < a+b and none
for d > a+b, with a > b. The old two-branch construction
could represent the first interval. The [baseline](drill-crossings/baseline.json.gz)
refused the whole middle interval tested here. Even in the
first interval, [none of 56 checks](drill-crossings/old-motion48.json.gz)
passed at 48 segments. The shared wall lacked material coordinates.

| Development histories, both orders | Old static | New static | New motion at 24 and 48 |
| --- | ---: | ---: | ---: |
| Two rings at 0, 0.24 mm | 4/4 | 4/4 | 112/112 |
| One loop at 0.26, 1, 2.24 mm | 0/6 | 6/6 | 168/168 |
| Separate at 2.26, 4 mm | 4/4 | 4/4 | 112/112 |
| Contact at 0.25 and 2.25 mm | 0/4 | 0/4 | excluded |

All four contacts refuse as uncertified on direct export and both
capture paths. The reference OCCT construction passes all 18 solid
checks, including the contacts. A conservative refusal loses coverage.

### Geometry and correspondence

For a single loop let w = a+b−d. Measure height h from the lower
end of the overlap and set h = w sin²(t). The two signed chords are

- x = sin(t) √(w (2b−h))
- y = cos(t) √(w (2a−w+h))

The [curve](../../crates/vcad-kernel-geom/src/crossing.rs)
stays regular through all four turning points. Each point has
a recoverable phase. Both walls use the same samples. STEP uses
endpoint positions and first and second derivatives for adaptive
quintic spans with the existing radial checks on both supports.
The [Boolean path](../../crates/vcad-kernel-booleans/src/pipeline/crossing.rs)
checks the cutter caps, bar clearance and axis directions before
splitting. A single loop can cover more than half the circumference.
Only this verified path can take the wider span on a full wall.
After sewing, require reciprocal half-edges, a single shell,
V−E+F = −4 and the complete set of consecutive analytic edges on
all three cylinder pairs before assigning shared drill metadata.

The [geometry-only pilot](drill-crossings/pilot.json.gz) passed all
14 regular solids but [0/140 overlap directions](drill-crossings/pilot-motion.json.gz).
For motion, hold the height fraction h/w fixed. At a turning point
this condition duplicates one of the wall equations. Use the
extremal generator instead. The [same linear constraint](../../crates/vcad-kernel-diff/src/crossing.rs)
supplies the forward rate and adjoint terms. Two-ring motion uses
the smaller cutter's meridians and seam. Frozen replay checks
phase, branch and displacement before using canonical vertices.

[Before stabilizing connectivity](drill-crossings/motion2.json.gz),
112/140 overlap directions passed. At zero separation an edit
reversed nearly equal angular stations. Comparing interval midpoints
keeps the same diagonal on those strips. At d = 1 a turning
generator met a rim sample exactly. Setting the partition back
by a quarter of a nominal angular sample keeps the same neighboring
anchors under these edits. The gates for signature, layout and
replay are unchanged.

## Evidence

[Original solids](drill-crossings/static.json.gz) and the
[additional 24 orders](drill-crossings/draw.json.gz) give **114/114**
regular STEP imports across direct export and both retained handles.
Each has closed oriented edge uses and one valid OCCT solid.
Separately OCCT built all 24 additional orders. For the volume
reference, integrate the product of the two horizontal chord lengths
to add back the common region after subtracting both holes.
For each radius derivative integrate the negative remaining
generator length times the cutter radius around the cutter.
The surface reference samples 17 points on every edge of each
import. Mesh derivatives and continuous volume slopes are separate
checks.

| Worst absolute error unless relative | Original | Additional |
| --- | ---: | ---: |
| STEP volume, relative | 4.17e−12 | 3.80e−12 |
| STEP support, mm | 3.10e−10 | 3.19e−10 |
| Mesh volume, relative | 0.0179% | 0.0181% |
| Radius slope, relative | 0.241% | 0.303% |
| Material motion | 2.15e−13 | 4.69e−14 |
| Forward versus central velocity | 4.29e−7 | 2.34e−8 |
| Reverse position contraction | 3.67e−9 | 2.76e−10 |
| Reverse normal contraction | 2.68e−9 | 7.20e−11 |
| Forward versus adjoint | 1.32e−16 | 6.94e−17 |

See [original 24](drill-crossings/motion24.json.gz),
[original 48](drill-crossings/motion48.json.gz),
[sample 24](drill-crossings/sample24.json.gz) and
[sample 48](drill-crossings/sample48.json.gz).
Six individual directions and one mixed direction at two central
steps per resolution give 392 and 672 checks. Every signed edit
preserved layout and topology. Frozen and fresh positions and
normals matched exactly on these 2,128 edits. The independent
material check uses all four external seams, both wall rates on
the mutual trim, and height fraction plus turning generators on
a single loop. Mesh normals are tested through scalar contractions.
The two requested resolutions can use the same trim density.
These data do not establish convergence, arbitrary pose derivatives,
second-order accuracy or performance on real assemblies.

## Angle boundary

The [separate angle screen](drill-crossings/angles.json.gz)
tries 60°, 89.999°, 90.001° and 120° with d = 0.24, 1 and
2.26 mm in each order. Signed distances perpendicular to the
two axes map the overlap to a rectangle. The volume correction
scales by 1/|sin θ| after bounding its farthest corner inside
the bar. OCCT passes 24/24. All eight separated controls pass.
All **16 overlapping orders refuse** on every dcad path. This
includes two-ring and single-loop cases. Keep these as explicit
coverage misses when extending the construction.

The two-ring formula in [DrillFrame](../../crates/vcad-kernel-geom/src/transverse.rs)
already projects nonparallel axes. The [generic cylinder dispatch](../../crates/vcad-kernel-booleans/src/ssi.rs)
uses it only for |axis dot product| ≤ 10⁻⁶. The specialized
crossing certificate requires perpendicular directions more
strictly. A future change needs finite-wall clearance and
verification for oblique trims before relaxing dispatch.

## Regression coverage and CPU costs

The [Rust suite](drill-crossings/rust.log.gz) passed 1,186 tests,
with four ignored and a preexisting unreachable pattern warning
in `seam_conformity`. The [Python suite](drill-crossings/python.log.gz)
passed 453 tests. Thirteen require the optional joined-bore build
and five require CUDA and nvdiffrast. These 18 were skipped.
The new [geometry and sewing tests](drill-crossings/unit3.log.gz)
and [12 Python regressions](drill-crossings/focused.log.gz) passed.
No GPU, renderer, proprietary kernel or general parity claim follows.

All 128 previously separated histories match the Round 75
records at [24](drill-crossings/orders24.json.gz) and
[48](drill-crossings/orders48.json.gz). All [112 paired
captures](drill-crossings/paired.json.gz) and [66 boundary
controls](drill-crossings/limits.json.gz) are unchanged, including
the 12 earlier refusals.

Each workload ran once for warm-up and five times at 48 segments.
Times below are medians in milliseconds with the first run
excluded. Forward includes build and capture. Reverse uses a
mean-square position and mean normal loss. Replay evaluates the
unmodified parameters. STEP measures retained export only.

| Workload | Forward | Build | Capture | Reverse | Replay | STEP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Two rings, prior | 43.65 | 40.98 | 2.27 | 3.14 | 41.66 | 3.52 |
| Two rings, current | 44.28 | 41.48 | 2.41 | 2.75 | 42.91 | 3.51 |
| One loop, current | 42.01 | 39.33 | 2.27 | 2.58 | 40.08 | 3.12 |
| Separate, prior | 35.04 | 32.30 | 2.36 | 2.99 | 33.20 | 2.58 |
| Separate, current | 35.54 | 32.66 | 2.36 | 2.98 | 34.65 | 2.63 |

The [prior extension](drill-crossings/old-time.json.gz)
refused the one-loop workload in 17.02 ms. The [current
run](drill-crossings/time.json.gz) and [repeat](drill-crossings/repeat.json.gz)
show no median slowdown above 10% on the unchanged groups.
Repeat forward medians were 43.52, 41.30 and 34.80 ms for
two rings, one loop and separate holes. Process peak RSS
was 721,396 KiB before and 719,852 and 719,760 KiB after,
including Python and imported dependencies. Replay still
spends most of its time rebuilding the B-rep.

## Reproduction

See [extension hashes, versions and skip reasons](drill-crossings/suites.json)
and the [gate distributions](drill-crossings/audit.log.gz).
Use a second checkout of `b1e7e21b`, build its release extension
with the same command and set `old` to its absolute `python` directory.
Build the candidate last. Use this report's drivers with either
extension. The original baseline used the earlier driver without
the additional phase and pairing fields. The two preliminary
builds are diagnostic captures from uncommitted working trees.
The main comparison uses the baseline and final native revisions.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/recheck76
mkdir -p "$t"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so "$old"/dcad/*.so
cargo test --release --locked -p vcad-kernel-geom signed_chords
cargo test --release --locked -p vcad-kernel-booleans --test crossing_drills
python -m pytest -q tests/test_crossing_drills.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests

PYTHONPATH="$old" python scripts/probe_drill_crossings.py "$t/baseline.json"
PYTHONPATH="$old" python scripts/probe_crossing_motion.py "$t/old-motion48.json"
python scripts/probe_drill_crossings.py "$t/static.json"
python scripts/probe_drill_crossings.py "$t/draw.json" --sample
python scripts/probe_drill_crossings.py "$t/angles.json" --angles
for n in 24 48; do
  python scripts/probe_crossing_motion.py "$t/motion$n.json" --segments "$n"
  python scripts/probe_crossing_motion.py "$t/sample$n.json" --segments "$n" --sample
  python scripts/validate_drill_order.py "$t/orders$n.json" --mode orders --segments "$n"
done
python scripts/compare_drill_captures.py "$t/paired.json"
python scripts/probe_drill_bands.py "$t/limits.json"
PYTHONPATH="$old" python scripts/probe_crossing_motion.py "$t/old-time.json" --time
python scripts/probe_crossing_motion.py "$t/time.json" --time
python scripts/probe_crossing_motion.py "$t/repeat.json" --time
python scripts/check_drill_crossings.py "$t"
python scripts/check_drill_crossings.py docs/results/drill-crossings
```
