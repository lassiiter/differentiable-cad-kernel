# Motion where straight walls meet circular ends

This is the first checkpoint of the [line and arc extrusion study](../kernel-targets.md#native-motion-of-line-and-arc-extrusions).
On a through slot, changing the radius now passes all 41 angles
in the sweep that exposed the [incidence problem](stepped-cavities.md#lines-and-arcs).
The [two-parameter screen](slot-incidence/final/smotion.json.gz)
passes 48 of 48 derivative pairs for cuts, up from 40. Standalone
tools still pass only four of 48, with 77 index changes across
96 signed edits. All 16 programs still need two local numerical
steps. Keep the reserve closed until the entire protocol passes.

## What went wrong

1. At 27°, an [arc sample](stepped-cavities/traceB966.log.gz)
   lies 0.00664 mm beyond the end of the straight wall but only
   0.000022 mm from its infinite plane. A broad bounding box
   covering the neighboring cylinder let that plane enter the
   velocity solve. [Geometric incidence](../../crates/vcad-kernel-diff/src/seam.rs)
   now also checks the projected interval of a straight wall with
   a tangent generator. Each outer edge must have a reciprocal
   mate and be either an intersection of transverse planes or
   a straight cylinder generator. Only single-face supports qualify.
   The test rejects extra geometric constraints outside the trim.
   It leaves topological adjacency and the general tolerance unchanged.
2. At 26.6°, the [remaining failure](slot-incidence/skew971.log.gz)
   is in the actual topology. The lower junction was at x = −3 mm
   in sketch coordinates and the upper one at x = −3.000344 mm.
   [Disabling the coarse weld](slot-incidence/unweld971.log.gz)
   for diagnosis restores the endpoint but leaves two nearby
   samples. An [attempt at pairing them first](slot-incidence/paired.patch.gz)
   created [ambiguous replay](slot-incidence/screen972.log.gz).
   Keeping both points would lose 26 of 42 fine probes.
3. The final [boundary repair](../../crates/vcad-kernel-booleans/src/repair.rs)
   retains the existing clusters. In a two-point cluster connected
   by an unpaired edge, prefer the vertex that also belongs to an
   already paired edge. Preserve the existing behavior for a tie,
   larger cluster or unrelated nearby vertices. This keeps the
   material endpoint in either traversal direction. The
   [same trace](slot-incidence/skew973.log.gz) now gives x = −3 mm
   at both ends. The [permanent regression](../../tests/test_slot_incidence.py)
   checks all eight endpoints, radial motion and replay.

## Radius checks

The [checker](../../scripts/validate_slot_incidence.py) recomputes
counts from the per-sample records. It compares the forward radius
velocity to central differences of frozen positions in float64 at
48 segments. A component error above 10⁻⁶ fails. The 16 nominal
models use steps of 10⁻⁵ and 5 × 10⁻⁶. Other rows use 10⁻⁵. The
last column counts explicit refusals separately from wrong velocities.
Rows overlap and are development evidence.

| Set | Probes | Wrong before | Wrong after trim check | Wrong after both | Final refusals |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Nominal](slot-incidence/final/local.json.gz) | 32 | 4 | 0 | 0 | 0 |
| [26° to 28°, 0.05° steps](slot-incidence/final/sweep.json.gz) | 41 | 29 | 4 | 0 | 0 |
| [Near atan(0.5), ±0.01°, 0.001° steps](slot-incidence/final/near.json.gz) | 42 | 42 | 42 | 0 | 0 |
| [Near 26.619718°, both arc representations](slot-incidence/final/micro.json.gz) | 40 | 24 | 24 | 0 | 4 |

The 41-angle maximum fell from 0.00609 to 7.55 × 10⁻¹⁰. The
fine grid maximum fell from 0.000504 to 8.68 × 10⁻¹⁰.
The last row approaches the angle where a world grid station and
a junction coincide. Both earlier and final builds report topology
changes at ±0.0001° from that angle for both representations.
The worst evaluated velocity error there is 7.81 × 10⁻⁷.
Small steps cannot establish smoothness at a sampling transition.

The [edited screen](slot-incidence/final/edited.json.gz) crosses
both arc representations, angles ±26.6° and ±27°, and nominal
dimensions plus separate ±2% changes of radius and span. All
40 meshes pass orientation, volume and slope checks. All 80
direct and retained STEP imports pass against CadQuery / OCCT.
The worst relative volume error fell from 1.77 × 10⁻¹⁰ to
4.45 × 10⁻¹⁶ and centroid distance from 5.99 × 10⁻¹⁰ to
1.03 × 10⁻¹⁴ mm. This screen checks surface counts and integral
properties. Full angular trim checks remain in the broader protocol.

## Four-parameter baseline

[Adding angle and lateral shift](../../scripts/probe_slot_pose.py)
gives ten pairs per model. All 128 end junctions agree with the
analytical position and all four velocities, to a maximum velocity
error of 1.58 × 10⁻¹⁶. The [previous](slot-incidence/before/pose.json.gz)
and [current](slot-incidence/final/pose.json.gz) measurements retain
the same 100 standalone and 32 cut layout switches across 160
signed edits per group. Tool pairs stay at 19/80. Cut pairs improve
from 48/80 to 56/80 with no lost passes. All 16 still use numerical
seeding. A passing pair does not establish native coverage.

Rotation remains a problem even with stable indices. At r = 1 mm
and 27°, both through slots have an exact zero volume derivative
for angle. The absolute mesh slope **increased** from 0.000101 to
0.000239 mm³/degree. On semicircular ends the new slope agrees
with a fresh mesh difference within 2 × 10⁻⁸. On quarter arcs it
misses by about 0.000102. The forward velocity error reaches
0.03491 mm/degree on the standalone tools. Check how intermediate
stations rotate on split arcs and how the world grid changes the
discretized integral. Treat these as separate problems. Avoid
replacing a measured mesh gradient with a continuous solid formula.

## Cost and tests

The [Rust suite](slot-incidence/rust973.log.gz) passed 1,203 tests
with four ignored. An existing unreachable pattern warning remains
in `seam_conformity.rs`. The [reader check](slot-incidence/void973.log.gz)
passed separately with the six OCCT fixtures. The
[Python suite](slot-incidence/suite973.log.gz) passed 650 and
skipped 13 optional tests and five GPU tests. The
[optional build](slot-incidence/joined973.log.gz) passed 24 joined tests.

Time the two-parameter programs after one warm-up per program.
Each number is the median in ms of 64 measurements on eight
programs in shuffled order. Capture includes normals. Replay uses
the original parameters. Backward includes computing mesh volume.
The [first run](slot-incidence/timeB973.log.gz) measured the earlier
binary first. Repeat in [reverse order](slot-incidence/repeat973.log.gz)
to check for drift. Both logs include p95 and maxima.

| Case | Call | Before | Final | Final repeat | Before repeat |
| --- | --- | ---: | ---: | ---: | ---: |
| Tool | Capture | 0.660 | 0.652 | 0.667 | 0.681 |
| Tool | Replay | 0.161 | 0.161 | 0.162 | 0.157 |
| Tool | Backward | 0.828 | 0.866 | 0.902 | 0.847 |
| Cut | Capture | 10.861 | 11.020 | 10.698 | 10.926 |
| Cut | Replay | 10.374 | 10.515 | 10.398 | 10.296 |
| Cut | Backward | 1.459 | 1.626 | 1.563 | 1.463 |

Cut backward was 6.8–11.5% slower across the two comparisons.
The change adds checks over the wall boundaries while constructing
incidence. Profile this work separately before attributing the
whole slowdown to the new checks. One final tool backward took
16.33 ms on the first run. These CPU timings do not establish a
comparison against other kernels.

## Reproduction

The [manifest](slot-incidence/manifest.json) associates each binary
with its native source. Use CPU setup, one clean target directory
per revision and the drivers from `79340bd27`. A record made before
a commit may name its parent. Check the extension hash. Use the
commands below at each source revision with `u` set to the relevant
subdirectory. For the second trial apply the decompressed
[patch](slot-incidence/paired.patch.gz) at `5fab46a69` and run
only the near and micro measurements before the failed sweep.
The first trial is `intermediate`. Run the two-variable screen
for before, intermediate and final. Run edited, pose and time
on before and final. Repeat timing in reverse order in fresh
output directories. The checker expects the full trial layout.
Use `python -m pytest -q tests/test_slot_incidence.py` on each
native build to compare the regression tests.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/slot-study
u="$t/final"
mkdir -p "$u"
CARGO_TARGET_DIR="$PWD/$t/native-final" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
python scripts/validate_slot_incidence.py "$u" --run near
python scripts/validate_slot_incidence.py "$u" --run micro
python scripts/localize_slot_velocity.py "$u/sweep.json" --sweep
python scripts/localize_slot_velocity.py "$u/local.json"
python scripts/probe_obround_slots.py "$u/slot.json"
python scripts/probe_obround_slots.py "$u/smotion.json" --motion
python scripts/validate_slot_incidence.py "$u" --run edited
python scripts/probe_slot_pose.py "$u/pose.json"
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
CARGO_TARGET_DIR="$PWD/$t/native-final" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
sha256sum "$t"/optional/dcad/*.so
PYTHONPATH="$t/optional" python -c 'from dcad import _dcad; print(_dcad.__file__); assert hasattr(_dcad, "capture_joined")'
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
python scripts/validate_slot_incidence.py "$u" --run time
python scripts/validate_slot_incidence.py docs/results/slot-incidence
```

To repeat the 26.6° trace after the Rust build, decompress
[trace.rs](slot-incidence/trace.rs.gz) and [trace.sh](slot-incidence/trace.sh.gz)
into `$t`. Run `bash "$t/trace.sh" "$t"` on Linux. Set
`VCAD_NO_WELD2=1` for the diagnostic with welding disabled.
The helper compiles a scratch copy of the differentiation crate.
It selects the latest release dependencies, so use a clean build.
