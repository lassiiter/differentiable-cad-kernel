# Reject helical tubes whose turns intersect

The [baseline](drill-stations.md#helical-sweeps-can-intersect-themselves)
produced eight self-intersecting solids. OCCT imported each as
one valid solid. Its separate self-intersection analyzer caught
all eight. The new shared sweep constructor refuses all eight
before capture or export and retains the four clear controls.

The [protocol](../kernel-targets.md#global-clearance-of-circular-helical-sweeps)
was frozen at `84ab74e7`. Candidate `9d8ca4b0` was committed
before running seed 791483. The [independent set](helix-clearance/reserved.json.gz)
is now regression data.

## Why local curvature was insufficient

For a radius 8 mm path, radius 1 mm wire and two turns, a
rise of 4.002 mm produces an invalid tube even though the axial
spacing exceeds the diameter. The nearest sections have a
slightly smaller angular separation than a full revolution.
Conversely, a 1.5 mm rise can be safe at 0.999 turns. The
remaining angular gap matters.

The [clearance calculation](../../crates/vcad-kernel-sweep/src/helical_tube/clearance.rs)
implements the [normal-plane minimum](drill-stations.md#proposed-geometric-test)
for a finite circular helix. It tests the two end disks if the
admissible interval ends while the required disk radius is
decreasing. Otherwise it brackets the larger stationary root
when present. The solver uses the complementary angle near a
full turn and 64 bisections. This classification depends on
height and signed turn count. The separate pitch input retains
zero derivative.

Both geometry and dual control nets pass through
[TubePanels::new](../../crates/vcad-kernel-sweep/src/helical_tube.rs).
The existing curvature, straight and flat-path checks still
apply. Near nonlocal contact the guard reserves a distance of
10⁻⁸ × (path radius + section radius) for numerical error and
spline interpolation. It can conservatively reject clear
inputs inside that margin. The geometric derivation concerns
the smooth circular helix. This test does not certify arbitrary
spline sweeps or every floating-point scale.

## Independent geometry results

The [driver](../../scripts/probe_helix_clearance.py) uses a
separate numerical search over pairs of normal planes for
these low-pitch examples. It projects the midpoint onto the
intersection of the two planes using least squares. The
production constructor does not depend on this search or on
OCCT. On reimport require one valid solid, a clean
`BOPAlgo_ArgumentAnalyzer` self-intersection result, and
agreement with πr² times centerline length.

| Cohort | Overlaps refused by capture and STEP | Clear programs retained | STEP checks passed | Worst relative volume error |
| --- | ---: | ---: | ---: | ---: |
| [Development](helix-clearance/original.json.gz) | 8/8 | 4/4 | 4/4 | 2.72e−11 |
| [Reserved](helix-clearance/reserved.json.gz) | 6/6 | 6/6 | 6/6 | 3.12e−11 |

The [regression tests](../../tests/test_helix_clearance.py)
also check exact contact, straight and circular limits, and
replay across the overlap boundary at 0.1×, 1× and 10×.
Reusing a clear handle for an unsafe edit rejects both position
and normal evaluation, even with unchanged panel count.
The original handle still exports the accepted solid.

## Clear sweep motion remains open

The [previous](helix-clearance/oldplanes.json.gz) and
[new](helix-clearance/planes.json.gz) results on all four clear
controls match field for field. The [motion driver](../../scripts/probe_helix_motion.py)
uses 48 circle segments and five parameter directions plus
a mixed direction at two step sizes. All 48 frozen differences
pass. The maximum velocity error is 3.75e−8, the largest
position or split-normal contraction error is 1.08e−10 and
the largest position adjoint error is 6.81e−16.

Only **20/48** central pairs preserve both fresh layouts.
Of 96 signed edits, 50 changed triangle indices. All retained
the B-rep signature and reproduced every position and normal.
Every changed triangle lies on an end plane, before and after
the edit. Each affected cap changes 46 triangles. Revisit
the triangulation of planar disks with spline boundaries.
Preserve the strict layout comparison.

| Rise, mm | Turns | Mesh volume error | Rise slope error | Turns slope error |
| ---: | ---: | ---: | ---: | ---: |
| 4.004 | 2 | 0.527% | 6.194% | 1.031% |
| 12 | 2 | 0.506% | 1.723% | 1.016% |
| −12 | −2 | 0.506% | 1.723% | 1.016% |
| 1.5 | 0.999 | 0.502% | 7.957% | 0.951% |

Both radius derivatives pass the 1% continuous threshold on
all four cases. Rise misses four times and turns three.
No local probes or program fallbacks were used. Accurate
frozen motion does not resolve this mesh integration bias.

## CPU and regression checks

At 48 segments, measure a warmup and five repetitions of
each of the twelve original cases. Across the 20 clear runs
the [prior](helix-clearance/old-time.json.gz) and
[new](helix-clearance/time.json.gz) medians are 36.75 and
38.07 ms forward, 10.70 and 10.91 ms reverse for signed
volume. Median solid construction takes 0.289 and 0.282 ms.
Peak process RSS including imports is 731,340 and 729,660
KiB respectively. All 40 unsafe attempts now refuse in a
median 0.007 ms. The former forward median of 35.89 ms on
those cases produced intersecting geometry.

The [historical helical survey](helix-clearance/control.json.gz)
passed STEP, mesh, frozen, fresh and OCCT derivative checks.
The [matrix launcher](helix-clearance/survey.log.gz) refuses
to start because the operation list lacks `BicubicBlock`.
The command below invokes its original `SweepHelix` evaluation
directly. The full operation matrix remains unverified.

The [sweep crate](helix-clearance/rust.log.gz) passed 44 unit
tests and two documentation tests. The [core crate](helix-clearance/motion.log.gz)
passed 30 tests. These were the two Rust packages rerun after
the safety change. The core log also records the initial
motion screen. A false result there denotes the fresh layout
misses detailed above. The [focused Python run](helix-clearance/finaltest.log.gz)
passed 15 tests. The [full Python run](helix-clearance/finalpython.log.gz)
passed 501 with 18 skipped, 13 requiring the optional joined
build and five requiring GPU dependencies. No GPU comparison
was made. The [audit](helix-clearance/audit.log.gz) reproduces
the geometry results and reports the outstanding motion failures.

## Reproduction

Use the CPU environment and the drivers from this report.
Build the previous version `84ab74e7` in a separate checkout
first, using the same command. Set `old` to the absolute path
of that checkout's `python` directory. Build `9d8ca4b0` last.
The [manifest](helix-clearance/manifest.json) distinguishes
the driver checkout and the extension actually loaded. The
[survey metadata](helix-clearance/control.json.gz) includes
package versions.

```bash
t=target/round79
mkdir -p "$t"
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
sha256sum "$old"/dcad/*.so python/dcad/*.so
cargo test --release --locked -p vcad-kernel-sweep
cargo test --release --locked -p dcad-core
python -m pytest -q tests/test_helix_clearance.py tests/test_gradcheck.py -k 'helical or helix'
python -m pytest -q -rs tests
python scripts/probe_helix_clearance.py "$t/original.json"
python scripts/probe_helix_clearance.py "$t/reserved.json" --reserved
PYTHONPATH="$old" python scripts/probe_helix_motion.py "$t/oldplanes.json"
python scripts/probe_helix_motion.py "$t/planes.json"
PYTHONPATH="$old" python scripts/probe_helix_motion.py "$t/old-time.json" --time
python scripts/probe_helix_motion.py "$t/time.json" --time
PYTHONPATH=validation/occt_inner python - <<'PY'
from operations import *
SCRATCH.mkdir(exist_ok=True, parents=True)
steps = [1e-5, 5e-6]
r = run('SweepHelix', START['SweepHelix'], steps)
data = dict(environment=environment(), segments=SEGMENTS, steps=STEPS, frozen_steps=steps,
            limits=LIMITS, observables=LABELS, units=UNITS, operations={'SweepHelix':r})
Path("target/round79/control.json").write_text(json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n")
print(r["ok"])
PY
python scripts/check_helix_clearance.py "$t"
python scripts/check_helix_clearance.py docs/results/helix-clearance
```
