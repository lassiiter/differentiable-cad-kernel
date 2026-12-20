# Cylinder proximity at a planar corner

Round 109 restores native first derivatives on **46 more
smooth cuts**. Forty of them also pass the full frozen and
fresh mesh checks. Of 296 smooth inputs, 14 refuse capture,
20 refuse vertex motion and seven change layout or lose
correspondence on some edits. All 70 exact contacts reject
a single mesh derivative while retaining continuous volume
gradients. The earlier geometry and STEP outputs are
unchanged. These are development cases.

## Choosing the constraints

In the [previous trace](chord-motion/incidenceTrace.log.gz)
the vertex of a three-plane corner lies about 0.0000827 mm
from a cylinder. The usual search within 0.0001 mm adds a
radial velocity equation that contradicts the planes. Reducing
the search radius globally could lose needed constraints at
a sampled seam.

The [shared incidence check](../../crates/vcad-kernel-diff/src/seam.rs)
keeps existing supports. When a **new** cylindrical candidate
passes the broad search, use only the original adjacency set
to test for three independent planes. With coordinate scale S
including the cylinder radius, define m = max(10⁻⁹ mm, 128 ε S)
where ε is the f64 machine epsilon. Require each plane residual
to be at most m and the absolute determinant D of the three
unit normals to exceed 10⁻⁶.

Each column of the inverse normal matrix has norm at most
1/D. Allowing 2m per plane for residual and roundoff bounds
the corner correction by 6m/D. Distance to an axis changes
by at most the displacement. Exclude the cylinder only when
the absolute radial gap exceeds m + 6m/D. Keep near contacts,
ill-conditioned triples and displaced corners on the existing
constraint path. This is a floating-point guard for a narrow
case. It does not certify general surface trims.

[Four previous failures](corner-incidence/oldCorners.log.gz)
now [pass](corner-incidence/newCorners.log.gz) in both sketch
directions. The [unit test](corner-incidence/unitCorners.log.gz)
covers exact contact, small residuals, dependent planes,
a poorly conditioned triple and a displaced corner. The
[second-order regression](../../crates/vcad-kernel-diff/tests/corner_incidence.rs)
checks both cap heights and both sketch directions under a
radius edit. At fixed wall distance d and radius r the chord
endpoint is stationary. With s = √(r² − d²) the upper endpoint
has y velocity r/s and acceleration −d²/s³. This checks node
motion in one family.

## Sweep across the incidence tolerance

Keep the [prior 200 cuts](chord-motion.md#motion-checks).
The [new inputs](corner-incidence/threshold.py.gz) use seed
109313, scales k = 0.45, 0.9 and 2.1, rotations −13°, −24°,
−41° and −62°, independent shifts per scale and angle, and
both windings. The incidence tolerance is
T = min(0.0001 mm, 10⁻⁵ √344 k mm). For angle magnitude θ,
advancing the chord endpoint past the wall by g cos(θ)
puts its intersection with the wall a radial distance g
inside the cylinder. Use g/T = 0, 0.55, 0.95, 1.05 and 1.6.
Report exact contacts separately.

| Smooth cuts | Inputs | Native passes before → after | Full passes before → after |
| --- | ---: | ---: | ---: |
| Original | 48 | 30 → 34 | 30 → 30 |
| Wider angles and shifts | 80 | 75 → 75 | 75 → 75 |
| Close subdivisions | 72 | 68 → 72 | 68 → 72 |
| New tolerance sweep | 96 | 43 → 81 | 42 → 78 |
| Total | 296 | 216 → 262 | 215 → 255 |

The [checker](corner-incidence/checkCorners.log.gz) compares
both cap endpoints, analytical rates, native forward and
weighted reverse derivatives, and independent fresh rebuilds
at three steps. Match the endpoints geometrically even when
indices change. Full passes also require frozen replay, stable
layout, signature and indices, and fresh continuous volume
slopes. The native threshold is 10⁻⁷. Finite differences use
10⁻⁶ with errors scaled by max(1, |reference|). Worst measured
scaled error among the accepted comparisons is below 1.52 × 10⁻⁷.
Six of the new native passes have incomplete mesh checks.
Original rows 11, 29, 46 and 47 and new rows 3 and 13 change
layout. Original rows 46 and 47 also lose some frozen matches.
New row 17 already changed layout on the baseline.

The [normal study](corner-incidence/after/planes.json.gz)
extends the previous 74 programs to 170. Weighted reverse
checks pass on 155, up from 113. All 680 frozen probes and
677 layout-compatible fresh probes agree with the expected
constant planar normals. Three fresh edits change layout.

At the [70 exact contacts](corner-incidence/after/singular.json.gz),
each forward seed and the reverse endpoint query reject the
inconsistent equations on both builds. Continuous volume
and its two slopes still agree with the analytical section.
Of 840 one-sided perturbations, 745 build with correct
endpoints and volume. All 745 change layout. The remaining
95 refuse.

## Where geometry still fails

The [new sweep](corner-incidence/after/threshold.json.gz) has
120 closed meshes. Fifteen miss the upper cap endpoint and
refuse both motion and continuous moments. The [weld
trace](corner-incidence/weldCorners.log.gz) reproduces all
15. In row 16, before welding, both caps have a vertex at
y = 1.705547308 mm. Three close points on each cap compete
during boundary repair. Vertex 1 wins on the bottom. On the
top, vertices 68 and 166 merge into 67 at y = 1.705331909 mm,
leaving the top off by 0.000215398 mm. Inspect the
[boundary weld](../../crates/vcad-kernel-booleans/src/repair.rs)
and preserve the common point on both caps. Original rows
6, 10, 24, 28 and 42 also remain unsupported. See the
[remaining conflicting equations](corner-incidence/diagnoseCorners.log.gz).
This diagnostic continues after each failed solve to report
other conflicting vertices. Its placeholder velocities are
excluded from all derivative checks.

The prior 175 Jacobians and 350 STEP reimports are unchanged.
On both export paths all 120 new inputs give one valid solid
with positive volume and centroid error under 10⁻⁵ mm. Eight
miss the 10⁻⁶ relative volume target on both builds, with a
worst error of 3.56 ppm or less. Track rows 2, 12, 14, 16,
24, 26, 28 and 38 alongside the [four previously known
misses](chord-motion.md#short-spans-in-step).

## Cost and regressions

[Rust](corner-incidence/rustCorners.log.gz) passed 1,207 with
four ignored and the existing unreachable pattern warning in
`seam_conformity`. The [second-order test](corner-incidence/secondCorners.log.gz)
was added during the run and passed separately. [Python](corner-incidence/suiteCorners.log.gz)
passed 741 with 13 optional and five GPU tests skipped.
The [optional build](corner-incidence/joinedCorners.log.gz)
passed 24 joined tests and the [OCCT void check](corner-incidence/voidCorners.log.gz)
passed on six fixtures.

[Alternating CPU processes](corner-incidence/costCorners.log.gz)
timed 30 unchanged cuts and the four original target cases.
One warmup and 16 shuffled repetitions gave 480 unchanged
pairs. Median capture went from 11.08 to 10.96 ms. Median
paired ratios were 0.996 for capture, 0.994 for inference,
1.011 for the two velocity calls and 1.005 for replay. Across
64 repaired samples the median and p95 for capture were
10.47 and 15.95 ms. The two velocity calls together took
0.696 ms median and 1.096 ms p95. Peak worker RSS including
libraries was 714172 KiB before and 714372 KiB after. These
are regression checks for one workload on this CPU.

## Reproduction

See the [manifest](corner-incidence/manifest.json) for source
revisions, packages and binary hashes. Check the archive with
`PYTHONPATH=tests:scripts python scripts/validate_corner_incidence.py docs/results/corner-incidence`.
Build `506380ef2` in a separate worktree using the release
command below and copy its `python/dcad` including the
extension into `$t/before/dcad`. Use the following drivers
from `83ea327d6`.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review109
mkdir -p "$t"/{before,after}
for f in docs/results/corner-incidence/*.{py,sh,rs}.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
cp -a python/dcad "$t/after/"
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    python scripts/validate_trimmed_moments.py "$t/$k" --collect
    for f in contact nearby strips moments scale ops edges extended chord extra stations threshold repairs finer new; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python "$t/contact8.py" "$t/$k/endpoint.json"
    python "$t/precision107.py" "$t/$k"
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
    python "$t/motion108.py" "$t/$k" chord extra stations
    python "$t/motion109.py" "$t/$k" threshold
    for f in normals step108 planes singular; do python "$t/$f.py" "$t/$k"; done
done
python scripts/validate_corner_incidence.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
cargo test --release --locked -p vcad-kernel-diff --test corner_incidence
bash "$t/diagnose.sh" "$t"
python "$t/cluster.py" "$t"
bash "$t/trace.sh" "$t/clusters"
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
