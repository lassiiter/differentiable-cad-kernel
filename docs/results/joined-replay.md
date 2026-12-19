# Guarded replay of joined through-cuts

Round 49 tests the [guarded reuse protocol](../kernel-targets.md#guarded-joined-cap-reuse)
at `1b20a8c4` against `62cf4e3b`. The opt-in Rust plan kept
the original triangles and matched the fresh f32 vertex buffer
on all 5,568 signed edits at both resolutions. It rejected
all 122 known inversions. Production exact mode still refuses
joined openings. No Python solver, fitting or export path
uses this experimental plan.

## What the plan checks

A [Program](../../crates/vcad-kernel/src/joined_replay.rs)
owns fixed stock, thickness, initial tools and placement.
Capture binds an immutable reference to that instance and one
resolution. Only the radius and XY center of each drill can
change. Changing history, pose, stock or tool order requires
a new program. Supplying the original instance with the two
centers exchanged is instead a large trial move.

1. Build the analytic joined shell and tessellate once.
   Match each cap's 192 stations to distinct vertex indices
   by exact f32 position equality. Require one directed edge
   in each direction per undirected edge, all vertices used,
   the genus-one count and every material edge between its
   cap and a reversed wall. The remaining vertices are fixed.
2. On each step repeat the first cut and analytic joined
   construction. This rechecks the transverse intersection,
   containment in both cap polygons and through depth. Read
   both wires in the builder's material order. Check owners
   and overwrite only the captured slots. Reject collisions
   and nonfinite output. The immutable index graph retains
   its directed edge pairs.
3. Recover a normal per corner on the placed analytic support
   using the actual rounded position. Require positive finite
   cross product projected on **each** incident oriented normal.
   Report the first inverted triangle index on failure. Return
   an owned sample only after validation. A trial cannot mutate
   the plan or an accepted sample.

This relies on the deterministic wire order of the staged
constructor and intact outside stock. Face ordinals alone
cannot identify material across general Boolean edits. The
sample stores split normals separately and clears the welded
shading buffer. Downstream code must consume the corner field.
The implementation still pays for a new B-rep on every step.

## Paired edits and refusal cases

The earlier [angle and reuse probes](joined-caps.md#angles-at-a-phase-switch)
repeated with identical rows apart from timings on the old
binary. The [driver](../../scripts/validate_joined_replay.py)
uses the archived inputs, signs, step sizes and independently
measured rotation outcomes. Each row below counts an edit
once. Both 24 and 48 segments gave the same decisions.

| Input | Signed edits accepted | Fresh layout changes | Rotations accepted | Rotations rejected |
| --- | ---: | ---: | ---: | ---: |
| [Development](joined-replay/fresh.json) | 2,688 / 2,688 | 0 | — | — |
| [Prior confirmation](joined-replay/fresh-confirm.json) | 1,536 / 1,536 | 0 | — | — |
| [Angle stress](joined-replay/phase.json) | 1,344 / 1,344 | 104 | 230 | 122 |
| [Oblique stock](joined-replay/pose.json) | — | — | 56 | 40 |

The 104 fresh switches remain visible. Every accepted replay
retained indices and face tags and matched all fresh vertex
positions. All 232 original base evaluations passed again at
the end of each sequence. Directed edges paired at exact f32
positions. Across the first three cohorts minimum corner
cosines exceeded 0.98310 and 0.99573 respectively. Maximum
relative volume errors against the disk union were below
0.168% and 0.040%. No invalid rotation returned a mesh.

The [regression](../../crates/vcad-kernel/examples/joined_bores/replay.rs)
starts at 1.875° and adds 0.000005 mm to the first radius.
It checks stale identity including a separately constructed
identical program, different stock, swapped order, changed pose,
wrong resolution, contact, separation, containment, nonfinite
input and a half-turn inversion. A repeat of the accepted
edit has identical positions and split normals after refusal.

The additional [oblique experiment](../../scripts/probe_joined_guard_pose.py)
uses radii 1.04 and 0.81 mm, center distance 1.75 mm, initial
angle 24.75°, X and Z rotations 125° and −51° and translation
(3, −4, 1) mm. All four stocks in both orders were tested in
both directions. An independent inverse placement and signed
area calculation on fresh vertices agreed on all 96 trials.
The total cap area discrepancy was below 4.3e−14 mm² even
when individual triangles inverted. All trials through 12°
passed. Eight of 16 passed at 24° and none at 48° or 90°.
A limit on rotation or total area cannot replace a local
orientation check.

## Precision before differentiation

The [precision probe](../../scripts/probe_joined_precision.py)
confirmed that both output meshes include every rounded
upper and lower wall station. The worst component discrepancies
between native double stations and rounded positions or
reprojected normals were 4.77e−7 mm and 6.72e−7 respectively.
Small point errors do not guarantee small slope errors.

For each of the 176 development and prior confirmation programs,
evaluate the independent arc formula at both signs of the two
ordinary step sizes in six tool coordinates. At each end
subtract the unrounded field from the one obtained by rounding
positions to f32 and reprojecting onto the moving cylinder.
Difference these residuals to isolate rounding. All
[2,112 pairs](joined-replay/precision.json) exceeded 1e−6
on both positions and normals. Median maximum component
errors were 0.222 and 0.205, with worst cases 2.057 and 2.241.
This measures output quantization on an independent formula.
It does not measure a native replay derivative.

The [STEP and motion controls](joined-replay/controls.json)
retain the prior rows except timing and build identifiers.
All 176 STEP checks and 1,056 high-precision local directions
still pass. The 968 ordinary difference misses near contact
remain. All [116 public guard controls](joined-replay/guards.json)
matched the earlier public outputs. The manifests store
digests of the source rows and the new timing samples.

## Cost

The [single-CPU benchmark](joined-replay/time.json) covers
the four stocks at 1.875° in both tool orders. Each Rust
worker received eight blocks, with the first two discarded
for timing. Each measured block included capture and two
identical radius edits timed in opposite orders followed
by a base reset. The measured intervals exclude JSON and
external mesh audit. They include cutting and placing the
solid. Stock creation is outside the interval. Replay includes
guard checks and corner normals. Fresh builds produce the
ordinary welded output. These are different shading contracts.

| Segments | Capture ms | Fresh ms | Replay ms | Median paired ratio | Worst ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 9.653 | 8.993 | 8.342 | 0.927 | 0.967 |
| 48 | 9.515 | 8.999 | 8.315 | 0.885 | 0.996 |

Each case contributes the median of six captures and 12 trials
per path. Take medians across the eight cases, computing the
ratio per case first. Worker peak resident memory ranged from
6,044 to 8,180 KiB for the combined workload. These timings
exclude gradients. The [next target](../kernel-targets.md#joined-material-motion-on-a-retained-mesh)
is double-precision motion and reverse accumulation on the
retained mesh.

## Reproduction

The [manifest](joined-replay/suites.json) records native,
Python and archive hashes and the ignored and skipped
tests. Run from the repository root in the validation
environment. The precision driver exits one on the recorded
rounding misses. The replay driver expects explicit
inversion errors on unsafe trials.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=3
root=$(mktemp -d)
d="$root/replay"
mkdir "$d"
ln -s "$PWD/docs/results/joined-caps" "$root/joined-caps"
ln -s "$PWD/docs/results/bore-web" "$root/bore-web"
p="$root/study"
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
cp target/release/examples/joined_bores "$p"
cargo test --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
maturin develop --release --locked --uv
sha256sum "$p" python/dcad/_dcad*.so
for source in phase fresh fresh-confirm; do
    python scripts/validate_joined_replay.py "$p" "$d/$source.json" "$source"
done
python scripts/probe_joined_guard_pose.py "$p" "$d/pose.json"
python scripts/probe_joined_precision.py "$p" "$d/precision.json" || test $? = 1
for flag in '' --confirm; do
    suffix=${flag/-/}
    for mode in static motion; do
        python scripts/validate_joined_caps.py "$p" "$d/$mode$suffix.json" --mode "$mode" $flag
    done
done
for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$d/guard$suffix.json" --mode static $flag
done
python -m pytest -q tests/test_bore_web.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_joined_replay.py "$p" "$d/time.json"
python scripts/check_joined_replay.py docs/results/joined-replay
```

The last audit checks the stored archive. To check a new
run independently, give the output directory siblings
named `joined-caps` and `bore-web` pointing to the matching
prior result directories. Write controls only into the new
folder.

```bash
python scripts/check_joined_replay.py "$d" --rerun "$d" --write-controls
```

On the AMD EPYC 9V74 with Python 3.12.14, Rust 1.100.1,
CadQuery 2.8.0 and CPU PyTorch 2.16.0, the four study tests
and 17 public bore tests passed. The default suites passed
1,165 Rust tests with four ignored and 368 Python tests
with five CUDA and nvdiffrast skips. The rebuilt extension
`python/dcad/_dcad.abi3.so` had SHA-256
`ced45ddd104722f0e8c7e177c8a263eacd4768e127331355855425df22bfd57a`.
The integrated seed 364877 remains unused. There is no GPU,
downstream reconstruction or proprietary comparison here.
