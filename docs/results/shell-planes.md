# Analytical derivatives for open planar shells

[Round 25](open-shell.md) solved selection and rim connectivity but still
required four local probe steps at the shell node. Round 26 compares
`923bc532` with `6813f061` on the [moving plane gates](../kernel-targets.md#analytical-open-shells-with-moving-planes).
On the retained path, the new build takes **zero local probes and zero
full fallbacks** for all 72 fixed-pose selector cases and 24 moving
boxes at each of three probe sizes. The small-step full-rebuild control
remains sensitive to cancellation.

## Construction and limits

The [shell builder](../../crates/solidgrad-shell/src/lib.rs) copies each
outer plane. An opening adds a hole to that plane, while a kept wall adds
a separate offset plane with reversed face orientation. The [analytical
path](../../crates/solidgrad-core/src/seed/shell.rs) verifies these copies
against the source, including frame, origin, orientation, surface index,
loop count and total number of surfaces. A mismatch returns control
to the existing probe path. No nearest-plane assignment is needed.

For inward unit normal **n**, original plane origin **p**, thickness
*t* and angular velocity **ω**, the inner plane has origin
`p + t n`. Its origin velocity is

```text
v_inner = v_outer + thickness_rate * n + ω × (t * n)
```

The rotation term follows from differentiating the unit normal. The
orientation flag reverses the face while preserving the plane frame.
The [dual lift](../../crates/solidgrad-diff/src/lift.rs) consumes the
origin velocity and frame rotation separately. The existing surface
intersection and normal pullbacks handle the resulting seeds.

The rule assumes a stable discrete choice of face. It declines curved
inputs, source voids, unmatched or merged walls, parameters that move
a selector expression and a fixed normal-only selection whose rim
normal rotates. This leaves numerical probes or an explicit failure
when the selector cannot resolve. The [regression tests](../../tests/test_shell_selectors.py)
cover two opposite openings, a cylinder, moving direction expressions
and rotating planes. An internal Rust test swaps wall order to check
that a mismatched copy cannot silently receive a seed.

## Retained and independent measurements

The [fixed-pose sweep](../../scripts/validate_shell_faces.py) retains the
base solids through autograd. The [corner check](../../scripts/probe_shell_replay.py)
originally kept only the frozen plan with gradients disabled. That
handle deliberately uses the full numerical path in
[`Capture::forward_velocities`](../../crates/solidgrad-core/src/diff.rs).
We preserve that independent control. A second pass with
`--retain-for-grad` explicitly captures the same parameters and verifies
the layout before measuring retained velocities. Both use the same
1e-7 corner threshold. The [checker](../../scripts/check_shell_planes.py)
compares controls, retained layouts, counts, case IDs and results across
probe sizes. The original replay checks apply to both passes.

Each row below combines 12 development stocks and 12 independent
stocks. The four-dimensional checks use seed 683971 from round 25.
The new nine-dimensional poses use seed 952613, first evaluated after
the candidate commit. We count each case once per probe size.
The pose accuracy column includes the absolute residual of the
volume derivative with respect to rigid motion, which should vanish.
The baseline fails the zero-probe requirement on every pose even
when the numerical results meet the accuracy thresholds.

| Probe size | Retained corners before → after | Full rebuild before → after | Pose accuracy before → after | Max pose volume derivative before → after |
| --- | --- | --- | --- | --- |
| [1e-4 before](shell-planes/before/1e-4/) · [after](shell-planes/after/1e-4/) | 24 → 24 | 24 → 24 | 24 → 24 | 3.23e-8 → 5.69e-13 |
| [1e-6 before](shell-planes/before/1e-6/) · [after](shell-planes/after/1e-6/) | 24 → 24 | 24 → 24 | 23 → 24 | 3.23e-6 → 5.69e-13 |
| [1e-8 before](shell-planes/before/1e-8/) · [after](shell-planes/after/1e-8/) | 15 → 24 | 15 → 15 | 0 → 24 | 4.35e-4 → 5.69e-13 |

Every retained result row is identical across the three probe sizes on
the candidate. Full-rebuild controls are identical between builds,
including the five development and four previous random failures at
1e-8. Their maximum velocity error is 1.71e-7. Changing only the
finite-difference step exposes the precision limit even with correct
indices. Retain intermediate solids for analytical velocities.

All 72 fixed-pose volume, gradient and exchange checks passed on each
build at each step. Worst relative volume-gradient error at 1e-8
decreased from 1.79e-7 to 3.33e-15. All 384 signed edits per step
kept the same layout. Each retained capture changed from nine analytical
steps and four local probes to 13 analytical steps. For moving poses,
20 analytical steps and nine probes became 29 analytical steps.

## Moving positions and normals

The [pose validator](../../scripts/validate_shell_pose.py) varies box
dimensions, wall thickness, two rotation angles and three translations
before opening the scoped face. It compares all 16 corners and the six
oriented normal directions with an independently rotated box and cavity.
Complex-step derivatives use 1e-20. Fresh and frozen differences use
1e-5 and 5e-6 in mm or degrees. Each pose uses 36 signed edits for
864 total per probe size. All passed both layout and mesh checks.
Each STEP edit changes the four dimensions, both angles and all three
translations. Open CASCADE accepted all 48 moving and 144 fixed-pose
STEP checks per probe size on the candidate. Maximum moving STEP
relative volume error was 2.67e-15 and centroid error was 3.24e-14 mm.

| Per-pose maximum error across nine parameters | Median | Worst |
| --- | ---: | ---: |
| Corner velocity vs formula | 6.66e-16 | 8.88e-16 |
| Volume dimension gradient, relative | 6.66e-16 | 4.22e-15 |
| Reverse position vs formula | 8.33e-17 | 1.94e-16 |
| Reverse normal vs formula | 4.88e-19 | 1.30e-18 |
| Position difference vs formula | 6.83e-10 | 1.72e-9 |
| Normal difference vs formula | 1.59e-11 | 4.44e-11 |
| Reverse position vs differences | 7.46e-11 | 2.90e-10 |
| Reverse normal vs differences | 2.10e-12 | 3.68e-12 |

Fresh and frozen maxima agree. Reverse checks use seeded random
position and normal weights. Direct forward velocities are available
for positions. For normals the validator checks the full central
difference against the formula and the projected pullback against
both. This does not evaluate second derivatives.

The [feature screen](shell-planes/features.json) retains 12/13 and
the [selector screen](shell-planes/selectors.json) retains 8/10.
The drilled opening passes its own mesh tolerances. Both stale
`cube:top` cases and the third cylindrical cut of a bicubic roof
remain refused. The third cut is the [next modeling gate](../kernel-targets.md#three-separate-circular-openings).

## CPU cost

The [profiler](../../scripts/profile_shell_faces.py) measures the same
rotated left opening as the previous study. Six fresh processes ran in
order A B B A A B. Each process ran 11 rounds per selector with one
first and five warm calls per operation per round. Entries give the
median of the three process medians and their range in microseconds.
Velocity varies thickness. Reverse covers four dimensions with both
position and normal weights. Both exclude preparation of a new capture.
Raw measurements include the first calls and process peak RSS including
imports. See [A1](shell-planes/before1.json), [A2](shell-planes/before2.json),
[A3](shell-planes/before3.json), [B1](shell-planes/after1.json),
[B2](shell-planes/after2.json) and [B3](shell-planes/after3.json).

| Selector | Operation | Before, µs | After, µs | Before / after |
| --- | --- | ---: | ---: | ---: |
| name | build_step | 246.9 (240.2–254.2) | 248.7 (242.6–253.7) | 0.99× |
| name | capture | 153.7 (152.4–158.4) | 151.5 (150.3–152.7) | 1.01× |
| name | replay | 102.1 (100.8–103.8) | 102.3 (101.6–105.0) | 1.00× |
| name | normals | 103.1 (102.5–104.6) | 103.9 (102.9–106.9) | 0.99× |
| name | velocity | 281.1 (279.6–282.5) | 28.1 (27.2–28.7) | 10.02× |
| name | reverse | 632.9 (603.2–672.1) | 120.6 (111.6–129.3) | 5.25× |
| point | build_step | 248.0 (247.3–265.3) | 253.7 (248.4–254.6) | 0.98× |
| point | capture | 157.4 (155.8–158.7) | 155.3 (154.6–160.3) | 1.01× |
| point | replay | 106.6 (104.7–107.8) | 107.2 (107.1–107.8) | 0.99× |
| point | normals | 107.9 (107.2–108.1) | 109.6 (108.5–109.9) | 0.98× |
| point | velocity | 270.4 (263.4–282.8) | 28.1 (27.7–28.9) | 9.62× |
| point | reverse | 655.6 (614.2–740.9) | 113.8 (108.5–128.5) | 5.76× |
| normal | build_step | 247.1 (240.0–250.5) | 246.8 (244.4–248.3) | 1.00× |
| normal | capture | 157.3 (152.4–161.7) | 153.9 (150.1–160.7) | 1.02× |
| normal | replay | 103.0 (99.7–104.9) | 103.2 (100.5–103.6) | 1.00× |
| normal | normals | 103.8 (102.4–104.5) | 104.1 (102.9–105.1) | 1.00× |
| normal | velocity | 267.0 (260.7–269.2) | 27.7 (27.5–27.8) | 9.64× |
| normal | reverse | 642.9 (627.1–663.3) | 110.6 (109.2–126.8) | 5.81× |

Before process peak RSS ranged from 663.1 to 664.1 MiB.
After process peak RSS ranged from 662.9 to 664.8 MiB.

Median reverse time fell by a factor of 5.25–5.81 across the three
selectors. Thickness velocities were 9.62–10.02 times faster. Capture
medians decreased by 1–3% and the ranges overlap. The derivative
measurements exclude capture and apply to this four-parameter workload.
They establish no general speed ratio for complex solids.

## Reproduce

Linux x86-64, AMD EPYC 9V74, four virtual CPUs, Rust 1.100.1,
Python 3.12.14, PyTorch 2.16 CPU, CadQuery 2.8.0 and cadquery-ocp
7.9.3.1.1. The [suite record](shell-planes/suites.json) gives both
binary hashes and the extension path. JSON revision fields identify
the candidate script checkout. Before files loaded the saved baseline
package. Binary hashes may differ across build locations.

Rust passed 1,152 tests with four ignored (two diagnostics, void
fixtures and a long optimization). Python passed 202 tests with
five skips requiring CUDA and nvdiffrast. GPU behavior and external
kernel performance remain unverified.

```bash
source /workspace/activate.sh
cd /workspace/differentiable-cad-kernel
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=$PWD
tmp=$(mktemp -d)
d=$tmp/results
mkdir -p "$d" "$tmp/oldpkg"
git worktree add --detach "$tmp/base" 923bc532
git worktree add --detach "$tmp/candidate" 6813f061
(cd "$tmp/base" && maturin develop --release --locked --uv)
cp -a "$tmp/base/python/dcad" "$tmp/oldpkg/"
cd "$tmp/candidate"
maturin develop --release --locked --uv
python -c 'import dcad._dcad; print(dcad._dcad.__file__)'
sha256sum python/dcad/*.so "$tmp"/oldpkg/dcad/*.so
PYTHONPATH="$tmp/oldpkg" python scripts/run_shell_planes.py "$d/before"
python scripts/run_shell_planes.py "$d/after"
python "$root/scripts/check_shell_planes.py" "$d"
python scripts/probe_kernel_features.py "$d/features.json"
python scripts/probe_kernel_features.py "$d/selectors.json" --selectors
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for j in before1 after1 after2 before2 before3 after3; do
    case "$j" in
        before*) PYTHONPATH="$tmp/oldpkg" python scripts/profile_shell_faces.py "$d/$j.json" --rounds 11 ;;
        *) python scripts/profile_shell_faces.py "$d/$j.json" --rounds 11 ;;
    esac
done
```

Run without shell exit-on-error. Both sweeps exit 1 because they
include the independent full-probe control. The checker requires
complete retained passes and identical control outcomes. Both feature
screens exit 1 for the documented refusals. The sweep JSON files
are stored with one case per line. Only whitespace changed after
measurement.
