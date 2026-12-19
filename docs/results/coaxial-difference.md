# Boring a ring torus with a coaxial cylinder

dcad went from **0/20 to 20/20** on the development cases. All **48/48**
reserved evaluations passed, representing 24 new shapes with two tool
directions each. [Baseline](coaxial-difference/before.json) failures were
explicit refusals. Open CASCADE constructed all 68 directly. A separate
inverse test recovered 12/12 hidden radii from exact volume using two
mesh resolutions. One resolution recovered 0/12 within tolerance.

## Supported domain

The cylinder and torus must be intact, coaxial and span two proper
circles of intersection. Both ends must clear the entire ring. The
[intersection domain and tolerances](coaxial-torus.md#supported-geometry)
also apply here. The operation is torus minus cylinder. The builder
excludes cylinder minus torus, union, offset axes, oblique tools and
cuts that involve an end face. General curved intersections remain open.

[Tool recognition](../../crates/vcad-kernel-booleans/src/torus_clip.rs)
checks both ends before taking the complement. The
[band construction](../../crates/vcad-kernel-primitives/src/torus_band.rs)
keeps the original cylinder frame, reverses its face and traces the outer
meridian from the lower rim to the upper rim. This exchanges the heights
of the two seam endpoints. Rim circles change direction accordingly.
The indexed grid follows increasing tube angle, while the per-face
display mesh and differentiable split normals face into the bore.

For major radius R, tube radius r, cutter radius C, u = C − R and
d = √((r−u)(r+u)), integrate the first moment of the outer circular
segment about the axis. This avoids subtracting nearly equal volumes
as the remainder shrinks.

- V = 2π[R(r² acos(u/r) − ud) + 2d³/3].
- dV/dC = −4πCd.
- The retained tube angle is centered on zero with half-width acos(u/r).
  Its signed chord height in the [derivative frame](../../crates/vcad-kernel-diff/src/band.rs)
  is R − C. Both the velocity and the reverse product use this sign.

## Independent evaluation

[Cases and criteria](../../scripts/validate_coaxial_torus.py) were frozen
in `941c0708` before implementing `61fe86e8`. Reports use `e456b65c`,
which adds a separate recovery test. The [development set](coaxial-difference/dev.json)
uses R = 5, r = 2 and C = 3.23, 5 or 6.5 mm at three scales plus a
tilted case. The [reserved set](coaxial-difference/held.json) uses
Python seed 758091 with r in [0.5, 8] mm, R/r in [1.4, 6], u/r in
[−0.8, 0.9], two common rotations in [−80°, 80°], axial travel within
0.8r and spin within 150°. Tool height is 6r. The JSON field `reverse`
flips the cylinder axis by 180° while keeping the operands in order.

Apply the [previous geometry and derivative gates](coaxial-torus.md#independent-evaluation)
to the outer segment. Reimport each native STEP and also construct the
Boolean directly via CadQuery. Check a point and inward normal at the
center of each cylindrical face's UV bounds to 1e-6 vector error.
Independently reimport the native intersection with the same tool volume
and require the two volumes to sum to 2π²Rr² within 1e-6 relative error.
Both references use volume integration tolerance 1e-9.

| Reserved absolute errors | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| Native STEP volume, relative | 5.10e-13 | 2.79e-12 | 4.43e-12 |
| Direct OCCT volume, relative | 6.66e-16 | 7.99e-15 | 1.69e-14 |
| Partition, relative | 4.44e-16 | 1.11e-15 | 1.11e-15 |
| Native STEP bounds, mm | 1.00e-7 | 1.00e-7 | 1.03e-7 |
| Native STEP center, mm | 1.05e-14 | 1.20e-13 | 2.04e-13 |
| Cylinder area, relative | 2.22e-16 | 6.27e-16 | 1.78e-15 |
| Cylinder normal | 2.04e-16 | 3.68e-16 | 5.51e-16 |
| Mesh volume, relative | 0.00204 | 0.00230 | 0.00245 |
| dV/dC at 32 columns, relative | 0.00925 | 0.0160 | 0.0228 |
| dV/dC at 64 columns, relative | 0.00232 | 0.00401 | 0.00572 |
| Forward velocity vs fresh differences | 9.78e-10 | 1.98e-9 | 2.14e-9 |
| Reverse projection vs fresh differences | 1.06e-11 | 4.47e-11 | 6.19e-11 |

The final two rows take maxima per evaluation over seven parameters
and steps of 1e-5 and 5e-6 mm or degrees. Fresh and frozen position and
normal differences agreed exactly on these inputs. The maximum absolute
gradient discrepancy against the independent polygon moment was 2.17e-10.
Every 64-column derivative improved over 32 columns. The JSON field
`dh_rel` measures error against the continuous dV/dC.

[Radial stress](coaxial-difference/limits.json) used R = 5 and r = 2 mm,
both axis directions and ten gaps per contact limit. **24/40 passed,
16/40 were explicitly refused.** All accepted meshes met both 1% gates.
At the inner limit C = 3 + gap the smallest accepted gap was 0.001 mm,
requiring 2,048 rows. Maximum volume and derivative errors were 0.225%
and 0.495%. At the outer limit C = 7 − gap the smallest accepted gap
was 1e-7 mm and corresponding maxima across accepted cases were 0.193%
and 0.199%. Exact contact, axial misalignment and cap interactions need
separate treatment. These tests use CPU float64.

## Radius recovery

The [inverse test](../../scripts/recover_coaxial_radius.py) retains the
[calibrated setup](coaxial-torus.md#radius-recovery), with the Newton
bracket updated for a decreasing volume. It uses the same initial C = R,
16-evaluation cap, 1e-10 relative residual and 1e-4 r radius gate.
The single input is exact volume with all other dimensions and pose
known. Both methods converged on every input in at most seven evaluations.

| Radius error divided by r | Success | Median | p95 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| [Development](coaxial-difference/recovery.json), 64 columns | 0/5 | 0.00188 | 0.00880 | 0.00990 |
| Development, extrapolated | 5/5 | 5.59e-6 | 2.31e-5 | 2.52e-5 |
| [Reserved](coaxial-difference/recovery-held.json), 64 columns | 0/12 | 0.00266 | 0.00774 | 0.00893 |
| Reserved, extrapolated | 12/12 | 8.40e-6 | 2.41e-5 | 2.61e-5 |

Seed 819534 selects the reserved cases. Combining volumes as
(4 V64 − V32)/3 reduces discretization bias. All two-grid fits and
edits increasing C by 0.05r produced valid STEP geometry. The maximum
reserved edited volume error relative to the hidden edited target was
1.08e-5. That error includes the fitted radius discrepancy. The 1e-6
geometry gate compares each solid to its own requested dimensions.
Noise, unknown pose and multi-parameter recovery remain open.

## CPU cost and regressions

[Profile](coaxial-difference/profile.json) on AMD EPYC 9V74, in ms.
Each row uses one initial call followed by the median of five warm calls
on the tilted seven-parameter case. Peak process RSS was 679,372 KiB,
including libraries and runtime.

| Columns | Build and STEP | Build and capture | Position replay | Normal replay | C velocity | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.0455 | 0.0646 | 0.0341 | 0.0597 | 0.0346 | 0.419 |
| 32 | 0.0457 | 0.151 | 0.0731 | 0.177 | 0.120 | 1.54 |
| 64 | 0.0456 | 0.575 | 0.231 | 0.609 | 0.470 | 5.72 |
| 128 | 0.0490 | 2.28 | 0.883 | 2.34 | 1.86 | 23.3 |

On the unchanged intersection, comparing the median of three process
medians ([one](coaxial-difference/intersection-1.json),
[two](coaxial-difference/intersection-2.json),
[three](coaxial-difference/intersection-3.json)) with the
[prior single process](coaxial-torus/optimized-coaxial.json), the largest
increase was 7.54% for 128-column position replay. All 24 comparisons
were below the 10% investigation threshold. Vertex and corner counts
were unchanged. These local measurements cannot establish parity with
other kernels.

[Regression record](coaxial-difference/regressions.json) captures 1,126
passing Rust tests with four ignored and 110 passing Python tests with
five CUDA and nvdiffrast skips. The 15 previous benchmark reports matched
numerically, including the 30 revolution cases and 42 derivative rows.
Use the [prior reconstruction procedure](coaxial-torus.md#cpu-cost-and-regression-checks)
with each source path relative to this round's regression record.
All 15 reconstructed file hashes matched.

Tests cover edited STEP walls, inward split normals, spin, axial travel,
stale capture rejection, invalid relative motion and unsupported operations.
The six-parameter Rust test checks six analytical Boolean propagation
steps with zero local probes. The second-order test compares derivatives
of volume velocity at three settings with all three radii moving. GPU
reconstruction, simulation loading and general freeform trims remain open.

## Reproduce

Use the [CPU setup](../../README.md#cpu-quick-start). The recorded Linux
run used Python 3.12.14, PyTorch 2.16.0+cpu, CadQuery 2.8.0, cadquery-ocp
7.9.3.1.1 and Rust 1.100.1. For the original refusal, run the validator
from `941c0708` on the `edeac27d` checkout and extension. It saves the
baseline JSON and exits 1. For all subsequent measurements use `e456b65c`.
Run the [15 prior rechecks](coaxial-torus.md#reproduce) without the
subtraction switch. Separate compilation and the timing-sensitive tests.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/bore-review
mkdir -p "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/validate_coaxial_torus.py "$out/dev.json" --subtract
python scripts/validate_coaxial_torus.py "$out/held.json" --subtract --held-out
python scripts/stress_coaxial_limits.py "$out/limits.json" --subtract
python scripts/recover_coaxial_radius.py "$out/recovery.json" --subtract
python scripts/recover_coaxial_radius.py "$out/recovery-held.json" --subtract --reserved
for i in 1 2 3
do
    python scripts/profile_axial_torus.py "$out/intersection-$i.json" --coaxial
done
python scripts/profile_axial_torus.py "$out/profile.json" --coaxial-subtract
```
