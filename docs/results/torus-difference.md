# Subtracting an axial box from a ring torus

**The supported subtraction cases improved from 0/20 to 20/20. All 24
reserved shapes passed with the cutter above and below.** The two orientations
give 48 evaluations. Each includes a fresh and frozen gradient check, STEP
reimport and an independent Open CASCADE construction. Further testing near
tangency exposed errors in both subtraction and intersection. The indexed
mesh resolved twelve additional stress cases and explicitly refuses eight
more when the required accuracy exceeds the sampling budget.

## Scope and method

[Round 2](axial-torus.md) defines the one-plane domain. The other five
box half-spaces must contain the complete torus. Only then does
[complementing the active half-space](../../crates/solidgrad-booleans/src/torus_clip.rs)
suffice for subtraction. This preserves the original ring surface, reverses
the cap normal and one tangent, and leaves the tool origin unchanged. The
[derivative mapping](../../crates/solidgrad-core/src/seed.rs) undoes that frame
change for the source lookup. The test
`axial_torus_subtraction_tracks_the_tool_without_local_probes` verified four
analytical propagations and zero local probes at four tool positions. A
relative tilt would need a different intersection curve. Both operations
reject that derivative. Box minus torus, union, two cutting planes and
oblique cuts remain outside this builder.

In the tool's outward direction the face is at height h. Subtraction retains
the part beyond h. With d = √(r²−h²), its volume is
2πR [r² acos(h/r) − hd]. The height derivative is −4πRd. The independent
bounding coordinate in a direction with component q along the **result**
cap normal is Rρ + r when rq ≤ −h, and Rρ − hq + dρ otherwise, where
ρ = √(1−q²). Rotating the meridian centroid gives the center of mass.

The [evaluation](../../scripts/validate_torus_difference.py) was frozen at
`2e93e857`. It offsets the tool laterally. Python 3.12 seed 608721 draws
r in [0.4, 9] mm, R/r in [1.2, 7], h/r in [−0.86, 0.86] and two rotations
in [−85°, 85°] around X then Y. We reserved these cases through development.
Data below use native revision `8bdcfd5f`. The [baseline](torus-difference/before.json)
at `73112fc6` rejected all 20 cases with an uncertified intersection error.

| Evaluation | dcad | Independent CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1 |
| --- | ---: | ---: |
| [Development](torus-difference/dev.json) | 20/20 | 20/20 |
| [Held out](torus-difference/held.json) | 48/48 | 48/48 |

Both solid checks require one valid solid, two correct circular rims,
relative volume and radii errors below 1e-6, cap normal error below 1e-6,
and bounds and center errors below 1e-5 r/2 mm with r in mm. Volume
integration uses tolerance 1e-9. The native path additionally checks the
connected mesh, directed edge pairing, volume within 1%, and partition
of the original volume with the complementary intersection to 1e-6.

| Held-out absolute discrepancy | Median | p95 | Maximum |
| --- | ---: | ---: | ---: |
| STEP volume, relative | 1.72e-15 | 5.62e-15 | 6.66e-15 |
| Partition volume, relative | 6.66e-16 | 2.64e-15 | 3.55e-15 |
| STEP center, mm | 6.56e-15 | 2.59e-14 | 9.67e-14 |
| STEP bounds, mm | 1.01e-7 | 1.06e-7 | 1.07e-7 |
| Cap unit normal | 1.24e-16 | 2.42e-16 | 2.72e-16 |
| Mesh volume, relative | 0.00204 | 0.00240 | 0.00254 |
| dV/dh vs continuous, 32 columns, relative | 0.00923 | 0.0198 | 0.0301 |
| dV/dh vs continuous, 64 columns, relative | 0.00231 | 0.00497 | 0.00757 |
| Forward velocity vs fresh difference | 1.51e-9 | 4.04e-9 | 8.10e-9 |
| Reverse projection vs fresh difference | 2.56e-11 | 9.10e-11 | 1.68e-10 |

The final two rows take the maximum across five parameters and both steps
(1e-5 and 5e-6 mm or degrees) per case. Reverse weights combine positions
and split normals. Frozen and fresh differences agreed exactly in this
test. They use the same material chart. Independent analytical polygonal
volume gradients agreed within 5.8e-10 on the reserved shapes, including
both resolutions. The gradient and convergence gates remain those of round 2.

## Near tangency

A [separate stress suite](../../scripts/stress_axial_limits.py) uses R = 5,
r = 2 mm and 64 azimuth columns. It crosses both operations and both arc
choices with ten radial clearances, 1 down to 1e-8 mm by decades plus
zero. Require less than 1% relative error in mesh volume and its height
derivative. No refusal earns construction credit.

| Revision | Passed | Inaccurate | Refused |
| --- | ---: | ---: | ---: |
| [Initial subtraction](torus-difference/stress-before.json) at `8bb9622d` | 12 | 20 | 8 |
| [Indexed mesh](torus-difference/stress-after.json) at `8bdcfd5f` | 24 | 0 | 16 |

The 0.001 mm weld threshold merged distinct meridian rows in thin remnants.
At 1e-7 mm the mesh lost virtually all of the retained volume. The
[indexed grid](../../crates/solidgrad-tessellate/src/axial_grid.rs) now
shares vertices at the two rims by construction, closes the meridian with
the annulus and splits the cap normal from the wall normal in the frozen plan.

For almost complete tori a different error reversed the volume gradient.
Let α be half the retained angle and M the number of meridian intervals.
Differentiating the polygonal segment area gives a derivative ratio
1 − [sin(α/M)/sin α]² relative to the exact circular segment. At fixed M
this becomes negative as α approaches π. Increasing M by powers of two
keeps the discrepancy bounded. At 64 azimuth columns we require
α / (M sin α) ≤ 5.6/64. Including the azimuthal factor
sin(2π/64)/(2π/64) keeps the combined discrepancy under 1%.

Both operations passed down to 1e-7 mm on the short arc and 0.001 mm on
the long arc. The maximum accepted derivative error was 0.659%. At smaller
long-arc gaps down to 1e-7 mm, the required resolution exceeds 2,048
intervals. Differentiable capture explicitly rejects these eight cases.
The eight cases at 1e-8 mm or contact already fail the transverse-plane
guard. STEP construction and display meshes have different precision
constraints. These float64 tests do not establish accuracy of float32
coordinates in very thin regions. A change of refinement level requires
a fresh frozen plan even when the B-rep signature stays unchanged.

### Derivative probe sensitivity

The [seven-step sweep](torus-difference/sweep.json) supplements the fixed
stress test. It varies the gap, applies a common pose and checks both tool
orientations. Only **2/6** passed the 1e-6 discrepancy gate at every step.
At 0.01 mm the largest velocity discrepancy fell from 1.18e-6 or less at
a 1e-5 step to below 3e-7 after one halving. At 0.001 mm the maximum fell
from 3.71e-4 or less to below 4.7e-7 at 3.125e-7. All six passed at the two
smallest steps. The calculation approaches a square-root singularity.

The [analytical check](../../scripts/check_refined_torus.py) constructs the
meridian grid in NumPy, differentiates the angle with respect to both tube
radius and tool height, and applies rotation matrices and their derivatives.
All five velocity arrays agreed within 3.3e-11 in every case. This and
approximately quadratic convergence at the coarser steps point to truncation
error in the difference oracle. The four coarse failures remain recorded.

## CPU cost and regressions

Linux x86-64 on a shared AMD EPYC 9V74 with four CPU equivalents, Rust
1.100.1 release, Python 3.12.14, PyTorch 2.16.0 CPU. The forward report
includes a warmup and five measurements per input. The median development
case took 0.037 ms for the baseline refusal and 0.739 ms for a successful
mesh. Whole-process peak RSS including CAD imports rose from 678,732 to
703,236 KiB. Reserved forward calls took 0.838 ms median and 0.987 ms p95.
These runs overlapped other work and cannot establish throughput parity.

On the [unchanged tilted intersection](torus-difference/cost.json), a
64-column capture still has 4,160 vertices. Bypassing spatial hashing,
inverse UV projection and cross-face welding reduced warm median build
and capture time from [6.10 ms](axial-torus/cost.json) to 0.575 ms.
Reverse evaluation measured 6.45 ms compared with 6.04 ms previously.
Sampling order changed. Random weights exercise the same array sizes but
can correspond to different corners. These timings apply to this CPU and
this single program.

[Near-contact cost](torus-difference/contact-cost.json) uses the same
intersection pose at 64 columns. The table gives warm medians in ms.

| Gap in mm | Vertices | Build and capture | Position replay | Normal replay | Reverse |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4,160 | 0.623 | 0.252 | 0.661 | 7.47 |
| 0.1 | 8,256 | 1.75 | 0.478 | 1.23 | 14.3 |
| 0.01 | 32,832 | 8.45 | 2.23 | 5.77 | 51.2 |
| 0.001 | 131,136 | 28.0 | 9.64 | 23.1 | 202 |

Process peak RSS reached 727,952 KiB. A [repeat](torus-difference/contact-repeat.json)
at 0.001 mm gave 31.0 ms capture and 233 ms reverse. The isolated jump in
build and STEP time at 0.01 mm from 0.054 to 0.479 ms did not reproduce
(0.059 ms on repeat). STEP does not use these mesh rows.

[Regression evidence](torus-difference/regressions.json) records 1,123 Rust
passes with four ignored and 72 Python passes with five CUDA skips. The first
Python run during compilation missed a 10 ms timing assertion on a rotated
linear pattern at 19.28 ms. Repeating lines 810–827 of
`tests/test_gradcheck.py` 21 times gave a maximum of 2.37 ms or less under
load and 0.51 ms or less in isolation. The unchanged suite passed in
isolation. The exact source of the outlier is uncertain.

The prior [54-case safety screen](torus-difference/recheck-planes.json)
and [20 edits](torus-difference/recheck-edits.json) passed. Both the
[20 original](torus-difference/recheck-dev-intersection.json) and
[48 reserved](torus-difference/recheck-held-intersection.json) intersections
passed again, including [development](torus-difference/recheck-dev-grad.json)
and [reserved](torus-difference/recheck-held-grad.json) derivatives.
All 30 revolution cases and 42 derivative rows reproduced the existing
[results](revolved-c3ef2c0d.json) with only the extension hash changed.
GPU rendering, inverse recovery, simulation loading and other kernel
comparisons remain unverified.

## Reproduce

Use the [CPU setup](../../README.md#cpu-quick-start). Native revision
`8bdcfd5f` produced the subtraction data and regressions. Validation revision
`9273dff5` adds the seven-step sweep and supports unequal grid dimensions
in the volume derivative reference. For the baseline run the generator from
`2e93e857` on `73112fc6`. For the stress baseline use the script from
`4cdab489` on `8bb9622d`. Both baseline commands exit 1 after saving
the expected failures. Run timing-sensitive tests separately from compilation.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/difference-review
mkdir -p "$out"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/validate_revolved_solids.py "$out/revolved.json"
python scripts/validate_torus_difference.py "$out/dev.json"
python scripts/validate_torus_difference.py "$out/held.json" --held-out
python scripts/stress_axial_limits.py "$out/stress.json"
python scripts/validate_torus_planes.py "$out/planes.json"
python scripts/check_axial_edits.py "$out/edits.json"
python scripts/validate_axial_torus.py "$out/intersection.json"
python scripts/validate_axial_torus.py "$out/old-held.json" --held-out
python scripts/validate_axial_gradients.py "$out/grad.json"
python scripts/validate_axial_gradients.py "$out/old-grad.json" --held-out
python scripts/profile_axial_torus.py "$out/cost.json"
python scripts/profile_axial_torus.py "$out/contact.json" --near-contact
# Exits 1 for the four documented coarse-step failures.
python scripts/check_refined_torus.py "$out/sweep.json"
```
