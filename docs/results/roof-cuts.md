# Differentiating through cuts in a bicubic roof

The [protocol](../kernel-targets.md#through-cut-motion-protocol) and
[generator](../../scripts/validate_roof_cuts.py) were frozen in
`56309cc4`. The [motion fix](../../crates/solidgrad-core/src/seed/roof.rs)
in `6275a6d6` passed all four development cuts, all 16 reserved cuts
and all 12 clearance checks. This covers one aligned rectangular or
circular opening in polynomial graph stock. The measured rectangles
are squares. The study does not establish arbitrary spline Booleans,
multiple holes, off-axis cuts, second derivatives or general parity.

## Using a through cut

```python
import torch
import dcad as dc

m = dc.Model()
r = m.param("radius", 2.)
d = m.param("lift", 1.)
stock = m.bicubic_block(12, 10, 8, [d, -0.5, 1.8, -1.2])
tool = m.cylinder(r, 30).translate(6, 5, -5)
p = m.compile(stock.difference(tool))
t = p.initial_theta(dtype=torch.float64, requires_grad=True)
v, f, n, attr, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype)
a, b, c = v[f.long()].unbind(1)
volume = (a * torch.cross(b, c, dim=1)).sum() / 6
grad, = torch.autograd.grad(volume, t)
print(volume.item(), grad.tolist())
```

For a square opening use `m.cube(2*r, 2*r, 30).translate(6-r, 5-r, -5)`.
Keep the tool strictly inside the horizontal footprint and past the base
and the entire control hull. Allow more than 1e-5 mm of clearance.
A positive probe margin alone does not ensure stable grid correspondence.
Rebuild after large edits and reject correspondence failures during fitting.

## Three failures and their remedies

* The [original clearance sweep](bicubic-block/clearance.json) put the
  cutter top at 10.00002 mm and the highest poles at 10 mm. All six
  transfers succeeded. The generic Boolean derivative probed beyond the
  guard at 1e-4, failing four of twelve backward calls. For a recognized
  [through cut](../../crates/solidgrad-booleans/src/roof.rs), the new
  path verifies the copied spline and five planes, maps each new wall to
  a unique tool support and transports its velocity to the new origin.
  Unrecognized or ambiguous layouts retain the checked general path.
* On square openings, the locations of the trim samples move in the
  roof's parameter domain. Treating their surface coordinates as fixed
  lost the position contribution to the normal derivative. The
  [frozen plan](../../crates/solidgrad-tessellate/src/frozen.rs)
  leaves those coordinates free at topological vertices on holed faces.
  The interior grid retains fixed material coordinates.
* The [circular construction](../../crates/solidgrad-booleans/src/roof/bore.rs)
  chooses rim angles in the stock frame. Removing all axial spin lost
  their motion under a common rotation. The angular rate now comes from
  three corner poles. Independent cutter spin leaves the samples alone.
  A derivative that tilts the tool relative to the stock or rotates the
  square out of alignment raises a differentiation error.

The [native test](../../crates/solidgrad-core/src/seed/roof.rs) counts three
Boolean provenance steps per call and no local or full probe fallback,
at both resolutions and all three step sizes. The
[public tests](../../tests/test_bicubic_cuts.py) also cover common
rotation before subtraction, axial spin, sliding normals and explicit
failure for a tool ending inside the stock.

## Independent verification

[Before](roof-cuts/before.json), all four development shapes passed
the mesh volume and STEP checks. All four failed a motion check.
[After](roof-cuts/dev.json), maximum absolute errors over the same
four shapes and both step sizes were as follows.

| Quantity | Before | After |
| --- | ---: | ---: |
| Vertex velocity against fresh builds | 0.03491 | 1.11e-9 |
| Frozen versus fresh split normal rate | 0.08580 | 2.06e-10 |
| Reverse position projection against fresh builds | 7.17e-4 | 1.88e-11 |
| Reverse normal projection against fresh builds | 7.38e-4 | 2.79e-12 |
| Absolute volume derivative under rotation at 48 segments, mm³/degree | 0.00538 | 1.22e-14 |

The [clearance rerun](roof-cuts/clearance.json) gives identical gradients
for steps 1e-4, 1e-6 and 1e-8 with each tool and grid. The largest relative
error among the height, tied lift and half-width or radius derivatives
was 0.380% at 24 segments and 0.0953% at 48. The [six controls](roof-cuts/controls.json)
with tied lifts 0, 2 and −4 mm passed at both resolutions.

The [reserved evaluation](roof-cuts/reserved.json) uses seed 829347 and
pairs eight independent stock shapes with the two tools. All 32 meshes
were closed with one directed edge per orientation and positive dot
products at every split corner. All 32 STEP imports into OCCT gave one
valid solid, including edits raising the second offset by 0.4 mm, moving
the center by −0.2 mm along X and growing the opening by 0.2 mm.
The table uses the median and worst case per shape, combining the two
STEP transfers as 32 observations for the last two rows.

| Reserved error | Median | Maximum |
| --- | ---: | ---: |
| Mesh volume, relative, 24 segments | 1.99e-5 | 1.34e-4 |
| Mesh volume, relative, 48 segments | 4.53e-6 | 3.42e-5 |
| Largest scaled shape derivative error, 24 segments | 0.00261 | 0.00329 |
| Largest scaled shape derivative error, 48 segments | 0.000661 | 0.000833 |
| Absolute pose derivative at 48 segments | 9.06e-15 | 2.26e-14 |
| Vertex velocity against fresh builds | 8.38e-10 | 1.33e-9 |
| Frozen versus fresh position rate | 4.44e-10 | 1.24e-9 |
| Frozen versus fresh normal rate | 5.83e-11 | 2.67e-10 |
| Reverse position projection against fresh builds | 1.02e-11 | 1.34e-11 |
| Reverse normal projection against fresh builds | 1.50e-12 | 3.10e-12 |
| STEP volume, relative | 4.44e-16 | 3.78e-15 |
| STEP centroid distance, mm | 2.24e-14 | 3.93e-12 |

The reference integrates the height, first moments and half the squared
height over the stock minus the opening. Eight Gauss nodes per coordinate
cover the polynomial degree. For disks, 32 equally spaced angles integrate
frequencies through 12 and the squared height times the Jacobian has radial
degree at most 13. Complex steps of 1e-20 give eight dimension derivatives.
The two rotations leave volume invariant. Scale height and radius errors by
their exact magnitudes, offset errors by 7.5 mm² and center errors by 2rH.
The 24-segment motion checks require stable face indices and signature,
compare ten directions at steps 1e-5 and 5e-6, and use separate reproducible
position and normal projections. The fresh and frozen reverse comparisons
both stayed below 1.4e-11 on reserved cases.

## Wider shape range

A separate [exploratory sweep](roof-cuts/boundary.json) cuts the
16 earlier block regression shapes with centered tools of radius or
half-width 0.18 times the shorter side. Both tools gave disagreements
between triangle orientation and corner normals on stock IDs 8, 9, 11,
12 and 14. All occurred on the **outer** roof boundary. The totals
were 34 at 24 segments, 60 at 48 and 111 at 96. The worst cosine
remained near −0.78. Increasing resolution alone did not fix the error.
The uncut versions pass at all three resolutions. Check the outer fan
in both opening tessellators and the shared side samples next.

## Cost of the motion repair

The [profile](../../scripts/profile_bicubic_block.py) uses the offset
development cut with ten inputs, first call and five warm repetitions.
The table lists the median of three warm process medians in ms.
Each velocity and combined reverse pass uses a new capture prepared
outside the timer. Replay edits one offset by 1e-5 mm. STEP includes
construction and in-memory serialization. Peak process RSS was
691,416 KiB before and 689,808 KiB after, including Python libraries.

| Tool, segments | Revision | STEP | Capture | Positions | Normals | One velocity | Reverse |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Square, 24 | 56309cc4 | 0.560 | 2.67 | 0.450 | 1.07 | 3.25 | 9.97 |
| Square, 24 | 6275a6d6 | 0.600 | 5.15 | 0.479 | 3.47 | 2.83 | 155.76 |
| Square, 48 | 56309cc4 | 0.575 | 7.56 | 0.935 | 2.99 | 3.63 | 13.21 |
| Square, 48 | 6275a6d6 | 0.678 | 10.37 | 0.969 | 5.50 | 3.29 | 159.97 |
| Circle, 24 | 56309cc4 | 2.883 | 33.86 | 3.68 | 26.08 | 9.73 | 1241.39 |
| Circle, 24 | 6275a6d6 | 2.882 | 37.39 | 3.51 | 25.70 | 8.90 | 1283.30 |
| Circle, 48 | 56309cc4 | 2.850 | 92.34 | 7.37 | 76.17 | 16.88 | 3962.68 |
| Circle, 48 | 6275a6d6 | 3.160 | 91.00 | 7.40 | 78.84 | 15.77 | 3915.38 |

Raw measurements are available for the original runs
[1](roof-cuts/before-1.json), [2](roof-cuts/before-2.json),
[3](roof-cuts/before-3.json) and corrected runs
[1](roof-cuts/after-1.json), [2](roof-cuts/after-2.json),
[3](roof-cuts/after-3.json). Square reverse times at 24 segments went
from 9.75–10.22 to 153.16–161.42 ms. At 48, circle reverse times
were 3902–4104 and 3890–3994 ms. Inspection of
[normal evaluation at the tested revision](https://github.com/lassiiter/differentiable-cad-kernel/blob/6275a6d6/crates/vcad-kernel-diff/src/normals.rs)
shows that each sliding sample repeats the spline projection for
each control coordinate in reverse. The square previously skipped
this work with incorrect fixed coordinates. Capture and replay also
solve for the surface coordinates. The next performance gate measures
a direct transpose of that projection. STEP medians at 48 segments rose
18% for squares and 11% for circles, although the STEP path is unchanged
and has no resolution argument. The 24-segment repetitions of the same
build changed by 7% and less than 1%. Circular capture at 24 rose 10.4%.
Retain these observations pending repeat measurement.

Rust passed 1,140 tests with four ignored. Python passed 137 with five
CUDA and nvdiffrast skips.

## Reproduce

The motion study used Linux x86-64 on AMD EPYC 9V74, four virtual CPUs,
Python 3.12.14, CPU PyTorch 2.16.0, CadQuery 2.8.0, cadquery-ocp
7.9.3.1.1 and Rust 1.100.1 release. Each report identifies the
checkout and SHA-256 of the loaded `python/dcad/_dcad.abi3.so`.
The baseline at `56309cc4` used the unchanged `9dc19818` binary
(`82fe9495b291` prefix). The corrected binary starts with `f20f98d4194b`.
Use the scripts from this report for the exploratory `--cuts` boundary
option. Run from the repository root with the validation dependencies.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
d=target/roof-review
mkdir -p "$d"
python scripts/validate_roof_cuts.py "$d/dev.json"
python scripts/validate_roof_cuts.py "$d/reserved.json" --reserved
python scripts/probe_bicubic_cuts.py "$d/controls.json"
python scripts/probe_bicubic_cuts.py "$d/clearance.json" --clearance
python scripts/probe_bicubic_boundary.py "$d/boundary.json" --cuts
for i in 1 2 3
do
    python scripts/profile_bicubic_block.py "$d/cost-$i.json" --cuts
done
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
bash scripts/recheck_kernel.sh "$d/recheck"
b="$d/recheck/block"
mkdir -p "$b"
python scripts/validate_bicubic_block.py "$b/grid-dev.json"
python scripts/validate_bicubic_block.py "$b/grid-regression.json" --reserved
python scripts/validate_bicubic_block.py "$b/confirmation.json" --confirmation
python scripts/probe_bicubic_boundary.py "$b/boundary-after.json"
python scripts/verify_kernel_rechecks.py docs/results/roof-cuts/regressions.json --compare "$d/recheck"
```

For the original failure, run only the development validation and cost
commands at `56309cc4` in a separate directory. The validator returns
a nonzero exit code after recording all four failures. The
[regression manifest](roof-cuts/regressions.json) reconstructs the full
35 reruns from the earlier reports, replacing revision metadata, extension
hashes, memory and timings. All evaluated fields match. The verifier also
works without `--compare` to check the stored hashes alone.
