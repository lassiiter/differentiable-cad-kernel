# A square and a circular through cut on a bicubic block

Kernel `8de486af` accepts a circular bore and a square cut in either
order, with native derivatives for both tools. Commit `1f4bfdcd`
aligns the two ordinary mesh outputs. Previously all four
published mixed pairs were refused. The [18-case probe](mixed-openings/paired.json)
now passes those four for original and edited STEP, orientation,
closure and both size gradients. The largest relative error among
their height and size gradients at 48 segments was 0.099% or less.
All other [previous results](paired-squares/paired.json) agree,
including the explicit refusals for two disks on a graph block.

## Using the feature

```python
import torch
import dcad as dc

m = dc.Model()
r = m.param("bore_radius", 1.5)
s = m.param("square_half_width", 1.25)
stock = m.bicubic_block(12, 10, 8, [2., 2., 2., 2.])
disk = m.cylinder(r, 30).translate(3, 5, -5)
square = m.cube(2*s, 2*s, 30).translate(9-s, 5-s, -5)
program = m.compile(stock.difference(disk).difference(square))
t = program.initial_theta(dtype=torch.float64, requires_grad=True)
v, f, _ = program(t, circle_segments=48, mesh_dtype=t.dtype)
a, b, c = v[f.long()].unbind(1)
volume = (a*torch.cross(b-a, c-a, dim=1)).sum()/6
volume.backward()
print(float(volume.detach()), t.grad)
```

Align both cutters with the stock. Their bodies must extend beyond the
bottom and above the entire control hull. Leave clearance from the
stock sides and a gap between the bounding rectangles along at least
one stock axis. Apply the common pose after cutting. Rebuild after
structural edits. If capture rejects a thin gap, try a finer mesh and
check its orientation. The exact STEP geometry may still be usable.

## Construction and failed trials

The [baseline](mixed-openings/before.json) refused 12/12 development
cases at the second Boolean. A bore leaves seven faces and a square
leaves ten. The previous recognizer required six faces for a new
bore and a rectangular footprint for an existing opening.

The [stock checks](../../crates/solidgrad-booleans/src/roof.rs)
now accept a marked single bore as well. The [bore check](../../crates/solidgrad-booleans/src/roof/bore.rs)
requires both 384-edge loops to border the same inward-facing
periodic wall. It checks the axis, station radii, base plane and
topology counts. The clearance proof uses the full cylinder radius
and the original rectangular wall planes. A gap above 1e-5 mm on
one axis certifies that no previously constructed wall or trim is
cut. This test can decline disjoint shapes at a diagonal.

The result appends the new walls and retains the first opening's
vertices, wall identities, spline traces and linear station constraints.
As in the [single-cut construction](roof-cuts.md), each circular
quarter arc is composed with the polynomial roof in rational Bernstein
form. The [surface derivative path](../../crates/solidgrad-core/src/seed/roof.rs)
copies prior rates and matches the new wall supports to the current
tool. It finds the cylinder through the rim's twin edges in either
order. The bore's angular stations move with the stock frame.

The [geometry and motion trial](mixed-openings/geometry.json) produced 24 valid STEP
imports. Generic meshing left all 24 meshes open at 24 and 48 segments.
Split-normal indices changed under local edits. At 48 segments the
largest scaled volume gradient error reached 70.8%.

The [shared grid](../../crates/solidgrad-tessellate/src/opening.rs)
reserves a rectangular window around each trim, retaining the common
outer band and, for close openings, the shared grid line from
[the square study](paired-squares.md#spacing-limits). For the ellipse
in roof coordinates, each side of its window connects to the matching
support point. The window corner lies outside the tangent lines of
the intervening quadrant and connects to all of its chords. This
keeps the station assignments fixed as the diameter changes within a
grid regime. On the bottom plane, rotate the corner order until the
disk is on the left. Split the two facing quadrant fans between the
outer corners and the square. The planar mesher checks each signed
area before using this connectivity.

That [grid trial](mixed-openings/fan.json) closed all 24 meshes and
passed 8/12 development cases. The four flat cases failed on small
lift edits. When the top of the cylinder ceased to be planar, the
wall mesher dropped an interior row of 384 vertices. The
[cylinder strip](../../crates/solidgrad-tessellate/src/lib.rs)
now interpolates the requested height rows between corresponding
endpoints on multi-opening graph blocks, including on a nonplanar
upper rim. The [Rust regression](../../crates/solidgrad-core/src/program/bicubic.rs)
checks that the seam remains a twin pair on the same wall, the first
rim and stations survive the second cut and derivatives need no probes.
The [Python tests](../../tests/test_bicubic_cuts.py) cover both orders,
both separating axes, rotated volume gradients and contact during replay.

## Edits on a flat roof

In the [flat transition probe](mixed-openings/flat.json), change one
control height by ±1e-5 mm and replay in both directions. Both orders
of the mixed pair passed all 12 combinations of sign, order and one,
two or four wall rows. Fresh and frozen positions and split normals
agreed within 5.33e-15 in their respective units.

The older single-bore path passed 2/6 combinations. With two or four
rows the mesh changed from 2,500 or 3,268 vertices to 2,116. Its
topology signature stayed the same and replay remained closed.
The fresh mesh had different indices. Use one height segment for
that single-bore transition when direct index correspondence matters.
The general single-bore subdivision change remains open.

## Spacing and unsupported cases

The [44 spacing cases](mixed-openings/spacing.json) vary the position
and order of both cutters. All 16 blind, touching, overlapping and
submargin cases were refused for both export and capture. All 28
separated tools produced valid STEP solids. Of these, 24 passed the
mesh checks at both resolutions, including side gaps of 0.1, 0.6,
1.2 and 3.25 mm, vertical separation and diagonal separation. For
the four controls, both position and normal replay accepted a local
edit and refused a move into the other opening. At 0.00002 mm all
four captures explicitly rejected a loss of orientation at 24
segments. The spacing script stops at the first failed capture
within a case.

## Ordered evaluation

The [protocol](../kernel-targets.md#a-square-and-a-circular-opening)
and executable generator were frozen at `c0777d39`. Both positions
and both operation orders were tested on each stock. The
[development set](mixed-openings/dev.json) includes flat, raised and
rotated stocks. The [independent set](mixed-openings/reserved.json)
uses seed 709251, first evaluated after committing the candidate.
These published cases are now regression inputs.

Use the [same through-cut tolerances](../kernel-targets.md#through-cut-motion-protocol)
and the [same moment calculation](paired-squares.md#ordered-evaluation)
with polar quadrature for the disk. Eight Gauss points integrate the
radial polynomial and 32 angular samples integrate the trigonometric
terms of the first moments. For each order, increase the second
tool's radius or half-width by 0.2 mm and reimport the edited STEP
in OCCT. Require one valid solid, two inner wires on each cap,
relative volume error below 1e-6 and centroid error below 1e-5 mm.

Each cell gives the median, 95th percentile and maximum over orders.
The first three rows use 48 segments. The last row takes the maximum
across all 13 parameters, both step sizes (1e-5 and 5e-6) and the
position and split-normal checks at 24 segments. These include
forward and reverse derivatives, frozen evaluation and fresh builds.

| Metric | Development (12/12 passed) | Independent (64/64 passed) |
| --- | ---: | ---: |
| Relative mesh volume error | 1.38e-5 / 7.29e-5 / 7.29e-5 | 1.53e-5 / 3.65e-5 / 3.73e-5 |
| Scaled volume gradient error | 1.29e-3 / 1.49e-3 / 1.49e-3 | 1.23e-3 / 1.77e-3 / 1.81e-3 |
| Maximum absolute pose derivative | 8.38e-15 / 1.78e-14 / 1.78e-14 | 1.00e-14 / 2.32e-14 / 2.66e-14 |
| Motion error | 9.17e-10 / 9.17e-10 / 9.17e-10 | 8.09e-10 / 9.01e-10 / 9.03e-10 |

The largest absolute change in any component of the 48-segment
volume gradient after reversing cut order was below 2.85e-14.
All 152 STEP imports passed. The largest relative volume error was
below 1.58e-14 and the largest centroid error was below 1.71e-11 mm.

## Native meshes and derivative sources

The [initial native audit](mixed-openings/before-refinement.json)
at `8de486af` found different display buffers on every mixed pair.
The main assembler split large triangles inside the bottom plane.
The other entry point kept the initial triangulation. At
`1f4bfdcd`, [both paths](../../crates/solidgrad-tessellate/src/lib.rs)
apply the same interior refinement to the planar cap of a marked
multi-opening block. This additional change affects the ordinary
Rust mesh. Frozen capture keeps the original material stations.

The [repeat audit](mixed-openings/native.json) passed 12/12 development
and 64/64 independent orders at both resolutions. Both entry points
now have identical vertices and indices, with every directed edge
paired and positive projected roof areas. The smallest projected area
was about 4.99e-4 mm². The roof shared all 672 or 768 boundary vertices
with adjacent faces at 24 or 48 segments respectively. The rectangular
walls retained 188 linear station constraints. Each of 152 captures
reported 38 analytical steps and 19 Boolean provenance steps, zero
local probes and zero parameters using full numerical fallback.

On the 28 additional separated cases, 24 passed. At the 0.00002 mm
gap, both ordinary meshes were closed but triangles on the curved
web disagreed with the analytic corner normals. With the disk on the
left, four triangles disagreed at 24 segments and six at 48. With
the disk on the right, the counts were 50 and 51. Both orders
gave the same counts. The native differentiable capture refused
all eight unresolved meshes. Closure alone is insufficient near contact.

## Regression checks

The initial mixed candidate matched the [49 historical reports](mixed-openings/regressions.json)
and [three rotated mesh reports](mixed-openings/rotated.json), including
120 rotated single-cut cases. The [two-square reports](mixed-openings/squares.json)
matched for all 38 ordered evaluations, 11 adversarial cases, 36 gap
measurements and 45 native checks, including the previous thin-gap
limitations. These comparisons allow build metadata, memory and
timings to change.

The final cap refinement only changes the legacy Rust assembler.
The mixed native check was repeated on all 104 inputs and the square
native check on all 45. In the mixed audit only buffer agreement and
the resulting pass flags changed. The [rebuilt extension](mixed-openings/rebuild.json)
also reproduced the 12 development evaluations, 18 flat-transition
cases and 18 published controls. The independent motion and STEP
numbers above are from the initial mixed candidate.

An [earlier test run](mixed-openings/interrupted.json) lost a compiled
dependency before the `vcad-kernel` documentation test could run.
A concurrent build had changed the ordinary mesh code in the same
Cargo target directory. Keep the sources fixed throughout the suite.
The full rerun at `1f4bfdcd` passed 1,146 Rust tests with four
ignored, including a successful run of the interrupted documentation
test. The existing unreachable-pattern warning at
`crates/vcad-kernel-booleans/tests/seam_conformity.rs:73` remains.
Python passed 152 tests with five CUDA and nvdiffrast skips.

## Cost

The [profiler](../../scripts/profile_paired_squares.py) uses the rotated
development stock with the disk on the left. Run each order at 24 and
48 segments. Each process measures one initial call and five warm
calls per operation. The table gives the median of warm medians in
milliseconds over [run 1](mixed-openings/cost-1.json),
[run 2](mixed-openings/cost-2.json) and [run 3](mixed-openings/cost-3.json).
Build includes STEP serialization. Position and normal replay use a
1e-5 mm lift edit. The velocity column measures one lift direction
and reverse combines position and split-normal pullbacks. Both
derivative times exclude capture.

| First cut | Segments | Vertices | Split normals | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Disk | 24 | 2,001 | 3,081 | 3.67 | 13.23 | 2.61 | 8.02 | 8.38 | 29.73 |
| Square | 24 | 2,001 | 3,081 | 3.88 | 14.19 | 2.49 | 8.23 | 8.99 | 32.81 |
| Disk | 48 | 3,681 | 4,857 | 3.72 | 21.78 | 4.89 | 12.70 | 8.97 | 35.25 |
| Square | 48 | 3,681 | 4,857 | 3.50 | 21.11 | 4.48 | 11.57 | 9.03 | 34.01 |

At 48 segments the process medians across both orders ranged from
20.69 to 29.26 ms for capture and 32.97 to 38.90 ms for reverse.
At 24 segments the reverse medians ranged from 29.26 to 49.49 ms.
The variation between runs limits conclusions about which order
is faster. Maximum process RSS was 686,144 KiB including Python
and its libraries. The prior kernel refused the second mixed cut,
so there is no previous successful runtime for this workload.
External performance and GPU behavior remain unverified.

## Reproduce

Use Linux x86-64, Rust 1.100.1, Python 3.12.14, CPU PyTorch 2.16.0,
CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1. The host has four
AMD EPYC 9V74 vCPUs. The baseline extension SHA-256 begins
`fa3c9de5c83c` for the two-square kernel, `2d379044b818` for the mixed
candidate and `b1366feb5a45` after the display refinement.
The [mixed evaluation](../../scripts/validate_mixed_openings.py)
uses the same [checks and moments](../../scripts/validate_paired_squares.py)
as the previous round. Use the scripts from this checkpoint with
kernel `1f4bfdcd`. Set `BEFORE` to the absolute path of the diagnostic
built at `47222ad2` following the [previous instructions](rotated-mesh.md#reproduce).
Choose a fresh directory for the results. Run timing-sensitive
tests and profiles separately from the builds and other jobs.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
d=target/mixed-review
bash scripts/recheck_paired.sh "$d"
python scripts/verify_kernel_rechecks.py docs/results/mixed-openings/rebuild.json --compare "$d"
mkdir "$d/rotated"
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --previous "$BEFORE" --reserved
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
python scripts/verify_kernel_rechecks.py docs/results/mixed-openings/rotated.json --compare "$d/rotated"
bash scripts/recheck_openings.sh "$d/verified"
python scripts/verify_kernel_rechecks.py docs/results/mixed-openings/regressions.json --compare "$d/verified"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
for i in 1 2 3
do
    python scripts/profile_paired_squares.py --mixed "$d/cost-$i.json"
done
```

To reproduce the first native audit, build `inspect_square_pair` at
`8de486af` and rerun `python scripts/probe_paired_native.py "$d/before-refinement.json" --mixed`
with the original dev, reserved and spacing JSON files in the output
directory. The native verifier exits nonzero when the buffers disagree.

For the baseline, run `python scripts/validate_mixed_openings.py target/before.json`
on the unmodified protocol revision `c0777d39`. For each intermediate
trial, start from that revision in a separate scratch checkout,
apply the corresponding patch from [the trial archive](mixed-openings/trials.json),
rebuild and run the same command with a different output file. Each
trial records the base revision and the loaded extension's hash.
The baseline and intermediate trials exit nonzero after recording
the failed cases.
