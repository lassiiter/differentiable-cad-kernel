# A6 · Continuous centroidal inertia for slots

[SolidGrad d0023465](https://github.com/lassiiter/solidgrad/commit/d0023465b26113b20234d58051e4bfd34c025496)
adds a continuous observation for perpendicular line-and-arc prisms
and certified enclosed through-cuts in rectangular stock. The 208
symmetric slot programs all passed values, the full Jacobian and a
weighted reverse derivative on both grids with fresh and retained
captures. The extra tensor components raised the local measurement
rank from two to four. A rotation of 180° remains indistinguishable.

[Measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/62b8b4f4884d9150f7e4860b9d0d8be77a7a0568/results/architecture/a6-inertia-d0023465/summary.json)
· [Reproduction manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/62b8b4f4884d9150f7e4860b9d0d8be77a7a0568/results/architecture/a6-inertia-d0023465/manifest.json)
· [Permanent regressions](../../tests/geometry/test_plate_inertia.py)

## Usage

```python
import solidgrad as sg
import torch

m = sg.Model()
r = m.param("radius", 1.0)
a = m.param("span", 6.0) / 2
angle = m.param("angle", 25.0)
wire = m.sketch().move_to(-a, -r).line_to(a, -r)
wire.arc_to(a, r, center=(a, 0.)).line_to(-a, r)
wire.arc_to(-a, -r, center=(-a, 0.))
tool = wire.extrude(12.).rotate(0., 0., angle).translate(10., 7.5, -1.)
p = m.compile(m.cube(20., 15., 10.) - tool)
t = p.initial_theta(dtype=torch.float64)
cap = p.capture(t, circle_segments=48)
inertia = p.plate_inertia(t, circle_segments=48, pre_captured=cap)
gradient, = torch.autograd.grad(inertia[3], t)
```

The six entries are xx, yy, zz, xy, xz, yz about the solid centroid
in world axes. Off-diagonal terms are negative integrated coordinate
products. Multiply by uniform density in consistent units. At unit
density the entries have dimensions of length to the fifth power.
The [capture](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs) exposes
`plate_inertia_jacobian()` with one row per input. The Python function
supports first derivatives. The four `plate_moments` outputs and the
simulation mesh measurements retain their original definitions.

## Calculation

The [section integrator](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/trimmed.rs)
checks caps, oriented rails, edge joins and motion compatibility in a
moving midplane. An existing mesh closure guard still applies. Section
values use the actual lines and circular sweeps of the B-rep. For local
position q, the planar divergence of qᵢ qⱼ q is 4 qᵢ qⱼ. Divide the
corresponding boundary flux by four to recover the raw section product.
The [second moments](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed/plate/trimmed/inertia.rs)
integrate cubic products along a line and use endpoint identities for
the first three angular moments of a circular arc.

Center the section product near the part. Its first variation is the
boundary integral of the centered product times normal speed. The
derivative of the centroid multiplies a vanishing centered first
moment. Extruding the section adds the axial second moment A h³ / 12
for section area A and height h. Include changes in height and the
rotation of the section frame, then form the inertia tensor from
the resulting second moments. This avoids subtracting moments
measured about a distant world origin.

## Development checks

The [reference](https://github.com/lassiiter/solidgrad-benchmarks/blob/62b8b4f4884d9150f7e4860b9d0d8be77a7a0568/results/architecture/a6-inertia-d0023465/formula.py)
integrates a rectangle and two half disks and applies the parallel
axis theorem. All 208 archived values and PyTorch formula Jacobians
were reproduced exactly. Errors are maximum absolute component
differences divided componentwise by the larger of one and the
reference magnitude. The target is 10⁻⁸.

| Observation | Within target | Median error | Worst error |
| --- | ---: | ---: | ---: |
| Mesh tensor at 48 segments | 0/208 | 1.97 × 10⁻³ | 4.58 × 10⁻³ |
| Mesh tensor at 128 segments | 0/208 | 3.81 × 10⁻⁴ | 6.45 × 10⁻⁴ |
| Continuous tensor | 832/832 | 1.50 × 10⁻¹⁵ | 1.20 × 10⁻¹² |
| Continuous 6 × 4 Jacobian | 832/832 | 1.09 × 10⁻¹³ | 7.79 × 10⁻¹³ |
| Continuous reverse contraction | 832/832 | 7.70 × 10⁻¹⁵ | 3.18 × 10⁻¹³ |

The 832 rows are four evaluations of each input, with both segment
counts and both capture modes. The four evaluations agreed exactly on
the tensor, rates and gradient. Every principal moment was positive.
The mesh results measure the discretized solid. Both grid settings
retain visible discretization error relative to the continuous target.

Open CASCADE reimported each native STEP as one valid solid. At
requested volume integration tolerances 10⁻¹⁰, 10⁻¹² and 10⁻¹⁴,
respectively 202, 208 and 208 of 208 inertia tensors met the target.
Maximum scaled error at the tightest setting was 1.75 × 10⁻¹⁰.
For another 16 tilted unequal-radius cases, including placing the
sketch before extrusion, the worst discrepancy between the new tensor
and STEP was 1.23 × 10⁻¹² at that setting.

Fresh centered differences covered all four parameter axes on all
208 inputs. At steps 10⁻³ and 10⁻⁴, every Jacobian met a separate
10⁻⁶ diagnostic tolerance. At 10⁻⁵, 59 exceeded it. In 50 of those
the worst component was zz differentiated against angle. That rate
vanishes analytically. The largest error, 4.37 × 10⁻⁶, came from
subtracting two values near 155,158.48 that differed by about
8.73 × 10⁻¹¹. The analytical checks above retain the tighter limit.

## Parameter recovery

Local least-squares fits used four solid variants and two initial angles.
The target radius, span, angle and shift were 1.3, 5.7, 25° and 0.32.
With only volume and first moments, all eight fits met the residual
tolerance at approximately 1.32744, 5.49687, the initial 18° or 198°,
and 0.32. The rank was two. Adding inertia recovered the four parameters
to within 10⁻⁸ in all eight runs modulo a half turn. Starts near 198°
converged to 205°. These are noiseless local fits with synthetic
observations. They do not establish identifiability from a photograph.

## Execution and limits

The [native trace](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/trace_plate_inertia.rs)
shows four analytical columns, nine seed visits on the free prism and
13 on the cut. Neither used numerical probes or rebuilds. The changing
arc sweep control returned a value and refused derivatives before a
probe, even under zero load. The through-cut path still made 480
surface comparisons on this centered fixture at the tested revision.
The [next checkpoint](slot-history.md) replaced those searches with
recorded face transfers. An [opt-in reverse pass](inertia-reverse.md)
now avoids the parameter loop on supported XY profiles.

At 48 segments, median Python forward time across the 208 inputs
was 714 µs with a fresh capture and 80 µs with a retained one. The
first retained weighted backward took 282 µs including the scalar
product. Six more contractions and stacking took 299 µs in total
using the cached rows. These are single-worker observations with one
sample per input. They describe this run only.

For a free rotated prism translated by 10⁷ units, the largest scaled
Jacobian error reached 8.13 × 10⁻⁹. At 10⁸, both split and whole arcs
failed section certification. The distance tolerance is unchanged.
Partial-depth cuts, changing sweep angles and arbitrary solids are
outside the verified derivative domain. The subsequent
[24-placement study](inertia-confirmation.md) used the frozen
recorded method.

The release suite passed 1,286 Rust tests with five ignored. Four
instrumented tests passed separately. Two ignored STEP tests passed
across seven exchanges. Two diagnostics and the long flywheel test
remain unrun. Pytest passed 1,188 with 18 GPU or optional joined-bore
skips. OCCT also passed 30 revolved solids and 42 derivative checks.
