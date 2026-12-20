# Signed distance to normal extrusions

`CompiledProgram.extrusion_distance(theta, points)` evaluates the original lines and circular arcs of an extruded sketch in PyTorch. This removes the chord bias seen when fitting a bore using [distance to a triangle mesh](distance_pytorch.md). It also takes the inverse placement of the points before computing local distances. The mesh API and native binary are unchanged.

```python
import dcad
import torch

m = dcad.Model()
r = m.param("radius", 2.)
s = m.sketch().rect(-10, -10, 20, 20).circle_hole(0, 0, r)
part = m.compile(s.extrude(8.))
x = part.initial_theta()
p = torch.tensor([[1., 0., 5.], [3., 0., 5.]], dtype=torch.float64, requires_grad=True)
d = part.extrusion_distance(x, p)  # [1, -1] mm, negative in material
dr, dp = torch.autograd.grad(d.sum(), (x, p))  # dr = [2]
```

The [implementation](../../../../python/solidgrad/_extrusion.py) evaluates the compiled expression tree. For each arc it selects the radial projection if it lies on the trimmed arc and the closer endpoint otherwise. Replacing a chord with an arc flips the polygon parity inside the corresponding circular segment. This works on either side of a half turn. The planar result and the signed distance to the axial interval determine whether a wall, cap or rim is closest.

Use valid single extrusions with simple closed contours and disjoint interior through holes. The sketch axes must be fixed and orthonormal. Scalar depth, constant normal vectors, variable depth along a principal axis, rotations and translations are supported. Shears and other solid operations are rejected. This path evaluates the sketch directly and does not certify the B-rep or test for self-intersections. Gradients assume smooth active features and regular expressions. Avoid medial axes and ties. Exact zero distance raises `DiffError` in backward for nonzero upstream weights. Inputs may be float32 or float64. Use float64 before placing points at large offsets.

## OCCT comparisons

All **512 signs agreed** including 158 stations in material. Maximum absolute distance difference was 8.00 × 10⁻¹⁵ mm, rounded up. Native mesh vertices sampled on the same parts were within 2.45 × 10⁻¹⁴ mm of the OCCT boundary. These are sampled checks. They do not bound error between samples.

The [comparison program](../../../../validation/occt_inner/extrusion_queries.py) tests eight solids at 64 stations each. These include circular segments spanning 110.5°, 180° and 241.3°, a rotated shoulder with a 0.05 mm tangent edge, two polygonal holes in separate parts, a rounded plate with a bore and a negative-depth plate with both hole types and three rotations. The rounded plate includes stations on the bore diameter, beyond both cap rims and at ±0.0001 mm from the smooth wall halfway between 96-segment samples.

The first eight stations per part have complete Jacobians. Each central step checks 256 parameter derivatives against fresh OCCT solids and 192 point derivatives against displaced OCCT queries. At steps 2 × 10⁻⁵ and 10⁻⁵ in mm or degrees, the worst absolute differences were 4.07 × 10⁻¹⁰ and 3.72 × 10⁻¹⁰ for parameters and points respectively. See [coordinates, distances and derivatives](extrusion_queries189.json).

## Inverse recovery

The [30 fits](extrusion_recovery189.json) repeat the five distinct station sets of the earlier mesh experiment at three offsets and two starts. The [solver](../../../../validation/occt_inner/extrusion_recovery.py) receives the known pose, probe locations, observations and one initial estimate. Target dimensions enter only reference generation and scoring. All fits reached a proposed change below 10⁻⁸ mm in at most three evaluations, without increasing mesh density or moving the model to the origin.

| Translation t × (1, −2, 3) in mm | Max width error in mm | Max thickness error in mm | Max radius error in mm |
|---:|---:|---:|---:|
| 0 | 1.78e−15 | 0 | 4.45e−16 |
| 10⁷ | 4.72e−10 | 0 | 4.20e−10 |
| 10⁹ | 4.72e−8 | 0 | 6.75e−8 |

The largest radius error across these stations at 96 segments was 0.000670 mm in the triangle experiment. World coordinates still round at large offsets. The observations come from local OCCT geometry because raw OCCT classifications can disagree [at extreme placements](far_cylinders.md).

## Reproduction

The [PowerShell commands](extrusion_commands189.json) create `target/occt_inner/pkg189` with the native binary of [build 185](distance_commands185.json). The [audit](extrusion_summary189.json) compares package hashes, checks the original probe sets and observations, and records 34 passing Python tests and all 27 operation controls. The [six focused tests](../../../../validation/occt_inner/test_extrusion_distance.py) include first and second derivative checks on a bore, masked contact, inactive parameters, empty batches, reversed arcs and rejection of a variable shear that happens to vanish at the initial point. All runs used CPU.
