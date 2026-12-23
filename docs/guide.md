# User guide

Start with the [cup example](../README.md#quick-start). The examples below use this plate:

```python
import torch
import solidgrad as sg

m = sg.Model()
width, radius = m.param("width", 40.0), m.param("radius", 5.0)
plate = m.cube(width, 30.0, 8.0) - m.cylinder(radius, 10.0).translate(15.0, 15.0, -1.0)
program = m.compile(plate)
theta = program.initial_theta(dtype=torch.float64)
```

## Constrain a sketch

Draw points roughly, then say what must hold. The solved points have exact derivatives in every
dimension. This is a belt around two circles:

```python
b = sg.Model()
big, small, gap = b.param("big", 3.0), b.param("small", 1.5), b.param("gap", 8.0)
s = b.constraints()
o, e = (0, 0), s.point(7, 0)                     # a plain pair stays where it is
p1, p2, p3, p4 = s.point(0, -3), s.point(7, -1), s.point(7, 1), s.point(0, 3)
low, high = s.line(p1, p2), s.line(p3, p4)
right, left = s.arc(p2, p3, center=e), s.arc(p4, p1, center=o)
for line in (low, high):
    s.tangent(line, right)
    s.tangent(line, left)
s.radius(left, big)
s.radius(right, small)
s.distance(o, e, gap)
s.horizontal(s.line(o, e))
belt = b.compile(b.xy().sketch().outline([low, right, high, left]).extrude(2))

sizes = belt.initial_theta()
belt.integrals(sizes)[0].backward()              # d(volume)/d(big, small, gap)
belt.freedom(sizes)                              # what the constraints leave open
```

- **Constraints:** `horizontal`, `vertical`, `parallel`, `perpendicular`, `angle`, `collinear`, `tangent`,
  `equal`, `length`, `radius`, `distance`, `on`, `coincident`, `concentric`, `midpoint` and `symmetric`.
  `zero(expression)` takes any other equation, and `value(guess)` adds any other unknown.
- **What is left open** stays as close as possible to the drawing, which also decides between mirror images.
- **Conflicts:** constraints that rule each other out raise `sg.CadBuildError` with their names.
- **Large changes:** if a dimension will move a lot, use it in the drawn positions too. Otherwise the
  sketch can jump to another solution.

The [design note](decisions/0004-sketch-constraints.md) explains the method and its limits.

## Cut holes

Subtract a cylinder with `stock - tool`. The hole can go through, stop inside, run at an
angle, break through a side or cross another hole.

## Round and bevel edges

`fillet_edges(radius)` and `chamfer_edges(length)` take the edges nearest to the points in `near`,
or all along a `direction`. Both have a second form:

```python
top = (20.0, 0.0, 8.0)                           # the middle of the front edge on top
grown = plate.fillet_edges([1.0, 3.0], near=top, start=(0.0, 0.0, 8.0))
bevel = plate.chamfer_edges(3.0, other=1.0, face={"normal": (0.0, 0.0, 1.0)}, near=top)
```

- **A radius that changes:** the radii are spread evenly along the edge and joined smoothly. Pairs
  such as `(0.3, 2.0)` put a radius at a share of the length. `start` is a point near the end
  where the first one belongs.
- **A chamfer with two lengths:** the first is measured on `face` and `other` on the wall next to it.

Every radius and length can be a parameter. A changing radius is refused on a closed rim without
corners, and where three such fillets share a corner.

## Write text

Text needs one more package: `pip install 'solidgrad[text]'`. Give it any TrueType or OpenType file:

```python
label = m.xy(7.5).text("SG-1", 6.0, font="Inter-Bold.otf", x=28.0, y=5.0, halign="center")
engraved = plate - label.extrude(1.0)
```

The letters keep the font's own curves, kerning and ligatures. The size, the place and the depth can
be parameters. Take a font whose license allows this use.

## Cut a cross-section

```python
cut = program.section(theta, origin=(15.0, 0.0, 0.0), normal=(1.0, 0.0, 0.0))
cut.area.backward()
cut.centroid, cut.second_moments                 # exact, with derivatives like the area
cut.outline                                      # closed lines to draw
```

The plane can depend on parameters too. A plane that lies on a face is refused, because the area
jumps there. One that only touches a wall gives an area without a derivative.

## Measure a solid

```python
volume, mx, my, mz = program.plate_moments(theta)
volume.backward()
```

| Call | Gives |
| --- | --- |
| `program.plate_moments(theta)` | Volume and the three first moments. Divide the moments by the volume for the centroid. |
| `program.plate_inertia(theta)` | The six inertia components about the centroid |
| `program.integrals(theta)` | All of these and the surface area |

They work for any part, at unit density. Use them instead of the mesh when your loss is about
volume or inertia. They are computed on the exact solid, while a mesh cuts across every curve.

## Fit dimensions

- **`sg.TrustRegionAdam(program)`** is for losses on the mesh, such as image losses.
- **`sg.descend(program, theta, loss_fn)`** is for losses on the integrals. It can stop
  exactly where two faces line up, and continue from there.

You write `loss_fn`. The first calls it with `(vertices, faces, meta)`, and the second with
`(integrals, theta)`.

If your loss uses particular mesh vertices or triangles, keep the mesh layout fixed:

```python
optimizer = sg.TrustRegionAdam(program, require_same_mesh_layout=True)
result = optimizer.optimize(theta, loss_fn)
```

The optimizer then takes a shorter step whenever a step would change the triangles. To
compare two captures yourself, use `a.same_mesh_layout(b)`.

After a fit, check the rebuilt part before you rely on its export.

## When a gradient does not exist

If two faces are flush and only one of them moves, growing and shrinking the dimension have
different effects. There is no single gradient, so asking for one raises `sg.DiffError` with
the name of the dimension. You can still ask for the rate in one direction:

```python
program.slope(theta, [1.0, 0.0])     # as the first dimension grows
program.slope(theta, [-1.0, 0.0])    # as it shrinks
program.shape_changes(theta)         # how far each dimension can move before faces meet
```

## Parts with rounded dimensions

Drawings and data sets often round their numbers, so faces that should meet miss by a hair.
Gaps between about 1e-9 and 1e-7 of the part's size are refused, because they cannot be told
from contact. To let the kernel close such gaps, allow a looser fit:

```python
program = m.compile(plate, fit=1e-6)    # a share of the part's size, at most 5e-6
```

It is used only when the part cannot be built otherwise. Values and gradients can then be off
by about that share.

## Freeform tops

`m.bicubic_block(12., 10., 8., [lift, -1., 4., -3.])` makes a block with a curved top. The four
numbers move the inner control points up or down, and the edges stay straight. You can cut,
drill and join it like any other part.

## Mesh precision

Use `float64` dimensions and meshes for small features. If a `float32` mesh would collapse or
turn a triangle over, SolidGrad raises `sg.CadBuildError`.

If you need `float32`, for example for a renderer, put the origin near the small feature:

```python
frame = sg.MeshFrame(origin=(12.0, 5.0, 5.0))
v, f, n, attrs, ids, meta = program.forward_with_normals(
    theta, mesh_frame=frame, mesh_dtype=torch.float32, retain_handle=True
)
world_vertices = frame.points_to_world(v)
```

Keep the frame fixed during a fit. STEP files stay in world coordinates and keep full precision.

## Errors

| Error | Meaning |
| --- | --- |
| `sg.CadBuildError` | The part cannot be built or exported. The message gives a reason and, where possible, a place. |
| `sg.DiffError` | The gradient does not exist, or could not be worked out. |
| `sg.TopologyChangedError` | The new dimensions change how the faces connect, so the old mesh no longer fits. |

All of them are `sg.SolidGradError`.
