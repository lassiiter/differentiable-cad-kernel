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

## Cut holes

Subtract a cylinder with `stock - tool`. The hole can go through, stop inside, run at an
angle, break through a side or cross another hole.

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
