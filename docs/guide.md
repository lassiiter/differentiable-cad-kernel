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

## Read a STEP file

```python
model = sg.Model()
radius = model.param("radius", 2.0)
parts = sg.read_step("bracket.step")             # every solid, with its name
bracket = model.add(parts[0])
drilled = model.compile(bracket - model.cylinder(radius, 50.0))
```

An added solid stands where the file has it, in millimetres. It can be moved, cut, joined, rounded and
measured like any other. It has no dimensions of its own, so gradients are for what you add to it.

`part.problem()` tells why a solid cannot be read, or gives `None`. Surfaces and curves that do not
belong to a solid are left out.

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

## Draw curves and loft between sections

A sketch side can be a line, an arc, an arc of an ellipse, a Bézier curve or a smooth curve through points. A loft joins
two or more sketches. This is a vase with an oval foot and a round mouth:

```python
v = sg.Model()
belly, mouth = v.param("belly", 5.0), v.param("mouth", 2.5)
foot = v.sketch().closed_spline([(4, 0), (0, 3), (-4, 0), (0, -3)])
middle = v.xy().translate(0, 0, 6).sketch().circle(0, 0, belly)
top = v.xy().translate(0, 0, 12).sketch().circle(0, 0, mouth)
vase = v.compile(v.loft([foot, middle, top], smooth=True))

leaf = v.sketch().move_to(0, 0).bezier_to(8, 0, controls=[(2, 3), (6, 3)]).spline_to([(4, -2), (0, 0)])
plate = v.compile(leaf.hole(v.sketch().circle(4, 0, 0.5)).extrude(1))
cam = v.compile(v.sketch().ellipse(0, 0, 6, belly - 1, rotation_deg=20).extrude(2))
```

- **Curves:** `bezier_to` takes the control points between its ends. `spline_to` goes through all its
  points, and `start_tangent` and `end_tangent` set its directions. `closed_spline` is a whole outline.
- **Ellipses:** `ellipse(cx, cy, rx, ry, rotation_deg=...)` is a whole outline. `ellipse_arc_to` goes to a
  point along an ellipse given by `center`, `radii` and `rotation_deg`. Both ends have to lie on it.
- **Walls:** lofts have straight walls between neighbouring sections, or with `smooth=True` one smooth
  wall through all of them. `closed=True` joins the last section to the first.
- **Corners:** sections with equally many sides are joined side by side, in order from the first. Otherwise
  each corner divides the side that it faces, seen from the middle of the section. A smooth loop has no
  corners and is divided the same way.
- **Refusals:** walls that cross or touch each other raise `sg.CadBuildError`.

## Sweep along a path

`sweep` carries a sketch along lines, arcs and smooth curves, for handles, spouts, pipes and rails.
Every number in the sketch and in the path can be a dimension:

```python
t = sg.Model()
tip, foot = t.param("tip", 9.5), t.param("foot", 1.3)
body = t.sphere(6)
path = t.path((4, 0, -1.5)).curve_to((6.8, 0, -0.3), (8, 0, 2.2), (tip, 0, 3.6), start_dir=(1, 0, 0))
ring = t.yz().sketch().move_to(foot, 0).arc_to(-foot, 0, center=(0, 0)).arc_to(foot, 0, center=(0, 0))
pot = t.compile(body | ring.sweep(path, scale=[1, 0.6, 0.5]))
```

- **Path:** `line_to` goes straight, and its `radius` rounds the corner that follows. Without one,
  the corner is a mitre, also beside arcs and curves. `arc_to` follows a circle, `curve_to` a smooth curve through all its
  points, and `close()` joins the end to the start.
- **Place:** the point `(0, 0)` of the sketch rides on the path. The sketch plane has to face
  roughly along the start of the path.
- **Size and twist:** `scale` is the size at the end, or a list of sizes along the way.
  `twist_deg` turns the outline about the path. Around a closed path the last size has to be the
  first one, and the twist has to bring the outline back onto itself.
- **Refusals:** a path that bends more sharply than the outline is wide, or a sweep that runs into
  itself, raises `sg.CadBuildError`.

## Cut holes

Subtract a cylinder with `stock - tool`. The hole can go through, stop inside, run at an
angle, break through a side or cross another hole.

## Pick faces and edges

`program.faces(theta)` and `program.edges(theta)` list what the part has, with names, kinds, sizes
and positions. On a part you are still modelling, `faces()` and `edges()` start a pick, and each
further call narrows it:

```python
top = plate.faces().facing((0, 0, 1))
rim = plate.edges().between(top, plate.faces().holes())
beveled = plate.chamfer_edges(0.5, rim)

for face in program.faces(theta, top):
    print(face.name, face.area, face.center)
```

A pick is made again at every build, so it follows the dimensions. Fillets, chamfers and shells take
picks. It is an error if a pick finds nothing there, or if `near` has a tie. The listed
numbers have no derivatives.

## Change faces

Some faces of a finished part can move or lean. The others stay on their surfaces and grow or
shrink to fit. Choose them with a [pick](#pick-faces-and-edges):

```python
faces = plate.faces()
wider = plate.offset(5.0, faces.facing((1, 0, 0)))              # one side moves out by 5
moved = plate.move_faces(faces.holes(), (10.0, 0.0, 0.0))        # the hole moves
walls = faces - faces.facing((0, 0, 1)) - faces.facing((0, 0, -1))
leaning = plate.draft(walls, 3.0, pull=(0, 0, 1), neutral=(0, 0, 0))
```

- **`offset(distance, faces)`** moves faces along their normals, or all of them without a pick.
  Positive is outward, so a hole gets smaller. Sharp edges stay sharp.
- **`move_faces(faces, by, axis=..., angle_deg=..., origin=...)`** turns faces, then shifts them.
- **`draft(faces, angle_deg, pull=..., neutral=...)`** leans walls, so that the part slides out of a
  mould along `pull`. The outline stays as it is in the plane through `neutral`, square to `pull`.
  The angle is between wall and `pull`, whatever it was before. With a positive one the part gets
  slimmer along `pull`, and holes wider.
- **Names** such as `n0:top` still find a face after it was changed.
- **Edges may come and go**, as when a hole moves over the side of its plate or a wall passes a step.
- **Refused:** changes to only one of two faces that join smoothly, moves whose result depends on which
  face goes first, and the draft of a ball that is round at its top.

## Round and bevel edges

`fillet_edges(radius)` and `chamfer_edges(length)` take a [pick](#pick-faces-and-edges), the edge
nearest to the point `near`, or all edges along a `direction`. Both have a second form:

```python
front = (20.0, 0.0, 8.0)                         # the middle of the front edge on top
grown = plate.fillet_edges([1.0, 3.0], near=front, start=(0.0, 0.0, 8.0))
bevel = plate.chamfer_edges(3.0, rim, other=1.0, face=top)
```

- **A radius that changes:** the radii are spread evenly along the edge and joined smoothly. Pairs
  such as `(0.3, 2.0)` put a radius at a share of the length. `start` is a point near the end
  where the first one belongs.
- **A chamfer with two lengths:** the first is measured on `face` and `other` on the wall next to it.

Every radius and length can be a parameter. Around a closed rim, the first and last radius must be the
same, and the list begins beside `start`. Three such fillets can share a corner if they have the
same radius there. The radius then starts to change where the fillets leave the corner.

## Write text

Text needs one more package: `uv pip install uharfbuzz`. Give it any TrueType or OpenType file:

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

## Measure distances

```python
sizes = theta.detach().requires_grad_()
wall = program.thinnest_wall(sizes)
wall.value.backward()                            # d(thickness)/d(width, radius)
wall.points, wall.between                        # where it is, and between which faces
```

| Call | Gives |
| --- | --- |
| `program.distance(theta, other)` | Shortest distance to another part of the same model, zero if they touch or overlap |
| `program.thinnest_wall(theta)` | Shortest line through material that is square to the surface at both ends |
| `program.bounding_box(theta)` | Least and greatest x, y and z |
| `program.signed_distance(theta, points)` | Distance of points from the surface, negative inside |
| `program.contains(theta, points)` | Whether points are inside or on the surface |

They are measured on the exact surfaces. All but `contains` have derivatives in the dimensions, and
`signed_distance` also in the points.

- **No gradient:** backward raises `sg.DiffError` when parts touch, or when equally short lines
  change differently, as around a shaft in the middle of its hole.
- **Overlap:** the distance is zero without a gradient. To push parts apart, use the volume of `a & b`.
- **Slanted walls:** sides that open by up to `opening_deg`, 30 by default, count as a wall, measured
  where they are closest. If they meet there, the thickness is zero.
- **Time:** most calls take milliseconds. The thinnest wall of a spring or a part with freeform
  fillets can take from one to over ten seconds.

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
Such parts are built as drawn, with a thin slit or sliver where the numbers do not agree. Only
gaps below about 1e-9 of the part's size count as closed. Building such a part gives an `sg.NearMissWarning`,
and `handle.near_misses` is then true. To close wider gaps, allow a looser fit:

```python
program = m.compile(plate, fit=1e-6)    # a share of the part's size, at most 5e-6
```

It is used only where faces almost touch. Values and gradients can then be off by about that share.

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
