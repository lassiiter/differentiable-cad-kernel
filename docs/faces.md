# Offsets, moved faces and draft angles

Each of these changes some faces of a finished part. The other faces stay on their
surfaces and grow or shrink to fit. Faces are chosen with a pick, such as
`part.faces().holes()`, and every distance and angle has exact gradients.

```python
import solidgrad as sg

m = sg.Model()
angle, wall = m.param("angle", 3.0), m.param("wall", 2.0)
box = m.cube(60, 40, 20) - m.cylinder(5, 30).translate(20, 20, -5)

# Move the hole 10 to the right, and pull one end out by 5.
box = box.move_faces(box.faces().holes(), (10, 0, 0))
box = box.offset(5, box.faces().facing((1, 0, 0)))

# Let the walls and the hole lean, so that the part slides out of a mould.
up, down = box.faces().facing((0, 0, 1)), box.faces().facing((0, 0, -1))
box = box.draft(box.faces() - up - down, angle, pull=(0, 0, 1), neutral=(0, 0, 0))
```

- `part.offset(distance)` moves all faces outward along their normals, and
  `part.offset(distance, faces)` some of them. A positive distance makes a picked hole
  smaller. Sharp edges stay sharp.
- `part.move_faces(faces, by, axis=..., angle_deg=..., origin=...)` turns faces about an
  axis and then shifts them.
- `part.draft(faces, angle_deg, pull=..., neutral=...)` leans walls. The outline stays as it
  is in the plane through `neutral` that is square to `pull`. The angle is between the wall
  and `pull`, whatever it was before. A positive one makes the part slimmer along `pull`, and
  its holes wider.

Names such as `n0:top` still find a face after it was changed.

These are refused with an error:

- A change after which a face or an edge would be gone, or a new one would be needed, as
  when a hole moves over the side of its plate or into another hole.
- A change to one of two faces that join smoothly. Pick both. When moving faces, one that
  only slides along itself can be left out.
- A draft angle on a face square to the pull, on a ball or a ring, or on a curved face that
  would bend so sharply that it folds.
