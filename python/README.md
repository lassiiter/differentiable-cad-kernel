# SolidGrad

A differentiable CAD kernel. Describe a part in Python with named dimensions, and get its exact
volume, inertia, cross-sections and mesh with their derivatives in every dimension.

```python
import solidgrad as sg

m = sg.Model()
width, radius = m.param("width", 40.0), m.param("radius", 5.0)
plate = m.cube(width, 30.0, 8.0) - m.cylinder(radius, 10.0).translate(15.0, 15.0, -1.0)
program = m.compile(plate)

theta = program.initial_theta()
volume = program.integrals(theta)[0]
volume.backward()                       # theta.grad is d(volume)/d(width, radius)
program.export_step(theta, "plate.step")
```

| Extra | Adds |
| --- | --- |
| `solidgrad[text]` | Text from font files |
| `solidgrad[sim]` | MuJoCo and USD export checks |
| `solidgrad[collision]` | Convex parts for collisions |

[User guide](https://github.com/lassiiter/solidgrad/blob/main/docs/guide.md) ·
[Method](https://github.com/lassiiter/solidgrad/blob/main/docs/architecture/new-core.md) ·
[Results](https://github.com/lassiiter/solidgrad/blob/main/docs/results.md)
