# SolidGrad

**A natively differentiable CAD kernel for parametric solid modeling, inverse design and simulation.**

SolidGrad builds editable boundary-representation (B-rep) solids in Rust from Python programs. Use PyTorch to fit dimensions, then export the accepted part to STEP, OpenUSD, MJCF or URDF.

[Current kernel checks](docs/benchmarks/kernel-status.md) · [Reconstruction roadmap](docs/solidgrad-layer-1-roadmap.md) · [Validation and replay](validation/README.md)

A gradient of the mesh describes positions and split-corner normals on a frozen tessellation. Volume, moments and inertia are integrated on the solid itself. Recheck topology after an edit and verify the rebuilt solid independently before relying on its export.

The [geometry core](docs/architecture/new-core.md) was written for this project. The [NOTICE](NOTICE) describes the earlier history.

## Migrating from dcad

The Python distribution and import are now `solidgrad`. Build from this
checkout using the [CPU quick start](#cpu-quick-start). Use `import solidgrad as sg`
and catch `sg.SolidGradError`. A compatibility package keeps `import dcad`
and `dcad.DcadError` working for existing programs. Remove the old
`differentiable-cad-kernel` distribution before installing in the same environment.

The Rust crates that came from vcad, with the `solidgrad` facade and the STEP
reader, are gone. Rust programs can use
[`solidgrad-kernel`](crates/solidgrad-kernel/README.md). Archived studies retain
their original names, identifiers and measurements.

## Layout

| Path | What |
|---|---|
| [`crates/solidgrad-kernel`](crates/solidgrad-kernel/README.md) | Geometry core, with no dependencies: surfaces, sketches, extrusions, revolves, sweeps, lofts, Booleans, fillets, chamfers, shells, meshes, exact properties, STEP export, and derivatives of all of them |
| `crates/solidgrad-core` | Evaluates programs written in Python and keeps their captures: mesh, replay, reverse pass and measurements |
| `crates/solidgrad-py` | PyO3 `abi3` extension module `solidgrad._solidgrad` |
| `python/solidgrad` | Python API (`import solidgrad`): `Model`, `Frame`, `Sketch2D`, `Assembly`, `torch.autograd.Function` (`forward` + `forward_with_normals`), `TrustRegionAdam`, GPU pose/joint transforms, sim export |
| `tests/` | Python regressions by subject, including gradients, modeling, integration and simulation |
| `benchmarks/` | Repeatable measurements and the 19-operation gradient audit |
| `validation/` | Independent Open CASCADE checks and the optional adOCCT comparison |
| `scripts/` | Cloud setup and repository checks |
| `docs/` | Architecture, decisions, benchmark summaries and milestone history |

See [Contributing](CONTRIBUTING.md) for test commands and the [documentation index](docs/README.md).
The [benchmark repository](https://github.com/lassiiter/solidgrad-benchmarks)
holds historical runs. The core build and test suite run without the archive.

## CPU quick start

For a small checkout use `git clone --depth 1 https://github.com/lassiiter/solidgrad.git`. Full Git history includes the archived studies.

For a reusable Linux workspace with both repositories, see the [cloud setup](scripts/cloud/README.md). Renderer dependencies are optional.

From the repository root, use a fresh virtual environment with Python 3.12, Rust and a C toolchain. The commands below use [uv](https://docs.astral.sh/uv/) and Bash on Linux.

```bash
uv venv --python 3.12
source .venv/bin/activate
uv pip install torch --index-url https://download.pytorch.org/whl/cpu
uv pip install 'maturin>=1.7,<2' numpy pytest pytest-xdist cadquery mujoco usd-core coacd
maturin develop --release --locked --uv
python -m pytest -n auto -q -rs tests
```

Rebuild with the same Maturin command after Rust changes. Run `cargo test --locked` for the default Rust workspace members. Live inverse rendering requires NVIDIA hardware, CUDA-enabled PyTorch and nvdiffrast. Those tests skip on CPU.

## Differentiate and export a cup

Run [the full example](examples/cup.py) with `python examples/cup.py`.

```python
import torch
import solidgrad as sg

m = sg.Model()
r_bot, r_top, h = m.param("r_bot", 30.0), m.param("r_top", 38.0), m.param("height", 90.0)
cup = m.compile(m.revolve([(0, 0), (r_bot, 0), (r_top, h), (r_top - 4, h), (r_bot - 4, 6), (0, 6)]))

theta = cup.initial_theta(dtype=torch.float64)
verts, faces, meta = cup(theta)                 # exact B-rep -> mesh, differentiable in theta
mp = sg.mass_properties(verts * 1e-3, faces, density=1100.0)
mp["mass"].backward()                           # d(mass)/d(r_bot, r_top, height) through the B-rep

sg.export_part(cup, "out/cup", name="cup", density=1100.0)   # cup.usda, cup.xml, cup.urdf, step/
```

## Constrain a sketch

Draw points roughly, then say what must hold. The solved points are expressions
like any other, with exact derivatives in every parameter.

```python
m = sg.Model()
big, small, gap = m.param("big", 3.0), m.param("small", 1.5), m.param("gap", 8.0)
s = m.constraints()
o, e = (0, 0), s.point(7, 0)                     # a plain pair stays where it is
a, b, c, d = s.point(0, -3), s.point(7, -1), s.point(7, 1), s.point(0, 3)
low, high = s.line(a, b), s.line(c, d)
right, left = s.arc(b, c, center=e), s.arc(d, a, center=o)
for line in (low, high):
    s.tangent(line, right)
    s.tangent(line, left)
s.radius(left, big)
s.radius(right, small)
s.distance(o, e, gap)
s.horizontal(s.line(o, e))
link = m.compile(m.xy().sketch().outline([low, right, high, left]).extrude(2))

theta = link.initial_theta()
link.integrals(theta)[0].backward()              # d(volume)/d(big, small, gap)
link.freedom(theta)                              # free=0: nothing is left open
link.values(theta, e)                            # where a point ended up
```

There are `horizontal`, `vertical`, `parallel`, `perpendicular`, `angle`, `collinear`,
`tangent`, `equal`, `length`, `radius`, `distance`, `on`, `coincident`, `concentric`,
`midpoint` and `symmetric`. `zero(expression)` takes any other equation, and `value(guess)`
adds any other unknown.

Whatever the constraints leave open stays as close as possible to the drawing, and the
drawing decides between mirror images. Constraints that repeat others are fine. Ones that
rule each other out near the drawing raise `CadBuildError` with their names. If a parameter
will move a lot, use it in the drawn positions too, so that they move along.
The [decision record](docs/decisions/0004-sketch-constraints.md) has the method and its limits.

## Drill holes

Subtract a cylinder with `stock - tool`. It may go through, end inside the
part, run at any angle, break through a side or cross another hole. It may
also just touch a wall. Where a gap is too small to tell from contact, between
about 1e-9 and 1e-7 of the part's size, the build raises an error that says where. `stock.blind_drill(tool)` is the same
operation and stays for existing programs.

## Measure a solid

`program.plate_moments(theta)` gives the volume and the three first moments of
any part, and `program.plate_inertia(theta)` the six components of its inertia
about the centroid, both at unit density. They are integrated on the solid and
not on the mesh, and so are their derivatives. Divide the first moments by the
volume for the centroid.

```python
volume, mx, my, mz = program.plate_moments(theta)
volume.backward()
```

Prefer them to the volume of the mesh for a loss on volume. With a fixed number of
points a mesh cuts across every curve, and the rate of that error can be large
where a cut only grazes a wall.

`program.integrals(theta)` gives all of these and the surface area in one tensor.

## Work where faces line up

If two faces are flush and only one of them moves, growing and shrinking the dimension
give different rates, so there is no gradient. Asking for it raises
`solidgrad.DiffError` with the name of the parameter. There still is a rate in every
direction, and `slope` gives it:

```python
program.slope(theta, [1., 0.])    # rates of the integrals as the first dimension grows
program.slope(theta, [-1., 0.])   # and as it shrinks
```

`sg.descend(program, theta, loss_fn)` lowers a loss of the integrals. It can stop exactly
where faces line up and go on from there, along that shape or off to either side.
`TrustRegionAdam` works on the mesh. If it starts where faces line up, it first steps to
the better side.

`program.shape_changes(theta)` warns before the shape changes. For each dimension it gives
how far it can move alone and names the two faces that meet there.

## Model an editable freeform roof

Use `m.bicubic_block(12., 10., 8., [lift, -1., 4., -3.])` for a rectangular
block with a bicubic Bézier roof. Each entry changes an interior control
height relative to the rim. The four roof edges remain straight. The roof can be
cut, drilled and joined like any other part, and can meet another freeform roof.
A flat roof still has mesh points inside, so a fit can start from zero heights.

## Mesh precision

Use double-precision dimensions and mesh output for small features.
Both PyTorch forward methods and binary STL export raise
`solidgrad.CadBuildError` on a detected float32 collapse or inversion.
Preserve double coordinates through placement and prefer STEP for precise
exchange.

For a float32 consumer, put the origin on a nearby wall and keep
the frame fixed during the fit. For example, for a plate with
its outer wall at x = 12 mm and the feature near y = z = 5 mm,
use double-precision `theta` and the following output transform.

```python
import solidgrad as sg
import torch

frame = sg.MeshFrame(origin=(12., 5., 5.))
v, f, n, attrs, ids, meta = program.forward_with_normals(
    theta, mesh_frame=frame, mesh_dtype=torch.float32, retain_handle=True
)
world_vertices = frame.points_to_world(v)
world_normals = frame.vectors_to_world(n)
```

Supply `axes` as three right-handed local unit vectors in world
coordinates for rotated walls. Origins use model units. The
retained handle and STEP stay in world coordinates. The transform
cannot recover detail already lost in the dimensions. 
## Fitting a loss that uses mesh indices

A B-rep can keep the same topology while a fresh mesh changes a
diagonal. If a loss uses particular mesh indices, enable the layout check
on the optimizer.

```python
optimizer = sg.TrustRegionAdam(program, require_same_mesh_layout=True)
result = optimizer.optimize(theta, loss_fn)
rejections = sum(step.layout_rejections for step in result.history)
```

The optimizer halves a trial step that changes mesh connectivity
before evaluating the trial loss. If it exhausts the attempts, it
restores the previous parameters. The option defaults to false.
For manual checks, call `a.same_mesh_layout(b)` on two handles from
`program.capture`. This compares the program instance, settings,
topology, vertex and normal counts, both index arrays and triangle
face ownership. Equal layouts alone cannot guarantee material
correspondence. A handle still belongs to its original parameters.

## Historical benchmarks

These were recorded on an RTX 2080 SUPER (Windows, Python 3.12, Rust 1.97) with the
core that `solidgrad-kernel` replaced. They have not been repeated.

**Inverse rendering through the B-rep** (`tests/integration/test_nvdiffrast_inverse.py`):

| Benchmark | Params | Mode / GT | IoU | Runtime & Recovery |
|---|---:|---|---|---|
| Filleted Boolean bracket | 6 | Silhouette (decoupled) | 0.595 → 0.9976 | 9.72 s (`22.8 ms/step` bwd), all params `0.0005–0.0174 mm` |
| Hollow revolved cup + 5-DoF pose | 8 | Silhouette (64-seg GT) | 0.453 → 0.9970 | 1.19 s, shape `≤ 0.091 mm`, pose `≤ 0.014 mm / 0.02°` |
| Articulated filleted 2-link hinge | 9 | Silhouette (2-link `Assembly`) | 0.419 → 0.9911 | 4.97 s, hinge angle err `0.07°` |
| Tapered ruled loft + internal `.rotate()` | 5 | Silhouette | 0.776 → 0.9980 | 0.42 s, loft dims `≤ 0.013 mm`, yaw err `0.20°` |
| Shaded RGB hollow cup interior (`forward_with_normals`) | 5 | Shaded RGB + mask (64-seg GT) | 0.545 → 0.9958 | 1.18 s, RGB MSE `0.232 → 0.00216`, interior `wall_t` err `0.011 mm`, `floor_t` err `0.188 mm` |

**CPU derivative checks.** `benchmarks/gradients/audit_ops.py` compares reverse volume derivatives with central differences on the same mesh for 19 operations.

**Simulator export** (`tests/simulation/test_sim_export.py`):
- Mass and inertia match closed form to `1e-10`; MJCF and URDF load in MuJoCo with matching masses, centroid frames, and principal inertias; articulated revolute and prismatic assemblies simulate cleanly with joint limits and static-link handling; a free-floating hollow cup settles upright on the floor; USD stages carry UsdPhysics rigid bodies, mass, collision, an articulation root, and consistent joint frames.

### Known kernel limits

| Limit | Effect today |
|---|---|
| Near misses | Gaps between about 1e-9 and 1e-7 of the part's size are refused, because they cannot be told from contact. For rounded dimensions, `compile(part, fit=1e-6)` allows such gaps to count as closed. |
| Contact without crossing | Parts may meet at a point or along a line. A few such contacts are still refused, such as some on a ring's flat top. Rates that contact makes undefined raise an error. |
| Blends | More than three edges at a corner, some mixes of sizes at one corner, and a radius that removes a wall or an edge are refused. |
| Freeform surfaces | No weights and no pinched sides. Loft sections have straight sides. |
| STEP | Export only. |
| Gradients | First order. |

The [design record](docs/architecture/new-core.md#not-covered-yet) has the full list. All of
these raise `solidgrad.CadBuildError` with a reason and, where there is one, a place.

## License and attribution

The repository uses Apache-2.0. SolidGrad began as a fork of
[`muni-works/vcad`](https://github.com/muni-works/vcad) at `c0bf32b5`, © 2026
Municipal Robotics Corporation. Its kernel crates are no longer in the tree. See
[NOTICE](NOTICE) for attribution.
