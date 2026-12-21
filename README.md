# SolidGrad

**A natively differentiable CAD kernel for parametric solid modeling, inverse design and simulation.**

SolidGrad builds editable boundary-representation (B-rep) solids in Rust from Python programs. Use PyTorch to fit dimensions, then export the accepted part to STEP, OpenUSD, MJCF or URDF.

[Current kernel checks](docs/benchmarks/kernel-status.md) · [Reconstruction roadmap](docs/solidgrad-layer-1-roadmap.md) · [Validation and replay](validation/README.md)

A local gradient describes positions and split-corner normals on a frozen tessellation plan. Some operations use numerical probes. Recheck topology after an edit and verify the rebuilt solid independently before relying on its export.

Derived from [`muni-works/vcad`](https://github.com/muni-works/vcad) at `c0bf32b5` (tag `upstream-baseline-c0bf32b5`) and pruned to the exact B-rep kernel plus its differentiable seam.

## Migrating from dcad

The Python distribution and import are now `solidgrad`. Build from this
checkout using the [CPU quick start](#cpu-quick-start). Use `import solidgrad as sg`
and catch `sg.SolidGradError`. A compatibility package keeps `import dcad`
and `dcad.DcadError` working for existing programs. Remove the old
`differentiable-cad-kernel` distribution before installing in the same environment.

Rust consumers should use `solidgrad` for the former `vcad-kernel` facade,
`solidgrad-*` for its subcrates, `solidgrad-step-parser` for the bundled
`stepperoni` parser, and `solidgrad-core` and `solidgrad-py` for the bridges.
Use the `SOLIDGRAD_` prefix for kernel diagnostics. Archived studies retain
their original names, identifiers and measurements.

## Layout

| Path | What |
|---|---|
| `crates/solidgrad`, `crates/solidgrad-*` | SolidGrad B-rep kernel: math, topology, analytic + NURBS surfaces, primitives, sketch/extrude/revolve, sweep/loft, Booleans, fillets/chamfers, shells, tessellation, STEP |
| [`crates/solidgrad-brep`](crates/solidgrad-brep/README.md) | Shared editable solid and build-scoped face references. [Design and compatibility](docs/decisions/0003-shared-brep.md) |
| `crates/solidgrad-diff` | Differentiable seam: frozen tessellation plans, forward + reverse-mode position & split-corner analytical normal sensitivities across all 7 surface kinds (Plane, Cylinder, Sphere, Cone, Torus, Bilinear, BSpline) |
| `crates/solidgrad-core` | CAD DAG evaluator (Python-authored programs run natively in Rust), analytical surface seeding with checked fallback probes, and reverse-mode VJP bridge |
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
uv pip install 'maturin>=1.7,<2' numpy pytest cadquery mujoco usd-core coacd
maturin develop --release --locked --uv
python -m pytest -q -rs tests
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

## Fit a blind hole in a round bar

For local floor or sideways edits of a single transverse hole,
[use `stock.blind_drill(tool)`](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-sampling.md#example).
It spends more time sampling the opening to keep nearby meshes aligned.
[Initial cylinder dimensions](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/inclined-tips.md#local-correspondence)
guide the mesh connections for small edits. Check layout before reusing a
mesh. For general subtraction use `stock - tool`.

## Measure a drilled plate

Use [program.plate_moments(theta)](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/plate-moments.md#using-the-feature)
for differentiable volume and first moments of a rectangular plate with
independent perpendicular holes. For a [blind hole or counterbore](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stepped-cavities.md#example),
subtract a cylinder that ends inside the plate. The depth derivative
accounts for the disk or annulus at its floor.

A [circular segment cut](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/trimmed-moments.md#example)
can also pass through the side of a rectangular block. Use
`plate_moments` for volume and centroid gradients near the edge.
For the [intersection of the tool and block](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-moments.md#example),
the same method measures the retained segment. Its volume can
have a derivative at contact even when vertex motion is ambiguous.
The signed volume of the triangles can give the wrong gradient sign.

For [slots and tapered profiles](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-moments.md#example),
measure a convex line-and-arc extrusion alone or an enclosed through
cut with tangent joins. The end arcs may have different radii.
A circular end can also [open through one side](docs/benchmarks/slot-notch.md)
of a rectangular plate, including a [split between arcs](docs/benchmarks/slot-junction.md)
on the same circle when they move together. Keep the crossings clear
of other sketch junctions and the corners of the plate.

For through bores, you can [finish two openings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/paired-finishes.md#example)
or [select a single rim in a three-hole pattern](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/pattern-rims.md#example).
To [finish a whole mounting pattern](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mounting-rims.md#example),
drill first, then select one rim per hole in separate calls.
These checks cover sharp stock and rounded vertical corners.
Near a rounded corner, [check the mesh layout after edits](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-clearance.md#mesh-and-derivative-failures).
A change in the gap can require recapturing the mesh even when
the solid retains all its faces.
On sharp stock you can also [treat one exterior cap edge after drilling](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-edges.md#example).
On vertically rounded stock, [picking one straight outer edge](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-chain.md#example)
finishes the entire perimeter of that cap. A plate with one through
hole supports [both treatments in either order](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/plate-finishes.md)
when the finishes are disjoint.
Divide the last three entries by the first for the centroid. Unsupported boundaries raise
an error. Existing mesh measurements are unchanged.

## Measure a slot's inertia

Use [program.plate_inertia(theta)](docs/benchmarks/plate-inertia.md#usage)
for the six centroidal inertia components of a convex line-and-arc
prism or a supported slot through rectangular stock. The calculation
integrates the B-rep at unit density and supports first derivatives.
For symmetric slots, these measurements distinguish changes in radius,
span and angle that leave volume and centroid unchanged.

For weighted losses on supported XY sketches, use
[`program.plate_inertia(theta, shared_reverse=True)`](docs/benchmarks/inertia-reverse.md#usage-and-limits)
to visit each operation once in backward. The default caches the full
analytical Jacobian.

## Model an editable freeform roof

Use `m.bicubic_block(12., 10., 8., [lift, -1., 4., -3.])` for a rectangular
block with a bicubic Bézier roof. Each entry changes an interior control
height relative to the rim. The four roof edges remain straight. The
[worked example](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bicubic-block.md#authoring) differentiates
mesh volume and exports an edited STEP solid. The [validation report](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bicubic-block.md#boundary-repair-and-verification)
covers gradients, normals and STEP reimport. For a square or circular hole, see
[through-cut derivatives](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/roof-cuts.md#using-a-through-cut).
For [two separated square cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/paired-squares.md#using-the-feature),
apply each difference to the previous result. You can also combine
[a square and a circular bore](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mixed-openings.md#using-the-feature)
in either order, or make [two circular bores](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/two-bores.md#using-the-feature).
For two bores, leave more than 1e-5 mm between the circular walls.
[Diagonal spacing](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/diagonal-bores.md) works even when
the bounding rectangles overlap. Larger clearances improve mesh
reliability. For pairs involving a square, keep a gap along at least
one stock axis. Keep each cutter aligned and extend it through the
control hull. The [steep roof study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/steep-cuts.md)
covers centered cuts. The [clearance study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/roof-clearance.md)
checks local motion down to a 0.00003 mm side gap. For tight gaps use
`mesh_dtype=torch.float64`. If [frozen replay](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/opening-replay.md)
reports lost orientation, reject the edit or recapture at the new dimensions.
The [ordinary f32 mesher](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/rotated-mesh.md) chooses triangles
using the rounded positions. A direct cast of the differentiable mesh
skips that check and can [lose orientation](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/opening-replay.md#ordinary-meshes).

## Mesh precision

Use double-precision dimensions and mesh output for small features.
Both PyTorch forward methods and binary STL export raise
`solidgrad.CadBuildError` on a detected float32 collapse or inversion.
For checked Rust output use `Solid::try_to_mesh`,
`try_to_mesh_with_chord` or `try_to_preview_mesh`. The infallible
methods warn and return the original buffers. See the
[precision study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mesh-precision.md) for coverage
and limits. Preserve double coordinates through placement and
prefer STEP for precise exchange.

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
cannot recover detail already lost in the dimensions. See the
[local mesh study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/local-mesh.md) for precision,
gradient checks and cost.

## Two overlapping through-bores on box stock

The [optional joined-opening API](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-api.md#using-the-feature)
supports an unplaced box or a rotated and translated part. Use
`program.capture_joined` with the study extension, then pass the
handle to PyTorch or the solver and export STEP from the accepted
handle. For a volume loss, [program.joined_volume](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-volume.md#using-the-feature)
differentiates the continuous solid directly. Ordinary exact capture
still refuses these intersections.

## Fitting a loss that uses mesh indices

A B-rep can keep the same topology while a fresh mesh changes a
diagonal. If a loss uses particular mesh indices, enable the
[layout check](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-switches.md#protecting-an-indexed-loss)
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

The following measurements were recorded on an RTX 2080 SUPER (Windows, Python 3.12, Rust 1.97).

**Inverse rendering through the B-rep** (`tests/integration/test_nvdiffrast_inverse.py`):

| Benchmark | Params | Mode / GT | IoU | Runtime & Recovery |
|---|---:|---|---|---|
| Filleted Boolean bracket | 6 | Silhouette (decoupled) | 0.595 → 0.9976 | 9.72 s (`22.8 ms/step` bwd), all params `0.0005–0.0174 mm` |
| Hollow revolved cup + 5-DoF pose | 8 | Silhouette (64-seg GT) | 0.453 → 0.9970 | 1.19 s, shape `≤ 0.091 mm`, pose `≤ 0.014 mm / 0.02°` |
| Articulated filleted 2-link hinge | 9 | Silhouette (2-link `Assembly`) | 0.419 → 0.9911 | 4.97 s, hinge angle err `0.07°` |
| Tapered ruled loft + internal `.rotate()` | 5 | Silhouette | 0.776 → 0.9980 | 0.42 s, loft dims `≤ 0.013 mm`, yaw err `0.20°` |
| Shaded RGB hollow cup interior (`forward_with_normals`) | 5 | Shaded RGB + mask (64-seg GT) | 0.545 → 0.9958 | 1.18 s, RGB MSE `0.232 → 0.00216`, interior `wall_t` err `0.011 mm`, `floor_t` err `0.188 mm` |

**Analytical seeding on selected programs** (`crates/solidgrad-core/src/seed.rs`):
- Propagates exact forward-mode dual sensitivities (`Expr::eval_dual`) analytically across primitives, rigid/axis/Euler transforms, mirrors, scales, patterns, and Boolean surface provenance without rebuilding Booleans during backward.
- **30-parameter 9-Boolean plate** (`test_thirty_param_multi_boolean_o1_analytical_backward`): forward `252.3 ms`, backward synthesis **`0.215 ms`**, total backward **`6.15 ms`** (`41×` faster than forward).
- **7-parameter hollow mug with curved D-handle** (`hollow_mug_d_handle`, 9 Planes + 4 Cylinders): forward `755 ms`, total backward **`18.1 ms`** (`41×` faster than forward).

**CPU derivative checks.** The [operation audit](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/spline-scales/operations.json) compares reverse volume derivatives with central differences on the same frozen mesh. All 19 examples ran. The largest absolute discrepancy divided by max(1, |finite difference|) was 2.61e-8. The circular sweep used a torus and the helical sweep used 136 spline panels. Separate [spline tests](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/spline-scales.md) check physical normals, parameter scaling, derivatives, edited solids and STEP reimport.

**Simulator export** (`tests/simulation/test_sim_export.py`):
- Mass and inertia match closed form to `1e-10` and the Rust kernel integrator to `1e-9`; MJCF and URDF load in MuJoCo with matching masses, centroid frames, and principal inertias; articulated revolute and prismatic assemblies simulate cleanly with joint limits and static-link handling; a free-floating hollow cup settles upright on the floor; USD stages carry UsdPhysics rigid bodies, mass, collision, an articulation root, and consistent joint frames.

### Known kernel limits

| Limit | Effect today |
|---|---|
| Rust second-order seam evaluation has partial coverage | Bilinear and spline patches support second-order lifting and smooth sliding constraints. At a knot with unequal one-sided derivatives the solver can reject the acceleration. See the [constraint code](crates/solidgrad-diff/src/implicit.rs). The Python autograd bridge exposes first-order gradients. |
| Ruled lofts | [Parallel section checks](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/loft-sections.md) reject collapses and crossings between corresponding polygon sections in open stacks. General self-intersection checks for tilted or closed lofts remain open. [Stable polygonal lofts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/loft-motion.md) differentiate shared corners and plane normals analytically. Changes of surface type can still require a new capture. |
| Curved Boolean intersections outside supported SSI routines | Exact-mode CAD raises `CadBuildError` for candidate face pairs that require the generic proximity sampler (for example, off-axis `Torus × Cylinder` crossings). A [coaxial cylinder](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/coaxial-torus.md) can intersect a ring torus or [bore through it](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/coaxial-difference.md) when both ends clear the tube. A box can clip a ring torus with a single perpendicular face by [intersection](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/axial-torus.md) or [subtracting the box](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/torus-difference.md). Unresolved [plane cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/torus-planes.md) still raise this error. Specialized sampled intersections still have coverage limits. |

## License and attribution

Upstream vcad is © 2026 Municipal Robotics Corporation. The repository and
SolidGrad additions use Apache-2.0. The upstream kernel crates retain MIT
in their Cargo metadata, and the STEP parser retains its MIT OR Apache-2.0
license. See [NOTICE](NOTICE) for attribution and the original revision.
The kernel uses [tang](https://github.com/muni-works/tang) (MIT OR Apache-2.0).
