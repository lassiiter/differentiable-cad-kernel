# SolidGrad

**A CAD kernel with gradients built in.**

Write a part in Python with named dimensions. SolidGrad builds the exact solid and tells
you how its shape, volume or mass changes with each dimension. Fit those dimensions with
PyTorch, then export to STEP, OpenUSD, MJCF or URDF.

- **Exact solids.** Faces are true planes, cylinders and splines. Meshes are only made for output.
- **Gradients for every operation.** Sketches, extrusions, revolves, lofts, sweeps, Booleans, fillets, chamfers and shells.
- **Clear refusals.** When it cannot build a part or a gradient does not exist, it is meant to raise an error that says why.

## Install

You need Python 3.12, Rust, a C toolchain and [uv](https://docs.astral.sh/uv/). On Linux:

```bash
git clone --depth 1 https://github.com/lassiiter/solidgrad.git
cd solidgrad
uv venv --python 3.12
source .venv/bin/activate
uv pip install torch --index-url https://download.pytorch.org/whl/cpu
uv pip install 'maturin>=1.7,<2' numpy mujoco usd-core coacd
maturin develop --release --locked --uv
```

To run the tests, see [Contributing](CONTRIBUTING.md).

## Example: a cup

Run it with `python examples/cup.py`.

```python
import torch
import solidgrad as sg

m = sg.Model()
r_bot, r_top, h = m.param("r_bot", 30.0), m.param("r_top", 38.0), m.param("height", 90.0)
cup = m.compile(m.revolve([(0, 0), (r_bot, 0), (r_top, h), (r_top - 4, h), (r_bot - 4, 6), (0, 6)]))

theta = cup.initial_theta(dtype=torch.float64)
verts, faces, meta = cup(theta)                 # a mesh that is differentiable in theta
mp = sg.mass_properties(verts * 1e-3, faces, density=1100.0)
mp["mass"].backward()                           # theta.grad: how the mass changes per mm

sg.export_part(cup, "out/cup", name="cup", density=1100.0)   # USD, MJCF, URDF and STEP
```

## How well it works

We built designs from public data sets that the kernel had not been tested on before, and
compared the volumes with other CAD kernels and with a count that uses no kernel.

| Designs | Correct |
| --- | --- |
| Fusion 360 | 999 of 1,000 |
| Fusion 360, complex | 490 of 500 |
| DeepCAD | 996 of 1,000 |
| DeepCAD, complex | 967 of 1,000 |
| WHUCAD, with fillets, chamfers and shells | 875 of 889 |

None was found wrong. The others were refused, ran out of time or could not be checked. These runs allowed the
[looser fit](docs/guide.md#parts-with-rounded-dimensions), which is off by default. Without
it, about a third of complex DeepCAD designs are refused.

On designs that both build, it typically takes a third to a half of Open CASCADE's time.
[Results](docs/results.md) has the details and the comparison with other kernels.

## Known limits

- **One known wrong shape.** Hollowing a part with an inside corner next to a slanted, opened wall can come out about 1% too light, without an error.
- **Near misses.** Faces that almost touch are refused, unless you allow a looser fit.
- **Blends.** Some corners are refused, such as those where more than three rounded edges meet.
- **Freeform surfaces.** No weights (NURBS) and no pinched sides.
- **STEP.** Export only.
- **Gradients.** First order only.

The [design notes](docs/architecture/new-core.md#not-covered-yet) have the full list.

## Learn more

- [Guide](docs/guide.md): holes, measuring, fitting, meshes and precision
- [How the kernel works](docs/architecture/new-core.md)
- [Results](docs/results.md)
- [Goals](KERNEL_GOAL.md) and [contributing](CONTRIBUTING.md)

| Folder | What is in it |
| --- | --- |
| `python/solidgrad` | The Python API |
| `crates/solidgrad-kernel` | The geometry core, in Rust, with no dependencies |
| `crates/solidgrad-core`, `crates/solidgrad-py` | Run Python programs on the core |
| `tests`, `benchmarks`, `validation` | Tests, timings and checks against Open CASCADE |

## License

Apache-2.0. SolidGrad began as a fork of [vcad](https://github.com/muni-works/vcad) by
Municipal Robotics Corporation. Its geometry core has since been rewritten. See [NOTICE](NOTICE).
