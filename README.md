# vcad — sim-native differentiable B-rep CAD (lassiiter fork)

> Working name. This fork is being renamed; the Python package is `vcad_torch` until then.

A lean, Python-first CAD kernel for turning images into **editable, simulator-ready parts**:

1. **Author** parts in Python (`Model`, `param`, `cube`, `fillet`, `revolve`, Booleans, joints) — written by a person or a VLM.
2. **Optimize** CAD parameters with exact frozen-topology gradients from `nvdiffrast.backward()` (or any PyTorch loss, including mass and inertia).
3. **Ship** to **OpenUSD + UsdPhysics** (Isaac Sim / USDCraft), **MJCF** (MuJoCo), **URDF**, and exact **STEP**.

Forked from [`muni-works/vcad`](https://github.com/muni-works/vcad) at `c0bf32b5` (tag `upstream-baseline-c0bf32b5`) and pruned to the exact B-rep kernel plus its differentiable seam.

## Layout

| Path | What |
|---|---|
| `crates/vcad-kernel-*`, `crates/stepperoni` | Upstream exact B-rep kernel: math, topology, analytic + NURBS surfaces, primitives, sketch/extrude/revolve, sweep/loft, Booleans, fillets/chamfers, shells, tessellation, STEP |
| `crates/vcad-kernel-diff` | Upstream differentiable seam: frozen tessellation plans, forward + reverse-mode parameter sensitivities |
| `crates/vcad-torch-core` | CAD DAG evaluator (Python-authored programs run natively in Rust) + reverse-mode VJP bridge |
| `crates/vcad-torch-py` | PyO3 `abi3` extension module `vcad_torch._vcad_torch` |
| `python/vcad_torch` | Python API: `Model` builder, `torch.autograd.Function`, trust-region optimizer, GPU pose/joint transforms, sim export |
| `tests/` | Gradient checks, live `nvdiffrast` inverse rendering, USD/MJCF/URDF export + MuJoCo simulation |

## Quick start

```powershell
# Rust kernel + bridge tests (no Python needed)
cargo test

# Build the Python extension (abi3 wheel, Python >= 3.10)
python -m pip install maturin
maturin build --release --out dist
pip install dist/vcad_torch-*.whl

# Python tests (nvdiffrast tests auto-skip without CUDA)
pytest -v tests/
```

```python
import math, torch, vcad_torch as vt

m = vt.Model()
r_bot, r_top, h = m.param("r_bot", 30.0), m.param("r_top", 38.0), m.param("height", 90.0)
cup = m.compile(m.revolve([(0, 0), (r_bot, 0), (r_top, h), (r_top - 4, h), (r_bot - 4, 6), (0, 6)]))

theta = cup.initial_theta(dtype=torch.float64)
verts, faces, meta = cup(theta)                 # exact B-rep -> mesh, differentiable in theta
mp = vt.mass_properties(verts * 1e-3, faces, density=1100.0)
mp["mass"].backward()                           # d(mass)/d(r_bot, r_top, height) through the B-rep

vt.export_part(cup, "out/cup", name="cup", density=1100.0)   # cup.usda, cup.xml, cup.urdf, step/
```

## What is verified

All numbers measured on an RTX 2080 SUPER (Windows, Python 3.12, Rust 1.97).

**Inverse rendering through the B-rep** (`tests/test_nvdiffrast_inverse.py`):

| Benchmark | Params | IoU | Recovery |
|---|---:|---|---|
| Filleted Boolean bracket | 6 | 0.594 → 0.9985 | all params within 0.0002–0.0167 mm |
| Hollow revolved cup + 6-DoF pose | 9 | 0.450 → 0.9996 in 0.94 s | shape ≤ 0.010 mm, pose ≤ 0.009 mm / 0.06° |
| Articulated filleted 2-link hinge | 9 | 0.419 → 0.9914 in 5.1 s | hinge angle error 0.04° |
| Tapered ruled loft + internal `.rotate()` | 5 | 0.776 → 0.9981 in 0.43 s | loft dims ≤ 0.013 mm, yaw error 0.20° |

**Gradient accuracy vs same-plan central differences** (`scripts/audit_ops.py`): `9.5e-11`–`2.8e-8` relative error across 17/19 tested ops — primitives, rolling-ball fillets, chamfers, Booleans (union / difference / intersection), parallel and trapezoidal extrude, revolve, open shells, untwisted sweeps, coplanar ruled tapered lofts, and parameterized internal `.rotate()` (via `SurfaceSeed::Rotate` across planes, cylinders, cones, spheres, tori, and rotating plane-blend tangency rows).

**Simulator export** (`tests/test_sim_export.py`): mass and inertia match closed form to `1e-10` and the Rust kernel integrator to `1e-9`; MJCF and URDF load in MuJoCo with matching masses and principal inertias; an articulated hinge simulates with joint limits respected; a free-floating hollow cup settles upright on the floor; USD stages carry UsdPhysics rigid bodies, mass, collision, an articulation root, and consistent joint frames.

### Known kernel gaps (planned work)

| Gap | Effect today |
|---|---|
| `Bilinear` / `BSpline` surfaces not supported by frozen capture | Twisted / helical sweeps raise `UnsupportedSurfaceError` |
| Second-order `lift_surface_second` does not yet handle `SurfaceSeed::Rotate` | First-order forward + reverse AD work; second-order Hessians on rotating surfaces return `UnsupportedSeed` |
| Seeding synthesis rebuilds the model `2K` times per backward pass | Filleted Boolean parts take ~135–220 ms per backward step |
| Some curved-surface Booleans (torus–cylinder, oblique cylinder–plane) degrade out of exact B-rep | Raised as `CadBuildError` (fail-closed) |

## License and attribution

Upstream vcad is © 2026 Municipal Robotics Corporation; the repository LICENSE is Apache-2.0 and the upstream kernel crates declare MIT in their Cargo metadata (kept unchanged). Code added by this fork is Apache-2.0. See [`NOTICE`](NOTICE). Depends on [`tang`](https://github.com/muni-works/tang) (MIT OR Apache-2.0) from crates.io.
