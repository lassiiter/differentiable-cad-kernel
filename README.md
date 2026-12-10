# vcad-torch

Differentiable frozen-topology B-rep CAD bridge connecting [`muni-works/vcad`](https://github.com/muni-works/vcad) (`vcad-kernel-diff`) and [`muni-works/tang`](https://github.com/muni-works/tang) directly into PyTorch (`torch.autograd.Function`) and `nvdiffrast.backward()`.

## Architecture

- **Pure-Rust CAD DAG + Reverse-Mode VJP (`crates/vcad-torch-core`)**:
  - Compiles Python-authored parametric CAD graphs (`Model` / `SolidRef` / `Expr`) into a native Rust AST with zero Python GIL callbacks during optimization.
  - Builds exact B-rep solids via `vcad-kernel` (fail-closed: Boolean degradation to mesh-CSG raises `CadBuildError` instead of corrupting gradients).
  - Captures frozen tessellation plans (`vcad_kernel_tessellate::frozen::capture_plan`) and computes exact reverse-mode gradients in one O(N_nodes) seam pullback (`evaluate_with_pullback`) contracted against `rayon`-parallelized, subtree-cached surface seedings (`synthesize_seeding`).
- **PyO3 Extension (`crates/vcad-torch-py`)**: Thin `abi3-py3.10` extension (`vcad_torch._vcad_torch`) exposing typed exceptions (`TopologyChangedError`, `UnsupportedSurfaceError`, `CadBuildError`, `DiffError`), binary vertex/face buffers, topology signatures, and ISO 10303-21 STEP export.
- **Pythonic CAD API + PyTorch Autograd (`python/vcad_torch`)**:
  - `Model`, `SolidRef`, `Expr` builder (so users and VLMs write Python instead of `.loon`).
  - `BRepDiffFunction(torch.autograd.Function)` wiring GPU `nvdiffrast.backward()` vertex cotangents `dL/dV` straight into Rust `evaluate_with_pullback` → `dL/dtheta`.
  - `TrustRegionAdam` outer loop with box clamping, topology-signature tracking, and step backtracking.
  - GPU-native differentiable 6-DoF rigid transforms (`apply_rigid_transform`) and articulated revolute joints (`apply_revolute_joint`).
  - Exporters for exact B-rep `.step`, binary `.stl`, `.urdf`, and OpenUSD `.usda`/`.usd`.

## Verified Benchmarks (RTX 2080 SUPER, Python 3.12, Rust 1.97.1 Release)

### Live `nvdiffrast.backward()` Multi-View Silhouette Inverse Rendering

| Benchmark | Parameters | Views | IoU (Init → Final) | Wall Time | Recovered Error |
|---|---|---:|---|---:|---|
| **Filleted Boolean Bracket** (`cube().fillet() - cylinder()`) | 6 (`sx, sy, sz, r_fillet, r_hole, hole_x`) | 10 | `0.5940 → 0.9994` | `42.2 s` (100 steps) | `0.0014–0.0030 mm` across all 6 params (`r_fillet`: `1.501` vs `1.500`, `r_hole`: `2.102` vs `2.100`, `hole_x`: `6.803` vs `6.800`) |
| **Hollow Revolved Tapered Cup + 6-DoF Pose** | 9 (`r_bot, r_top, height` + `trans, rot`) | 8 | `0.4503 → 0.9990` | `1.01 s` (100 steps) | Shape `≤ 0.031 mm`, trans `≤ 0.020 mm`, rot `≤ 0.12°` |
| **Articulated Filleted 2-Link Hinge** | 9 (base `w,d,h,r_f` + lid `w,d,h,r_f` + `angle`) | 6 | `0.4185 → 0.9903` | `5.52 s` (85 steps) | Hinge angle `107.71°` vs `108.00°` (`0.29°` err), link dims `≤ 0.066 mm` |

### Empirical Capability Matrix (`scripts/audit_ops.py` vs Same-Plan Central FD)

| Operation | Status | Max Rel Error | Forward / Backward | Notes |
|---|---|---:|---:|---|
| `cube`, `cylinder`, `sphere`, `cone`, `torus` | Exact | `9.5e-11 – 2.1e-9` | `0.2–0.5 ms` / `0.1–0.9 ms` | Analytic quadrics & torus |
| `fillet_all` (rolling-ball blends + corner spheres) | Exact | `1.18e-9` | `13.4 ms` / `12.0 ms` | 6 Plane + 12 Cyl + 8 Sphere |
| `chamfer_all` | Exact | `5.86e-10` | `0.35 ms` / `0.41 ms` | 26 Plane |
| `union`, `difference`, `intersection` (analytic pairs) | Exact | `7.9e-10 – 5.5e-9` | `12.8–34.8 ms` / `14.1–35.8 ms` | Exact frozen rim & carry velocity |
| `extrude` (parallel-wall polygon) | Exact | `7.70e-10` | `0.11 ms` / `0.14 ms` | Analytic planes |
| `revolve` (hollow tapered vessel) | Exact | `1.30e-8` | `1.17 ms` / `1.33 ms` | Analytic planes + cones |
| `shell_open` (hollowed box) | Exact | `3.30e-10` | `0.27 ms` / `0.30 ms` | Offset planes |
| `sweep_circle` (untwisted planar sweep) | Exact | `5.04e-10` | `34.4 ms` / `39.5 ms` | Emits planar strips |
| GPU 6-DoF rigid pose & articulated revolute joints | Exact | `< 1e-4` | GPU-native | Composes with B-rep autograd |
| **Upstream gap 1:** Surface-normal/axis tilt (`loft` taper, internal `rotate`) | **Unsupported in upstream `vcad-kernel-diff`** | — | — | `SurfaceSeed` currently lacks normal/axis angular-velocity seeds; use GPU `apply_rigid_transform` / `apply_revolute_joint` for rigid/articulated rotations |
| **Upstream gap 2:** Twisted `Bilinear`/`BSpline` sweeps (`sweep_helix`) | **Raises `UnsupportedSurfaceError`** | — | — | `capture_plan` rejects `Bilinear`/`BSpline` cleanly |
| **Upstream gap 3:** Torus–cylinder Booleans | **Raises `CadBuildError`** | — | — | `vcad-kernel-booleans` degrades out of exact B-rep; caught fail-closed |

## Setup & Reproduction

Expects sibling fork [`lassiiter/vcad`](https://github.com/lassiiter/vcad) at `../vcad` (cloned automatically by `scripts/fetch_third_party.ps1`).

```powershell
# 1. Ensure sibling ../vcad fork and pinned third_party/tang are present
.\scripts\fetch_third_party.ps1

# 2. Run pure-Rust core tests
cargo test -p vcad-torch-core -- --nocapture

# 3. Build the abi3 release wheel via maturin
.\.build-venv\Scripts\maturin.exe build --release -i <path-to-python3.12> --out dist

# 4. Run gradcheck, RTX nvdiffrast inverse-rendering tests, and 18-op audit
pytest -v -s tests/
python scripts/audit_ops.py
```

## License & Attribution

Licensed under the Apache License, Version 2.0 (see `LICENSE` and `NOTICE`).
Wraps upstream `muni-works/vcad` (Apache 2.0) and `muni-works/tang` (MIT OR Apache-2.0).
