# Python extension signature and cone derivative check

The [original stub](bindings_before101.json) at `ef5d5b6c` used a nonexistent `forward_velocities_f64_bytes` method and omitted `TopologySignature.as_tuple`. It also left the `_bytes` suffix off the gradient keyword names of both reverse calls. The [corrected stub](bindings101.json) matches the same extension on all 34 public members checked. The [audit](../../../../validation/occt_inner/bindings.py) checks public classes, properties, method names, named parameters and defaults. It does not verify all Python types or return annotations.

For the [renderer cone](../rulings/README.md), the audit also calls the methods by keyword on the CPU. The mean radial distance of the 194 vertices has derivatives (96/194, 96/194, 0) for radii of 32 and 33 mm and height of 97 mm. Autograd agreed within 1e−9. Direct forward velocities contracted against seeded weights agree with the position pullback, and the position plus split-normal pullback agrees with autograd, both within 1e−8.

Each JSON error vector records absolute discrepancies against fresh central differences in this order.

| Observable | Maximum at steps 0.001 and 0.0005 mm |
|---|---:|
| Analytic mean-radius partial | 1.26e−11 |
| Per-coordinate forward velocity | 5.57e−10 |
| Weighted position partial | 2.99e−9 |
| Weighted position and normal partial | 2.99e−9 |

Use the [build 101 command](mug_commands101.json) from the CAD root. The following PowerShell command checks the current source stub. For the original result run the same script against the parent stub with the output filename `bindings_before101.json`. That check exits 1 on the mismatches.

```powershell
$env:RAYON_NUM_THREADS = '2'
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg101).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
 & $python -B -u validation/occt_inner/bindings.py docs/results/occt_inner/fixtures/bindings101.json
```
