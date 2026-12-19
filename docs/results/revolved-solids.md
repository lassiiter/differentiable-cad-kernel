# Revolved solids and pose derivatives at `89313c1d`

> **Historical result.** The [recheck at `b84d0d14`](kernel-status.md) passed all 30 mesh and STEP cases and all 42 derivative rows. The failure analysis below describes the earlier build.

**Use an independent STEP import check before releasing a revolved model. For this cup, apply rigid pose after CAD evaluation.** The tested mesh volumes and centroids agree with OpenCASCADE, yet all 21 full-revolution STEP files failed the single-valid-solid check. Internal CAD pose derivatives also disagreed with fresh rebuilds. This report documents those failures. No kernel changes or replacement exports are part of the test.

[Raw measurements](revolved-solids.json) · [Executable CPU comparison](../../scripts/validate_revolved_solids.py)

## STEP and mesh checks

At each of 0.25×, 1× and 4×, the script constructs a dcad model and an independent OpenCASCADE solid using the same dimensions. Each OpenCASCADE reference must be valid and contain one solid. Native STEP files are reimported through CadQuery. Invalid imports are excluded from physical measurements and counted as failures.

| Native construction | Mesh volume and centroid | Valid STEP and matching mass properties | Zero-length STEP vectors per file |
| --- | ---: | ---: | ---: |
| Box, primitive cylinder and primitive frustum | 9/9 | 9/9 | 0 |
| Full revolution of a cylinder or frustum profile | 6/6 | 0/6 | 4 |
| Open-ended cylindrical tube | 3/3 | 0/3 | 6 |
| Straight, flared, tilted flared and narrowing cups | 12/12 | 0/12 | 7 |

The 96-segment meshes had at most 0.0714% relative volume error and less than 6e-9 mm centroid error. These measures do not certify surface fidelity. Mesh limits were 0.1% and 0.01 mm times scale. STEP limits were 1e-6 relative volume and 1e-5 mm times scale.

### Minimal failure

In the following reproducer the revolution returns one invalid solid. Using `model.cylinder(25, 78)` in the same program returns one valid solid. The revolved file contains four zero-length line vectors and no `CIRCLE` entities. The primitive file has four circles. The tube and cup imports each contain two solids. Inspect the boundary loops at the revolution seam before trusting the writer's success status.

```python
from pathlib import Path
import cadquery as cq
import dcad

model = dcad.Model()
profile = [(0, 0), (25, 0), (25, 78), (0, 78)]
program = model.compile(model.revolve(profile))
path = program.export_step(program.initial_theta(), Path("cylinder.step"))
solid = cq.importers.importStep(str(path)).val()
print(len(solid.Solids()), solid.isValid())
```

## Rigid pose and optimization

The flared cup has 25 and 37 mm outer radii, 78 mm height, a 2.6 mm radial wall and a 4 mm floor at 1×. Rotate it 13° about X, then translate it by (7, −3, 4) mm. One test uses dcad model operations. The other uses `dcad.apply_rigid_transform` on the returned vertices and rotates the split normals without translating them. The base objective values agree within 3e-11. Both evaluations use float64 on CPU.

| Pose placement | Frozen central differences | Fresh central differences | OpenCASCADE central differences |
| --- | ---: | ---: | ---: |
| Internal CAD operations | 84/84 | 66/84 | 60/63 |
| After CAD forward | 84/84 | 84/84 | 63/63 |

Each cell counts parameter–objective pairs across all scales. A pair passes only when **all three** step sizes agree with autograd. The five shape multipliers passed throughout. X translation and X tilt account for all failing pairs.

* Translating an entire solid should leave its normals unchanged. The internal derivative of the mean squared normal projection with respect to the X translation multiplier was **0.00319547**. Frozen finite differences matched it. Rebuilding gave −1.22e-7 at step 5e-5. The external pose path gave zero.
* Rotating about X should leave the X centroid unchanged. The normalized internal derivative was **0.00131842**. OpenCASCADE and the external pose derivative were effectively zero. Six fresh-build mismatches per scale show why checking only a frozen capture can miss pose errors. The precise kernel cause is still open.

The seven unitless multipliers scale the two radii, height, wall, floor, X translation and X angle. Objectives are mesh volume divided by 100,000 after undoing scale, the X and Z centroids divided by 100 after undoing scale, and the average squared projection of split triangle-corner normals onto (0.31, −0.43, 0.83). OpenCASCADE supplies the first three objectives. Fresh rebuilds require the original topology signature. Their central steps and the OpenCASCADE steps are 1e-5, 5e-5 and 1e-4. Larger perturbations lost node correspondence on frozen evaluations, so those use 1e-7, 2e-7 and 4e-7. Absolute and relative tolerances are 2e-5 and 2e-4 for dcad comparisons, 5e-4 and 0.002 for the independent solid comparisons.

## Reproduction

The tested native extension was built at `89313c1d`. The CPU audit used CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1. The JSON includes package versions and the extension SHA-256. Use a Python environment with the tested dcad wheel, CadQuery, Torch and NumPy. From the CAD checkout, the local setup used the renderer virtual environment with the isolated wheel installation first on the Python path.

```powershell
$env:CUDA_VISIBLE_DEVICES = "-1"
$env:OMP_NUM_THREADS = "1"
$env:PYTHONPATH = (Resolve-Path target/layer/pkg).Path
& ../inverse-differentiable-renderer/.venv/Scripts/python.exe scripts/validate_revolved_solids.py target/revolved-solids.json
```

The original run exited **1** after writing the report. The 27 failing comparisons consist of 21 STEP imports and six grouped pose-parameter failures. A repeat run reproduced all classifications. Small numerical differences remained between runs. The script will exit zero only if all checks pass.
