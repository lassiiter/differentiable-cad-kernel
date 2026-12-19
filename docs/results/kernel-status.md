# Kernel validation at `b84d0d14`

**The original revolution and pose regression passes.** The remaining reproducible issue is sensitivity to very small changes in tilt on almost cylindrical cones. These are separate tests with different profiles and tolerances.

| CPU check | Result | Evidence |
| --- | --- | --- |
| Python tests | 28 passed, 5 CUDA tests skipped | [Test suite](../../tests) |
| Revolved solids and controls | 30/30 mesh and STEP cases passed, including all 21 full revolutions | [Recheck data](revolved-b84d0d14.json) · [Original failure](revolved-solids.md) |
| Cup derivatives | 42/42 parameter rows passed across three scales and both internal and external pose | [Reproducer](../../scripts/validate_revolved_solids.py) |
| Moving revolutions | Analytical projections passed on all ten programs. Four exceeded the finite difference tolerance. | [Round 264](occt_inner/fixtures/turn264.md) · [CPU recheck](turn-chart-b84d0d14.json) |

The first geometry comparison checks STEP reimport as one valid solid, volume and centroid. It also checks mesh mass properties. It cannot certify arbitrary surfaces or prove that a fitted model matches a photograph. For a new part, reimport both the fitted and edited exports and check feature placement as well as validity.

## Next kernel investigation

Use an 8 mm base radius, 18 mm height and a rim radius of 7.9995 or 8.0005 mm. Both full and 227.5° turns exceed the 1e-6 tolerance. At a tilt step of 5e-6 radians, the largest fresh position derivative discrepancy is about 2.65e-5. The independent complex-step projections agree with autograd within tolerance.

Compare a direct rigid transform against rebuilt and frozen coordinates **before** differencing. Check sample correspondence and trace the first divergence through cone projection and rim evaluation. Keep the original tolerance and include the steeper cones as controls. The discrepancy alone does not establish an autograd defect.

## Reproduce on Linux

Use the [CPU setup](../../README.md#cpu-quick-start) from the repository root. The recorded run used Python 3.12.14, CPU PyTorch 2.16.0 and CadQuery 2.8.0. Each JSON records the extension hash. Write new results under `target/` to preserve the committed experiments.

```bash
mkdir -p target/review
python scripts/validate_revolved_solids.py target/review/revolved.json
PYTHONPATH=validation/occt_inner RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python - <<'PY'
from pathlib import Path
import shutil
import turn_chart

out = Path("target/review")
shutil.copyfile(turn_chart.OUT / "turn_rates264.json", out / "turn_rates264.json")
turn_chart.OUT = out
print("All chart checks passed:", turn_chart.run("264"))
PY
```

The first script should exit successfully. The chart prints `False` for the recorded revision. Inspect the per-case results in `target/review/turn_chart264.json` to distinguish threshold failures from exceptions.
