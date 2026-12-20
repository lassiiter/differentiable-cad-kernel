# Shallow cones in moving sketch frames

**All ten programs pass the independent derivative check.** The [baseline](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/turn-chart-b84d0d14.json) failed four cases. At `c3ef2c0d` the [updated run](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/occt_inner/fixtures/turn_chart265.json) uses the same 64 angular segments, two height segments, central steps of 1e-5 and 5e-6 and 1e-6 threshold. The four previously failing cases have a base radius of 8 mm, a height of 18 mm, rim radii of 7.9995 or 8.0005 mm and sweeps of 360° or 227.5°.

| Maximum derivative discrepancy across all ten programs | Before | After |
| --- | ---: | ---: |
| Fresh positions | 2.65e-5 | 1.37e-09 |
| Fresh split normals | 1.80e-6 | 2.87e-10 |
| Frozen positions | 4.81e-6 | 1.3e-09 |
| Frozen split normals | 1.78e-6 | 2.87e-10 |

## What changed

The apex is 288,000 mm from the base. Subtracting apex-scale coordinates to recover a local radius or height introduced tiny displacements that finite differences amplified. On partial turns the sampled rim was already accurate, but converting the interior samples to surface coordinates and back lost precision.

The sketch now supplies the meridian. For intact revolutions the kernel recovers a nearby point on the cone axis from the seam and scalar radius. Capped material rims use the local frame after the intersection check. Interior samples interpolate their welded endpoints at capture and replay. Split normals use the same local axis with its rotational velocity. The tilt derivative rotates the actual apex of the constructed cone, avoiding a second estimate from nearly equal radii. Oblique intersections retain the general solver.

The [rigid tilt regression](../../tests/differentiation/test_shallow_cones.py) checks positions and split normals against a direct rotation, including a one-to-one corner match across rebuilds. The [independent chart](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/validation/occt_inner/turn_chart.py) also compares autograd projections against complex-step derivatives of analytical frustum formulas.

All [12 additional cases](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/occt_inner/fixtures/turn_scale265.json) passed with a different orientation and origin at 0.25×, 1× and 4× scale. The two scaled tilt tests guard the forward velocity and reverse gradient at 4×.

## Geometry controls

All ten meshes and 30 velocity and pullback checks passed in the [rates run](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/occt_inner/fixtures/turn_rates265.json). Its **workplane STEP comparison still fails on four cases**. OpenCASCADE's workplane revolution produces cylinders for those tiny tapers. The [explicit cone comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/occt_inner/fixtures/turn_reference265.json) verifies the independent reference against the frustum volume formula. All ten native STEP exports reimported as a valid single solid and passed that comparison. Both results are retained, as in [round 264](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/occt_inner/fixtures/turn264.md).

The [revolved solids suite](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/revolved-c3ef2c0d.json) passed all 30 geometry cases and 42 derivative rows. In the separate [seven-profile check](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/occt_inner/fixtures/frame265.json), the cup's moment derivative still exceeded the continuous reference tolerance at 128 segments. The [resolution check](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/occt_inner/fixtures/frame_resolution265.json) confirmed that all seven profiles pass at 256 and 512 segments.

## Reproduce on Linux

From the repository root, follow the [CPU setup](../../README.md#cpu-quick-start). The JSON records the loaded extension hash and package versions. Run the following commands after rebuilding the extension.

```bash
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
mkdir -p target/review
python validation/occt/validate_revolved_solids.py target/review/recheck.json
```

The [archived instructions](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shallow-cones.md#reproduce-on-linux) include the original complex-step comparison.
