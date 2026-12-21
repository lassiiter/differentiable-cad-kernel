# SolidGrad compatibility programs for IDR

[Version 1](compatibility.py) defines two synthetic CAD programs for
[IDR's compatibility cases](https://github.com/lassiiter/inverse-differentiable-renderer/blob/fa1f9762931723e97bc95a7930c99605e6adce0a/docs/architecture/idr-continuation.md#l5-and-solidgrad-handoff).
These are proposed kernel inputs. IDR selects the build and verifies
downstream use. No photos, calibration or reconstruction scores enter
this check.

| Case | Shape in local mm | Height probes in mm |
| --- | --- | --- |
| IDR-RBOX-001 | Extruded 60 × 40 rectangle with four radius 4 corners in XY | 72, 90, 99 |
| IDR-SLOT-001 | 60 × 40 plate with a through slot between radius 4 ends centered at (21, 20) and (39, 20) | 8, 10, 11 |

Each box spans x = 0…60, y = 0…40 and z = 0…height. The slot cutter
extends from −1 to 13 mm. Its 18 mm center spacing is fixed. The
rounded box has sharp horizontal rims. Use the public `program(case)`
function and a one-element float64 tensor containing `height_mm`.
For different structural proposals build a fresh program and capture.
Keep v1 fixtures fixed when adding cases.

## Replay

In a separate validation environment with the [CPU dependencies](../../README.md#cpu-quick-start)
and CadQuery, install the candidate wheel. From the kernel root run

```sh
maturin build --locked --release --out target/review/idr-wheel
uv pip install --no-deps --reinstall target/review/idr-wheel/solidgrad-*.whl
python -I validation/idr/compatibility.py
```

The script recovers height from known mesh span in one derivative
step and checks the +10% edit. The analytic cross-section gives the
exact volume slope. The separate mesh slope must match fresh ±0.01 mm
differences within 10⁻⁸ of the section area, and the area itself
within 0.1%. Normals must remain invariant. Keep all triangle face IDs
stable over height changes. Replacing the feature by a plain block
must invalidate the signature. For direct and captured native STEP,
require one valid solid, local bounds and center of mass within
10⁻⁵ mm and relative volume error below 10⁻⁸. Assume uniform unit
density. Convert mm to metres once at the consumer boundary.

The bounds in the program span the three heights tested. Negative
topology checks and height recovery do not validate image inference,
arbitrary parameter changes, simulation or the full L5 handoff.
