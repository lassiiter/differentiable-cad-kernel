# Programs that IDR depends on

[`compatibility.py`](compatibility.py) holds two small parts that
[IDR](https://github.com/lassiiter/inverse-differentiable-renderer) uses to check a new SolidGrad
build. Both have one dimension, `height_mm`.

| Case | Shape in mm | Heights tested |
| --- | --- | --- |
| IDR-RBOX-001 | 60 × 40 box with four rounded corners of radius 4 | 72, 90, 99 |
| IDR-SLOT-001 | 60 × 40 plate with a through slot, ends of radius 4 centered at (21, 20) and (39, 20) | 8, 10, 11 |

Build and install a wheel, then run the check from the repository root:

```bash
maturin build --locked --release --out target/review/idr-wheel
uv pip install --no-deps --reinstall target/review/idr-wheel/solidgrad-*.whl
python -I validation/idr/compatibility.py
```

It checks that:

- the height can be recovered from the mesh, and a 10% edit works
- mesh and solid gradients match rebuilt parts
- face numbers and normals stay the same as the height changes
- replacing the part by a plain block is noticed
- the STEP files hold one valid solid with the right size, volume and center

Do not change these two cases. Add new ones beside them. Passing says nothing about photo
reconstruction itself.
