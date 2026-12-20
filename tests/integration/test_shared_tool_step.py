"""Check ordinary and captured B-reps with an independent STEP reader."""
import math

import pytest

from benchmarks.gradients.architecture import control


@pytest.mark.parametrize("r,x", [(1.5, 4.), (1.2, 5.5)])
def test_shared_tool_step_after_edit(tmp_path, r, x):
    cq = pytest.importorskip("cadquery")
    program = control("shared_tool")
    path = program.export_step([r, x], tmp_path / "direct.step")
    captured = program.capture([r, x]).export_step_bytes()
    assert captured == path.read_bytes()
    part = cq.importers.importStep(str(path)).val()
    assert part.isValid() and len(part.Solids()) == 1
    assert math.isclose(part.Volume(), 1200 - 12 * math.pi * r**2, rel_tol=1e-9)
    box = part.BoundingBox()
    assert (box.xmin, box.ymin, box.zmin, box.xmax, box.ymax, box.zmax) == pytest.approx(
        (0, 0, 0, 20, 10, 6), abs=1e-6
    )
    walls = [face for face in part.Faces() if face.geomType() == "CYLINDER"]
    assert len(walls) == 2
    for wall, cx in zip(sorted(walls, key=lambda f: f.Center().x), (x, 20 - x)):
        assert wall.Center().toTuple() == pytest.approx((cx, 5, 3), abs=1e-8)
        assert math.isclose(wall.Area(), 12 * math.pi * r, rel_tol=1e-9)
