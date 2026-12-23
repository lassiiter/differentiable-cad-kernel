"""A ball face with corners that point into it, read back from STEP."""
import pytest

import solidgrad as dc
from tests.occt import assert_same


@pytest.mark.parametrize("corner", [(0., 0., 0.), (-2., 1., 0.)])
@pytest.mark.parametrize("turn", [0., 31.])
def test_ball_without_a_corner(corner, turn, tmp_path):
    m = dc.Model()
    r = m.param("radius", 5.)
    part = (m.sphere(r)-m.cube(9., 9., 9.).translate(*corner)).rotate(turn, 0., 2.*turn)

    def reference(cq):
        ball = cq.Workplane().sphere(5.)
        return ball.cut(cq.Workplane().box(9., 9., 9., centered=False).translate(corner))

    assert_same(m.compile(part), [5.], reference, tmp_path/"ball.step")
