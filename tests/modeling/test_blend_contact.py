"""A tangent generator separates the supported flat cap from its blend."""

import numpy as np
import pytest

import solidgrad as dc
from tests.occt import assert_same


def program(width):
    m = dc.Model()
    stock = m.cube(12., width, 8.).fillet(m.param("round", 2.5))
    cutter = m.cylinder(m.param("b", 1.), 10., segments=48).translate(m.param("u", 4.), width/2, -1.)
    return m.compile(stock.difference(cutter))


@pytest.mark.parametrize("penetration", [0., .0001, .001, .01])
def test_cut_into_a_round(tmp_path, penetration):
    p = program(16.)
    x = [2.5, 1., 3.5-penetration]
    if penetration == 0.:
        # The drill touches the round and stays in the flat part.
        m = dc.Model()
        whole = m.compile(m.cube(12., 16., 8.).fillet(2.5)).capture([]).plate_moments()[0]
        got = p.capture(x, circle_segments=48).plate_moments()[0]
        assert got == pytest.approx(whole-8.*np.pi, rel=1e-10)
        return

    def reference(cq):
        w = cq.Workplane().box(12., 16., 8., centered=False).edges().fillet(2.5)
        return w.cut(cq.Workplane().circle(1.).extrude(10.).translate((x[2], 8., -1.)))

    assert_same(p, x, reference, tmp_path/"part.step")


@pytest.mark.parametrize("width", [10., 16.])
@pytest.mark.parametrize("gap", [.001, .00001])
def test_flat_cap_bore_does_not_follow_adjacent_round(width, gap):
    p = program(width)
    x = [2.5, 1., 3.5+gap]
    h = p.capture(x, circle_segments=48)
    assert h.analytical_seeding_stats()["local_probe_steps"] == 0
    v = np.frombuffer(h.vertices_f64_bytes()).reshape(-1, 3)
    radial = v[:, :2]-[x[2], width/2]
    inside = np.abs(np.linalg.norm(radial, axis=1)-1.) < 1e-9
    assert inside.sum() > 48
    for i, wanted in enumerate((np.zeros_like(radial[inside]), radial[inside], np.tile([1., 0.], (inside.sum(), 1)))):
        velocity = np.frombuffer(h.forward_velocities_bytes(i)).reshape(-1, 3)
        np.testing.assert_allclose(velocity[inside, :2], wanted, atol=1e-9, rtol=0)
