"""A tangent generator separates the supported flat cap from its blend."""

import numpy as np
import pytest

import solidgrad as dc


def program(width):
    m = dc.Model()
    stock = m.cube(12., width, 8.).fillet(m.param("round", 2.5))
    cutter = m.cylinder(m.param("b", 1.), 10., segments=48).translate(m.param("u", 4.), width/2, -1.)
    return m.compile(stock.difference(cutter))


@pytest.mark.parametrize("penetration", [0., .0001, .001, .01])
def test_cut_into_quarter_cylinder_cannot_silently_return_a_chord(tmp_path, penetration):
    p = program(16.)
    x = [2.5, 1., 3.5-penetration]
    with pytest.raises(dc.CadBuildError, match="uncertified.*Cylinder"):
        p.capture(x, circle_segments=48)
    with pytest.raises(dc.CadBuildError, match="uncertified.*Cylinder"):
        p.export_step(x, tmp_path/"invalid.step")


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
