"""Through-bores need a positive web to carry independent rim constraints."""

import numpy as np
import pytest

import dcad as dc


def model(gap, rounded=False, reverse=False):
    m = dc.Model()
    stock = m.cube(12., m.param("width", 10.), 8.)
    if rounded:
        stock = stock.fillet(1.25)
    a = m.cylinder(m.param("a", 1.), 10.).translate(5., m.param("v", 5.), -1.)
    b = m.cylinder(1., 10.).translate(m.param("u", 7.+gap), 5., -1.)
    for tool in ((b, a) if reverse else (a, b)):
        stock = stock.difference(tool)
    return m.compile(stock)


@pytest.mark.parametrize("rounded,reverse", [(False, False), (True, True)])
@pytest.mark.parametrize("gap", [0., -1e-5, -.001, -.01, -.1, -.5])
def test_unresolved_bore_pair_fails_before_capture_and_step(tmp_path, gap, rounded, reverse):
    p = model(gap, rounded, reverse)
    x = [10., 1., 5., 7.+gap]
    with pytest.raises(dc.CadBuildError, match="uncertified.*Cylinder"):
        p.capture(x)
    with pytest.raises(dc.CadBuildError, match="uncertified.*Cylinder"):
        p.export_step(x, tmp_path/"unsafe.step")


@pytest.mark.parametrize("gap", [.5, .001, .0001, .00001])
def test_clear_bore_web_carries_the_edited_rim(gap):
    p = model(gap)
    x = [10., 1., 5., 7.+gap]
    base = p.capture(x, circle_segments=48)
    for i in range(4):
        ends = []
        for sign in (1, -1):
            y = x.copy()
            y[i] += sign*1e-6
            fresh = p.capture(y, circle_segments=48)
            assert base.same_mesh_layout(fresh)
            ends.append(np.frombuffer(fresh.vertices_f64_bytes()))
        v = np.frombuffer(base.forward_velocities_bytes(i))
        np.testing.assert_allclose(v, (ends[0]-ends[1])/2e-6, atol=1e-7, rtol=0)
