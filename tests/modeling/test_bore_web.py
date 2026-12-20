"""Through-bores need a positive web to carry independent rim constraints."""

import numpy as np
import pytest

import solidgrad as dc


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


def test_unequal_diagonal_bores_keep_triangle_order():
    # A cap with identical oriented triangles was returned in a different
    # order on both signed edits. This also renumbered split normals.
    m = dc.Model()
    stock = m.cube(12., 10., 8.).fillet_edges(1.25, near=(0., 0., 4.))
    a = m.cylinder(m.param("radius", .8252336298767633), 10., segments=48)
    b = m.cylinder(.7174053430111219, 10., segments=48)
    first = stock.difference(a.translate(6.534356367067565, 5.557806251794342, -1.))
    cut = first.difference(b.translate(5.465643632932435, 4.442193748205658, -1.))
    p = m.compile(cut.rotate(-31.226929688749475, 0., 0.).rotate(0., 0., -36.03192356380125)
                  .translate(-3.5741494235010443, -.4752328823744154, -1.2134915127067658))
    r = .8252336298767633
    base = p.capture([r], circle_segments=24)
    for sign in (-1., 1.):
        fresh = p.capture([r+sign*5e-6], circle_segments=24)
        assert base.same_mesh_layout(fresh)
