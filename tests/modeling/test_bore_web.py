"""Through-bores need a positive web to carry independent rim constraints."""

import math

import pytest

import solidgrad as dc
from tests.shapes import check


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
def test_touching_bores(tmp_path, rounded, reverse):
    p = model(0., rounded, reverse)
    x = [10., 1., 5., 7.]
    whole = p.capture([10., 1., 5., 8.5]).plate_moments()[0]
    assert p.capture(x).plate_moments()[0] == pytest.approx(whole, rel=1e-10)
    p.export_step(x, tmp_path/"touching.step")
    cq = pytest.importorskip("cadquery")
    part = cq.importers.importStep(str(tmp_path/"touching.step")).val()
    assert part.Volume(1e-10) == pytest.approx(whole, rel=1e-7)


@pytest.mark.parametrize("rounded,reverse", [(False, False), (True, True)])
@pytest.mark.parametrize("gap", [-1e-5, -.001, -.01, -.1, -.5])
def test_overlapping_bores_open_into_each_other(gap, rounded, reverse):
    p = model(gap, rounded, reverse)
    x = [10., 1., 5., 7.+gap]
    base = p.capture(x, circle_segments=48)
    whole = p.capture([10., 1., 5., 8.5]).plate_moments()[0]
    half = .5*(2.+gap)
    lens = 2.*(math.acos(half)-half*math.sqrt((1.-half)*(1.+half)))
    assert base.plate_moments()[0] == pytest.approx(whole+8.*lens, rel=1e-9)
    # Moving the second bore away closes the lens by the length of its chord.
    chord = 2.*math.sqrt((1.-half)*(1.+half))
    assert base.plate_moments_jacobian()[3][0] == pytest.approx(-8.*chord, rel=1e-7, abs=1e-9)


@pytest.mark.parametrize("gap", [.5, .001, .0001, .00001])
def test_clear_bore_web_carries_the_edited_rim(gap):
    p = model(gap)
    x = [10., 1., 5., 7.+gap]
    check(p, x, segments=48, step=min(1e-6, .01*gap))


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
