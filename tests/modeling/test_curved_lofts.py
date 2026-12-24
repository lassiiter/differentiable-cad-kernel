"""Lofts between curved sketches: measurements, rates, meshes, STEP files and refusals."""

import math

import pytest
import torch

import solidgrad as sg
from tests.shapes import check

cq = pytest.importorskip("cadquery")
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps


def leaning(m, x, z, degrees):
    """A sketch at a point of the plane y = 0 whose normal leans from z towards x."""
    s, c = math.sin(math.radians(degrees)), math.cos(math.radians(degrees))
    return m.sketch(origin=(x, 0., z), x_dir=(c, 0., -s))


def volume_read_back(program, values, path):
    program.export_step(values, path)
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    found = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, found, 1e-11)
    return found.Mass()


def test_ruled_loft_between_circles_is_a_cone(tmp_path):
    m = sg.Model()
    r, h = m.param("r", 5.), m.param("h", 9.)
    p = m.compile(m.loft([m.sketch().circle(0., 0., r), m.sketch(origin=(1., 0., h)).circle(0., 0., 2.)]))
    base = check(p, [5., 9.], segments=48)
    exact = math.pi*9/3*(25+10+4)
    assert base.plate_moments()[0] == pytest.approx(exact, rel=1e-10)
    assert volume_read_back(p, [5., 9.], tmp_path/"cone.step") == pytest.approx(exact, rel=1e-7)


def spout(m, r):
    path = [(0., 0., 60.), (5., 4., 45.), (8., 8., 20.), (11., 12., 40.)]
    radii = [r, r*.8, r*.6, r*.5]
    return m.loft([leaning(m, *at).circle(0., 0., q) for at, q in zip(path, radii)], smooth=True)


def test_smooth_spout_joins_a_turned_pot(tmp_path):
    m = sg.Model()
    r = m.param("r", 2.)
    p = m.compile(spout(m, r))
    base = check(p, [2.], segments=48)
    back = volume_read_back(p, [2.], tmp_path/"spout.step")
    assert back == pytest.approx(base.plate_moments()[0], rel=1e-6)

    m = sg.Model()
    r, belly = m.param("r", 2.), m.param("belly", 9.)
    body = m.sketch(y_dir=(0., 0., 1.)).move_to(0., -6.).line_to(5., -6.).spline_to(
        [(belly, 0.), (5., 7.)]).line_to(0., 7.).close().revolve()
    pot = m.compile(body | spout(m, r).translate(6., 0., -1.))
    base = check(pot, [2., 9.], segments=48, atol=1e-4)
    back = volume_read_back(pot, [2., 9.], tmp_path/"pot.step")
    assert back == pytest.approx(base.plate_moments()[0], rel=1e-6)


def test_section_kinds_can_be_mixed(tmp_path):
    m = sg.Model()
    w, r = m.param("w", 8.), m.param("r", 3.)
    egg = [(3., 0.), (1., 2.), (-2., 1.5), (-2.5, -1.), (.5, -2.)]
    p = m.compile(m.loft([
        m.sketch().rect(-w/2, -3., w, 6.),
        m.sketch(origin=(0., 0., 6.)).circle(0., 0., r),
        m.sketch(origin=(1., 0., 11.)).closed_spline(egg),
    ], smooth=True))
    base = check(p, [8., 3.], segments=48)
    back = volume_read_back(p, [8., 3.], tmp_path/"mixed.step")
    assert back == pytest.approx(base.plate_moments()[0], rel=1e-6)


def test_sections_can_have_other_numbers_of_corners(tmp_path):
    m = sg.Model()
    side, h = m.param("side", 4.), m.param("h", 5.)
    foot = m.sketch().rect(-side/2, -side/2, side, side)
    top = m.sketch(origin=(0., 0., h)).move_to(3., .2)
    for x, y in [(1., 2.5), (-2., 2.), (-2.5, -1.), (.5, -3.), (3., .2)]:
        top = top.line_to(x, y)
    p = m.compile(m.loft([foot, top]))
    base = check(p, [4., 5.])
    # Four walls and five are divided by the corners that face them.
    assert len(p.faces([4., 5.])) == 2+4+5
    read = volume_read_back(p, [4., 5.], tmp_path/"loft.step")
    assert base.plate_moments()[0] == pytest.approx(read, rel=1e-9)


def test_lofts_that_do_not_work_are_explained():
    m = sg.Model()
    up = lambda: m.sketch(origin=(0., 0., 5.))
    with pytest.raises(ValueError, match="holes"):
        m.loft([m.sketch().rect(0., 0., 4., 4.).circle_hole(2., 2., 1.), up().rect(0., 0., 4., 4.)])
    # A tube that turns back through itself between its sections.
    bow = [(0., 0., 45.), (8., 8., 0.), (0., 13., -90.), (-8., 8., -180.), (0., 0., -225.), (8., -8., -225.)]
    m = sg.Model()
    p = m.compile(m.loft([leaning(m, *at).circle(0., 0., 1.) for at in bow], smooth=True))
    with pytest.raises(sg.CadBuildError, match="cross or touch"):
        p.integrals(p.initial_theta(dtype=torch.float64))
