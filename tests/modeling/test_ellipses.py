"""Parts with ellipses have the volumes of the textbook, and their rates agree with rebuilds."""
from math import cos, pi, radians, sin

import pytest
import torch

import solidgrad as sg
from tests.shapes import check


def volume(program, values):
    return program.capture([float(x) for x in values]).plate_moments()[0]


def read_back(program, values, path):
    """Volumes of the exported file, read here and by Open CASCADE."""
    cq = pytest.importorskip("cadquery")
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    program.export_step(values, path)
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid()
    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, g, 1e-11)
    m = sg.Model()
    part, = sg.read_step(path)
    return [g.Mass(), volume(m.compile(m.add(part)), [])]


def test_turned_ellipse_extruded_aslant(tmp_path):
    m = sg.Model()
    a, b, turn = m.param("a", 5.), m.param("b", 2.), m.param("turn", 25.)
    p = m.compile(m.sketch().ellipse(1., -2., a, b, rotation_deg=turn).extrude((1., .5, 3.)))
    check(p, [5., 2., 25.])
    assert volume(p, [5, 2, 25]) == pytest.approx(30*pi, rel=1e-9)
    assert read_back(p, [5., 2., 25.], tmp_path/"a.step") == pytest.approx([30*pi]*2, rel=1e-8)


def test_equal_radii_make_a_circle():
    m = sg.Model()
    r = m.param("r", 3.)
    p = m.compile(m.sketch().ellipse(0., 0., r, r, rotation_deg=10.).extrude(2.))
    check(p, [3.], mesh=.02)
    assert volume(p, [3]) == pytest.approx(18*pi, rel=1e-13)


def test_elliptical_arcs_next_to_lines(tmp_path):
    """A slot with half ellipses as ends, and a quarter of a turned ellipse."""
    m = sg.Model()
    a, w = m.param("a", 2.), m.param("w", 6.)
    slot = m.sketch().move_to(0., -1.5).line_to(w, -1.5).ellipse_arc_to(
        w, 1.5, center=(w, 0.), radii=(a, 1.5)).line_to(0., 1.5).ellipse_arc_to(
        0., -1.5, center=(0., 0.), radii=(a, 1.5)).close()
    p = m.compile(slot.extrude(2.))
    check(p, [2., 6.])
    exact = 2*(3*6+pi*2*1.5)
    assert volume(p, [2, 6]) == pytest.approx(exact, rel=1e-9)
    assert read_back(p, [2., 6.], tmp_path/"slot.step") == pytest.approx([exact]*2, rel=1e-8)

    m = sg.Model()
    a, t = m.param("a", 4.), m.param("t", 30.)
    c, s = sg.cos(t*pi/180), sg.sin(t*pi/180)
    quarter = m.sketch().move_to(0., 0.).line_to(-1.5*s, 1.5*c).ellipse_arc_to(
        a*c, a*s, center=(0., 0.), radii=(a, 1.5), rotation_deg=t, ccw=False).close()
    p = m.compile(quarter.extrude(1.))
    check(p, [4., 30.])
    assert volume(p, [4, 30]) == pytest.approx(pi*4*1.5/4, rel=1e-9)


@pytest.mark.parametrize("angle", [360., 80.])
def test_ellipse_turned_about_a_line(angle, tmp_path):
    m = sg.Model()
    a, r = m.param("a", 2.), m.param("r", 5.)
    p = m.compile(m.sketch(y_dir=(0., 0., 1.)).ellipse(r, 0., a, 1., rotation_deg=20.).revolve(angle))
    if angle < 360:
        check(p, [2., 5.], segments=32, mesh=.02)
    exact = radians(angle)*5*pi*2
    assert volume(p, [2, 5]) == pytest.approx(exact, rel=1e-9)
    assert read_back(p, [2., 5.], tmp_path/"ring.step") == pytest.approx([exact]*2, rel=1e-7)


@pytest.mark.parametrize("smooth", [False, True])
def test_loft_between_ellipses(smooth, tmp_path):
    m = sg.Model()
    a, h = m.param("a", 4.), m.param("h", 5.)
    p = m.compile(m.loft([m.sketch().ellipse(0., 0., a, 2.), m.sketch(origin=(1., 0., h)).ellipse(0., 0., 1., 3.)],
                         smooth=smooth))
    check(p, [4., 5.])
    exact = pi*5*((4*2+1*3)/3+(4*3+1*2)/6)
    assert volume(p, [4, 5]) == pytest.approx(exact, rel=1e-9)
    assert read_back(p, [4., 5.], tmp_path/"loft.step") == pytest.approx([exact]*2, rel=1e-7)


def test_ellipse_swept_around_a_bend():
    m = sg.Model()
    a, r = m.param("a", 1.5), m.param("r", 6.)
    way = m.path().line_to(0., 0., 3.).arc_to(r, 0., r+3., through=(r-r*cos(pi/4), 0., 3.+r*sin(pi/4)))
    p = m.compile(m.sketch().ellipse(0., 0., a, .8).sweep(way))
    check(p, [1.5, 6.], mesh=.03)
    assert volume(p, [1.5, 6]) == pytest.approx(pi*1.5*.8*(3+pi/2*6), rel=1e-9)


def test_elliptical_hole_with_a_drill_through_its_wall():
    m = sg.Model()
    a, x = m.param("a", 4.), m.param("x", .5)
    plate = m.sketch().rect(-8., -5., 16., 10.).hole(m.sketch().ellipse(0., 0., a, 2.5, rotation_deg=15.)).extrude(4.)
    drill = m.cylinder(.7, 20., centered=True).rotate(90., 0., 0.).translate(x, 0., 2.)
    p = m.compile(plate-drill)
    check(p, [4., .5])


def test_finishes_on_elliptical_edges():
    m = sg.Model()
    a, r = m.param("a", 6.), m.param("r", .5)
    body = m.sketch().ellipse(0., 0., a, 4.).extrude(3.)
    check(m.compile(body.fillet(r)), [6., .5])
    check(m.compile(body.shell(r)), [6., .5])


def test_ends_off_the_ellipse_are_refused():
    m = sg.Model()
    s = m.sketch().move_to(2., 0.).ellipse_arc_to(0., 1.2, center=(0., 0.), radii=(2., 1.)).line_to(0., 0.).close()
    p = m.compile(s.extrude(1.))
    with pytest.raises(sg.CadBuildError, match="ellipse"):
        p.integrals(p.initial_theta(dtype=torch.float64))
