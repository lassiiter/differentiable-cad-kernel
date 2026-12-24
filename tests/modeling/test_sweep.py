"""Outlines carried along paths in space."""
import math

import pytest
import torch

import solidgrad as sg
from tests.shapes import check


def disc(sketch, r):
    return sketch.move_to(r, 0).arc_to(-r, 0, center=(0, 0)).arc_to(r, 0, center=(0, 0))


def imported(program, values, path):
    """Volume of the part as Open CASCADE reads it."""
    cq = pytest.importorskip("cadquery")
    program.export_step(values, path)
    part = cq.importers.importStep(str(path)).val()
    assert part.isValid() and len(part.Solids()) == 1
    return part.Volume(1e-10)


def test_bent_pipe(tmp_path):
    m = sg.Model()
    r, wall, bend = m.param("r", 1.), m.param("wall", .2), m.param("bend", 4.)
    path = m.path().line_to(0, 0, 10, radius=bend).line_to(20, 0, 10)
    pipe = disc(m.sketch(), r).circle_hole(0, 0, r-wall).sweep(path)
    p = m.compile(pipe)
    values = [1., .2, 4.]
    base = check(p, values, segments=48)
    length = 30+4*(math.pi/2-2)
    assert base.plate_moments()[0] == pytest.approx(math.pi*.36*length, rel=1e-12)
    assert imported(p, values, tmp_path/"pipe.step") == pytest.approx(math.pi*.36*length, rel=1e-9)


def test_arcs_and_mitres():
    m = sg.Model()
    w, h = m.param("w", 2.), m.param("h", 1.)
    outline = m.yz().sketch().rect(-w/2, -h/2, w, h)
    # Straight, half around, and straight back with a mitre at the end.
    path = m.path().line_to(10, 0, 0).arc_to(10, 8, 0).line_to(0, 8, 0).line_to(0, 8, 6)
    base = check(m.compile(outline.sweep(path)), [2., 1.], segments=48)
    assert base.plate_moments()[0] == pytest.approx(2*(26+4*math.pi), rel=1e-12)


def test_ring_closes():
    m = sg.Model()
    r, w = m.param("r", 6.), m.param("w", 2.)
    path = m.path((r, 0, 0)).arc_to(-r, 0, 0, through=(0, r, 0)).arc_to(r, 0, 0, through=(0, -r, 0)).close()
    base = check(m.compile(m.xz().sketch().rect(-w/2, -.5, w, 1).sweep(path)), [6., 2.], segments=48)
    assert base.plate_moments()[0] == pytest.approx(2*2*math.pi*6, rel=1e-12)


def test_ring_with_a_twist():
    def ring(turn):
        m = sg.Model()
        r, w = m.param("r", 6.), m.param("w", 2.)
        path = m.path((r, 0, 0)).arc_to(-r, 0, 0, through=(0, r, 0)).arc_to(r, 0, 0, through=(0, -r, 0)).close()
        return m.compile(m.xz().sketch().rect(-w/2, -w/2, w, w).sweep(path, scale=[1., .5, 1.], twist_deg=turn))
    base = check(ring(90), [6., 2.], segments=48)
    assert base.plate_moments()[0] == pytest.approx(ring(0).capture([6., 2.]).plate_moments()[0], rel=1e-9)
    with pytest.raises(sg.CadBuildError, match="back onto itself"):
        ring(45).capture([6., 2.])


def test_corner_beside_an_arc(tmp_path):
    m = sg.Model()
    w, rise = m.param("w", 1.), m.param("rise", 5.)
    path = m.path().line_to(6, 0, 0).line_to(6, 0, rise).arc_to(9, 0, rise+3, through=(9-3*math.cos(.7), 0, rise+3*math.sin(.7))).line_to(9, 0, rise+9)
    p = m.compile(m.yz().sketch().rect(-w/2, -w/2, w, w).sweep(path))
    base = check(p, [1., 5.], segments=48)
    assert base.plate_moments()[0] == pytest.approx(imported(p, [1., 5.], tmp_path/"hook.step"), rel=1e-9)


def belly(m):
    return m.sphere(6.) & m.cube(20, 20, 9).translate(-10, -10, -4.5)


def spout(m):
    tip, foot = m.param("tip", 9.5), m.param("foot", 1.3)
    path = m.path((4, 0, -1.5)).curve_to((6.8, 0, -.3), (8, 0, 2.2), (tip, 0, 3.6), start_dir=(1, 0, 0))
    return disc(m.yz().sketch(), foot).sweep(path, scale=[1., .6, .5])


def handle(m):
    out, width = m.param("out", 9.), m.param("width", 1.1)
    path = m.path((-4.6, 0, 2.2)).curve_to((-7.6, 0, 3), (-out, 0, .8), (-7.4, 0, -1.6), (-4.6, 0, -2.6),
                                            start_dir=(-1, 0, .3), end_dir=(1, 0, -.2))
    return m.yz().sketch().rounded_rect(-width/2, -.35, width, .7, .25).sweep(path)


@pytest.mark.parametrize("part,values", [(spout, [9.5, 1.3]), (handle, [9., 1.1])])
def test_teapot_parts(part, values):
    """What a part adds to the body agrees with what it takes away and with its own size."""
    m = sg.Model()
    alone = part(m)
    volume = check(m.compile(alone), values, segments=48).plate_moments()[0]
    added, taken = (m.compile(x).capture(values).plate_moments()[0]
                    for x in (belly(m) | alone, belly(m) - alone))
    assert added-taken == pytest.approx(volume, rel=1e-8)


def test_joined_spout_moves_with_its_path():
    m = sg.Model()
    check(m.compile(belly(m) | spout(m)), [9.5, 1.3], segments=48)


def test_teapot_is_one_solid(tmp_path):
    m = sg.Model()
    p = m.compile(belly(m) | spout(m) | handle(m))
    values = [9.5, 1.3, 9., 1.1]
    volume = p.capture(values).plate_moments()[0]
    assert imported(p, values, tmp_path/"teapot.step") == pytest.approx(volume, rel=1e-8)


def test_curved_outline(tmp_path):
    m = sg.Model()
    a = m.param("a", 1.5)
    outline = m.sketch().closed_spline([(a, 0), (.5, 1), (-1, .8), (-1.2, -.4), (.2, -1.1)]).circle_hole(0, 0, .4)
    p = m.compile(outline.sweep(m.path().line_to(0, 0, 8, radius=4).line_to(12, 0, 8)))
    volume = check(p, [1.5], segments=48).plate_moments()[0]
    assert imported(p, [1.5], tmp_path/"bar.step") == pytest.approx(volume, rel=1e-7)


def test_sketch_plane_does_not_matter():
    """The outline rides on the path wherever its plane was placed."""
    def volume(frame):
        m = sg.Model()
        path = m.path((1, 2, 3)).curve_to((3, 5, 11), (9, -1, 17), start_dir=(0, 0, 1))
        part = frame(m).sketch().rect(-1, -.5, 2, 1).sweep(path, scale=.5, twist_deg=90)
        return m.compile(part).capture([]).plate_moments()
    assert volume(lambda m: m.xy()) == pytest.approx(volume(lambda m: m.xy().translate(4, 5, 6)), rel=1e-12)


def test_refusals():
    m = sg.Model()
    r = m.param("r", 1.)
    tight = m.compile(disc(m.sketch(), r).sweep(m.path().line_to(0, 0, 10, radius=2).line_to(20, 0, 10)))
    tight.capture([1.])
    with pytest.raises(sg.CadBuildError, match="bends more sharply"):
        tight.capture([2.5])
    across = m.compile(disc(m.sketch(), r).sweep(m.path().line_to(10, 0, 0)))
    with pytest.raises(sg.CadBuildError):
        across.capture([1.])
    with pytest.raises(ValueError, match="empty path"):
        disc(m.sketch(), r).sweep(m.path())
    with pytest.raises(ValueError, match="same solidgrad.Model"):
        disc(m.sketch(), r).sweep(sg.Model().path().line_to(0, 0, 1))
    with pytest.raises(ValueError, match="closed already"):
        m.path().line_to(0, 0, 1).line_to(1, 0, 1).close().line_to(3, 3, 3)


def test_curved_rod_is_measured_and_offset():
    m = sg.Model()
    r, d = m.param("r", 1.), m.param("d", .1)
    ring = disc(m.sketch(), r)
    rod = ring.sweep(m.path().curve_to((2, 3, 8), (8, -3, 14), (15, 2, 15), start_dir=(0, 0, 1)))
    p = m.compile(rod)
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    # A point on the path is as deep as the rod is thick.
    depth = p.signed_distance(theta, [[2., 3., 8.]])[0]
    assert depth.item() == pytest.approx(-1., rel=1e-9)
    assert torch.autograd.grad(depth, theta)[0].tolist() == pytest.approx([-1., 0.], abs=1e-8)
    # A thinner rod, cut off along flat planes at both ends. The path bends a little there.
    length = p.integrals(theta)[0].item()/math.pi
    thinner = m.compile(rod.offset(-d)).integrals(theta)[0]
    assert thinner.item() == pytest.approx(math.pi*.81*(length-.2), rel=1e-5)
    hollow = m.compile(rod.shell(d)).integrals(theta)[0]
    assert hollow.item() == pytest.approx(math.pi*length-thinner.item(), rel=1e-10)
    # Past its ends, the wall of a thicker rod goes on straight.
    thicker = m.compile(rod.offset(d)).integrals(theta)[0]
    assert thicker.item() == pytest.approx(math.pi*1.21*(length+.2), rel=1e-5)
    rates = torch.autograd.grad(thicker, theta)[0].tolist()
    assert rates == pytest.approx([2*math.pi*1.1*(length+.2), 2*math.pi*(1.1*(length+.2)+1.21)], rel=1e-5)


def test_swept_bar_becomes_a_tube():
    m = sg.Model()
    bar = m.sketch().rect(-1, -1, 2, 2).sweep(m.path().line_to(0, 0, 10, radius=3).line_to(12, 0, 10))
    tube = bar.shell_open(.2, bar.faces().farthest((0, 0, -1)))
    solid, hollow = (m.compile(x).capture([]).plate_moments()[0] for x in (bar, tube))
    # Along the path the cavity stops short of the closed end.
    length = solid/4
    assert solid-hollow == pytest.approx(1.6**2*(length-.2), rel=1e-9)
