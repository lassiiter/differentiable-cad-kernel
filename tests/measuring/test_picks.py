"""Lists of faces and edges, and picks that choose among them."""

import math

import pytest
import torch

import solidgrad as sg

UP = (0, 0, 1)


def drilled_plate():
    """A plate with a post on it and a hole through it, away from the origin."""
    m = sg.Model()
    r = m.param("r", 3.0)
    plate = m.cube(40, 20, 6)
    post = m.cylinder(4, 10).translate(30, 10, 6)
    part = (plate | post) - m.cylinder(r, 20).translate(10, 10, -5)
    return m, part.translate(100, 0, 0)


def test_faces_of_a_plate():
    m, part = drilled_plate()
    program = m.compile(part)
    faces = program.faces([3.0])
    assert sorted(f.kind for f in faces) == ["cylinder"] * 2 + ["plane"] * 7
    [hole] = program.faces([3.0], part.faces().holes())
    assert hole.radius == pytest.approx(3) and hole.hollow
    assert hole.area == pytest.approx(2 * math.pi * 3 * 6)
    assert hole.center == pytest.approx((110, 10, 3))
    assert abs(hole.axis[1][2]) == pytest.approx(1)
    [top] = program.faces([3.0], part.faces().named("n0:top"))
    assert top.name == "n0:top" and top.normal == pytest.approx(UP)
    area = 800 - 9 * math.pi - 16 * math.pi
    assert top.area == pytest.approx(area)
    x = (800 * 20 - 9 * math.pi * 10 - 16 * math.pi * 30) / area
    assert top.center == pytest.approx((100 + x, 10, 6))
    assert sum(f.area for f in faces) == pytest.approx(program.integrals(program.initial_theta())[1].item())


def test_names_last_when_a_dimension_changes():
    m, part = drilled_plate()
    program = m.compile(part)
    names = [[f.name for f in program.faces([r])] for r in (2.0, 3.0)]
    assert sorted(names[0]) == sorted(names[1])
    # Every name in a list finds its face again.
    for f in program.faces([2.0]):
        assert f in program.faces([2.0], part.faces().named(f.name))


def test_steps_narrow_down_in_order():
    m, part = drilled_plate()
    program = m.compile(part)

    def find(pick):
        return program.faces([3.0], pick)

    faces = part.faces()
    [cap] = find(faces.farthest(UP))
    assert cap.center == pytest.approx((130, 10, 16))
    assert {round(f.center[2], 9) for f in find(faces.facing(UP))} == {6.0, 16.0}
    assert find(faces.near((130, 10, 15.9))) == [cap]
    assert find(faces.radius(4)) == find(faces.kind("cylinder") - faces.holes())
    assert len(find(faces.holes() | faces.facing(UP))) == 3
    [bottom] = find(faces.largest())
    assert bottom.normal == pytest.approx((0, 0, -1))
    beside = find(faces.beside(faces.farthest(UP)))
    assert beside == find(faces.radius(4))
    assert find(faces.kind("torus")) == []


def test_edges_of_a_plate():
    m, part = drilled_plate()
    program = m.compile(part)
    edges = program.edges([3.0])
    faces = program.faces([3.0])
    for e in edges:
        assert e.between == tuple(faces[f].name for f in e.faces)
        assert all(e.index in faces[f].edges for f in e.faces)
    [foot] = program.edges([3.0], part.edges().concave())
    assert foot.kind == "circle" and foot.radius == pytest.approx(4)
    assert foot.length == pytest.approx(8 * math.pi)
    assert foot.center == pytest.approx((130, 10, 6))
    assert foot.ends is None and foot.fold == "concave"
    lines = program.edges([3.0], part.edges().kind("line"))
    assert len(lines) == 12 and {e.fold for e in lines} == {"convex"}
    assert sorted(round(e.length, 9) for e in lines) == [6] * 4 + [20] * 4 + [40] * 4
    assert len(program.edges([3.0], part.edges().longest())) == 4
    assert len(program.edges([3.0], part.edges().along((0, 0, -2)))) == 4
    rims = program.edges([3.0], part.faces().holes().edges())
    assert {round(e.center[2], 9) for e in rims} == {0, 6}


def test_a_smooth_edge():
    m = sg.Model()
    part = m.cube(10, 10, 10).fillet_edges(2, near=(0, 0, 5))
    program = m.compile(part)
    smooth = [e for e in program.edges([]) if e.fold == "smooth"]
    assert len(smooth) == 2 and all(e.length == pytest.approx(10) for e in smooth)


def test_fillet_and_chamfer_picked_edges():
    m, part = drilled_plate()
    r = m.param("fillet", 1.0)
    round_foot = part.fillet_edges(r, part.edges().concave())
    program = m.compile(round_foot)
    theta = program.initial_theta()
    plain = m.compile(part).integrals(theta)[0]
    volume = program.integrals(theta)[0]
    # Pappus: a square less a quarter disc, turned around the post.
    ring = 2 * math.pi * (1 * 4.5 - math.pi / 4 * (5 - 4 / (3 * math.pi)))
    assert (volume - plain).item() == pytest.approx(ring)
    volume.backward()
    assert theta.grad[1] > 0

    rims = part.edges().of(part.faces().holes())
    cut = m.compile(part.chamfer_edges(0.5, rims)).integrals(theta)[0]
    each = math.pi * 0.25 * (3 + 0.5 / 3)
    assert (plain - cut).item() == pytest.approx(2 * each)


def test_shell_open_through_picked_faces():
    m = sg.Model()
    part = m.cube(10, 10, 10)
    ends = part.faces().farthest(UP) | part.faces().farthest((0, 0, -1))
    tube = m.compile(part.shell_open(1, ends)).integrals(torch.zeros(0, dtype=torch.float64))
    assert tube[0].item() == pytest.approx((100 - 64) * 10)


def test_a_pick_follows_a_parameter():
    m = sg.Model()
    h = m.param("h", 5.0)
    part = m.cube(10, 10, h)
    program = m.compile(part)
    pick = part.faces().near((5, 5, h))
    for height in (5.0, 50.0):
        [face] = program.faces([height], pick)
        assert face.center[2] == pytest.approx(height)


def test_clear_errors():
    m, part = drilled_plate()
    program = m.compile(part)
    with pytest.raises(sg.CadBuildError, match="no face `n7:lid`"):
        program.faces([3.0], part.faces().named("n7:lid"))
    with pytest.raises(sg.SolidGradError, match="not one of plane"):
        program.faces([3.0], part.faces().kind("flat"))
    with pytest.raises(sg.CadBuildError, match="equally near"):
        program.edges([3.0], part.edges().near((110, 10, 3)))
    with pytest.raises(ValueError, match="part it was made from"):
        part.fillet(1).fillet_edges(1, part.edges().concave())
    with pytest.raises(sg.CadBuildError, match="no sharp edge matches"):
        m.compile(part.fillet_edges(1, part.edges().radius(77))).faces([3.0])


def test_picks_and_measures_follow_a_solved_sketch():
    m = sg.Model()
    w = m.param("w", 12.0)
    s = m.constraints()
    a, b, c, d = (0, 0), s.point(11, 1), s.point(10, 6), s.point(1, 6)
    low, side, high, back = s.line(a, b), s.line(b, c), s.line(c, d), s.line(d, a)
    s.horizontal(low)
    s.horizontal(high)
    s.vertical(side)
    s.vertical(back)
    s.length(low, w)
    s.length(side, w / 2)
    block = m.xy().sketch().outline([low, side, high, back]).extrude(20)
    corner = block.edges().near((c.x, c.y, 10))
    part = block.fillet_edges(2, corner)
    program = m.compile(part)
    theta = torch.tensor([12.0], dtype=torch.float64, requires_grad=True)
    [fillet] = [f for f in program.faces(theta) if f.kind == "cylinder"]
    assert fillet.axis[0][:2] == pytest.approx((10, 4))
    wall = program.thinnest_wall(theta).value
    assert wall.item() == pytest.approx(6)
    assert torch.autograd.grad(wall, theta)[0].item() == pytest.approx(0.5)
    [side] = program.faces(theta, part.faces().near((c.x, c.y / 3, 10)))
    assert side.normal == pytest.approx((1, 0, 0))
