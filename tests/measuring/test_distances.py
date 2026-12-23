"""Distances, bounding boxes, inside tests and walls on exact surfaces."""

import math

import pytest
import torch

import solidgrad as sg


def theta(*values):
    return torch.tensor(values, dtype=torch.float64, requires_grad=True)


def slope(value, at):
    return torch.autograd.grad(value, at, retain_graph=True)[0].tolist()


def test_distance_between_two_balls():
    m = sg.Model()
    r, x = m.param("r", 3.0), m.param("x", 17.0)
    programs = m.compile_many({"a": m.sphere(2), "b": m.sphere(r).translate(x, 0, 0)})
    t = theta(3.0, 17.0)
    d = programs["a"].distance(t, programs["b"])
    assert d.value.item() == pytest.approx(12)
    assert slope(d.value, t) == pytest.approx([-1, 1])
    assert d.points[0] == pytest.approx((2, 0, 0), abs=1e-9)
    assert d.points[1] == pytest.approx((14, 0, 0), abs=1e-9)


def test_distance_from_a_turned_corner_to_a_face():
    m = sg.Model()
    x = m.param("x", 17.0)
    turned = m.cube(4, 4, 4).rotate(0, 0, 45).translate(x, 5, 2)
    programs = m.compile_many({"block": m.cube(10, 20, 10), "turned": turned})
    t = theta(17.0)
    d = programs["block"].distance(t, programs["turned"])
    assert d.value.item() == pytest.approx(7 - 4 / math.sqrt(2))
    assert slope(d.value, t) == pytest.approx([1])


def test_a_shaft_in_a_hole():
    m = sg.Model()
    r, x = m.param("r", 3.0), m.param("x", 0.5)
    shaft = m.cylinder(r, 30).translate(x, 0, -5)
    programs = m.compile_many({"block": m.cylinder(9, 20) - m.cylinder(5, 20), "shaft": shaft})
    t = theta(3.0, 0.5)
    d = programs["block"].distance(t, programs["shaft"])
    assert d.value.item() == pytest.approx(1.5)
    assert slope(d.value, t) == pytest.approx([-1, -1])
    # In the middle either way brings it closer.
    t = theta(3.0, 0.0)
    d = programs["block"].distance(t, programs["shaft"])
    assert d.value.item() == pytest.approx(2)
    with pytest.raises(sg.DiffError, match="x"):
        d.value.backward()


@pytest.mark.parametrize("size", [2, 12, 5])
def test_overlap_and_contact_are_zero(size):
    m = sg.Model()
    x = m.param("x", 5.0)
    other = m.cube(size, size, size).translate(x, 1, 1)
    programs = m.compile_many({"a": m.cube(10, 14, 14), "b": other})
    for at in (5.0, 10.0):
        t = theta(at)
        d = programs["a"].distance(t, programs["b"])
        assert d.value.item() == pytest.approx(0, abs=1e-9)
        with pytest.raises(sg.DiffError):
            d.value.backward()


def test_a_ball_loose_in_a_closed_cavity():
    m = sg.Model()
    r = m.param("r", 2.0)
    shell = m.cube(20, 20, 20) - m.sphere(6).translate(10, 10, 10)
    ball = m.sphere(r).translate(11, 10, 10)
    programs = m.compile_many({"shell": shell, "ball": ball})
    t = theta(2.0)
    d = programs["shell"].distance(t, programs["ball"])
    assert d.value.item() == pytest.approx(3)
    assert slope(d.value, t) == pytest.approx([-1])


def test_parts_of_two_models_are_refused():
    a, b = sg.Model(), sg.Model()
    first, second = (m.compile(m.sphere(m.param("r", 1.0))) for m in (a, b))
    with pytest.raises(ValueError, match="same"):
        first.distance([1.0], second)


def test_bounding_box_of_a_leaning_cylinder():
    m = sg.Model()
    r, x = m.param("r", 3.0), m.param("x", 7.0)
    program = m.compile(m.cylinder(r, 10).rotate(0, 30, 0).translate(x, 0, 0))
    t = theta(3.0, 7.0)
    box = program.bounding_box(t)
    c, s = math.cos(math.radians(30)), math.sin(math.radians(30))
    want = [7 - 3 * c, -3, -3 * s, 7 + 3 * c + 10 * s, 3, 3 * s + 10 * c]
    assert box.flatten().tolist() == pytest.approx(want)
    assert slope(box[1, 0], t) == pytest.approx([c, 1])
    assert slope(box[0, 2], t) == pytest.approx([-s, 0], abs=1e-9)


def test_signed_distance_moves_with_the_part_and_the_points():
    m = sg.Model()
    r, x = m.param("r", 3.0), m.param("x", 100.0)
    program = m.compile((m.cylinder(5, 20) - m.cylinder(r, 20)).translate(x, 0, 0))
    t = theta(3.0, 100.0)
    points = torch.tensor(
        [[103.2, 0, 10], [101, 0, 10], [109, 0, 10], [104.9, 0, 10]],
        dtype=torch.float64, requires_grad=True,
    )
    d = program.signed_distance(t, points)
    assert d.tolist() == pytest.approx([-0.2, 2, 4, -0.1])
    assert program.contains(t, points).tolist() == [True, False, False, True]
    assert slope(d[0], t) == pytest.approx([1, 1])
    assert slope(d[2], t) == pytest.approx([0, -1], abs=1e-9)
    ways = torch.autograd.grad(d.sum(), points)[0]
    want = [[-1, 0, 0], [-1, 0, 0], [1, 0, 0], [1, 0, 0]]
    assert torch.allclose(ways, torch.tensor(want, dtype=torch.float64), atol=1e-9)


def test_signed_distance_on_an_axis_has_no_slope():
    m = sg.Model()
    program = m.compile(m.cylinder(m.param("r", 3.0), 20))
    points = torch.tensor([[0.0, 0.0, 10.0]], dtype=torch.float64, requires_grad=True)
    t = theta(3.0)
    d = program.signed_distance(t, points)
    # The radius still has one: all lines to the side grow alike.
    assert d.item() == pytest.approx(-3)
    assert slope(d.sum(), t) == pytest.approx([-1])
    with pytest.raises(sg.DiffError):
        d.sum().backward()


def walls():
    m = sg.Model()
    w = m.param("w", 2.0)
    return m, {
        "plate": (m.cube(30, 20, w), 2, 1),
        "tube": (m.cylinder(8, 20) - m.cylinder(8 - w, 20), 2, 1),
        "rod": (m.cylinder(w, 20), 4, 2),
        "drilled": (m.cube(30, 20, 9) - m.cylinder(3, 9).translate(3 + w, 10, 0), 2, 1),
        "cavity": (m.cube(20, 20, 20) - m.sphere(6).translate(10, 10, 6 + w), 2, 1),
    }


@pytest.mark.parametrize("name", walls()[1])
def test_thinnest_wall(name):
    m, parts = walls()
    part, size, rate = parts[name]
    t = theta(2.0)
    wall = m.compile(part).thinnest_wall(t)
    assert wall.value.item() == pytest.approx(size)
    assert slope(wall.value, t) == pytest.approx([rate])
    assert math.dist(*wall.points) == pytest.approx(size)


def test_a_knife_has_no_thickness_and_a_wide_corner_does_not_count():
    m = sg.Model()
    h = m.param("h", 3.0)
    program = m.compile(m.extrude([(0, 0), (20, 0), (0, h)], (0, 0, 50)))
    # The corner is 8.5 degrees.
    assert program.thinnest_wall([3.0]).value.item() == pytest.approx(0, abs=1e-9)
    wide = program.thinnest_wall([3.0], opening_deg=5)
    assert wide.value.item() == pytest.approx(50)
    with pytest.raises(ValueError, match="opening"):
        program.thinnest_wall([3.0], opening_deg=90)


def test_a_part_without_opposite_sides_has_no_wall():
    m = sg.Model()
    program = m.compile(m.cone(m.param("r", 8.0), 0, 8))
    assert program.thinnest_wall([8.0]) is None


def test_shape_changes_of_a_ring():
    """Its mesh once folded with the fewest sides."""
    m = sg.Model()
    program = m.compile(m.torus(m.param("R", 10.0), 4))
    assert program.shape_changes([10.0]) == []
