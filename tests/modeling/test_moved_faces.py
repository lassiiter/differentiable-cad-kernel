"""Offsets, moved faces and draft angles from Python."""

import json
import math

import pytest
import torch

import solidgrad as sg

UP = (0, 0, 1)


def values(model, part, theta=None):
    program = model.compile(part)
    x = program.initial_theta() if theta is None else torch.tensor(theta, dtype=torch.float64)
    x = x.detach().clone().requires_grad_()
    volume = program.integrals(x)[0]
    [slope] = torch.autograd.grad(volume, x)
    return volume.item(), slope.tolist()


def walls(part):
    return part.faces() - part.faces().facing(UP) - part.faces().facing((0, 0, -1))


def test_offset_of_a_whole_part_and_of_one_face():
    m = sg.Model()
    d = m.param("d", 1.5)
    box = m.cube(20, 30, 10).translate(100, 0, 0)
    volume, [slope] = values(m, box.offset(d))
    assert volume == pytest.approx(23 * 33 * 13)
    assert slope == pytest.approx(2 * (33 * 13 + 23 * 13 + 23 * 33))
    volume, [slope] = values(m, box.offset(-d, box.faces().named("n0:top")))
    assert (volume, slope) == pytest.approx((20 * 30 * 8.5, -600))


def test_names_last_through_moved_faces():
    m = sg.Model()
    box = m.cube(20, 30, 10)
    moved = box.offset(2, box.faces().named("n0:top"))
    leaning = moved.draft(walls(moved), 5)
    again = leaning.offset(1, leaning.faces().named("n0:top"))
    names = [f.name for f in m.compile(again).faces([])]
    assert sorted(names) == ["n0:back", "n0:bottom", "n0:front", "n0:left", "n0:right", "n0:top"]


def test_a_hole_moves_without_its_plate():
    m = sg.Model()
    x, r = m.param("x", 4.0), m.param("r", 1.0)
    plate = m.cube(40, 30, 8) - m.cylinder(5, 20).translate(15, 15, -5)
    moved = plate.move_faces(plate.faces().holes(), (x, 2, 0))
    wider = moved.offset(-r, moved.faces().holes())
    volume, slope = values(m, wider)
    assert volume == pytest.approx(8 * (1200 - 36 * math.pi))
    assert slope == pytest.approx([0, -8 * 12 * math.pi], abs=1e-7)
    program = m.compile(wider)
    [hole] = program.faces([4, 1], wider.faces().holes())
    assert hole.center == pytest.approx((19, 17, 4)) and hole.radius == pytest.approx(6)


def test_a_face_turns_about_an_axis():
    m = sg.Model()
    a = m.param("a", 10.0)
    box = m.cube(20, 30, 10).translate(50, 0, 0)
    top = box.faces().facing(UP)
    turned = box.move_faces(top, axis=(0, 1, 0), angle_deg=a, origin=(50, 0, 10))
    volume, [slope] = values(m, turned)
    t = math.radians(10)
    assert volume == pytest.approx(6000 - 30 * 200 * math.tan(t))
    assert slope == pytest.approx(-6000 / math.cos(t) ** 2 * math.pi / 180)


def test_draft_about_a_plane_that_moves():
    m = sg.Model()
    angle, z = m.param("angle", 3.0), m.param("z", 2.0)
    box = m.cube(20, 30, 10).translate(0, 0, 100)
    part = box.draft(walls(box), angle, neutral=(0, 0, 100 + z))
    volume, slope = values(m, part)

    def exact(angle, z):
        t = math.tan(math.radians(angle))
        total = 0
        for node, weight in ((-math.sqrt(0.6), 5), (0, 8), (math.sqrt(0.6), 5)):
            shrink = 2 * t * (5 + 5 * node - z)
            total += 5 * weight / 9 * (20 - shrink) * (30 - shrink)
        return total

    h = 1e-4
    rates = [(exact(3 + h, 2) - exact(3 - h, 2)) / 2 / h, (exact(3, 2 + h) - exact(3, 2 - h)) / 2 / h]
    assert volume == pytest.approx(exact(3, 2), rel=1e-12)
    assert slope == pytest.approx(rates, rel=1e-7)


def test_draft_along_a_slanted_pull():
    """Turning part and pull together changes nothing."""
    m = sg.Model()
    pull = (math.sin(0.4), 0, math.cos(0.4))
    box = m.cube(20, 30, 10)
    turned = box.rotate_axis((0, 1, 0), math.degrees(0.4))
    ends = turned.faces().facing(pull) | turned.faces().facing([-x for x in pull])
    leaning = turned.draft(turned.faces() - ends, 4, pull=pull)
    upright = box.draft(walls(box), 4)
    a, b = (m.compile(p).integrals(torch.zeros(0, dtype=torch.float64)) for p in (leaning, upright))
    assert a[:2].tolist() == pytest.approx(b[:2].tolist(), rel=1e-10)


def test_a_drafted_part_can_be_finished_and_meshed():
    m = sg.Model()
    angle = m.param("angle", 4.0)
    s = m.sketch().rounded_rect(0, 0, 40, 30, 6).extrude(12)
    leaning = s.draft(walls(s), angle)
    top = leaning.faces().facing(UP)
    done = leaning.shell_open(2, leaning.faces().facing((0, 0, -1)))
    program = m.compile(done)
    x = program.initial_theta().requires_grad_()
    assert torch.autograd.gradcheck(lambda x: program.integrals(x)[:2], x, atol=1e-5, rtol=1e-6)
    mesh = program(x)
    a, b, c = (mesh[0][mesh[1][:, k].long()] for k in range(3))
    volume = (a * torch.linalg.cross(b, c)).sum() / 6
    assert volume.item() == pytest.approx(program.integrals(x)[0].item(), rel=1e-2)
    rounded = leaning.fillet_edges(1.0, top.edges())
    assert values(m, rounded)[0] < values(m, leaning)[0]


def test_changes_can_add_and_remove_edges():
    m = sg.Model()
    x, a = m.param("x", 14.), m.param("a", .1)
    plate = m.cube(40, 30, 8) - m.cylinder(5, 20).translate(25, 15, -5)
    # The hole moves over the side of its plate.
    volume, slope = values(m, plate.move_faces(plate.faces().holes(), (x, 0, 0)))
    half = math.acos(.2)
    gone = 25*half - math.sqrt(24)
    assert volume == pytest.approx(8*(1200 - 25*math.pi + gone), rel=1e-9)
    assert slope[0] == pytest.approx(8*2*math.sqrt(24), rel=1e-8)
    ball = m.sphere(3) & m.cube(20, 20, 3).translate(-10, -10, -1)
    volume, slope = values(m, ball.draft(ball.faces().kind("sphere"), a*(180/math.pi)))
    cone = lambda t: math.pi/3/t*((3+t)**3 - (3-2*t)**3)
    assert volume == pytest.approx(cone(math.tan(.1)), rel=1e-9)
    around = [math.tan(.1+h) for h in (-1e-5, 1e-5)]
    assert slope[1] == pytest.approx((cone(around[1]) - cone(around[0]))/2e-5, rel=1e-6)


def test_an_offset_can_take_all_away():
    m = sg.Model()
    d = m.param("d", -6.)
    assert values(m, m.cube(20, 30, 10).offset(d)) == (0, [0])


def test_wrong_requests_are_explained():
    m = sg.Model()
    box = m.cube(20, 30, 10)
    with pytest.raises(TypeError, match="FacePick"):
        box.draft([{"name": "n0:top"}], 3)
    with pytest.raises(TypeError, match="FacePick"):
        box.offset(1, "n0:top")
    other = m.cube(1, 1, 1)
    with pytest.raises(ValueError, match="made from"):
        box.offset(1, other.faces())
    refused = [
        (box.draft(box.faces().facing(UP), 3), "square to the pull"),
        (box.draft(walls(box), 89.9), "below 89 degrees"),
    ]
    s = m.sketch().rounded_rect(0, 0, 40, 30, 6).extrude(12)
    refused.append((s.draft(s.faces().kind("cylinder"), 3), "smoothly"))
    for part, words in refused:
        with pytest.raises(sg.CadBuildError, match=words):
            m.compile(part).capture([])


def test_programs_can_leave_out_the_turn():
    m = sg.Model()
    box = m.cube(20, 30, 10)
    moved = box.move_faces(box.faces().facing(UP), (0, 0, 5))
    program = m.compile(moved)
    spec = json.loads(program._spec_json)
    for key in ("axis", "angle_deg", "origin"):
        del spec["nodes"][-1][key]
    handle = sg._solidgrad.Program.from_json(json.dumps(spec)).capture([])
    assert handle.integrals()[0] == pytest.approx(9000)


def test_faces_picked_by_a_solved_point():
    m = sg.Model()
    w = m.param("w", 4.0)
    s = m.constraints()
    pts = [s.point(0.1, 0.0), s.point(3.0, 0.1), s.point(3.2, 2.0), s.point(0.0, 2.2)]
    sides = [s.line(p, q) for p, q in zip(pts, pts[1:] + pts[:1])]
    s.coincident(pts[0], (0.0, 0.0))
    for side in sides[::2]:
        s.horizontal(side)
    for side in sides[1::2]:
        s.vertical(side)
    s.length(sides[0], w)
    s.length(sides[1], w / 2)
    block = m.xy().sketch().outline(sides).extrude(9.0)
    x, y = pts[2]
    right = block.faces().near((x, y / 2, 4.5))
    # The wall at x = w moves out by 1: (w + 1) (w / 2) 9.
    volume, [slope] = values(m, block.offset(1.0, right))
    assert (volume, slope) == pytest.approx((90.0, 40.5))
