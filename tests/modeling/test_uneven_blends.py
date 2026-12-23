"""Chamfers of two lengths and fillets whose radius changes along the edge."""
import math

import cadquery as cq
import numpy as np
import pytest
import torch
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer
from OCP.TopoDS import TopoDS

import solidgrad as sg

TOP = {"normal": (0.0, 0.0, 1.0)}


def value_and_rates(program):
    theta = program.initial_theta()
    volume = program.plate_moments(theta)[0]
    volume.backward()
    return volume.item(), theta.grad.tolist()


def plate(m, corner=0.0):
    stock = m.cube(m.param("width", 30.0), 20.0, 12.0)
    return stock.fillet_edges(corner, direction=(0.0, 0.0, 1.0)) if corner else stock


def test_two_lengths_follow_the_named_face():
    m = sg.Model()
    stock = plate(m)
    a, b = m.param("a", 3.0), m.param("b", 5.0)
    part = stock.chamfer_edges(a, other=b, face=TOP, near=(9.0, 0.0, 12.0))
    program = m.compile(part)
    volume, rates = value_and_rates(program)
    assert volume == pytest.approx(7200.0 - 7.5 * 30.0, rel=1e-12)
    assert rates == pytest.approx([240.0 - 7.5, -75.0, -45.0], rel=1e-10)
    verts, _, _ = program(program.initial_theta())
    on_top = verts[(verts[:, 2] - 12.0).abs() < 1e-9]
    assert on_top[:, 1].min().item() == pytest.approx(3.0, abs=1e-9)


@pytest.mark.parametrize("corner", [0.0, 4.0])
def test_two_lengths_match_open_cascade(corner):
    m = sg.Model()
    part = plate(m, corner)
    for at in [(9.0, 0.0, 12.0)] if corner else [(9.0, 0.0, 12.0), (9.0, 20.0, 12.0)]:
        part = part.chamfer_edges(2.0, other=4.5, face=TOP, near=at)
    volume, _ = value_and_rates(m.compile(part))
    want = cq.Workplane().box(30, 20, 12, centered=False)
    if corner:
        want = want.edges("|Z").fillet(corner)
        top = want.faces(">Z").val()
        want = asymmetric(want.val(), top.Edges(), top)
    else:
        top = want.faces(">Z").val()
        edges = [e for e in top.Edges() if abs(e.Center().x - 15.0) < 1e-6]
        want = asymmetric(want.val(), edges, top)
    assert volume == pytest.approx(want.Volume(), rel=1e-6)


def asymmetric(shape, edges, face):
    maker = BRepFilletAPI_MakeChamfer(shape.wrapped)
    for e in edges:
        maker.Add(2.0, 4.5, TopoDS.Edge_s(e.wrapped), TopoDS.Face_s(face.wrapped))
    return cq.Shape.cast(maker.Shape())


def test_changing_radius_matches_its_closed_form():
    m = sg.Model()
    stock = plate(m)
    a, b = m.param("a", 2.0), m.param("b", 5.0)
    program = m.compile(stock.fillet_edges([a, b], near=(9.0, 0.0, 12.0), start=(0.0, 0.0, 12.0)))
    volume, rates = value_and_rates(program)
    share = (1.0 - math.pi / 4.0) * 30.0 / 3.0
    assert volume == pytest.approx(7200.0 - share * 39.0, rel=1e-11)
    assert rates[1:] == pytest.approx([-9.0 * share, -12.0 * share], rel=1e-8)


def rounded_off(ends, walls, stops, radii):
    """What a fillet takes off the edge between two flat walls, up to two flat end faces.

    Integrated over a section of the edge without the kernel. The section at each
    place is a scaled copy of one shape, so its points run along straight lines.
    """
    start, end = ends
    length = np.linalg.norm(end - start)
    way = (end - start) / length
    a, b = walls
    grow = (radii[1] - radii[0]) / length
    centre = -(a + b) / (1.0 + a @ b)
    side = b - (a @ b) * a
    side /= np.linalg.norm(side)
    angle = math.acos(a @ b)
    x, w = np.polynomial.legendre.leggauss(30)
    x, w = 0.5 * (x + 1.0), 0.5 * w
    total = 0.0
    for u, wu in zip(x, w):
        s, c = math.sin(u * angle), math.cos(u * angle)
        arc = centre + c * a + s * side
        turn = angle * (c * side - s * a)
        for v, wv in zip(x, w):
            q = v * arc
            # The place s where s * way + (r0 + grow * s) * q reaches each end face.
            lo, hi = (
                (base * (way @ n) - radii[0] * (q @ n)) / (way @ n + grow * (q @ n))
                for base, n in zip((0.0, length), stops)
            )
            r0, r1 = radii[0] + grow * lo, radii[0] + grow * hi
            along = (hi - lo) * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
            total += wu * wv * v * np.linalg.norm(np.cross(arc, turn)) * along
    return total


@pytest.mark.parametrize("height,radii", [(0.0, (1.0, 3.0)), (12.0, (3.0, 1.5))])
def test_changing_radius_matches_an_independent_integral(height, radii):
    """The edge stands at other than right angles to the faces around it."""
    m = sg.Model()
    up = np.array([4.0, 3.0, 12.0])
    sharp = m.extrude([(0, 0), (30, 0), (24, 16), (3, 13)], tuple(up))
    start = up * height / 12.0
    end = start + (30.0, 0.0, 0.0)
    near = tuple(0.5 * (start + end))
    program = m.compile(sharp.fillet_edges(list(radii), near=near, start=tuple(start)))
    normals = [np.cross(v, up) for v in [(1.0, 0, 0), (3.0, 13.0, 0), (-6.0, 16.0, 0)]]
    wall, *stops = [n / np.linalg.norm(n) for n in normals]
    wall = -wall if wall[1] > 0 else wall
    cap = np.array([0.0, 0.0, 1.0 if height else -1.0])
    lost = rounded_off((start, end), (wall, cap), stops, radii)
    area = 0.5 * (30 * 16 + (24 * 13 - 3 * 16))
    volume, _ = value_and_rates(program)
    assert volume == pytest.approx(area * 12.0 - lost, rel=1e-11)


def test_changing_radius_goes_around_a_plate(tmp_path):
    m = sg.Model()
    a, b = m.param("a", 1.0), m.param("b", 3.0)
    part = plate(m, 6.0).fillet_edges([a, b, a], near=(9.0, 0.0, 12.0), start=(6.0, 0.0, 12.0))
    program = m.compile(part)
    theta = program.initial_theta()
    verts, faces, _ = program(theta, circle_segments=48)
    mass = sg.mass_properties(verts, faces, density=1.0)["mass"]
    exact = program.plate_moments(theta)[0]
    assert mass.item() == pytest.approx(exact.item(), rel=2e-3)
    path = tmp_path / "plate.step"
    program.export_step(theta.tolist(), path)
    read = cq.importers.importStep(str(path)).val()
    assert read.isValid() and len(read.Solids()) == 1
    assert read.Volume(1e-10) == pytest.approx(exact.item(), rel=1e-8)
    exact.backward()
    h = 1e-3
    for k in range(3):
        step = torch.zeros(3, dtype=torch.float64)
        step[k] = h
        up, down = (program.plate_moments(theta.detach() + s)[0].item() for s in (step, -step))
        assert theta.grad[k].item() == pytest.approx((up - down) / (2 * h), rel=1e-5)


def test_what_is_missing_is_said():
    m = sg.Model()
    s = plate(m)
    near = (9.0, 0.0, 12.0)
    with pytest.raises(ValueError, match="start"):
        s.fillet_edges([1.0, 2.0], near=near)
    with pytest.raises(ValueError, match="start"):
        s.fillet_edges(1.0, near=near, start=(0, 0, 0))
    with pytest.raises(ValueError, match="face"):
        s.chamfer_edges(1.0, other=2.0, near=near)
    with pytest.raises(ValueError, match="two or more"):
        s.fillet_edges([1.0], near=near, start=(0, 0, 0))
    m.compile(s.fillet_edges([(0.0, 1.0), (0.3, 2.0), (1.0, 1.0)], near=near, start=(0, 0, 0)))
    side = {"normal": (1.0, 0.0, 0.0)}
    p = m.compile(s.chamfer_edges(1.0, other=2.0, face=side, near=near))
    with pytest.raises(sg.CadBuildError, match="beside each edge"):
        p.capture(p.initial_theta())


def test_two_lengths_and_changing_radii_take_picks():
    m = sg.Model()
    stock = plate(m)
    a, b = m.param("a", 3.0), m.param("b", 1.0)
    top = stock.faces().facing((0, 0, 1))
    front = stock.edges().between(top, stock.faces().facing((0, -1, 0)))
    volume, rates = value_and_rates(m.compile(stock.chamfer_edges(a, front, other=b, face=top)))
    assert volume == pytest.approx(7200.0 - 45.0, rel=1e-12)
    assert rates == pytest.approx([240.0 - 1.5, -15.0, -45.0], rel=1e-10)
    grown = m.compile(stock.fillet_edges([a, b], front, start=(0.0, 0.0, 12.0)))
    lost = (1 - math.pi / 4) * 30.0 * (9.0 + 3.0 + 1.0) / 3.0
    assert value_and_rates(grown)[0] == pytest.approx(7200.0 - lost, rel=1e-11)
    sides = stock.faces().facing((0, 0, 1)) | stock.faces().facing((0, -1, 0))
    with pytest.raises(sg.SolidGradError, match="one face"):
        value_and_rates(m.compile(stock.chamfer_edges(a, front, other=b, face=sides)))
