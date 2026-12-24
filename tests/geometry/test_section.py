"""Cross-sections against closed forms, Open CASCADE and rebuilds."""
import math

import numpy as np
import pytest
import torch

import solidgrad as sg


def tube(m):
    outer, wall = m.param("outer", 10.0), m.param("wall", 2.0)
    height = m.param("height", 30.0)
    body = m.cylinder(outer, height) - m.cylinder(outer - wall, height + 2.0).translate(0, 0, -1)
    return body.translate(100.0, m.param("y", 5.0), 0.0), (outer, wall, height)


def test_a_cut_that_follows_the_part():
    m = sg.Model()
    part, (_, _, height) = tube(m)
    program = m.compile(part)
    theta = program.initial_theta()
    cut = program.section(theta, origin=(0, 0, height * 0.5), segments=256)
    assert cut.area.item() == pytest.approx(math.pi * (100 - 64), rel=1e-12)
    assert cut.centroid.tolist() == pytest.approx([100.0, 5.0, 15.0], rel=1e-12)
    assert cut.second_moments.tolist() == pytest.approx(
        [math.pi / 4 * (1e4 - 8**4)] * 2 + [0.0], abs=1e-8)
    (grad,) = torch.autograd.grad(cut.area, theta, retain_graph=True)
    # The hole's radius is `outer - wall`.
    assert grad.tolist() == pytest.approx([4 * math.pi, 16 * math.pi, 0.0, 0.0], abs=1e-9)
    (grad,) = torch.autograd.grad(cut.centroid[1] + cut.centroid[2], theta)
    assert grad.tolist() == pytest.approx([0.0, 0.0, 0.5, 1.0], abs=1e-10)
    rings = sorted(cut.outline_2d, key=len)
    signed = [0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]) for p in rings]
    assert sorted(signed) == pytest.approx([-64 * math.pi, 100 * math.pi], rel=1e-3)
    assert all(np.allclose(line[:, 2], 15.0) for line in cut.outline)


def test_axes_follow_the_request():
    m = sg.Model()
    program = m.compile(m.cube(m.param("w", 6.0), 4.0, 10.0))
    cut = program.section(
        program.initial_theta(), origin=(0, 0, 3), normal=(0, 0, 2), x_dir=(0, 1, 5))
    assert cut.x_dir.tolist() == [0, 1, 0] and cut.y_dir.tolist() == [-1, 0, 0]
    assert cut.second_moments.tolist() == pytest.approx([6 * 4**3 / 12, 4 * 6**3 / 12, 0])
    assert [len(line) for line in cut.outline] == [4]


def test_a_filleted_part_matches_open_cascade(tmp_path):
    cq = pytest.importorskip("cadquery")
    m = sg.Model()
    w, r = m.param("w", 30.0), m.param("r", 3.0)
    part = m.cube(w, 20.0, 12.0) - m.cylinder(4.0, 20.0).translate(12.0, 9.0, -1.0)
    part = part.fillet_edges(r, near=(9.0, 0.0, 12.0)).rotate(10.0, 20.0, 30.0)
    program = m.compile(part)
    theta = program.initial_theta()
    # This plane crosses the fillet, so both dimensions change the area.
    origin, normal = (8.0, 9.0, 10.0), (0.3, -0.2, 1.0)
    cut = program.section(theta, origin=origin, normal=normal)
    path = tmp_path / "part.step"
    program.export_step(theta.tolist(), path)
    shape = cq.importers.importStep(str(path)).val()
    face = cq.Face.makePlane(200, 200, cq.Vector(*origin), cq.Vector(*normal))
    want = face.intersect(shape)
    assert cut.area.item() == pytest.approx(want.Area(), rel=1e-6)
    assert cut.centroid.tolist() == pytest.approx(list(want.Center().toTuple()), rel=1e-5)
    grad = torch.autograd.grad(cut.area, theta)[0]
    for k, h in enumerate([1e-4, 1e-4]):
        step = torch.zeros(2, dtype=torch.float64)
        step[k] = h
        up, down = (
            program.section(theta.detach() + s, origin=origin, normal=normal).area.item()
            for s in (step, -step))
        assert grad[k].item() == pytest.approx((up - down) / (2 * h), rel=1e-6)


def test_the_plane_that_halves_the_area_can_be_found():
    """The gradient in the plane's own height drives a search."""
    m = sg.Model()
    z = m.param("z", 2.0)
    program = m.compile(m.cone(10.0, 0.0, 20.0))
    theta = program.initial_theta()
    for _ in range(8):
        area = program.section(theta, origin=(0, 0, z)).area
        (slope,) = torch.autograd.grad(area, theta)
        theta = (theta - (area - 50 * math.pi) / slope).detach().requires_grad_()
    assert theta.item() == pytest.approx(20 - 2 * math.sqrt(50), rel=1e-12)


def test_what_has_no_answer_is_refused():
    m = sg.Model()
    h = m.param("h", 12.0)
    program = m.compile(m.cube(30.0, 20.0, h))
    theta = program.initial_theta()
    with pytest.raises(sg.CadBuildError, match="on a face"):
        program.section(theta, origin=(0, 0, 12))
    empty = program.section(theta, origin=(0, 0, 13))
    assert empty.area.item() == 0.0 and empty.outline == []
    assert empty.centroid.isnan().all()
    empty.area.backward()
    assert theta.grad.item() == 0.0
    # Along a diagonal through two edges.
    ridge = program.section(theta, normal=(0, 12, -20), segments=8)
    assert ridge.area.item() == pytest.approx(30 * math.hypot(12, 20), rel=1e-12)
    with pytest.raises(sg.DiffError, match="edge"):
        ridge.area.backward()
    with pytest.raises(ValueError, match="three"):
        program.section(theta, normal=(0, 1))
    with pytest.raises(sg.CadBuildError, match="normal"):
        program.section(theta, normal=(0, 0, 0))
    other = sg.Model().param("q", 1.0)
    with pytest.raises(ValueError, match="different"):
        program.section(theta, origin=(0, 0, other))


def test_a_plane_can_follow_a_constrained_point():
    m = sg.Model()
    w, h = m.param("w", 30.0), m.param("h", 20.0)
    k = m.constraints()
    a, b, c = k.point(0.0, 0.0), k.point(28.0, 1.0), k.point(1.0, 19.0)
    k.coincident(a, (0.0, 0.0))
    foot, side = k.line(a, b), k.line(a, c)
    k.horizontal(foot)
    k.vertical(side)
    k.length(foot, w)
    k.length(side, h)
    loose = m.constraints()
    apart = loose.point(3.0, 4.0)
    part = m.xy().sketch().outline([foot, k.line(b, c), k.line(c, a)]).extrude(5.0)
    program = m.compile(part)
    theta = program.initial_theta().double().detach().requires_grad_(True)
    # Halfway along the foot of the triangle, it is half as high.
    area = program.section(theta, origin=(b.x * 0.5, 0.0, 0.0), normal=(1.0, 0.0, 0.0)).area
    area.backward()
    assert area.item() == pytest.approx(50.0, rel=1e-12)
    assert theta.grad.tolist() == pytest.approx([0.0, 2.5], abs=1e-10)
    with pytest.raises(sg.SolidGradError, match="not solved"):
        program.section(theta, origin=(apart.x, 0.0, 0.0), normal=(1.0, 0.0, 0.0))
