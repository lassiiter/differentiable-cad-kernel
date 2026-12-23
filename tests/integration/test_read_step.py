"""STEP files written by Open CASCADE, read as exact solids."""
import math

import numpy as np
import pytest
import torch

import solidgrad as sg

cq = pytest.importorskip("cadquery")


def one(shape, path):
    cq.exporters.export(cq.Workplane(obj=shape) if isinstance(shape, cq.Shape) else shape, str(path))
    [part] = sg.read_step(path)
    assert part.problem() is None
    return part


def measured(part):
    model = sg.Model()
    return integrals(model.compile(model.add(part)))


def integrals(program, *values):
    return program.integrals(torch.tensor(values, dtype=torch.float64)).numpy()


def bracket():
    base = cq.Workplane().box(40, 30, 8).edges("|Z").fillet(4)
    return base.faces(">Z").workplane().circle(6).extrude(10).faces(">Z").hole(5).edges("<Z").chamfer(0.5)


def leaning():
    return cq.Workplane().circle(8).workplane(offset=12).circle(3).loft().rotate((0, 0, 0), (1, 2, 3), 40)


SHAPES = {
    "bracket": bracket,
    "leaning cone": leaning,
    "ball": lambda: cq.Workplane().sphere(5).translate((3, 2, 1)),
    "ring": lambda: cq.Workplane().add(cq.Solid.makeTorus(10, 3)),
    "half ring": lambda: cq.Workplane("XZ").moveTo(10, 0).circle(3).revolve(200, (0, 0), (0, 1)),
    "tee": lambda: cq.Workplane().cylinder(30, 5).union(cq.Workplane("XZ").circle(3).extrude(20)),
    "shell": lambda: cq.Workplane().box(20, 20, 10).edges("|Z").fillet(3).faces(">Z").shell(-1),
    "oval": lambda: cq.Workplane().ellipse(9, 5).extrude(4),
    "far away": lambda: cq.Workplane().box(3, 4, 5).edges().fillet(1).translate((5000, -8000, 2000)),
    "hollow": lambda: cq.Workplane().box(9, 9, 9).cut(cq.Workplane().sphere(3)),
}


@pytest.mark.parametrize("name", SHAPES)
def test_agrees_with_open_cascade(name, tmp_path):
    shape = SHAPES[name]()
    got = measured(one(shape, tmp_path / "part.step"))
    solid = shape.val()
    volume = solid.Volume(1e-10)
    assert got[0] == pytest.approx(volume, rel=1e-7)
    middle = cq.Shape.centerOfMass(solid).toTuple()
    assert np.array(got[2:5]) / got[0] == pytest.approx(np.array(middle), abs=1e-4)


def test_periodic_spline(tmp_path):
    """Checked with a fine polygon, as Open CASCADE integrates such a side poorly."""
    points = [cq.Vector(*p) for p in [(10, 0), (5, 9), (-7, 6), (-6, -8)]]
    edge = cq.Edge.makeSpline(points, periodic=True)
    solid = cq.Solid.extrudeLinear(cq.Wire.assembleEdges([edge]), [], cq.Vector(0, 0, 5))
    x, y = np.array([edge.positionAt(k / 20000).toTuple()[:2] for k in range(20000)]).T
    area = abs(x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2
    assert measured(one(solid, tmp_path / "part.step"))[0] == pytest.approx(5 * area, rel=1e-7)


@pytest.mark.parametrize("name", ["leaning cone", "half ring", "oval", "bracket"])
def test_weighted_splines(name, tmp_path):
    """The same shapes with each surface as a weighted spline, read, written and read."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert

    exact = SHAPES[name]().val()
    splines = cq.Shape.cast(BRepBuilderAPI_NurbsConvert(exact.wrapped).Shape())
    part = one(splines, tmp_path / "in.step")
    assert "RATIONAL_B_SPLINE_SURFACE" in (tmp_path / "in.step").read_text()
    model = sg.Model()
    program = model.compile(model.add(part))
    assert integrals(program)[0] == pytest.approx(exact.Volume(1e-10), rel=1e-7)
    program.export_step([], tmp_path / "out.step")
    back = cq.importers.importStep(str(tmp_path / "out.step")).val()
    assert back.isValid()
    assert back.Volume(1e-10) == pytest.approx(exact.Volume(1e-10), rel=1e-5)


def test_cut_by_a_parameter(tmp_path):
    """The rates of a drilled part are those of the hole."""
    part = one(cq.Workplane().box(20, 20, 8).edges("|Z").fillet(3), tmp_path / "part.step")
    model = sg.Model()
    radius, x = model.param("radius", 2.0), model.param("x", 1.0)
    program = model.compile(model.add(part) - model.cylinder(radius, 20.0).translate(x, 0.0, -10.0))
    theta = torch.tensor([2.0, 1.0], dtype=torch.float64, requires_grad=True)
    got = program.integrals(theta)
    block = (400 - (4 - math.pi) * 9) * 8
    assert got[0].item() == pytest.approx(block - 32 * math.pi, rel=1e-12)
    got[0].backward()
    assert theta.grad.numpy() == pytest.approx([-32 * math.pi, 0], abs=1e-9)
    theta.grad = None
    got = program.integrals(theta)
    got[2].backward()
    assert theta.grad.numpy() == pytest.approx([-32 * math.pi, -32 * math.pi], abs=1e-9)


def test_assembly(tmp_path):
    """Names and places come from the assembly, and one shape can be used twice."""
    pin = cq.Workplane().circle(1).extrude(6)
    inner = cq.Assembly(name="pair").add(pin, name="pin", loc=cq.Location((4, 0, 0)))
    whole = cq.Assembly(cq.Workplane().box(20, 10, 2), name="plate")
    whole.add(inner, loc=cq.Location((0, 0, 5), (1, 0, 0), 90))
    whole.add(pin, name="other", loc=cq.Location((-4, 0, 0)))
    whole.export(str(tmp_path / "all.step"))
    parts = sg.read_step(tmp_path / "all.step")
    assert len(parts) == 3 and parts[0].name.startswith("plate")
    middles = sorted(tuple(np.round(measured(p)[2:5] / measured(p)[0], 9) + 0.0) for p in parts)
    assert middles == [(-4, 0, 3), (0, 0, 0), (4, -3, 5)]
    model = sg.Model()
    together = model.add(parts[0]) | model.add(parts[2])
    volume = integrals(model.compile(together))[0]
    assert volume == pytest.approx(400 + math.pi * 5, rel=1e-12)


def test_read_part_is_a_part_like_others(tmp_path):
    """It can be rounded, turned, meshed, written and read again."""
    part = one(cq.Workplane().box(10, 12, 14), tmp_path / "box.step")
    model = sg.Model()
    size = model.param("size", 1.0)
    program = model.compile(model.add(part).fillet_edges(size).rotate(0, 0, 30.0))
    program.export_step([1.0], tmp_path / "round.step")
    [again] = sg.read_step(tmp_path / "round.step")
    want = integrals(program, 1.0)
    assert measured(again) == pytest.approx(want, rel=1e-9, abs=1e-8)
    vertices, faces, *_ = program(torch.tensor([1.0], dtype=torch.float64))
    assert len(vertices) and len(faces)


def test_clear_errors(tmp_path):
    (tmp_path / "no.step").write_text("solid stl")
    with pytest.raises(sg.CadBuildError, match="not a STEP file"):
        sg.read_step(tmp_path / "no.step")
    path = tmp_path / "bad.step"
    cq.exporters.export(cq.Workplane().box(1, 2, 3), str(path))
    text = path.read_text()
    first = text.index("ADVANCED_FACE")
    path.write_text(text.replace(text[first:text.index(";", first)], "ADVANCED_FACE('',(),$,.T.)", 1))
    [part] = sg.read_step(path)
    assert part.problem()
    with pytest.raises(sg.CadBuildError):
        measured(part)
