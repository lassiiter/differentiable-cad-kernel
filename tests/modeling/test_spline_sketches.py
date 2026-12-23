"""Sketches with Bézier and spline sides agree with Open CASCADE and with rebuilds."""

import math

import numpy as np
import pytest
import torch

import solidgrad as sg
from tests.shapes import check

cq = pytest.importorskip("cadquery")
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.Geom import Geom_BezierCurve
from OCP.gp import gp_Pnt, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.TColgp import TColgp_Array1OfPnt


def edge(*points):
    poles = TColgp_Array1OfPnt(1, len(points))
    for i, (x, y) in enumerate(points):
        poles.SetValue(i+1, gp_Pnt(x, y, 0))
    return BRepBuilderAPI_MakeEdge(Geom_BezierCurve(poles)).Edge()


def cubics(points, tangents=None):
    """Bézier edges of the cubic spline through points, over the distances between them.

    Found from all its conditions at once, four numbers a stretch. Without tangents it
    is closed.
    """
    p = np.array(points+points[:1] if tangents is None else points, float)
    h = np.hypot(*np.diff(p, axis=0).T)
    n = len(h)
    rows, sides = [], []

    def at(i, t, order):
        row = np.zeros(4*n)
        for k in range(order, 4):
            row[4*i+k] = math.perm(k, order)*t**(k-order)
        return row

    for i in range(n):
        rows += [at(i, 0, 0), at(i, h[i], 0)]
        sides += [p[i], p[i+1]]
    for i in range(n if tangents is None else n-1):
        for order in (1, 2):
            rows.append(at(i, h[i], order)-at((i+1) % n, 0, order))
            sides.append((0, 0))
    if tangents is not None:
        rows += [at(0, 0, 1), at(n-1, h[-1], 1)]
        sides += [np.array(t)/math.hypot(*t) for t in tangents]
    c = np.linalg.solve(np.array(rows), np.array(sides)).reshape(n, 4, 2)
    slopes = [(c[i, 1], c[i, 1]+2*h[i]*c[i, 2]+3*h[i]**2*c[i, 3]) for i in range(n)]
    return [edge(p[i], p[i]+h[i]/3*a, p[i+1]-h[i]/3*b, p[i+1]) for i, (a, b) in enumerate(slopes)]


def measures(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, 1e-12)
    BRepGProp.SurfaceProperties_s(shape, area, 1e-12)
    c = volume.CentreOfMass()
    v = volume.Mass()
    return [v, area.Mass(), v*c.X(), v*c.Y(), v*c.Z()]


def prism(edges, height):
    make = BRepBuilderAPI_MakeWire()
    for e in edges:
        make.Add(e)
    face = BRepBuilderAPI_MakeFace(make.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, height)).Shape()


def agrees(program, shape, tol=1e-8):
    theta = program.initial_theta(dtype=torch.float64)
    own = program.integrals(theta).tolist()
    ref = measures(shape)
    assert own[0] == pytest.approx(ref[0], rel=tol)
    assert own[1:5] == pytest.approx(ref[1:], rel=tol, abs=1e-6)


def test_letter_like_outline_with_a_curved_hole():
    m = sg.Model()
    w, bulge = m.param("w", 6.), m.param("bulge", 2.)
    hole = m.sketch().move_to(2., 2.).bezier_to(4., 2., controls=[(3., 1.)]).bezier_to(
        2., 2., controls=[(4.5, 4.), (1.5, 4.)])
    outline = m.sketch().move_to(0., 0.).line_to(w, 0.).bezier_to(
        w, 5., controls=[(w+bulge, 1.), (w+bulge, 4.)]).line_to(0., 5.).close()
    p = m.compile(outline.hole(hole).extrude(3.))
    a = edge((0, 0), (6, 0)), edge((6, 0), (8, 1), (8, 4), (6, 5)), edge((6, 5), (0, 5)), edge((0, 5), (0, 0))
    b = edge((2, 2), (1.5, 4), (4.5, 4), (4, 2)), edge((4, 2), (3, 1), (2, 2))
    solid, hollow = prism(a, 3), prism(b, 3)
    own = p.integrals(p.initial_theta(dtype=torch.float64)).tolist()
    ref = [abs(x)-abs(y) for x, y in zip(measures(solid), measures(hollow))]
    ref.pop(1)
    own.pop(1)
    assert own[:4] == pytest.approx(ref, rel=1e-9)
    check(p, [6., 2.])


def test_spline_through_points_with_tangents():
    m = sg.Model()
    h = m.param("h", 3.)
    s = m.sketch().move_to(0., 0.).line_to(10., 0.).spline_to(
        [(7., h), (4., 2.5), (0., 4.)], start_tangent=(0., 2.), end_tangent=(-1., 0.)).close()
    p = m.compile(s.extrude(2.))
    curve = cubics([(10, 0), (7, 3), (4, 2.5), (0, 4)], tangents=[(0, 1), (-1, 0)])
    agrees(p, prism([edge((0, 0), (10, 0)), *curve, edge((0, 4), (0, 0))], 2))
    check(p, [3.])


def test_closed_spline_extruded_and_exported(tmp_path):
    points = [(5, 0), (3, 4), (-2, 3), (-5, -1), (0, -3)]
    m = sg.Model()
    k = m.param("k", 1.)
    p = m.compile(m.sketch().closed_spline([(x*k, y) for x, y in points]).extrude(4.))
    ref = prism(cubics(points), 4)
    agrees(p, ref)
    base = check(p, [1.], segments=48)
    assert abs(base.plate_moments()[0]/measures(ref)[0]-1) < 1e-8
    path = tmp_path/"loop.step"
    p.export_step([1.], path)
    back = cq.importers.importStep(str(path)).val()
    assert back.isValid()
    assert measures(back.wrapped)[0] == pytest.approx(measures(ref)[0], rel=1e-8)


@pytest.mark.parametrize("angle", [360., 100.])
def test_vase_turned_from_a_spline(angle, tmp_path):
    m = sg.Model()
    r = m.param("r", 5.)
    s = m.sketch(y_dir=(0., 0., 1.)).move_to(0., 0.).line_to(3., 0.).spline_to(
        [(r, 4.), (2., 10.)]).line_to(0., 10.).close()
    p = m.compile(s.revolve(angle))
    base = check(p, [5.], segments=48)
    path = tmp_path/"vase.step"
    p.export_step([5.], path)
    back = cq.importers.importStep(str(path)).val()
    assert back.isValid()
    assert measures(back.wrapped)[0] == pytest.approx(base.plate_moments()[0], rel=1e-7)


def test_bad_sketches_are_explained():
    m = sg.Model()
    with pytest.raises(ValueError, match="move_to"):
        m.sketch().bezier_to(1., 1., controls=[(0., 1.)])
    with pytest.raises(ValueError, match="control point"):
        m.sketch().move_to(0., 0.).bezier_to(1., 1., controls=[])
    with pytest.raises(ValueError, match="three points"):
        m.sketch().closed_spline([(0., 0.), (1., 0.)])
    loop = m.sketch().move_to(0., 0.).bezier_to(4., 0., controls=[(9., 5.), (-5., 5.)]).line_to(2., -3.).close()
    p = m.compile(loop.extrude(1.))
    with pytest.raises(sg.CadBuildError, match="cross or touch"):
        p.integrals(p.initial_theta(dtype=torch.float64))
    with pytest.raises(ValueError, match="lines and circular arcs"):
        p.extrusion_distance(p.initial_theta(dtype=torch.float64), torch.zeros(1, 3, dtype=torch.float64))


def test_a_freeform_outline_is_not_swept_as_a_straight_one():
    m = sg.Model()
    outline = m.xy().sketch().move_to(0.0, 0.0).line_to(2.0, 0.0)
    outline.bezier_to(0.0, 0.0, controls=[(1.0, 2.0)])
    bar = outline.sweep(m.path((0.0, 0.0, 0.0)).line_to(0.0, 0.0, 9.0))
    with pytest.raises(sg.CadBuildError, match="freeform side"):
        m.compile(bar).capture([])
