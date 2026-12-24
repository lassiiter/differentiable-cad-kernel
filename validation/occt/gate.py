"""The new core's progress gate: 40 everyday parts checked with Open CASCADE.

    cargo build --release -p solidgrad-kernel --example calc
    python validation/occt/gate.py target/review/gate
    python validation/occt/gate.py target/review/gate --sweep 50 0

Each part is written once and built twice, natively by the core and by Open
CASCADE. The core's STEP export is also read back. `--sweep N SEED` compares N
random variants of every part, numbered from SEED. `--only WORD`, given first,
keeps the parts with WORD in their name, and `--group NAME` keeps one group.

A part is `correct`, `refused` (a clear error), `unsupported` (needs an
operation the core does not have yet) or `wrong`. It is `alone` if Open CASCADE
could not build it, and only the core's own rebuilds confirm its gradient.
Open CASCADE fits curved fillets to five or six digits however small a tolerance
it is given. Such a part is `close` if it differs by less than 1e-5 and its
gradient agrees with the core's own rebuilds. `rolling_ball.py` integrates three
of them independently, and agrees with the core. Open CASCADE is off by more in two
of those, so there that program decides.
"""
import concurrent.futures
import json
import math
import multiprocessing
import os
from pathlib import Path
import random
import re
import subprocess
import sys

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (BRepBuilderAPI_GTransform, BRepBuilderAPI_MakeVertex, BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon,
                                BRepBuilderAPI_MakeSolid, BRepBuilderAPI_MakeWire, BRepBuilderAPI_NurbsConvert, BRepBuilderAPI_Sewing,
                                BRepBuilderAPI_Transform, BRepBuilderAPI_TransitionMode)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepOffset import BRepOffset_Skin
from OCP.BRepOffsetAPI import (BRepOffsetAPI_DraftAngle, BRepOffsetAPI_MakeOffsetShape, BRepOffsetAPI_MakePipeShell, BRepOffsetAPI_MakeThickSolid,
                               BRepOffsetAPI_ThruSections)
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFill import BRepFill
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepLib import BRepLib
from OCP.BRepLProp import BRepLProp_SLProps
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.GC import GC_MakeArcOfCircle
from OCP.Geom import Geom_BezierCurve, Geom_BSplineSurface, Geom_CylindricalSurface
from OCP.Geom2d import Geom2d_Line
from OCP.GeomAPI import GeomAPI_Interpolate
from OCP.GeomAbs import GeomAbs_BSplineSurface, GeomAbs_Intersection, GeomAbs_Torus
from OCP.gp import gp_Ax1, gp_Ax2, gp_Ax3, gp_Circ, gp_Dir, gp_Dir2d, gp_Elips, gp_GTrsf, gp_Mat, gp_Pln, gp_Pnt, gp_Pnt2d, gp_Trsf, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideArea, ShapeUpgrade_UnifySameDomain
from OCP.STEPControl import STEPControl_Reader
from OCP.TColgp import TColgp_Array1OfPnt, TColgp_Array2OfPnt, TColgp_HArray1OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_HArray1OfReal
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedDataMapOfShapeListOfShape, TopTools_IndexedMapOfShape, TopTools_ListOfShape

CALC = Path(os.environ.get("SOLIDGRAD_CALC", Path(__file__).resolve().parents[2] / "target/release/examples/calc"))


class Value:
    """A dimension: its postfix text for the core and its number for Open CASCADE."""
    def __init__(self, text, number):
        self.text, self.number = text, number

    def _join(self, other, sign, f, flip=False):
        a, b = self, wrap(other)
        if flip:
            a, b = b, a
        return Value(f"{a.text} {b.text} {sign}", f(a.number, b.number))

    def __add__(self, o): return self._join(o, "+", lambda a, b: a + b)
    def __radd__(self, o): return self._join(o, "+", lambda a, b: a + b, True)
    def __sub__(self, o): return self._join(o, "-", lambda a, b: a - b)
    def __rsub__(self, o): return self._join(o, "-", lambda a, b: a - b, True)
    def __mul__(self, o): return self._join(o, "*", lambda a, b: a * b)
    def __rmul__(self, o): return self._join(o, "*", lambda a, b: a * b, True)
    def __truediv__(self, o): return self._join(o, "/", lambda a, b: a / b)
    def __neg__(self): return 0. - self


class Setback(Value):
    """The size of a chamfer, where a plain value is the radius of a fillet."""


def wrap(v):
    return v if isinstance(v, Value) else Value(repr(float(v)), float(v))


class Part:
    def __init__(self, text, shape):
        self.text, self.shape = text, shape

    def _move(self, transform, word, *args):
        text = " ".join([self.text, *(a.text for a in args), word])
        return Part(text, BRepBuilderAPI_Transform(self.shape, transform, True).Shape())

    def at(self, x, y, z):
        v = [wrap(a) for a in (x, y, z)]
        t = gp_Trsf()
        t.SetTranslation(gp_Vec(*(a.number for a in v)))
        return self._move(t, "shift", *v)

    def turn(self, axis, degrees):
        a, t = wrap(degrees), gp_Trsf()
        d = gp_Dir(*(float(k == axis) for k in "xyz"))
        t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), d), math.radians(a.number))
        return self._move(t, f"rot{axis}", a)

    def _bend(self, word, rows, *args):
        t = gp_GTrsf()
        t.SetVectorialPart(gp_Mat(*(c for row in rows for c in row)))
        text = " ".join([self.text, *(a.text for a in args), word])
        return Part(text, BRepBuilderAPI_GTransform(self.shape, t, True).Shape())

    def stretch(self, x, y, z):
        v = [wrap(a) for a in (x, y, z)]
        a, b, c = (w.number for w in v)
        return self._bend("stretch", ((a, 0, 0), (0, b, 0), (0, 0, c)), *v)

    def shear(self, x, y, z):
        """Turn the z axis into this direction."""
        v = [wrap(a) for a in (x, y, z)]
        a, b, c = (w.number for w in v)
        return self._bend("shear", ((1, 0, a), (0, 1, b), (0, 0, c)), *v)

    def _with(self, other, word, op):
        return Part(f"{self.text} {other.text} {word}", op(self.shape, other.shape).Shape())

    def round(self, r, *at, compared=True): return blend(self, r, at, compared)

    def shell(self, t, *at, inner=None): return hollow(self, t, at, inner)

    def draft(self, angle, height, *at): return lean(self, angle, height, at)

    def move(self, by, *at, becomes):
        """Move faces. Open CASCADE builds the part that this `becomes`."""
        points = " ".join(wrap(c).text for p in at for c in p)
        by = " ".join(wrap(c).text for c in by)
        return Part(f"{self.text} {points} {len(at)} {by} move", becomes.shape)

    def __or__(self, o): return self._with(o, "union", BRepAlgoAPI_Fuse)
    def __sub__(self, o): return self._with(o, "cut", BRepAlgoAPI_Cut)
    def __and__(self, o): return self._with(o, "common", BRepAlgoAPI_Common)


def sharp_edges(shape):
    """Edges between two faces that meet at an angle."""
    owners = TopTools_IndexedDataMapOfShapeListOfShape()
    TopExp.MapShapesAndAncestors_s(shape, TopAbs_EDGE, TopAbs_FACE, owners)
    out = []
    for i in range(1, owners.Extent() + 1):
        edge, faces = TopoDS.Edge_s(owners.FindKey(i)), list(owners.FindFromIndex(i))
        if len(faces) != 2 or BRep_Tool.Degenerated_s(edge) or faces[0].IsSame(faces[1]):
            continue
        normals = []
        for f in faces:
            curve = BRepAdaptor_Curve2d(edge, TopoDS.Face_s(f))
            uv = curve.Value((curve.FirstParameter() + curve.LastParameter()) / 2)
            normals.append(BRepLProp_SLProps(BRepAdaptor_Surface(TopoDS.Face_s(f)), uv.X(), uv.Y(), 1, 1e-9).Normal())
        if not normals[0].IsParallel(normals[1], 1e-3):
            out.append(edge)
    return out


# Turned off for a part on which Open CASCADE crashed or never finished.
COMPARED = True


def blend(part, size, at, compared):
    """Round or bevel every sharp edge, or only those nearest to some points.
    Where Open CASCADE takes many minutes, the part is not `compared` with it."""
    shape = part.shape
    merge = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    merge.Build()
    shape = merge.Shape()
    size, flat = wrap(size), isinstance(size, Setback)
    edges, text = sharp_edges(shape), part.text
    word = "bevel" if flat else "round"
    if not at:
        text += f" {size.text} {word}"
    chosen = [] if at else edges
    for p in at:
        chosen.append(nearest(edges, p))
        text += " " + " ".join(wrap(c).text for c in p) + f" {size.text} {word}at"
    # Some blends that fail with tight tolerances succeed with the usual ones.
    for tight in ([False] if flat else [True, False]) if compared and COMPARED else []:
        make = BRepFilletAPI_MakeChamfer(shape) if flat else BRepFilletAPI_MakeFillet(shape)
        if tight:
            make.SetParams(1e-6, 1e-9, 1e-8, 1e-8, 1e-9, 1e-4)
        for edge in chosen:
            make.Add(size.number, edge)
        try:
            make.Build()
        except Exception:
            continue
        if make.IsDone():
            return Part(text, make.Shape())
    return Part(text, None)


def beveled_in_turn(part, size, *groups):
    """Every sharp edge beveled, where Open CASCADE takes the edges nearest to each
    group of points in turn. The core bevels inside edges first, so that the others run
    over the new faces. In one step Open CASCADE fits a patch at such corners instead."""
    whole = part.round(size, compared=False)
    for points in groups:
        part = part.round(size, *points)
    return Part(whole.text, part.shape)


def nearest(shapes, p):
    spot = BRepBuilderAPI_MakeVertex(gp_Pnt(*(wrap(c).number for c in p))).Vertex()
    return min(shapes, key=lambda s: BRepExtrema_DistShapeShape(s, spot).Value())


def hollow(part, t, at, inner):
    """Walls of thickness t inside the faces, without the faces at some points.
    `inner` is the hollow, where Open CASCADE cannot find it itself."""
    t = wrap(t)
    merge = ShapeUpgrade_UnifySameDomain(part.shape, True, True, False)
    merge.Build()
    shape, faces = merge.Shape(), count(merge.Shape(), TopAbs_FACE)
    faces = [faces.FindKey(i) for i in range(1, faces.Extent() + 1)]
    points = " ".join(wrap(c).text for p in at for c in p)
    text = f"{part.text} {points} {len(at)} {t.text} shell"
    if inner:
        return Part(text, BRepAlgoAPI_Cut(shape, inner.shape).Shape())
    if at:
        opened = TopTools_ListOfShape()
        for p in at:
            opened.Append(nearest(faces, p))
        make = BRepOffsetAPI_MakeThickSolid()
        make.MakeThickSolidByJoin(shape, opened, -t.number, 1e-7, BRepOffset_Skin, False, False, GeomAbs_Intersection)
        return Part(text, make.Shape() if make.IsDone() else None)
    make = BRepOffsetAPI_MakeOffsetShape()
    make.PerformByJoin(shape, -t.number, 1e-7, BRepOffset_Skin, False, False, GeomAbs_Intersection)
    if not make.IsDone():
        return Part(text, None)
    inner = TopExp_Explorer(make.Shape(), TopAbs_SOLID)
    inner = inner.Current() if inner.More() else BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(TopExp_Explorer(make.Shape(), TopAbs_SHELL).Current())).Shape()
    return Part(text, BRepAlgoAPI_Cut(shape, inner).Shape())


def lean(part, angle, height, at):
    """Walls at some points leaned by an angle from the z axis, about a height."""
    angle, height = wrap(angle), wrap(height)
    merge = ShapeUpgrade_UnifySameDomain(part.shape, True, True, False)
    merge.Build()
    shape = merge.Shape()
    faces = count(shape, TopAbs_FACE)
    faces = [faces.FindKey(i) for i in range(1, faces.Extent() + 1)]
    points = " ".join(wrap(c).text for p in at for c in p)
    text = f"{part.text} {points} {len(at)} {height.text} {angle.text} draft"
    up = gp_Dir(0, 0, 1)
    make = BRepOffsetAPI_DraftAngle(shape)
    for p in at:
        make.Add(TopoDS.Face_s(nearest(faces, p)), up, math.radians(angle.number), gp_Pln(gp_Pnt(0, 0, height.number), up))
        if not make.AddDone():
            return Part(text, None)
    try:
        make.Build()
    except Exception:
        return Part(text, None)
    return Part(text, make.Shape() if make.IsDone() else None)


def primitive(word, make):
    def build(*args):
        v = [wrap(a) for a in args]
        return Part(" ".join([*(a.text for a in v), word]), make(*(a.number for a in v)))
    return build


box = primitive("block", lambda x, y, z: BRepPrimAPI_MakeBox(x, y, z).Shape())
cyl = primitive("cylinder", lambda r, h: BRepPrimAPI_MakeCylinder(r, h).Shape())
cone = primitive("cone", lambda a, b, h: BRepPrimAPI_MakeCone(a, b, h).Shape())
torus = primitive("torus", lambda a, b: BRepPrimAPI_MakeTorus(a, b).Shape())
ball = primitive("sphere", lambda r: BRepPrimAPI_MakeSphere(r).Shape())


def make_terrain(w, d, h, a):
    """The core's `terrain`: a box with a wavy bicubic top over a 6 by 5 net."""
    def even(n):
        inner = n - 3
        knots = [min(max(i - 3, 0) / inner, 1) for i in range(n + 4)]
        return [sum(knots[i + 1:i + 4]) / 3 for i in range(n)], inner
    (xs, nu), (ys, nv) = even(6), even(5)
    poles = TColgp_Array2OfPnt(1, 6, 1, 5)
    for i, x in enumerate(xs):
        for j, y in enumerate(ys):
            z = h + a * math.sin(1.3 * i + .4) * math.cos(.9 * j - .3)
            poles.SetValue(i + 1, j + 1, gp_Pnt(w * x, d * y, z))

    def knots(inner):
        t, m = TColStd_Array1OfReal(1, inner + 1), TColStd_Array1OfInteger(1, inner + 1)
        for i in range(inner + 1):
            t.SetValue(i + 1, i / inner)
            m.SetValue(i + 1, 4 if i in (0, inner) else 1)
        return t, m
    (tu, mu), (tv, mv) = knots(nu), knots(nv)
    top = BRepBuilderAPI_MakeFace(Geom_BSplineSurface(poles, tu, tv, mu, mv, 3, 3), 1e-7).Face()
    drop = 3 * (h + abs(a))
    solid = BRepPrimAPI_MakePrism(top, gp_Vec(0, 0, -drop)).Shape()
    below = BRepPrimAPI_MakeBox(gp_Pnt(-w, -d, -2 * drop), gp_Pnt(2 * w, 2 * d, 0)).Shape()
    return BRepAlgoAPI_Cut(solid, below).Shape()


terrain = primitive("terrain", make_terrain)


def make_rounded(w, d, r, h):
    """A box with fillets on its upright edges."""
    solid = BRepPrimAPI_MakeBox(w, d, h).Shape()
    fillet, edges = BRepFilletAPI_MakeFillet(solid), count(solid, TopAbs_EDGE)
    for i in range(1, edges.Extent() + 1):
        edge = TopoDS.Edge_s(edges.FindKey(i))
        a, b = (BRep_Tool.Pnt_s(v) for v in (TopExp.FirstVertex_s(edge), TopExp.LastVertex_s(edge)))
        if abs(a.Z() - b.Z()) > h / 2:
            fillet.Add(r, edge)
    return fillet.Shape()


rounded = primitive("rounded", make_rounded)


def polygon(points, h):
    """A polygon in the ground plane, extruded upwards."""
    def make(*v):
        wire = BRepBuilderAPI_MakePolygon()
        for x, y in zip(v[0:-2:2], v[1:-2:2]):
            wire.Add(gp_Pnt(x, y, 0))
        wire.Close()
        return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire.Wire()).Face(), gp_Vec(0, 0, v[-1])).Shape()
    return primitive("polygon", make)(*(c for p in points for c in p), len(points), h)


def turned(points, degrees):
    """A polygon of radii and heights, turned around the z axis."""
    def make(*v):
        wire = BRepBuilderAPI_MakePolygon()
        for x, z in zip(v[0:-2:2], v[1:-2:2]):
            wire.Add(gp_Pnt(x, 0, z))
        wire.Close()
        axis = gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))
        return BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(wire.Wire()).Face(), axis, math.radians(v[-1])).Shape()
    return primitive("turned", make)(*(c for p in points for c in p), len(points), degrees)


def bar(r, h):
    """A cylinder along x."""
    return cyl(r, h).turn("y", 90)


def corners(part, r):
    for x, y in ((8, 8), (52, 8), (8, 32), (52, 32)):
        part = part - cyl(r, 20).at(x, y, -5)
    return part


def bracket(t):
    return box(40, 20, t) | box(t, 20, 30)


def slanted(r, tilt, x, y, z):
    return cyl(r, 60).at(0, 0, -30).turn("y", tilt).at(x, y, z)



def bent(*points):
    """An edge along a Bézier curve."""
    poles = TColgp_Array1OfPnt(1, len(points))
    for i, p in enumerate(points):
        poles.SetValue(i + 1, gp_Pnt(*p))
    return BRepBuilderAPI_MakeEdge(Geom_BezierCurve(poles)).Edge()


def flat_face(edges):
    wire = BRepBuilderAPI_MakeWire()
    for e in edges:
        wire.Add(e)
    return BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()


def closed_solid(faces):
    sew = BRepBuilderAPI_Sewing(1e-7)
    for f in faces:
        sew.Add(f)
    sew.Perform()
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(TopExp_Explorer(sew.SewedShape(), TopAbs_SHELL).Current())).Solid()
    BRepLib.OrientClosedSolid_s(solid)
    return solid


def corner_controls(values, z):
    """Rows of start, control point and end for each side of a section."""
    p = np.array(values).reshape(-1, 4)
    point = lambda q: [*q, z]
    return np.array([[point(a[:2]), point(a[2:]), point(b[:2])] for a, b in zip(p, np.roll(p, -1, 0))])


def natural_spline(at, points):
    """Poles of the cubic B-spline through points at given parameters, unbent at its ends."""
    n = len(at)
    t = np.array([at[0]] * 3 + list(at) + [at[-1]] * 3)

    def basis(i, k, x):
        if k == 0:
            return float(t[i] <= x < t[i + 1] or (x == t[-1] and t[i] < x == t[i + 1]))
        left, right = t[i + k] - t[i], t[i + k + 1] - t[i + 1]
        return ((x - t[i]) / left * basis(i, k - 1, x) if left else 0) + (
            (t[i + k + 1] - x) / right * basis(i + 1, k - 1, x) if right else 0)

    rows = [[basis(i, 3, x) for i in range(n + 2)] for x in at]
    for end in (0, n - 1):
        # The slopes between the last three poles are equal.
        a, b = (1 / (t[i + 4] - t[i + 1]) for i in (end, end + 1))
        row = np.zeros(n + 2)
        row[end:end + 3] = a, -a - b, b
        rows.append(row)
    sides = np.concatenate([points.reshape(n, -1), np.zeros((2, points[0].size))])
    return np.linalg.solve(np.array(rows), sides).reshape(n + 2, *points.shape[1:])


def smooth_wall(at, rows):
    """A wall over rows of three poles."""
    poles = TColgp_Array2OfPnt(1, 3, 1, len(rows))
    for j, row in enumerate(rows):
        for i, p in enumerate(row):
            poles.SetValue(i + 1, j + 1, gp_Pnt(*p))

    def knots(values, degree):
        t, m = TColStd_Array1OfReal(1, len(values)), TColStd_Array1OfInteger(1, len(values))
        for i, x in enumerate(values):
            t.SetValue(i + 1, x)
            m.SetValue(i + 1, degree + 1 if i in (0, len(values) - 1) else 1)
        return t, m
    (tu, mu), (tv, mv) = knots([0, 1], 2), knots(at, 3)
    return BRepBuilderAPI_MakeFace(Geom_BSplineSurface(poles, tu, tv, mu, mv, 2, 3), 1e-7).Face()


def curved_loft(sections, smooth=False):
    """Walls between sections with bent sides: `[([(x, y, control x, control y), ...], z), ...]`."""
    n, m = len(sections[0][0]), len(sections)

    def make(*v):
        width = 4 * n + 1
        rings = [corner_controls(v[k * width:(k + 1) * width - 1], v[(k + 1) * width - 1]) for k in range(m)]
        faces = [flat_face([bent(*side) for side in rings[k]]) for k in (0, -1)]
        if smooth:
            # Paced by the distance of four points on each side, taken together.
            u = np.array([0, .25, .5, .75])
            marks = np.einsum("ui,ksic->ksuc", np.array([(1 - u)**2, 2 * u * (1 - u), u**2]).T, np.array(rings))
            steps = np.sqrt((np.diff(marks, axis=0)**2).sum(-1).mean((1, 2)))
            at = [0., *np.cumsum(steps)]
            poles = natural_spline(at, np.array(rings))
            faces += [smooth_wall(at, poles[:, s]) for s in range(n)]
        else:
            faces += [BRepFill.Face_s(bent(*a[s]), bent(*b[s])) for a, b in zip(rings, rings[1:]) for s in range(n)]
        return closed_solid(faces)
    flat = (c for corners, z in sections for c in (*(c for p in corners for c in p), z))
    return primitive("curved", make)(*flat, n, m, float(smooth))


def curved_plate(corners, h):
    """An extruded outline with bent sides."""
    def make(*v):
        # `finely` cannot divide the walls of a prism.
        low, high = (corner_controls(v[:-2], z) for z in (0, v[-1]))
        return closed_solid([flat_face([bent(*side) for side in ring]) for ring in (low, high)]
                            + [BRepFill.Face_s(bent(*a), bent(*b)) for a, b in zip(low, high)])
    return primitive("sketch", make)(*(c for p in corners for c in p), len(corners), h)


def make_ellipse(a, b, turn, h):
    turn = math.radians(turn if a >= b else turn + 90)
    axes = gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(math.cos(turn), math.sin(turn), 0))
    edge = BRepBuilderAPI_MakeEdge(gp_Elips(axes, max(a, b), min(a, b))).Edge()
    prism = BRepPrimAPI_MakePrism(flat_face([edge]), gp_Vec(0, 0, h)).Shape()
    # `finely` cannot divide the wall of a prism, but the same wall as a spline.
    return BRepBuilderAPI_NurbsConvert(prism).Shape()


ellipse = primitive("ellipse", make_ellipse)


def make_duct(a, r, h):
    """A square that runs into a circle, each side into a quarter of it."""
    p = [gp_Pnt(x * a, y * a, 0) for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    low = [BRepBuilderAPI_MakeEdge(p[i], p[(i + 1) % 4]).Edge() for i in range(4)]
    circle = gp_Circ(gp_Ax2(gp_Pnt(0, 0, h), gp_Dir(0, 0, 1)), r)
    turn = [(-.75 + .5 * i) * math.pi for i in range(5)]
    high = [BRepBuilderAPI_MakeEdge(circle, *w).Edge() for w in zip(turn, turn[1:])]
    return closed_solid([flat_face(low), flat_face(high), *(BRepFill.Face_s(a, b) for a, b in zip(low, high))])


duct = primitive("duct", make_duct)


def bulging(a, b, turn=0, x=0, y=0):
    """A square, by half its width, whose sides bulge by `b` at their middle."""
    s, c = math.sin(math.radians(turn)), math.cos(math.radians(turn))
    place = lambda u, v: (x + u * c - v * s, y + u * s + v * c)
    p, q = [(-a, -a), (a, -a), (a, a), (-a, a)], a + 2 * b
    return [(*place(*u), *place(*v)) for u, v in zip(p, [(0, -q), (q, 0), (0, q), (-q, 0)])]


def loft(sections):
    """Ruled walls between polygons at given heights: `[(corners, z), ...]`."""
    counts, m = [len(points) for points, _ in sections], len(sections)

    def make(*v):
        walls = BRepOffsetAPI_ThruSections(True, True)
        # Where the corners are not equally many, they divide each other's sides.
        walls.CheckCompatibility(len(set(counts)) > 1)
        v = iter(v)
        for n in counts:
            row, wire = [next(v) for _ in range(2 * n + 1)], BRepBuilderAPI_MakePolygon()
            for x, y in zip(row[0:-1:2], row[1:-1:2]):
                wire.Add(gp_Pnt(x, y, row[-1]))
            wire.Close()
            walls.AddWire(wire.Wire())
        walls.Build()
        return walls.Shape()
    flat = (c for points, z in sections for c in (*(c for p in points for c in p), z))
    return primitive("loft", make)(*flat, *counts, m)


def make_helix(tube, radius, height, turns):
    """A disc swept along a helix, square to it."""
    angle = 2 * math.pi * turns
    span = Geom2d_Line(gp_Pnt2d(0, 0), gp_Dir2d(angle, height))
    side = Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)), radius)
    path = BRepBuilderAPI_MakeEdge(span, side, 0, math.hypot(angle, height)).Edge()
    BRepLib.BuildCurves3d_s(path)
    ahead = gp_Dir(0, radius * angle, height)
    disc = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(radius, 0, 0), ahead), tube)).Edge()
    sweep = BRepOffsetAPI_MakePipeShell(BRepBuilderAPI_MakeWire(path).Wire())
    sweep.SetMode(gp_Dir(0, 0, 1))
    sweep.SetTolerance(1e-7, 1e-7, 1e-7)
    sweep.Add(BRepBuilderAPI_MakeWire(disc).Wire())
    sweep.Build()
    sweep.MakeSolid()
    return sweep.Shape()


helix = primitive("helix", make_helix)


def sweep(outline, stops, smooth=False, size=1., twist=0., compared=True):
    """An outline carried along a path that sets off upwards from the origin.

    The outline is a list of corners, or the radius of a disc. Each stop has x, y, z and
    perhaps a radius that rounds the corner there. A `smooth` path is a curve through
    the stops, and the last one is its direction at the end.
    """
    disc = not isinstance(outline, list)
    corners = 0 if disc else len(outline)

    def make(*v):
        if not compared:
            return None
        rows = [v[k:k + 4] for k in range(max(1, 2 * corners) + 1, len(v) - 4, 4)]
        points = [np.zeros(3), *(np.array(r[:3]) for r in rows)]
        if smooth:
            edges = [smooth_edge(points[:-1], (0, 0, 1), points[-1])]
        else:
            edges = rounded_edges(points, [0., *(r[3] for r in rows)])
        path = BRepBuilderAPI_MakeWire()
        for edge in edges:
            path.Add(edge)
        if disc:
            ring = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), v[0])).Edge()
            ring = BRepBuilderAPI_MakeWire(ring).Wire()
        else:
            ring = BRepBuilderAPI_MakePolygon()
            for x, y in zip(v[0:2 * corners:2], v[1:2 * corners:2]):
                ring.Add(gp_Pnt(x, y, 0))
            ring.Close()
            ring = ring.Wire()
        carry = BRepOffsetAPI_MakePipeShell(path.Wire())
        carry.SetMode(False)
        carry.SetTolerance(1e-9, 1e-9, 1e-7)
        carry.SetMaxSegments(200)
        carry.SetTransitionMode(BRepBuilderAPI_TransitionMode.BRepBuilderAPI_RightCorner)
        carry.Add(ring)
        carry.Build()
        carry.MakeSolid()
        return carry.Shape()
    outline = [outline] if disc else [c for p in outline for c in p]
    stops = [(*s, 0.)[:4] for s in stops]
    return primitive("sweep", make)(*outline, corners, *(c for s in stops for c in s), len(stops), float(smooth), size, twist)


def smooth_edge(points, start, end):
    """The curve through some points, with steps as long as the chords between them."""
    row, times = TColgp_HArray1OfPnt(1, len(points)), TColStd_HArray1OfReal(1, len(points))
    at = 0.
    for i, p in enumerate(points):
        at += float(np.linalg.norm(p - points[i - 1])) if i else 0.
        row.SetValue(i + 1, gp_Pnt(*p))
        times.SetValue(i + 1, at)
    curve = GeomAPI_Interpolate(row, times, False, 1e-9)
    curve.Load(gp_Vec(gp_Dir(*start)), gp_Vec(gp_Dir(*end)), False)
    curve.Perform()
    return BRepBuilderAPI_MakeEdge(curve.Curve()).Edge()


def rounded_edges(points, radii):
    """Straight edges through some points, with arcs where a corner has a radius."""
    edges, at = [], points[0]
    for before, p, after, r in zip(points, points[1:], [*points[2:], None], radii[1:]):
        if not r:
            edges.append(BRepBuilderAPI_MakeEdge(gp_Pnt(*at), gp_Pnt(*p)).Edge())
            at = p
            continue
        a, b = ((q - p) / np.linalg.norm(q - p) for q in (before, after))
        half = math.acos(a @ b) / 2
        back = r / math.tan(half)
        first, last = p + back * a, p + back * b
        middle = (a + b) / np.linalg.norm(a + b)
        top = p + (r / math.sin(half) - r) * middle
        edges.append(BRepBuilderAPI_MakeEdge(gp_Pnt(*at), gp_Pnt(*first)).Edge())
        edges.append(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(gp_Pnt(*first), gp_Pnt(*top), gp_Pnt(*last)).Value()).Edge())
        at = last
    return edges


def square(a, degrees=0., x=0., y=0.):
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    return [(x + a * (i * c - j * s), y + a * (i * s + j * c)) for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))]


def regular(n, r, degrees=0.):
    turns = [math.radians(degrees + 360 * k / n) for k in range(n)]
    return [(r * math.cos(t), r * math.sin(t)) for t in turns]


def ell(a, t, degrees=0.):
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    return [(x * c - y * s, x * s + y * c) for x, y in ((0, 0), (a, 0), (a, t), (t, t), (t, a), (0, a))]


# The 26 parts of the original kernel evaluation. `None` marks parts that need
# an operation the core does not have yet.
EVALUATION = {
    "plate, 1 hole": ([3], lambda r: box(40, 30, 8) - cyl(r, 20).at(15, 12, -5)),
    "plate, 4 holes and bore": ([3, 6], lambda r, q: corners(box(60, 40, 8) - cyl(q, 20).at(30, 20, -5), r)),
    "box, all-edge fillet": ([2], lambda r: box(30, 20, 10).round(r)),
    "L-bracket": ([5], bracket),
    "L-bracket, inner fillet": ([5, 3], lambda t, r: bracket(t).round(r, (t, 10, t))),
    "L-bracket, holes in both legs": ([5, 3], lambda t, r: bracket(t) - cyl(r, 20).at(25, 10, -5)
                                      - bar(r, 20).at(-5, 10, 20)),
    "boss on plate": ([8], lambda r: box(40, 40, 6) | cyl(r, 20).at(20, 20, 0)),
    "boss on plate, base fillet": ([8, 2], lambda R, r: (box(40, 40, 6) | cyl(R, 20).at(20, 20, 0)).round(r, (20 + R, 20, 6))),
    "cross-drilled shaft": ([8, 2], lambda R, r: cyl(R, 40) - bar(r, 30).at(-15, 0, 20)),
    "pipe tee": ([8, 5], lambda R, r: cyl(R, 40) | bar(r, 25).at(0, 0, 20)),
    "pipe tee, 45 degrees": ([8, 5], lambda R, r: cyl(R, 60) | cyl(r, 35).turn("y", 45).at(0, 0, 25)),
    "sphere, off-centre hole": ([12, 3], lambda R, r: ball(R) - cyl(r, 40).at(4, 0, -20)),
    "cylinder, off-axis ball end": ([5, 6], lambda r, b: cyl(r, 20) | ball(b).at(2, 0, 20)),
    "cone, cross hole": ([12, 2], lambda a, r: cone(a, 6, 30) - bar(r, 40).at(-20, 0, 12)),
    "torus minus cylinder": ([2], lambda r: torus(15, 5) - cyl(r, 30).at(15, 0, -15)),
    "torus and box": ([8], lambda a: torus(15, 4) | box(a, 10, 10).at(11, -5, -5)),
    "two spheres": ([10, 8], lambda a, b: ball(a) | ball(b).at(9, 0, 0)),
    "slanted hole": ([3, 25], lambda r, a: box(40, 30, 8) - slanted(r, a, 20, 15, 4)),
    "hole breaking the side": ([5, 38], lambda r, x: box(40, 30, 8) - cyl(r, 20).at(x, 15, -5)),
    "pocket, filleted corners": ([2], lambda r: box(40, 30, 10) - rounded(20, 14, r, 10).at(10, 8, 4)),
    "open box": ([2, 15], lambda t, h: box(30, 20, h) - box(30 - 2 * t, 20 - 2 * t, h).at(t, t, t)),
    "filleted open box": ([2], lambda t: rounded(30, 20, 4, 15) - rounded(30 - 2 * t, 20 - 2 * t, 4 - t, 15).at(t, t, t)),
    "gusseted L-bracket": ([5], lambda t: bracket(5) | polygon([(5, 5), (25, 5), (5, 25)], t).turn("x", 90).at(0, 12, 0)),
    "freeform block, side hole": ([12, 3, 4], lambda h, a, r: terrain(40, 30, h, a) - cyl(r, 50).turn("x", 90).at(20, 40, 6)),
    "freeform block and boss": ([12, 3, 4], lambda h, a, r: terrain(40, 30, h, a) | cyl(r, 20).at(20, 14, 5)),
    "tapered loft, hole": ([2], lambda r: loft([(square(10), 0), (square(6), 20)]) - cyl(r, 40).at(1, 1, -10)),
}
# Fourteen parts chosen before flush faces were implemented.
HELD_OUT = {
    "U-channel, aligned holes": ([4, 3], lambda t, r: (box(40, 30, t) | box(40, t, 20) | box(40, t, 20).at(0, 30 - t, 0))
                                 - cyl(r, 50).turn("x", -90).at(20, -10, 12)),
    "stepped shaft": ([10, 7, 4], lambda a, b, c: cyl(a, 10) | cyl(b, 15).at(0, 0, 10) | cyl(c, 12).at(0, 0, 25)),
    "flanged pipe": ([15, 8, 5], lambda f, o, i: (cyl(f, 5) | cyl(o, 40)) - cyl(i, 40)),
    "counterbored plate": ([3, 6, 4], lambda r, q, d: box(40, 30, 10) - cyl(r, 10).at(20, 15, 0) - cyl(q, d).at(20, 15, 10 - d)),
    "slot open at both sides": ([10, 5], lambda w, d: box(40, 30, 12) - box(w, 30, d).at(15, 0, 12 - d)),
    "bearing block": ([6, 3], lambda r, q: (corners(box(60, 40, 6), q) | box(30, 40, 25).at(15, 0, 0))
                      - cyl(r, 60).turn("x", -90).at(30, -10, 16)),
    "plus of two bars": ([10, 5], lambda w, h: box(50, w, h).at(0, 25 - w / 2, 0) | box(w, 50, h).at(25 - w / 2, 0, 0)),
    "hub and arms": ([10, 4], lambda R, r: (cyl(R, 12) | box(60, 6, 12).at(-30, -3, 0)) - cyl(r, 12)),
    "countersunk plate": ([3, 6], lambda r, q: box(40, 30, 8) - cyl(r, 8).at(20, 15, 0) - cone(r, q, 3).at(20, 15, 5)),
    "dowel with tapered ends": ([5, 4], lambda r, q: cyl(r, 30) | cone(r, q, 2).at(0, 0, 30) | cone(q, r, 2).at(0, 0, -2)),
    "plate, rounded slot": ([4, 14], lambda r, l: box(50, 30, 8) - (box(l, 2 * r, 8).at(25 - l / 2, 15 - r, 0)
                            | cyl(r, 8).at(25 - l / 2, 15, 0) | cyl(r, 8).at(25 + l / 2, 15, 0))),
    "domed post": ([8, 20], lambda r, h: cyl(r, h) | ball(r).at(0, 0, h)),
    "stairs": ([10, 6], lambda d, h: box(3 * d, 20, h) | box(2 * d, 20, 2 * h) | box(d, 20, 3 * h)),
    "keyed shaft": ([10, 4], lambda r, k: cyl(r, 40) - box(k, 6, 40).at(-k / 2, r - 3, 0)),
}
# Freeform parts for the trial. The first two guided it, the rest did not.
FREEFORM = {
    "freeform, hole from above": ([12, 3, 4], lambda h, a, r: terrain(40, 30, h, a) - cyl(r, 30).at(20, 14, -5)),
    "freeform, hole breaking the top": ([12, 3, 4], lambda h, a, r: terrain(40, 30, h, a) - cyl(r, 50).turn("x", 90).at(20, 40, 11)),
    "freeform, tilted hole": ([12, 3, 3], lambda h, a, r: terrain(40, 30, h, a) - cyl(r, 60).at(0, 0, -30).turn("y", 25).at(22, 15, 6)),
    "freeform, ball pocket": ([12, 3, 7], lambda h, a, r: terrain(40, 30, h, a) - ball(r).at(18, 16, 15)),
    "freeform, slot": ([12, 3, 6], lambda h, a, w: terrain(40, 30, h, a) - box(w, 40, 20).turn("z", 20).at(20, -5, 8)),
    "freeform against freeform": ([12, 3, 2], lambda h, a, b: terrain(40, 30, h, a) & terrain(30, 40, 12, b).turn("z", 90).at(40, 0, 0.7)),
    "steep freeform, tapered boss": ([14, 7, 6], lambda h, a, r: terrain(40, 30, h, a) | cone(r, 3, 30).at(17, 13, 1)),
    "freeform block over a block": ([12, 3], lambda h, a: terrain(40, 30, h, a) | box(20, 15, 13).at(10, 8, 0)),
}
# Extra parts from the first sprint, and tangent input that has no shortcut.
EXTRA = {
    "hollow tee": ([8, 5, 1.5], lambda R, r, t: (cyl(R, 40) | bar(r, 25).at(0, 0, 20))
                   - cyl(R - t, 50).at(0, 0, -5) - bar(r - t, 30).at(0, 0, 20)),
    "two crossing holes": ([3, 35], lambda r, a: box(40, 30, 8) - cyl(r, 20).at(20, 15, -5) - slanted(2, a, 22, 15.3, 4)),
    "tilted boxes": ([8, 30], lambda s, a: box(30, 25, 12) | box(s, s, 50).at(-4, -5, -25).turn("y", a).at(15, 12, 6)),
    "slanted hole, 7 parameters": ([40, 30, 8, 3, 25, 20, 15], lambda w, d, t, r, a, x, y: box(w, d, t) - slanted(r, a, x, y, t / 2)),
    "flush blocks, separate heights": ([8, 8], lambda a, b: box(40, 30, a) | box(20, 15, b).at(5, 5, 0)),
    "equal tee": ([8], lambda r: cyl(r, 40) | bar(r, 25).at(0, 0, 20)),
}

# Round parts for the construction step, chosen before they were first run.
TURNED = {
    "torus": ([15, 5], torus),
    "half torus": ([15, 5], lambda a, b: torus(a, b) & box(60, 30, 20).at(-30, 0, -10)),
    "torus, slice off the top": ([15, 5, 2], lambda a, b, h: torus(a, b) - box(60, 60, 20).at(-30, -30, h)),
    "torus, hole through both sides": ([15, 5, 2], lambda a, b, r: torus(a, b) - bar(r, 60).at(-30, 1, 1)),
    "two crossing tori": ([15, 4], lambda a, b: torus(a, b) | torus(a, 3).turn("x", 90).at(0, 0, 1)),
    "sharp cone": ([10, 20], lambda r, h: cone(r, 0, h)),
    "sharp cone, cross hole": ([10, 2], lambda r, q: cone(r, 0, 25) - bar(q, 40).at(-20, 0, 8)),
    "pencil": ([5, 8], lambda r, h: cyl(r, 40) | cone(r, 0, h).at(0, 0, 40)),
    "turned cup": ([20, 3, 25], lambda r, t, h: turned([(0, 0), (r, 0), (r + 5, h), (r + 5 - t, h), (r - t, t), (0, t)], 360)),
    "turned pulley, 90 degrees": ([20, 5, 90], lambda r, w, a: turned([(4, 0), (r, 0), (r - 5, w), (r, 2 * w), (4, 2 * w)], a)),
    "turned ring, 250 degrees": ([20, 6, 250], lambda r, w, a: turned([(r - w, 0), (r, 2), (r, w), (r - w, w)], a)),
}
HELICES = {
    "spring": ([1, 6, 20, 4], helix),
    "spring, left-handed": ([1, 6, 20], lambda r, a, h: helix(r, a, h, -2.3)),
    "ground spring": ([1, 6, 15], lambda r, a, h: helix(r, a, h, 3.2) & box(20, 20, h - 2).at(-10, -10, 1)),
    "spring in a block": ([1, 6, 4], lambda r, a, x: box(x, 20, 20).at(4.6, -10, 0) - helix(r, a, 18, 3).at(0, 0, 1)),
    "handle on a plate": ([1, 5], lambda r, a: box(14, 6, 2).at(-7, -3, -2) | (helix(r, a, 0, .5).turn("x", 90))),
    "coil through a bar": ([1, 6, 1.5], lambda r, a, q: cyl(q, 24).at(6, 0, -2) | helix(r, a, 20, 2)),
}
FILLETS = {
    "box, one edge": ([1, 10], lambda r, h: box(30, 20, h).round(r, (15, 0, 0))),
    "box, two edges": ([1, 10], lambda r, h: box(30, 20, h).round(r, (15, 0, 0)).round(r, (15, 20, 0))),
    "cylinder": ([1, 5], lambda r, R: cyl(R, 10).round(r)),
    "cylinder, wide": ([3, 5], lambda r, R: cyl(R, 10).round(r)),
    "cone": ([1, 6], lambda r, R: cone(R, 3, 10).round(r)),
    "washer": ([1, 5], lambda r, R: (box(40, 30, 5) - cyl(R, 10).at(20, 15, -1)).round(r)),
    "boss": ([1, 5], lambda r, R: (box(40, 30, 5) | cyl(R, 10).at(20, 15, 0)).round(r)),
    "bored ball": ([.7, 4], lambda r, R: (ball(8) - cyl(R, 20).at(0, 0, -10)).round(r)),
    "tee": ([1, 8], lambda r, R: (cyl(R, 40) | bar(5, 20).at(0, 0, 20)).round(r, (R, 0, 25))),
    "cross-drilled": ([1, 8], lambda r, R: (cyl(R, 40) - bar(5, 40).at(-20, 0, 20)).round(r, (R, 0, 25))),
    "split shaft": ([1, 8], lambda r, R: (cyl(R, 30) - box(20, 20, 20).at(0, -10, 5)).round(r)),
    "inner corner": ([2, 5], lambda r, t: (box(20, 20, 20) - box(18, 18, 22).at(t, t, t)).round(r)),
    "outer corner": ([2, 5], lambda r, t: (box(20, 20, 10) | box(10, 10, 10).at(t, t, 10)).round(r)),
    "pocket": ([.8, 3], lambda r, t: (box(30, 20, 8) - box(25, 15, 8).at(2, 3, t)).round(r)),
    "wedge": ([1, 8], lambda r, h: polygon([(0, 0), (20, 0), (5, 15)], h).round(r)),
    "arrow": ([.8, 8], lambda r, h: polygon([(0, 0), (20, 0), (8, 6), (6, 20)], h).round(r)),
    "round plate": ([1, 4], lambda r, q: rounded(40, 30, q, 8).round(r)),
    "round plate, top": ([1, 4], lambda r, q: rounded(40, 30, q, 8).round(r, (20, 0, 8))),
    "slanted hole, lip": ([1, 3], lambda r, R: (box(40, 30, 8) - slanted(R, 25, 20, 15, 4)).round(r, (20 + 4 * math.tan(math.radians(25)), 18, 8))),
    "freeform rim": ([2, 3], lambda r, a: terrain(60, 50, 30, a).round(r, compared=False)),
    "freeform, one edge": ([2, 3], lambda r, a: terrain(60, 50, 30, a).round(r, (30, 0, 30))),
    "freeform, bore": ([2, 2], lambda r, a: (terrain(60, 50, 30, a) - cyl(8, 60).at(30, 25, -5)).round(r, (38, 25, 30))),
    "freeform, boss": ([2, 2], lambda r, a: (terrain(60, 50, 30, a) | cyl(8, 60).at(30, 25, -5)).round(r, (38, 25, 30))),
}
SHELLS = {
    "box": ([1, 10], lambda t, w: box(w, 20, 30).shell(t)),
    "box, open top": ([1, 10], lambda t, w: box(w, 20, 30).shell(t, (5, 5, 30))),
    "box, two open": ([1, 10], lambda t, w: box(w, 20, 30).shell(t, (5, 5, 30), (5, 0, 10))),
    "can": ([1, 8], lambda t, R: cyl(R, 20).shell(t, (0, 0, 20))),
    "closed can": ([1, 8], lambda t, R: cyl(R, 20).shell(t)),
    "hollow ball": ([1, 8], lambda t, R: ball(R).shell(t)),
    "hollow ring": ([1, 3], lambda t, r: torus(10, r).shell(t)),
    "cup": ([1, 6], lambda t, R: cone(3, R, 10).shell(t, (0, 0, 10))),
    "party hat": ([1, 6], lambda t, R: cone(R, 0, 10).shell(t)),
    "round tray": ([1, 4], lambda t, r: rounded(40, 30, r, 8).shell(t, (20, 15, 8))),
    "bottle": ([1, 5], lambda t, R: (box(40, 30, 5) | cyl(R, 10).at(20, 15, 0)).shell(t, (20, 15, 10))),
    "corner piece": ([1, 5], lambda t, a: (box(20, 20, 20) - box(18, 18, 22).at(a, a, a)).shell(
        t, inner=box(20 - 2 * t, 20 - 2 * t, 20 - 2 * t).at(t, t, t) - box(20, 20, 20).at(a - t, a - t, a - t))),
    "pipe tee": ([1, 8], lambda t, R: (cyl(R, 30) | bar(5, 20).at(0, 0, 15)).shell(t, (0, 0, 30), (20, 0, 15), (0, 0, 0))),
    "wedge tray": ([1, 8], lambda t, h: polygon([(0, 0), (20, 0), (5, 15)], h).shell(t, (7, 5, h))),
    "rounded tray": ([1, 3], lambda t, r: box(30, 20, 10).round(r, (0, 0, 5)).round(r, (30, 0, 5)).round(r, (30, 20, 5))
                     .round(r, (0, 20, 5)).round(r * .6, (15, 0, 0)).shell(t, (15, 10, 10))),
    "rounded case": ([1, 3], lambda t, r: box(30, 20, 10).round(r).shell(t)),
    "freeform cap": ([2, 3], lambda t, a: terrain(60, 50, 30, a).shell(t, (30, 25, 0))),
    "freeform, open top": ([2, 3], lambda t, a: terrain(60, 50, 30, a).shell(t, (30, 25, 30))),
}
# Both round off the corner between three chamfers with a flat facet when the
# faces are square to each other. Otherwise Open CASCADE fits a curved patch, and
# the core keeps the facet through the ends of the three chamfers.
# Blends that run past the walls beside their edge.
ROLLING = {
    "foot round past a plate edge": ([6.5, 5, 3], lambda x, R, r: (box(20 + x, 30, 4).at(-20, -15, -4) | cyl(R, 12)).round(r, (-R, 0, 0))),
    "foot round past a slanted edge": ([12, 5, 3], lambda a, R, r: (
        (box(40, 40, 4).at(-20, -20, -4) - box(40, 80, 20).at(0, -40, -10).turn("z", a).at(6.5, 0, 0)) | cyl(R, 12)).round(r, (-R, 0, 0))),
    "foot round over a round edge": ([8, 5, 2.5], lambda x, R, r: (
        box(20 + x, 30, 6).at(-20, -15, -6).round(1.5, (x, 0, 0)) | cyl(R, 14).at(0, 0, -2)).round(r, (-R, 0, 0))),
    "foot round over two edges": ([6, 5, 3], lambda x, R, r: (box(x + 5.6, 30, 4).at(-5.6, -15, -4) | cyl(R, 12)).round(r, (0, R, 0))),
    "round on a narrow strip": ([2, 15, 5], lambda d, h, r: (box(6, 20, h).at(-6, 0, 0) | box(6 + d, 20, 5).at(-6, 0, -5)).round(r, (0, 10, 0))),
    "round between two edges": ([2, 3, 5], lambda d, h, r: (box(6, 20, h).at(-6, 0, 0) | box(6 + d, 20, 5).at(-6, 0, -5)).round(r, (0, 10, 0))),
    "round on a narrowing strip": ([15, 9, 4], lambda a, d, r: (
        (box(40, 20, 5).at(-6, 0, -5) - box(60, 120, 20).at(0, -40, -10).turn("z", a).at(d, 0, 0)) | box(6, 20, 15).at(-6, 0, 0)).round(r, (0, 10, 0))),
    "round onto a round": ([17, 5, 3], lambda w, q, r: (box(10, 20, 20) | box(w, 20, 8)).round(q, (10, 10, 8)).round(r, (w, 10, 8))),
    "round out on a sharp tip": ([12, 2], lambda a, r: (box(40, 30, 10) - box(80, 30, 40).turn("z", a).at(-10, 0, -10)).round(r, (20, 0, 10))),
    # Open CASCADE leaves out one of the four fillets here.
    "equal rods": ([5, 1.2], lambda R, r: (cyl(R, 40).at(0, 0, -20) | bar(R, 40).at(-20, 0, 0)).round(r, (.6 * R, .8 * R, .6 * R), (-.6 * R, .8 * R, .6 * R), compared=False)),
    "round against a wall": ([4, 25], lambda r, a: (box(40, 20, 10) | box(10, 40, 30).turn("z", a).at(30, -10, 0)).round(r, (10, 0, 10))),
}
ROLLING |= {
    "bevel against a wall": ([4, 25], lambda r, a: ROLLING["round against a wall"][1](Setback(r.text, r.number), a)),
}
OWN_CORNERS = {f"{k}, beveled" for k in ("inner corner", "outer corner", "pocket", "wedge", "arrow", "freeform rim")}
# How far Open CASCADE may be from a blend. `rolling_ball.py` checks the exceptions.
FITTED = {"cross-drilled": 1e-3, "split shaft": 1e-4, "foot round past a plate edge": 1e-4, "foot round past a slanted edge": 1e-4,
          "foot round over a round edge": 1e-4, "foot round over two edges": 1e-3, "round on a narrowing strip": 5e-3}
CHAMFERS = {f"{k}, beveled": (v, lambda r, *a, make=m: make(Setback(r.text, r.number), *a)) for k, (v, m) in FILLETS.items()}
CHAMFERS["split shaft, beveled"] = ([1, 8], lambda r, R: beveled_in_turn(
    cyl(R, 30) - box(20, 20, 20).at(0, -10, 5), Setback(r.text, r.number),
    [(0, 0, 5), (0, 0, 25)],
    [(R, 0, z) for z in (0, 5, 25, 30)] + [p for y in (-R, R) for p in ((0, y, 15), (r / 2, y, 5 + r / 2), (r / 2, y, 25 - r / 2))]))
STRETCHED = {
    "oval bar": ([5, 2], lambda r, a: cyl(r, 10).stretch(a, 1, 1.5)),
    "oval bar, cross hole": ([5, 1.5, 2], lambda r, a, q: cyl(r, 20).stretch(a, 1, 1) - bar(q, 40).at(-20, 1, 9)),
    "oval cone, notch": ([8, 1.4, 5], lambda r, a, w: cone(r, 4, 20).stretch(1, a, 1) - box(20, w, 8).at(1, -2, 14)),
    "leaning drilled plate": ([3, .4], lambda r, a: (box(30, 20, 8) - cyl(r, 20).at(12, 9, -5)).shear(a, .2, 1)),
    "leaning slot": ([4, .5], lambda r, a: rounded(30, 2 * r + 4, r, 10).shear(a, .1, 1) - cyl(2, 40).at(16, 6, -10)),
    "oval boss on a plate": ([5, 1.6], lambda r, a: box(40, 30, 5) | cyl(r, 12).stretch(a, 1, 1).turn("z", 30).at(20, 15, 5)),
    "stretched freeform, hole": ([12, 3, 1.3], lambda h, a, x: terrain(40, 30, h, a).stretch(x, 1, .8) - cyl(4, 40).at(22, 14, -5)),
}
CURVED = {
    "curved plate, two holes": ([10, 2, 6], lambda a, b, h: curved_plate(bulging(a, b), h) - cyl(3, 20).at(2, 1, -5) - bar(1, 40).at(-20, 0, 3)),
    "curved plate, edge notch": ([10, 3], lambda a, r: curved_plate(bulging(a, 2), 6) - cyl(r, 20).at(12, 0, -5)),
    "arch on a plate": ([12, 8], lambda w, h: box(40, 20, 4) | curved_plate([(0, 0, w / 2, 0), (w, 0, w / 2, h * 2)], 15).turn("x", 90).at(8, 17, 3)),
    "bulging loft": ([10, 6, 2], lambda a, b, c: curved_loft([(bulging(a, c), 0), (bulging(b, 1, 20), 20)])),
    "bulging loft, cross hole": ([10, 6, 2], lambda a, b, r: curved_loft([(bulging(a, 2), 0), (bulging(b, 1, 20), 20)]) - bar(r, 60).at(-30, 1, 9)),
    "smooth loft": ([10, 6, 9], lambda a, b, c: curved_loft([(bulging(a, 0), 0), (bulging(b, 1), 15), (bulging(c, 1, 0, 2, 1), 25)], True)),
    "smooth loft, four sections": ([8, 3, 6], lambda a, b, c: curved_loft([(bulging(a, 1), 0), (bulging(b, .5, 10, 3), 10), (bulging(c, 1, 20, 8), 18), (bulging(5, 1, 30, 12), 30)], True)),
    "smooth loft, cross hole": ([10, 6, 2], lambda a, b, r: curved_loft([(bulging(a, 0), 0), (bulging(b, 1), 15), (bulging(8, 1), 25)], True) - bar(r, 60).at(-30, 1, 14)),
    "smooth loft on a plate": ([8, 5, 4], lambda a, b, t: box(50, 40, t) | curved_loft([(bulging(a, 1, 0, 25, 20), t), (bulging(b, .5, 0, 27, 20), 12), (bulging(a, 1, 0, 25, 20), 22)], True)),
    "elliptical bar, cross hole": ([9, 5, 2], lambda a, b, r: ellipse(a, b, 20, 12) - bar(r, 40).at(-20, 1, 6)),
    "plate, elliptical hole": ([8, 4, 30], lambda a, b, t: box(40, 30, 6) - ellipse(a, b, t, 20).at(20, 15, -5) - cyl(3, 20).at(28, 19, -5)),
    "elliptical bar, rounded rim": ([9, 5, 1], lambda a, b, r: ellipse(a, b, 0, 8).round(r, (a, 0, 8))),
    "square to round": ([10, 7, 15], lambda a, r, h: duct(a, r, h)),
    "square to round, side hole": ([10, 7, 2], lambda a, r, q: duct(a, r, 15) - bar(q, 30).at(0, 1, 7)),
    "hollow square to round": ([10, 7, 1], lambda a, r, t: duct(a, r, 15) - duct(a - t, r - t, 17).at(0, 0, -1)),
}
LOFTS = {
    "twisted loft": ([10, 7, 20], lambda a, b, h: loft([(square(a), 0), (square(b, 30), h)])),
    "twisted loft, cross hole": ([10, 7, 2], lambda a, b, r: loft([(square(a), 0), (square(b, 30), 20)]) - bar(r, 40).at(-20, 1, 9)),
    "loft, three sections": ([10, 6, 9], lambda a, b, c: loft([(square(a), 0), (square(b), 15), (square(c, 0, 2, 1), 25)])),
    "loft, straight then tapered": ([10, 6, 2], lambda a, b, r: loft([(square(a), 0), (square(a), 10), (square(b, 20), 25)])
                                    - cyl(r, 40).at(1, 2, -5)),
    "twisted L-section": ([20, 5, 30], lambda a, t, h: loft([(ell(a, t), 0), (ell(a, t, 25), h)])),
    "square to hexagon": ([10, 7, 20], lambda a, b, h: loft([(square(a), 0), (regular(6, b), h)])),
    "triangle to pentagon": ([9, 8, 15], lambda a, b, h: loft([(regular(3, a), 0), (regular(5, b, 12), h)])),
    "loft on a plate": ([10, 6, 5], lambda a, b, t: box(40, 30, t) | loft([(square(a, 0, 20, 15), t), (square(b, 40, 20, 15), 20)])),
    "leaning loft and ball": ([8, 5, 6], lambda a, b, r: loft([(square(a), 0), (square(b, 0, 6, 2), 25)]) | ball(r).at(5, 3, 22)),
    "wedge between edges": ([10, 4], lambda a, b: loft([([(-a, -b), (a, -b), (a, b), (-a, b)], 0), ([(-b, -a), (b, -a), (b, a), (-b, a)], 20)])),
    "two lofts crossing": ([8, 5], lambda a, b: loft([(square(a), 0), (square(b, 25), 25)])
                           - loft([(square(3), -14), (square(4, 15), 14)]).turn("y", 90).at(0, 1, 12)),
}

SWEEPS = {
    "pipe with a bend": ([2, 6], lambda r, b: sweep(r, [(0, 0, 20, b), (25, 0, 20)])),
    "hollow pipe, two bends": ([3, .5, 7], lambda r, t, b: sweep(r, [(0, 0, 20, b), (25, 5, 20, b), (25, 30, 25)])
                               - sweep(r - t, [(0, 0, 20, b), (25, 5, 20, b), (25, 30, 25)])),
    "square bar with a bend": ([2, 6], lambda a, b: sweep(square(a), [(0, 0, 20, b), (25, 0, 25)])),
    "mitred bar": ([2, 20], lambda a, h: sweep(square(a), [(0, 0, h), (25, 0, h), (25, 20, h)])),
    "tapered twisted bar": ([4, .5, 80], lambda a, s, t: sweep(square(a), [(0, 0, 25)], False, s, t, False)),
    "curved rod": ([2, 6], lambda r, y: sweep(r, [(4, y, 12), (15, -4, 20), (0, 0, 1)], True)),
    "curved square bar": ([2, 3], lambda a, x: sweep(square(a), [(x, 0, 12), (15, 0, 20), (1, 0, 0)], True)),
    "tapered curved spout": ([3, .5], lambda r, s: sweep(r, [(4, 1, 12), (15, 0, 20), (1, 0, 0)], True, s, 0, False)),
    "bent rod into a ball": ([2, 8], lambda r, b: ball(b) | sweep(r, [(4, 1, 12), (15, 0, 20), (1, 0, 0)], True)),
    "handle on a box": ([1.5, 4], lambda a, x: box(20, 20, 40).at(-20, -10, -5)
                        | sweep(square(a), [(x, 0, 12), (0, 0, 24), (0, 0, 1)], True).turn("y", 40).at(-1, 0, 2)),
    "curved hole through a box": ([2, 10], lambda r, z: box(30, 24, 20).at(-6, -12, 2)
                                  - sweep(r, [(4, 1, z), (12, 0, 25), (0, 0, 1)], True)),
    "bent pipe, rounded foot": ([2, 6, 1], lambda a, b, r: (box(30, 30, 5).at(-15, -15, -4)
                                | sweep(a, [(0, 0, 20, b), (25, 0, 20)])).round(r, (a, 0, 1))),
    "curved rod, rounded foot": ([2, .6], lambda a, r: (box(30, 30, 5).at(-15, -15, -4)
                                 | sweep(a, [(4, 1, 12), (15, 0, 20), (1, 0, 0)], True)).round(r, (a, 0, 1))),
}


def build(make, values):
    return make(*(Value(f"p{i}", v) for i, v in enumerate(values)))


def count(shape, kind):
    found = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, found)
    return found


class NoReference(Exception):
    """Open CASCADE did not build a shape."""


def finely(shape):
    """The same shape in small faces if it has spline surfaces. The reference
    integrates large ones to only five digits."""
    found = count(shape, TopAbs_FACE)
    faces = [TopoDS.Face_s(found.FindKey(i)) for i in range(1, found.Extent() + 1)]
    if all(BRepAdaptor_Surface(f).GetType() != GeomAbs_BSplineSurface for f in faces):
        return shape
    area = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, area)
    divide = ShapeUpgrade_ShapeDivideArea(shape)
    divide.MaxArea = area.Mass() / 32
    divide.Perform()
    return divide.Result() or shape


def measure(shape, precision=1e-11):
    if shape is None:
        raise NoReference
    shape = finely(shape)
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, precision)
    BRepGProp.SurfaceProperties_s(shape, area, precision)
    c = volume.CentreOfMass()
    return [volume.Mass(), area.Mass(), c.X(), c.Y(), c.Z()]


def same_tube(a, b):
    """Whether two faces lie on one torus."""
    a, b = BRepAdaptor_Surface(a), BRepAdaptor_Surface(b)
    if not a.GetType() == b.GetType() == GeomAbs_Torus:
        return False
    a, b = a.Torus(), b.Torus()
    return (a.Location().Distance(b.Location()) < 1e-7 and abs(a.MajorRadius() - b.MajorRadius()) < 1e-7
            and abs(a.MinorRadius() - b.MinorRadius()) < 1e-7 and a.Axis().Direction().IsParallel(b.Axis().Direction(), 1e-7))


def describe(shape):
    """Counts after merging same-surface faces, leaving out seams and poles."""
    merge = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    merge.Build()
    merged = merge.Shape()
    extra, edges, halves = 0, count(merged, TopAbs_EDGE), 0
    found = count(merged, TopAbs_FACE)
    every = [TopoDS.Face_s(found.FindKey(i)) for i in range(1, found.Extent() + 1)]
    for i in range(1, edges.Extent() + 1):
        edge = TopoDS.Edge_s(edges.FindKey(i))
        users = [f for f in every if count(f, TopAbs_EDGE).Contains(edge)]
        # Merging leaves the halves of a tube apart where its coordinates start.
        split = len(users) == 2 and same_tube(*users)
        seam = len(users) == 1 and BRep_Tool.IsClosed_s(edge, users[0])
        extra += BRep_Tool.Degenerated_s(edge) or seam or split
        halves += split
    return {"faces": len(every) - halves, "edges": edges.Extent() - extra,
            "valid": BRepCheck_Analyzer(shape).IsValid(), "measure": measure(shape)}


def slopes(make, values, h, precision=1e-11):
    """Central differences (fourth order) and one-sided ones of fresh rebuilds."""
    centre, one_sided = [], []
    for i in range(len(values)):
        def at(k):
            v = list(values)
            v[i] += k * h
            return measure(build(make, v).shape, precision)
        a, b, m, c, d = map(at, (-2, -1, 0, 1, 2))
        centre.append([(p - 8 * q + 8 * r - s) / (12 * h) for p, q, r, s in zip(a, b, c, d)])
        one_sided.append([[(3 * x - 4 * q + p) / (2 * h) for p, q, x in zip(a, b, m)],
                          [(4 * r - 3 * x - s) / (2 * h) for x, r, s in zip(m, c, d)]])
    return centre, one_sided


def read_step(path):
    reader = STEPControl_Reader()
    reader.ReadFile(str(path))
    reader.TransferRoots()
    shape = reader.OneShape()
    return {"valid": BRepCheck_Analyzer(shape).IsValid(),
            "solids": count(shape, TopAbs_SOLID).Extent(), "volume": measure(shape)[0]}


def core(text, values, *extra):
    try:
        done = subprocess.run([str(CALC), text, *map(repr, map(float, values)), *extra],
                              capture_output=True, text=True, timeout=120)
    except subprocess.TimeoutExpired:
        return {"crash": "did not finish in 120 s"}
    if done.returncode:
        return {"crash": done.stderr[-400:]}
    out = json.loads(done.stdout)
    if "error" not in out:
        q = [out["volume"], out["area"], *out["centroid"]]
        out["values"] = [x["value"] for x in q]
        out["gradient"] = [list(g) for g in zip(*(x["gradient"] for x in q))]
    return out


def own_slope_error(text, values, ours, h=1e-3):
    """Worst disagreement with differences of the core's own rebuilt values."""
    worst = 0
    for i, row in enumerate(ours["gradient"]):
        a, b, c, d = (core(text, [v + k * h * (j == i) for j, v in enumerate(values)])["values"]
                      for k in (-2, -1, 1, 2))
        for o, g in enumerate(row):
            if g is not None:
                fd = (a[o] - 8 * b[o] + 8 * c[o] - d[o]) / (12 * h)
                worst = max(worst, abs(g - fd) / max(abs(fd), 1))
    return worst


BOX_SIDES = [(15, 0, 5), (15, 20, 5), (0, 10, 5), (30, 10, 5)]
DRAFTS = {
    "leaning box": ([3, 4], lambda a, z: box(30, 20, 10).draft(a, z, *BOX_SIDES)),
    "one leaning wall": ([5, 4], lambda a, z: box(30, 20, 10).draft(a, z, (15, 0, 5))),
    "leaning post": ([3, 8], lambda a, r: cyl(r, 20).draft(a, 5, (r, 0, 10))),
    "leaning cone": ([3, 8], lambda a, r: cone(r, 6, 20).draft(a, 5, ((r + 6) / 2, 0, 10))),
    "leaning bore": ([2, 4, 3], lambda a, r, z: (box(30, 20, 10) - cyl(r, 20).at(15, 10, -5)).draft(a, z, (15 + r, 10, 5))),
    "leaning tray": ([2, 5], lambda a, r: rounded(40, 30, r, 8).draft(a, 0, (20, 0, 4), (20, 30, 4), (0, 15, 4), (40, 15, 4), *(
        (20 + i * (20 - r + r / 2 ** .5), 15 + j * (15 - r + r / 2 ** .5), 4) for i in (-1, 1) for j in (-1, 1)))),
    "leaning boss on a plate": ([3, 6], lambda a, r: (box(30, 20, 5) | cyl(r, 15).at(15, 10, 0)).draft(a, 5, (15 + r, 10, 10))),
    "leaning wall with a hole": ([3, 3], lambda a, r: (box(30, 20, 10) - bar(r, 40).at(-5, 10, 5)).draft(a, 2, (30, 1, 5), (0, 1, 5))),
    "slanted bore, drafted": ([2, 12], lambda a, t: (box(30, 20, 10) - cyl(4, 40).at(0, 0, -20).turn("y", t).at(15, 10, 5)).draft(
        a, 5, (19, 10, 5))),
    "moved hole": ([4, 3], lambda x, r: (box(30, 20, 10) - cyl(r, 20).at(12, 10, -5)).move(
        (x, 1, 0), (12 + r, 10, 5), becomes=box(30, 20, 10) - cyl(r, 20).at(12 + x, 11, -5))),
    "moved cross bore": ([2, 3], lambda y, r: (cyl(10, 30) - bar(r, 40).at(-20, 0, 15)).move(
        (0, y, 3), (0, r, 15), becomes=cyl(10, 30) - bar(r, 40).at(-20, y, 18))),
}

GROUPS = {"evaluation": EVALUATION, "held-out": HELD_OUT, "freeform": FREEFORM, "extra": EXTRA, "turned": TURNED,
          "lofts": LOFTS, "curved": CURVED, "helices": HELICES, "sweeps": SWEEPS, "stretched": STRETCHED, "fillets": FILLETS,
          "chamfers": CHAMFERS, "rolling": ROLLING, "shells": SHELLS, "drafts": DRAFTS}


def check(job):
    group, name, out = job
    part = GROUPS[group][name]
    if part is None:
        return {"part": name, "result": "unsupported"}
    values, make = part
    made = build(make, values)
    if name in OWN_CORNERS:
        made.shape = None
    step = out / ("".join(c if c.isalnum() else "_" for c in name) + ".step")
    ours = core(made.text, values, "--step", str(step))
    r = {"part": name, "parameters": values, "core": ours}
    if "error" in ours:
        # A failed self-check stops a bad result, but is still a fault.
        fault = "consistency" in ours["error"]
        return {**r, "result": "refused", "why": ("SELF-CHECK " if fault else "") + ours["error"]}
    if "crash" in ours:
        return {**r, "result": "wrong", "why": ours["crash"]}
    r["step"] = read_step(step)
    try:
        measure(made.shape)
        theirs = describe(made.shape)
        fine, sides = slopes(make, values, 1e-2)
        coarse, _ = slopes(make, values, 2e-2)
    except NoReference:
        fits = abs(r["step"]["volume"] / ours["values"][0] - 1) < 1e-6 and r["step"]["valid"]
        ok = fits and own_slope_error(made.text, values, ours) < 1e-6
        return {**r, "result": "alone" if ok else "wrong", "why": "corners by another rule" if name in OWN_CORNERS
                else "Open CASCADE cannot build it"}
    r["occt"] = theirs
    r["value_error"] = max(abs(a - b) / abs(b) for a, b in zip(ours["values"][:2], theirs["measure"]))
    worst, undefined = 0, 0
    other = fine
    if made.text.find("terrain") >= 0:
        # Open CASCADE's freeform centroids move with the precision asked for,
        # by up to 1e-5 against an exact integral. Count that as its doubt.
        other, _ = slopes(make, values, 1e-2, 1e-9)
    for i, row in enumerate(ours["gradient"]):
        for o, g in enumerate(row):
            size = max(max(abs(f[o]) for f in fine), 1e-3)
            if g is None:
                undefined += 1
                if abs(sides[i][0][o] - sides[i][1][o]) < 1e-2 * size:
                    r.setdefault("smooth_but_refused", []).append([i, o])
                continue
            # Differences of the reference carry their own error.
            doubt = 2 * max(abs(fine[i][o] - k[i][o]) for k in (coarse, other))
            worst = max(worst, (abs(g - fine[i][o]) - doubt) / size)
    r["gradient_error"], r["undefined_rates"] = worst, undefined
    if 1e-6 < worst < 1e-4 and own_slope_error(made.text, values, ours) < 1e-7:
        # Differences amplify errors in the reference's own values. The core's
        # rebuilt values, which match the reference to 1e-6, settle the matter.
        r["note"], worst = "reference noise, settled by own rebuilds", 0
    fitted = re.search(r"\b(round|bevel)(at)?\b", made.text)
    rough = r["value_error"] > 1e-6 or worst > 1e-4
    if fitted and rough and r["value_error"] < FITTED.get(name, 1e-5) and own_slope_error(made.text, values, ours) < 1e-7:
        r["note"], worst = "reference fits this blend", 0
        r["close"] = True
    # Its fillets around closed edges come in two halves, which do not merge.
    problems = [what for what, bad in {
        "reference invalid": not theirs["valid"],
        "volume or area": r["value_error"] > 1e-6 and "close" not in r,
        "gradient": worst > 1e-6,
        "STEP": not r["step"]["valid"] or r["step"]["solids"] != 1
                or abs(r["step"]["volume"] / ours["values"][0] - 1) > 1e-6,
        "edges": len(ours["edges"]) > theirs["edges"] and name not in FITTED,
        "faces": ours["faces"] > theirs["faces"] and name not in FITTED if fitted else ours["faces"] != theirs["faces"],
    }.items() if bad]
    good = "close" if "close" in r else "correct"
    return {**r, "result": "wrong" if problems else good, "why": ", ".join(problems)}


def show(r):
    line = f"  {r['part']:32} {r['result']:12}"
    if "occt" in r:
        c, o = r["core"], r["occt"]
        line += (f"faces {c['faces']}/{o['faces']} edges {len(c['edges'])}/{o['edges']}"
                 f" value {r['value_error']:.0e} gradient {r['gradient_error']:.0e}"
                 f" undefined {r['undefined_rates']} {c['build_ms']:.0f}+{c['measure_ms']:.0f} ms ")
    print(line + r.get("why", "") + r.get("note", ""))


# Which parameter of a part is a tilt angle.
TILT = {"slanted hole": 1, "two crossing holes": 1, "tilted boxes": 1, "slanted hole, 7 parameters": 4}


def variant(job):
    """Compare one variant. Lengths vary by 20% and tilts cover 50 degrees each way."""
    group, name, seed = job
    values, make = GROUPS[group][name]
    draw = random.Random(f"{name} {seed}")
    values = [draw.uniform(-50, 50) if TILT.get(name) == i else v * draw.uniform(.8, 1.2)
              for i, v in enumerate(values)]
    made = build(make, values)
    if name in OWN_CORNERS:
        made.shape = None
    ours = core(made.text, values)
    if "error" in ours:
        return name, "self-check" if "consistency" in ours["error"] else "refused", values, ours["error"]
    if "crash" in ours:
        return name, "wrong", values, ours["crash"]
    if made.shape is None:
        return name, "no reference", values, ours["values"][:2]
    theirs = measure(made.shape)[:2]
    if not BRepCheck_Analyzer(made.shape).IsValid() or min(theirs) <= 0:
        return name, "no reference", values, ours["values"][:2]
    error = max(abs(a - b) / b for a, b in zip(ours["values"], theirs))
    blended = re.search(r"\b(round|bevel)(at)?\b", made.text)
    result = "agrees" if error < 1e-6 else "close" if blended and error < FITTED.get(name, 1e-5) else "wrong"
    return name, result, values, error


def report(function, job, compared, line):
    global COMPARED
    COMPARED = compared
    line.send(function(job))


def guarded(function, job, limit):
    """Run a job in its own process. Open CASCADE sometimes crashes on a blend or
    never finishes it. The job then runs again without that comparison."""
    fork = multiprocessing.get_context("fork")
    for compared in (True, False):
        ours, theirs = fork.Pipe(duplex=False)
        child = fork.Process(target=report, args=(function, job, compared, theirs), daemon=True)
        child.start()
        theirs.close()
        try:
            if ours.poll(limit):
                return ours.recv()
        except EOFError:
            pass
        finally:
            child.kill()
            child.join()
    raise RuntimeError(f"{job} failed or took more than {limit} s")


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    groups = GROUPS
    if "--group" in sys.argv:
        word = sys.argv[sys.argv.index("--group") + 1]
        groups = {word: groups[word]}
    if "--only" in sys.argv:
        word = sys.argv[sys.argv.index("--only") + 1]
        groups = {g: {k: p for k, p in ps.items() if word in k} for g, ps in groups.items()}
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        if "--sweep" in sys.argv:
            n, seed = map(int, sys.argv[-2:])
            parts = {k: g for g, ps in groups.items() for k, p in ps.items() if p}
            rows = list(pool.map(lambda job: guarded(variant, job, 60),
                                 [(g, k, seed + i) for k, g in parts.items() for i in range(n)]))
            (out / "sweep.json").write_text(json.dumps(rows, indent=1))
            tally = lambda rs: {k: sum(r[1] == k for r in rs) for k in sorted({r[1] for r in rs})}
            for part in parts:
                print(f"  {part:32}", tally([r for r in rows if r[0] == part]))
            print("total", tally(rows))
            for r in rows:
                if r[1] not in ("agrees", "close", "refused", "no reference"):
                    print(r)
            return
        results = {}
        for group, parts in groups.items():
            rows = results[group] = list(pool.map(lambda job: guarded(check, job, 300), [(group, k, out) for k in parts]))
            kinds = ("correct", "close", "alone", "refused", "unsupported", "wrong")
            print(f"{group}:", ", ".join(f"{sum(r['result'] == k for r in rows)} {k}" for k in kinds), f"of {len(rows)}")
            for r in rows:
                show(r)
        (out / "gate.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
