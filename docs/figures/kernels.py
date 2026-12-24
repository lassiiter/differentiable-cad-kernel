"""Draw docs/figures/kernels.png: three parts in SolidGrad, Open CASCADE and NVIDIA usd-brep.

Every kernel gets the same steps in the same order, in 24 sizes of each part. Where one fails, its
other settings are tried too. A result is right if its volume and area are within 0.1% of the
reference, which Open CASCADE makes by a route that avoids the difficulty. SolidGrad is not used for it.

Needs matplotlib, cadquery-ocp and usd-brep. Run from the repository root. With `--count` it builds
all sizes again, which takes several minutes, prints every outcome and draws the new counts.
"""
import itertools
import math
import sys
from multiprocessing import get_context
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch
import usd_brep as nv
from OCP.BRep import BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex, BRepBuilderAPI_Transform
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepOffset import BRepOffset_Mode
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeThickSolid
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.ChFi3d import ChFi3d_FilletShape
from OCP.collections import List_TopoDS_Shape
from OCP.GeomAbs import GeomAbs_JoinType
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.TopAbs import TopAbs_Orientation, TopAbs_ShapeEnum
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS

import solidgrad as sg
from teaser import draw


def shade(x, tri):
    """Normals for a mesh without good ones: the mean over triangles that meet at under 25 degrees."""
    where = np.unique(np.round(x, 6), axis=0, return_inverse=True)[1].reshape(-1)[tri]
    flat = np.cross(x[tri[:, 1]] - x[tri[:, 0]], x[tri[:, 2]] - x[tri[:, 0]])
    size = np.linalg.norm(flat, axis=1)
    tri, where, flat, size = (v[size > 1e-12] for v in (tri, where, flat, size))
    unit, around = flat / size[:, None], {}
    for t, corner in np.ndindex(where.shape):
        around.setdefault(where[t, corner], []).append(t)
    n = np.zeros((len(tri), 3, 3))
    for t, corner in np.ndindex(where.shape):
        near = np.array(around[where[t, corner]])
        n[t, corner] = flat[near[unit[near] @ unit[t] > 0.906]].sum(0)
    n /= np.linalg.norm(n, axis=2, keepdims=True)
    return x[tri].reshape(-1, 3), n.reshape(-1, 3), np.arange(3 * len(tri)).reshape(-1, 3)


class SolidGrad:
    """`size` is the parameter whose rates are drawn."""

    settings = [{}]

    def __init__(self, size, **_):
        self.model = sg.Model()
        self.size = self.model.param("size", size)

    def box(self, a, b, c):
        return self.model.cube(a, b, c)

    def cylinder(self, r, h):
        return self.model.cylinder(r, h)

    def move(self, s, *v):
        return s.translate(*v)

    def turn(self, s, axis, degrees):
        return s.rotate_axis(axis, degrees)

    def join(self, a, b):
        return a | b

    def cut(self, a, b):
        return a - b

    def fillet(self, s, r, points):
        return s.fillet_edges(r, self._any(s.edges(), points))

    def shell(self, s, t, points):
        return s.shell_open(t, self._any(s.faces(), points))

    @staticmethod
    def _any(picks, points):
        out = picks.near(points[0])
        for p in points[1:]:
            out = out | picks.near(p)
        return out

    def measure(self, s):
        program = self.model.compile(s)
        theta = program.initial_theta(dtype=torch.float64)
        values = program.integrals(theta)
        rate = torch.autograd.grad(values[0], theta)[0]
        return values[0].item(), values[1].item(), True, rate[0].item()

    def mesh(self, s, rates=False):
        program = self.model.compile(s)
        theta = program.initial_theta(dtype=torch.float64)
        v, f, n, fn, _, meta = program.forward_with_normals(
            theta, mesh_dtype=torch.float64, circle_segments=72, retain_handle=True)
        corners, inverse = torch.unique(
            torch.stack([f.long().reshape(-1), fn.long().reshape(-1)], 1), dim=0, return_inverse=True)
        x, normal = v[corners[:, 0]].detach().numpy(), n[corners[:, 1]].detach().numpy()
        mesh = x, normal, inverse.reshape(-1, 3).numpy()
        if not rates:
            return mesh
        moves = np.frombuffer(meta.handle.forward_velocities_bytes(0)).reshape(-1, 3)
        return mesh, (moves[corners[:, 0]] * normal).sum(1)


class OpenCascade:
    settings = [{}, {"fuzzy": 1e-3}, {"form": ChFi3d_FilletShape.ChFi3d_QuasiAngular},
                {"form": ChFi3d_FilletShape.ChFi3d_Polynomial}]

    def __init__(self, size, fuzzy=0.0, form=ChFi3d_FilletShape.ChFi3d_Rational):
        self.size, self.fuzzy, self.form = size, fuzzy, form

    def box(self, a, b, c):
        return BRepPrimAPI_MakeBox(a, b, c).Shape()

    def cylinder(self, r, h):
        return BRepPrimAPI_MakeCylinder(r, h).Shape()

    def move(self, s, *v):
        t = gp_Trsf()
        t.SetTranslation(gp_Vec(*v))
        return BRepBuilderAPI_Transform(s, t, True).Shape()

    def turn(self, s, axis, degrees):
        t = gp_Trsf()
        t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*axis)), math.radians(degrees))
        return BRepBuilderAPI_Transform(s, t, True).Shape()

    def _boolean(self, kind, a, b):
        m, left, right = kind(), List_TopoDS_Shape(), List_TopoDS_Shape()
        left.Append(a)
        right.Append(b)
        m.SetArguments(left)
        m.SetTools(right)
        if self.fuzzy:
            m.SetFuzzyValue(self.fuzzy)
        m.Build()
        if not m.IsDone():
            raise RuntimeError("the Boolean failed")
        u = ShapeUpgrade_UnifySameDomain(m.Shape())
        u.Build()
        return u.Shape()

    def join(self, a, b):
        return self._boolean(BRepAlgoAPI_Fuse, a, b)

    def cut(self, a, b):
        return self._boolean(BRepAlgoAPI_Cut, a, b)

    @staticmethod
    def parts(s, kind, cast):
        out, walk = [], TopExp_Explorer(s, kind)
        while walk.More():
            e = cast(walk.Current())
            if not any(e.IsSame(o) for o in out):
                out.append(e)
            walk.Next()
        return out

    def faces(self, s):
        return self.parts(s, TopAbs_ShapeEnum.TopAbs_FACE, TopoDS.Face)

    def edges(self, s):
        """The edges of the shape, without the seams of round faces."""
        edges = lambda x: self.parts(x, TopAbs_ShapeEnum.TopAbs_EDGE, TopoDS.Edge)
        seams = [e for f in self.faces(s) for e in edges(f) if BRep_Tool.IsClosed_s(e, f)]
        return [e for e in edges(s) if not any(e.IsSame(x) for x in seams)]

    @staticmethod
    def near(items, p):
        v = BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
        found, away = min(((e, BRepExtrema_DistShapeShape(e, v).Value()) for e in items),
                          key=lambda pair: pair[1])
        assert away < 1e-6, "nothing at the chosen place"
        return found

    def fillet(self, s, r, points):
        m, edges = BRepFilletAPI_MakeFillet(s, self.form), self.edges(s)
        for p in points:
            e = self.near(edges, p)
            if m.Contour(e) == 0:
                m.Add(r, e)
        m.Build()
        if not m.IsDone():
            raise RuntimeError("the fillet failed")
        return m.Shape()

    def shell(self, s, t, points):
        away, m = List_TopoDS_Shape(), BRepOffsetAPI_MakeThickSolid()
        for p in points:
            away.Append(self.near(self.faces(s), p))
        m.MakeThickSolidByJoin(s, away, -t, 1e-6, BRepOffset_Mode.BRepOffset_Skin, False, False,
                               GeomAbs_JoinType.GeomAbs_Intersection)
        if not m.IsDone():
            raise RuntimeError("the shell failed")
        return m.Shape()

    def measure(self, s):
        v, a = GProp_GProps(), GProp_GProps()
        BRepGProp.VolumeProperties_s(s, v, 1e-9)
        BRepGProp.SurfaceProperties_s(s, a, 1e-9)
        return v.Mass(), a.Mass(), BRepCheck_Analyzer(s).IsValid()

    def mesh(self, s):
        BRepMesh_IncrementalMesh(s, 0.05, False, 0.2, False)
        x, tri = [], []
        for face in self.faces(s):
            t = BRep_Tool.Triangulation_s(face, TopLoc_Location())
            if t is None:
                continue
            first = len(x) - 1
            x += [t.Node(i).Coord() for i in range(1, t.NbNodes() + 1)]
            turn = -1 if face.Orientation() == TopAbs_Orientation.TopAbs_REVERSED else 1
            tri += [[first + c for c in t.Triangle(i).Get()][::turn] for i in range(1, t.NbTriangles() + 1)]
        return shade(np.array(x), np.array(tri))


class UsdBrep:
    settings = [{"extended": a, "crossing": b} for a, b in itertools.product((True, False), repeat=2)]

    def __init__(self, size, extended=True, crossing=True):
        self.size, self.extended, self.crossing = size, extended, crossing

    def box(self, a, b, c):
        return nv.create_box((0.0, 0.0, 0.0), a, b, c)

    def cylinder(self, r, h):
        return nv.create_cylinder((0.0, 0.0, 0.0), r, h)

    def move(self, s, *v):
        return nv.translate(s, tuple(map(float, v)))

    def turn(self, s, axis, degrees):
        return nv.rotate(s, (0.0, 0.0, 0.0), tuple(map(float, axis)), float(degrees))

    def join(self, a, b):
        return nv.boolean_union(a, b)

    def cut(self, a, b):
        return nv.boolean_difference(a, b)

    def fillet(self, s, r, points):
        chosen = {}
        for p in points:
            index, t = nv.find_edge(s, tuple(map(float, p)))
            edge = s.edges()[index]
            assert math.dist(edge.point_at(t), p) < 1e-6, "nothing at the chosen place"
            for e, _ in edge.tangent_edge_string(5.0):
                low, high = e.parameter_range()
                chosen[tuple(round(c, 5) for c in e.point_at((low + high) / 2))] = e
        return nv.fillet_edges(s, list(chosen.values()), radius=r)

    def shell(self, s, t, points):
        return nv.shell_brep(s, -t, extended_offset=self.extended, self_intersection=self.crossing,
                             faces_to_shell=[nv.find_face(s, tuple(map(float, p))) for p in points])

    def measure(self, s):
        solid = s.is_manifold_solid()
        return s.volume(1e-8), s.area(1e-8), solid

    def mesh(self, s):
        mesh = nv.tessellate(s, curve_angle_tolerance_deg=5.0, surface_angle_tolerance_deg=5.0)
        arrays = mesh.to_numpy_arrays()
        x, tri = arrays["points"], arrays["faces"].reshape(-1, 4)[:, 1:]
        return shade(x, tri)


KERNELS = [SolidGrad, OpenCascade, UsdBrep]


# A part takes its dimensions and returns its steps, and the same shape by another route. A step takes
# the kernel and the shape so far. `k.size` is the dimension whose rates are drawn.

def knob(lobes, radius):
    """A disc with scallops. Its tips are rounded first, and then its rim with the same radius."""
    rim, height = 20.0, 10.0
    away, tool = {4: (26.0, 10.0), 5: (25.0, 8.0), 6: (24.0, 6.0), 8: (22.0, 4.0)}[lobes]
    half = math.acos((away**2 + rim**2 - tool**2) / (2 * away * rim))
    at = lambda r, a, z: (r * math.cos(a), r * math.sin(a), z)
    middles = [2 * math.pi * i / lobes for i in range(lobes)]
    tips = [at(rim, a + side * half, height / 2) for a in middles for side in (-1, 1)]
    crests = [at(rim, a + math.pi / lobes, height) for a in middles]
    dips = [at(away - tool, a, height) for a in middles]

    def disc(k, _):
        s = k.cut(k.cylinder(rim, height), k.move(k.cylinder(5.0, height + 2), 0, 0, -1))
        for a in middles:
            s = k.cut(s, k.move(k.cylinder(tool, height + 2), *at(away, a, -1)))
        return s

    return [("cut the scallops", disc),
            ("round the tips", lambda k, s: k.fillet(s, k.size, tips)),
            ("round the rim", lambda k, s: k.fillet(s, k.size, crests[:1])),
            ], lambda k: k.fillet(disc(k, None), radius, tips + crests + dips), radius


def mount(thick, corner, width):
    """A plate with a rib. The plate's corners and rim are rounded alike, and the rib's top fully."""
    low, high, top = 20 - width / 2, 20 + width / 2, thick + 17.0
    crown = [(20, low, top), (20, high, top)]

    def plate(k, _):
        return k.fillet(k.box(60.0, 40.0, thick), k.size,
                        [(x, y, thick / 2) for x in (0, 60) for y in (0, 40)])

    def rim(k, s):
        return k.fillet(s, k.size, [(30, 0, thick)])

    def rib(k, s):
        s = k.join(s, k.move(k.box(40.0, width, 21.0), 10, low, thick - 4))
        return k.cut(s, k.move(k.turn(k.cylinder(4.0, 20.0), (1, 0, 0), 90), 30, 30, thick + 8))

    return [("round the corners", plate), ("round the rim", rim), ("add the rib", rib),
            ("round the rib", lambda k, s: k.fillet(s, width / 2, crown)),
            ], lambda k: k.fillet(rib(k, rim(k, plate(k, None))), width / 2 - 1e-5, crown), corner


def fitting(branch, seam, wall):
    """A hollow pipe tee with a rounded seam, and a lug with a fully rounded end."""
    run, corner = 10.0, (0, branch, math.sqrt(100 - branch**2))

    def pipes(k, _):
        s = k.move(k.turn(k.cylinder(run, 70.0), (0, 1, 0), 90), -35, 0, 0)
        return k.join(s, k.cylinder(branch, 30.0))

    def hollow(k, s):
        return k.shell(s, wall, [(35, 0, 0), (-35, 0, 0), (0, 0, 30)])

    def lug(k, radius):
        s = k.fillet(k.move(k.box(16.0, 6.0, 24.0), 10, -3, -32), radius, [(18, -3, -32), (18, 3, -32)])
        s = k.cut(s, k.move(k.turn(k.cylinder(3.0, 20.0), (1, 0, 0), 90), 18, 10, -21))
        return k.cut(s, k.move(k.turn(k.cylinder(run - wall / 2, 90.0), (0, 1, 0), 90), -45, 0, 0))

    return [("join the pipes", pipes), ("round the seam", lambda k, s: k.fillet(s, k.size, [corner])),
            ("hollow the tee", hollow), ("add the lug", lambda k, s: k.join(s, lug(k, 3.0))),
            ], lambda k: k.join(hollow(k, k.fillet(pipes(k, None), seam, [corner])), lug(k, 3 - 1e-5)), seam


# The name, the part, its rate, the sizes to count, and the one to draw.
PARTS = [
    ("Knob", knob, "tip and rim radius",
     list(itertools.product((4, 5, 6, 8), (1.0, 1.5, 2.0, 2.25, 2.5, 3.0))), (8, 2.5)),
    ("Ribbed mount", mount, "plate corner radius",
     list(itertools.product((8.0, 10.0), (3.0, 4.0, 5.0, 6.0), (5.0, 6.0, 8.0))), (8.0, 5.0, 6.0)),
    ("Hollow fitting", fitting, "seam radius",
     list(itertools.product((5.0, 6.0, 7.0, 8.0), (2.0, 3.0, 4.0), (1.0, 1.5))), (7.0, 3.0, 1.5)),
]


# How many of the 24 sizes each kernel gets right, as `--count` found.
RIGHT = {
    "Knob": {"SolidGrad": 24, "OpenCascade": 0, "UsdBrep": 7},
    "Ribbed mount": {"SolidGrad": 24, "OpenCascade": 0, "UsdBrep": 18},
    "Hollow fitting": {"SolidGrad": 24, "OpenCascade": 0, "UsdBrep": 0},
}


def build(kernel, setting, steps, size):
    """The kernel, the last shape that it returned, its measures, and what went wrong at which step."""
    k, shape = kernel(size, **setting), None
    for name, step in steps:
        try:
            new = step(k, shape)
            result = k.measure(new)
        except Exception as problem:  # every kernel raises its own kinds
            return k, shape, None, (name, str(problem))
        if not result[2]:
            return k, new, result, (name, "invalid solid")
        shape = new
    return k, shape, result, None


def outcomes(job):
    """How every kernel does on one size: right, and otherwise what its default settings give."""
    part, sizes = job
    steps, other, size = PARTS[part][1](*sizes)
    reference = OpenCascade(size)
    truth = reference.measure(other(reference))
    assert truth[2]
    out = {}
    for kernel in KERNELS:
        first = None
        for setting in kernel.settings:
            _, _, result, problem = build(kernel, setting, steps, size)
            if problem is None and max(abs(result[i] / truth[i] - 1) for i in (0, 1)) < 1e-3:
                first = "right"
                break
            first = first or (f"wrong: {result[:2]}, not {truth[:2]}" if problem is None
                              else ": ".join(problem))
        out[kernel.__name__] = first
    return {"part": PARTS[part][0], "size": sizes, **out}


def picture(job):
    """The last shape of one kernel at its default settings, or how SolidGrad's shape moves."""
    part, kernel = job
    steps, _, size = PARTS[part][1](*PARTS[part][4])
    k, shape, _, problem = build(KERNELS[max(kernel, 0)], {}, steps, size)
    up = lambda v: np.c_[v[:, 0], v[:, 2], -v[:, 1]]  # the camera has y up
    if kernel >= 0:
        x, n, tri = k.mesh(shape)
        return problem, draw(up(x), up(n), tri, None, None, 900)
    (x, n, tri), rate = k.mesh(shape, rates=True)
    return problem, draw(up(x), up(n), tri, rate, np.abs(rate).max(), 900)


def main():
    right = RIGHT
    with get_context("spawn").Pool(4, maxtasksperchild=8) as pool:
        if "--count" in sys.argv:
            jobs = [(p, sizes) for p, part in enumerate(PARTS) for sizes in part[3]]
            rows = pool.map(outcomes, jobs, chunksize=1)
            print(*rows, sep="\n")
            right = {name: {kernel: sum(r[kernel] == "right" for r in rows if r["part"] == name)
                            for kernel in RIGHT[name]} for name in RIGHT}
            print(right, "as before" if right == RIGHT else "differs from RIGHT")
        shown = [(p, k) for p in range(len(PARTS)) for k in (0, -1, 1, 2)]
        drawn = dict(zip(shown, pool.map(picture, shown, chunksize=1), strict=True))
    for p in range(len(PARTS)):  # one height for a row, so that the shapes line up
        row = [drawn[p, k][1] for k in (0, -1, 1, 2)]
        tall = max(len(image) for image in row)
        for k, image in zip((0, -1, 1, 2), row, strict=True):
            gap = (0, tall - len(image)) if PARTS[p][0] == "Hollow fitting" else (tall - len(image), 0)
            drawn[p, k] = drawn[p, k][0], np.pad(image, (gap, (0, 0), (0, 0)), constant_values=1.0)

    fig, axes = plt.subplots(3, 4, figsize=(12, 9.6), layout="constrained")
    good, bad = "#1a7f37", "#b42318"
    for (p, k), (problem, image) in drawn.items():
        ax = axes[p, {0: 0, -1: 1, 1: 2, 2: 3}[k]]
        ax.imshow(image if problem is None else 0.5 + 0.5 * image)
        ax.set(xticks=[], yticks=[])
        ax.spines[:].set_visible(False)
        if k == -1:
            text, color = f"rate with {PARTS[p][2]}", "black"
        else:
            name = KERNELS[k].__name__
            says = "finishes every step" if problem is None else f"invalid after \u201c{problem[0]}\u201d" if (
                problem[1] == "invalid solid") else f"stops at \u201c{problem[0]}\u201d"
            mark = "\u2713" if problem is None else "\u2717"
            text = f"{mark} {says}\nright in {right[PARTS[p][0]][name]} of {len(PARTS[p][3])} sizes"
            color = good if problem is None else bad
        ax.set_xlabel(text, fontsize=12, color=color, family=["DejaVu Serif", "DejaVu Sans"])
    for ax, title in zip(axes[0], ("SolidGrad", "SolidGrad, derivative", "Open CASCADE 8.0.1",
                                   "NVIDIA usd-brep 2.0.0"), strict=True):
        ax.set_title(title, fontsize=14, family=["DejaVu Serif", "DejaVu Sans"], pad=10)
    for ax, part, letter in zip(axes[:, 0], PARTS, "abc", strict=True):
        ax.set_ylabel(f"({letter}) {part[0]}", fontsize=14, family=["DejaVu Serif", "DejaVu Sans"])
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=130)


if __name__ == "__main__":
    main()
