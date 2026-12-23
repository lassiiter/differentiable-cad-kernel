"""Distances, bounding boxes and inside tests compared with Open CASCADE.

    python validation/occt/distances.py --pairs 200 --seed 0

Each case places two random parts of the list below at random, exports both as
STEP and measures them in Open CASCADE too. Rates are compared with rebuilds at
nearby values. The pass criteria are no `wrong` and no `unknown`.

A distance is `wrong` if Open CASCADE finds a shorter one, or if the ends given
for it are not on the parts. Open CASCADE sometimes misses the closest points, so
one that is shorter than its answer counts as `better` if both its ends are on the
parts there as well. `refused` is a clear error. A box is `alone` if a fine mesh
confirms it but Open CASCADE's box differs.
"""
import argparse
import collections
import concurrent.futures
import json
import math
from pathlib import Path
import random
import tempfile

import numpy as np
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.gp import gp_Pnt
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_IN, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
import torch

import solidgrad as sg


def oval(m, s):
    """A bar whose outline has two arcs that meet two lines smoothly."""
    r, a = 2*s, 3*s
    out = m.sketch().move_to(-a, -r).line_to(a, -r).arc_to(a, r, center=(a, 0))
    return out.line_to(-a, r).arc_to(-a, -r, center=(-a, 0)).extrude(5)


PARTS = {
    "box": lambda m, s: m.cube(8*s, 6, 4),
    "ball": lambda m, s: m.sphere(4*s),
    "cylinder": lambda m, s: m.cylinder(3*s, 9),
    "cone": lambda m, s: m.cone(4*s, 0, 7),
    "cut cone": lambda m, s: m.cone(4*s, 2, 7),
    "ring": lambda m, s: m.torus(5, 1.5*s),
    "tube": lambda m, s: m.cylinder(4, 8) - m.cylinder(2.5*s, 8),
    "drilled box": lambda m, s: m.cube(8, 8, 5) - m.cylinder(2*s, 9).translate(4, 4, -2),
    "round box": lambda m, s: m.cube(8, 6, 5).fillet(s),
    "bevelled box": lambda m, s: m.cube(8, 6, 5).chamfer(s),
    "post on plate": lambda m, s: m.cube(9, 9, 2) | m.cylinder(2*s, 6).translate(4, 4, 1),
    "cut ball": lambda m, s: m.sphere(5) - m.cube(9, 9, 9).translate(s, -4, -1),
    "bowl": lambda m, s: (m.sphere(5) - m.sphere(4*s)) - m.cube(12, 12, 6).translate(-6, -6, 1),
    "half ring": lambda m, s: m.torus(5, 1.5) - m.cube(14, 14, 6).translate(-7, s, -3),
    "spring": lambda m, s: m.sweep_helix(.6*s, 4, 3, 6, 2.),
    "wavy block": lambda m, s: m.bicubic_block(9, 8, 4, [3*s, -2, 2, -3*s]),
    "two balls": lambda m, s: m.sphere(3*s) | m.sphere(2.5).translate(3, 1, 0),
    "oval bar": oval,
    "crossed bars": lambda m, s: m.cylinder(2, 9) | m.cylinder(1.5*s, 9).rotate(0, 90, 0).translate(-4, 0, 4),
    "box shell": lambda m, s: m.cube(8, 7, 6).shell_open(s, [{"normal": (0, 0, 1)}]),
}


def read(program, values, folder, name):
    path = Path(folder)/f"{name}.step"
    program.export_step(values, path)
    reader = STEPControl_Reader()
    reader.ReadFile(str(path))
    reader.TransferRoots()
    return reader.OneShape()


def surface_distance(shape, p):
    """From the surface, since a point in a solid is at no distance from it."""
    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
    best = math.inf
    shells = TopExp_Explorer(shape, TopAbs_SHELL)
    while shells.More():
        best = min(best, BRepExtrema_DistShapeShape(vertex, shells.Current()).Value())
        shells.Next()
    return best


def slope(f, values, k, h=1e-4):
    def at(x):
        moved = list(values)
        moved[k] += x*h
        return f(moved)
    return (at(-2)-8*at(-1)+8*at(1)-at(2))/(12*h)


def rates(value, theta):
    """The gradient, or None where the core says that there is none."""
    try:
        return torch.autograd.grad(value, theta, retain_graph=True)[0].tolist()
    except sg.DiffError:
        return None


def case(seed):
    rng = random.Random(seed)
    names = [rng.choice(list(PARTS)) for _ in range(2)]
    m = sg.Model()
    values = [rng.uniform(.8, 1.2) for _ in range(2)]
    # Some just miss each other, and some cross or lie in each other.
    way = [rng.gauss(0, 1) for _ in range(3)]
    far = rng.uniform(4, 22)/math.hypot(*way)
    values += [far*w for w in way]
    values += [rng.uniform(-180, 180)]
    s, t, x, y, z, turn = (m.param(n, v) for n, v in zip(("s", "t", "x", "y", "z", "turn"), values))
    a = PARTS[names[0]](m, s)
    axis = [rng.gauss(0, 1) for _ in range(3)]
    b = PARTS[names[1]](m, t).rotate_axis(axis, turn).translate(x, y, z)
    out = {"seed": seed, "parts": names, "values": values, "distance": "correct"}
    try:
        pair = m.compile_many({"a": a, "b": b})
        shapes = [None, None]
        with tempfile.TemporaryDirectory() as folder:
            shapes = [read(p, values, folder, n) for n, p in pair.items()]
        theta = pair["a"].initial_theta()
        found = pair["a"].distance(theta, pair["b"])
    except sg.SolidGradError as e:
        return {**out, "distance": "refused", "why": str(e)}
    ours = found.value.item()
    theirs = BRepExtrema_DistShapeShape(*shapes).Value()
    out.update(ours=ours, theirs=theirs)
    off = max(surface_distance(s, p) for s, p in zip(shapes, found.points))
    if ours > theirs+1e-6 or ours > 0 and off > 1e-6:
        out["distance"] = "wrong"
    elif ours < theirs-1e-6:
        out["distance"] = "better"
    if ours > .01:
        def fresh(v):
            return pair["a"].distance(v, pair["b"]).value.item()
        own = rates(found.value, theta)
        if own is None:
            out["rates"] = "none"
        else:
            miss = max(abs(g-slope(fresh, values, k)) for k, g in enumerate(own))
            out.update(rates="correct" if miss < 1e-5 else "wrong", miss=miss)
    # The box of the second part, and points around it.
    box = pair["b"].bounding_box(theta)
    room = Bnd_Box()
    BRepBndLib.AddOptimal_s(shapes[1], room, False, False)
    limits = room.Get()
    gap = max(abs(p-q) for p, q in zip(box.flatten().tolist(), limits))
    lo, hi = box.tolist()
    # The box that Open CASCADE finds around a cut ring or ball can be too wide or
    # too narrow. Then a fine mesh, which cannot reach past the part, decides.
    mesh = np.frombuffer(pair["b"].capture(values, circle_segments=120).vertices_f64_bytes()).reshape(-1, 3)
    reach = np.array([mesh.min(0)-lo, hi-mesh.max(0)])
    good = reach.min() > -1e-9 and reach.max() < 2e-2
    out.update(box="wrong" if not good else "correct" if gap < 1e-4 else "alone", box_gap=gap, box_reach=reach.max())
    points = [[rng.uniform(p-1, q+1) for p, q in zip(lo, hi)] for _ in range(12)]
    try:
        near = pair["b"].signed_distance(theta, points)
    except sg.SolidGradError as e:
        return {**out, "points": "refused", "why": str(e)}
    judged = "correct"
    for p, d in zip(points, near.tolist()):
        inside = BRepClass3d_SolidClassifier(shapes[1], gp_Pnt(*p), 1e-7).State() == TopAbs_IN
        reference = surface_distance(shapes[1], p)*(-1 if inside else 1)
        if abs(d-reference) > 1e-6:
            judged = "wrong"
            out.setdefault("missed", []).append([p, d, reference])
    out["points"] = judged
    own = rates(near[0], theta)
    if own is not None:
        def fresh(v):
            return pair["b"].signed_distance(v, points[:1]).item()
        miss = max(abs(g-slope(fresh, values, k)) for k, g in enumerate(own))
        out.update(point_rates="correct" if miss < 1e-5 else "wrong", point_miss=miss)
    return out


def guarded(seed):
    try:
        return case(seed)
    except Exception as e:
        return {"seed": seed, "distance": "unknown", "why": repr(e)}


def main():
    ask = argparse.ArgumentParser()
    ask.add_argument("--pairs", type=int, default=100)
    ask.add_argument("--seed", type=int, default=0)
    ask.add_argument("--out", type=Path, default=Path("target/review/distances.json"))
    given = ask.parse_args()
    with concurrent.futures.ProcessPoolExecutor() as pool:
        done = list(pool.map(guarded, range(given.seed, given.seed+given.pairs)))
    given.out.parent.mkdir(parents=True, exist_ok=True)
    given.out.write_text(json.dumps(done, indent=1))
    for what in ("distance", "rates", "box", "points", "point_rates"):
        print(f"{what:12s}", dict(collections.Counter(r[what] for r in done if what in r)))
    for r in done:
        if {"wrong", "unknown", "refused"} & set(map(str, r.values())):
            print(json.dumps(r))


if __name__ == "__main__":
    main()
