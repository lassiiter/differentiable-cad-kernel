"""Compare the prototype geometry core with Open CASCADE.

    cargo build --release -p solidgrad-kernel --example part
    python validation/occt/new_core.py target/review/new-core
    python validation/occt/new_core.py target/review/new-core --sweep 100 1000

Every part is rebuilt natively in Open CASCADE for its volume, area, edges and
central differences. The core's own STEP export is also read back and checked.
`--sweep N SEED` instead compares the volume and area of N random variants of each
part, numbered from SEED.
"""
import concurrent.futures
import json
import math
from pathlib import Path
import random
import subprocess
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere)
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from OCP.GProp import GProp_GProps
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape

PART = Path(__file__).resolve().parents[2] / "target/release/examples/part"


def box(size, at=(0, 0, 0), x=(1, 0, 0), z=(0, 0, 1)):
    return BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(*at), gp_Dir(*z), gp_Dir(*x)), *size).Shape()


def axis(at, z):
    return gp_Ax2(gp_Pnt(*at), gp_Dir(*z))


def cylinder(r, h, at=(0, 0, 0), z=(0, 0, 1)):
    return BRepPrimAPI_MakeCylinder(axis(at, z), r, h).Shape()


def sphere(r, at=(0, 0, 0)):
    return BRepPrimAPI_MakeSphere(gp_Pnt(*at), r).Shape()


def cut(a, b):
    return BRepAlgoAPI_Cut(a, b).Shape()


def fuse(a, b):
    return BRepAlgoAPI_Fuse(a, b).Shape()


def drill(r, tilt, x, y, z):
    s, c = math.sin(math.radians(tilt)), math.cos(math.radians(tilt))
    return cylinder(r, 60, (x - 30 * s, y, z - 30 * c), (s, 0, c))


def tee(R, H, r, h, z, tilt=0.):
    a = math.radians(tilt)
    return fuse(cylinder(R, H), cylinder(r, h, (0, 0, z), (math.cos(a), 0, math.sin(a))))


def hollow_tee(R, r, t):
    part = cut(tee(R, 40, r, 25, 20), cylinder(R - t, 50, (0, 0, -5)))
    return cut(part, cylinder(r - t, 30, (0, 0, 20), (1, 0, 0)))


def tilted_boxes(size, tilt):
    s, c = math.sin(math.radians(tilt)), math.cos(math.radians(tilt))
    x, z = (c, 0, -s), (s, 0, c)
    at = [o - 4 * x[i] - 5 * (i == 1) - 25 * z[i] for i, o in enumerate((15, 12, 6))]
    return fuse(box((30, 25, 12)), box((size, size, 50), at, x, z))


# name: (parameter values, Open CASCADE construction)
TARGETS = {
    "slanted_hole": ((40, 30, 8, 3, 25, 20, 15),
                     lambda w, d, t, r, a, x, y: cut(box((w, d, t)), drill(r, a, x, y, t / 2))),
    "tee": ((8, 40, 5, 25, 20, 0), tee),
}
HELD_OUT = {
    "tee@45": ((8, 60, 5, 35, 25, 45), tee),
    "hollow_tee": ((8, 5, 1.5), hollow_tee),
    "tilted_hole_through_side": ((5, 20, 38), lambda r, a, x: cut(box((40, 30, 8)), drill(r, a, x, 15, 4))),
    "two_crossing_holes": ((3, 35), lambda r, a: cut(
        cut(box((40, 30, 8)), cylinder(r, 20, (20, 15, -5))), drill(2, a, 22, 15.3, 4))),
    "cross_drilled_shaft": ((8, 2), lambda R, r: cut(cylinder(R, 40), cylinder(r, 30, (-15, 0, 20), (1, 0, 0)))),
    "sphere_off_centre_hole": ((12, 3, 4), lambda R, r, x: cut(sphere(R), cylinder(r, 40, (x, 0, -20)))),
    "off_axis_ball_end": ((5, 6, 2), lambda r, b, x: fuse(cylinder(r, 20), sphere(b, (x, 0, 20)))),
    "cone_cross_hole": ((12, 6, 2), lambda a, b, r: cut(
        BRepPrimAPI_MakeCone(a, b, 30).Shape(), cylinder(r, 40, (-20, 0, 12), (1, 0, 0)))),
    "two_spheres": ((10, 8, 9), lambda a, b, x: fuse(sphere(a), sphere(b, (x, 0, 0)))),
    "tilted_boxes": ((8, 30), tilted_boxes),
    "l_bracket": ((5,), lambda t: fuse(box((40, 20, t)), box((t, 20, 30)))),
    "boss_on_plate": ((8,), lambda r: fuse(box((40, 40, 6)), cylinder(r, 20, (20, 20, 0)))),
    "equal_tee": ((8,), lambda r: tee(r, 40, r, 25, 20)),
}


def count(shape, kind):
    found = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, found)
    return found


def measure(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, 1e-11)
    BRepGProp.SurfaceProperties_s(shape, area, 1e-11)
    c = volume.CentreOfMass()
    return [volume.Mass(), area.Mass(), c.X(), c.Y(), c.Z()]


def describe(shape):
    """Counts after merging same-surface faces. Seams and poles are listed apart."""
    merge = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    merge.Build()
    merged = merge.Shape()
    seams, poles, edges = 0, 0, count(merged, TopAbs_EDGE)
    for i in range(1, edges.Extent() + 1):
        edge = TopoDS.Edge_s(edges.FindKey(i))
        if BRep_Tool.Degenerated_s(edge):
            poles += 1
            continue
        walk = TopExp_Explorer(merged, TopAbs_FACE)
        while walk.More():
            if BRep_Tool.IsClosed_s(edge, TopoDS.Face_s(walk.Current())):
                seams += 1
                break
            walk.Next()
    return {"faces": count(merged, TopAbs_FACE).Extent(), "all_edges": edges.Extent(),
            "real_edges": edges.Extent() - seams - poles,
            "solids": count(merged, TopAbs_SOLID).Extent(),
            "valid": BRepCheck_Analyzer(shape).IsValid(), "measure": measure(shape)}


def slopes(make, values, h=2e-2):
    """Fourth-order central differences of independent Open CASCADE rebuilds."""
    out = []
    for i in range(len(values)):
        def at(k):
            v = list(values)
            v[i] += k * h
            return measure(make(*v))
        a, b, c, d = at(-2), at(-1), at(1), at(2)
        out.append([(p - 8 * q + 8 * r - s) / (12 * h) for p, q, r, s in zip(a, b, c, d)])
    return out


def read_step(path):
    reader = STEPControl_Reader()
    reader.ReadFile(str(path))
    reader.TransferRoots()
    shape = reader.OneShape()
    return {"valid": BRepCheck_Analyzer(shape).IsValid(),
            "solids": count(shape, TopAbs_SOLID).Extent(), "measure": measure(shape)}


def run(job):
    name, values, make, out = job
    step = out / f"{name}.step"
    command = [str(PART), name.split("@")[0], *map(repr, map(float, values)), "--step", str(step)]
    ours = json.loads(subprocess.run(command, capture_output=True, text=True, check=True, timeout=300).stdout)
    result = {"part": name, "parameters": values, "core": ours, "occt": describe(make(*values))}
    if "error" not in ours:
        result["occt"]["gradient"] = slopes(make, values)
        result["step"] = read_step(step)
    return result


def outputs(core):
    q = [core["volume"], core["area"], *core["centroid"]]
    return [x["value"] for x in q], [list(g) for g in zip(*(x["gradient"] for x in q))]


def summary(r):
    core, occt = r["core"], r["occt"]
    if "error" in core:
        return f"{r['part']:26} refused: {core['error']}"
    value, gradient = outputs(core)
    rel = lambda a, b, floor: abs(a - b) / max(abs(b), floor)
    v, a = (rel(value[i], occt["measure"][i], 1e-30) for i in (0, 1))
    # Relative to the largest rate of that output, so that zero rates count.
    worst = []
    for o in range(5):
        size = max(max(abs(g[o]) for g in occt["gradient"]), 1e-3)
        worst.append(max(abs(p[o] - q[o]) / size for p, q in zip(gradient, occt["gradient"])))
    step = rel(r["step"]["measure"][0], value[0], 1e-30)
    return (f"{r['part']:26} faces {core['faces']}/{occt['faces']} edges {len(core['edges'])}/{occt['real_edges']}"
            f" (+{occt['all_edges'] - occt['real_edges']} seam/pole) | V {v:.1e} A {a:.1e}"
            f" | dV {worst[0]:.1e} dA {worst[1]:.1e} dC {max(worst[2:]):.1e}"
            f" | STEP valid={r['step']['valid']} V {step:.1e}"
            f" | {core['build_ms']:.0f}+{core['measure_ms']:.0f} ms")


# Position of each part's tilt angle among its parameters.
TILT = {"slanted_hole": 4, "tee": 5, "tee@45": 5, "tilted_hole_through_side": 1,
        "two_crossing_holes": 1, "tilted_boxes": 1}


def variant(job):
    """Compare one random variant. Lengths vary by 30% and tilts by 50 degrees."""
    name, values, make, seed = job
    draw = random.Random(f"{name} {seed}")
    values = [draw.uniform(-50, 50) if TILT.get(name) == i else v * draw.uniform(.7, 1.3)
              for i, v in enumerate(values)]
    command = [str(PART), name.split("@")[0], *map(repr, values)]
    done = subprocess.run(command, capture_output=True, text=True, timeout=120)
    if done.returncode:
        return name, "crashed", values, done.stderr[-300:]
    ours = json.loads(done.stdout)
    if "error" in ours:
        kind = "inconsistent" if "consistency" in ours["error"] else "refused"
        return name, kind, values, ours["error"]
    reference = make(*values)
    if not BRepCheck_Analyzer(reference).IsValid():
        return name, "no reference", values, ""
    theirs = measure(reference)
    error = max(abs(a - b) / b for a, b in zip((ours["volume"]["value"], ours["area"]["value"]), theirs))
    return name, "agrees" if error < 1e-6 else "differs", values, error


def sweep(out, n, seed):
    parts = {k: v for k, v in {**TARGETS, **HELD_OUT}.items()
             if k not in ("l_bracket", "boss_on_plate", "equal_tee")}
    jobs = [(k, v, f, i) for k, (v, f) in parts.items() for i in range(seed, seed + n)]
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(variant, jobs))
    (out / "sweep.json").write_text(json.dumps(rows, indent=1))
    for part in parts:
        kinds = [r[1] for r in rows if r[0] == part]
        print(f"{part:26}", {k: kinds.count(k) for k in sorted(set(kinds))})
    for r in rows:
        if r[1] not in ("agrees", "refused"):
            print(r)


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    if "--sweep" in sys.argv:
        return sweep(out, *map(int, sys.argv[-2:]))
    jobs = [(n, v, f, out) for group in (TARGETS, HELD_OUT) for n, (v, f) in group.items()]
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        results = list(pool.map(run, jobs))
    (out / "results.json").write_text(json.dumps(results, indent=1))
    for r in results:
        print(summary(r))


if __name__ == "__main__":
    main()
