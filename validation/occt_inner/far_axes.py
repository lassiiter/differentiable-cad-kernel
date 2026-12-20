"""Raw world OCCT checks on native cylinder carriers and controls."""
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import solidgrad
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.gp import gp_Pnt

from far_local import single
from far_profiles import OUT, environment

ANGLES = [0, 10, 17, 31, 45, 51, 63, 73, 89, 90, 115, 137, 180]
EXPECTED = dict(cylinder=math.pi*9, bore=16*14-math.pi*9, shell=math.pi*6.75,
                quarter=16*14-(4-math.pi)*2.25)


def model(kind, angle, tx, axis):
    m = solidgrad.Model()
    part = m.cylinder(3, 8)
    if kind == "bore":
        block = m.cube(16, 14, 8).translate(-8, -7, 0)
        part = block.difference(m.cylinder(3, 10).translate(0, 0, -1))
    elif kind == "shell":
        part = part.difference(m.cylinder(1.5, 10).translate(0, 0, -1))
    elif kind == "quarter":
        part = m.cube(16, 14, 8).translate(-8, -7, 0).fillet_edges(1.5, direction=(0, 0, 1))
    rotation = (angle, 0, 0) if axis == "x" else (0, angle, 0)
    return m.compile(part.rotate(*rotation).translate(*tx))


def labels(kind, angle, tx, axis):
    co, si = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    for z in (.45, 3.42, 7.3):
        for r in (.25, 1., 2., 2.75, 3.25, 5., 12.):
            for i in range(4):
                a = i*math.pi/2+.374
                x, y = r*math.cos(a), r*math.sin(a)
                inside = {"bore": 3 < r < 8, "shell": 1.5 < r < 3,
                          "cylinder": r < 3, "quarter": r < 8}[kind]
                q = (x, y*co-z*si, y*si+z*co) if axis == "x" else (x*co+z*si, y, z*co-x*si)
                yield tuple(u+v for u, v in zip(q, tx)), "TopAbs_IN" if inside else "TopAbs_OUT"


def probe(kind, angle, tx, axis, path):
    model(kind, angle, tx, axis).export_step([], path)
    raw = path.read_bytes()
    s = single(path)
    classifier = BRepClass3d_SolidClassifier(s.wrapped)
    failures = []
    samples = list(labels(kind, angle, tx, axis))
    for index, (q, goal) in enumerate(samples):
        classifier.Perform(gp_Pnt(*q), 1e-6)
        actual = classifier.State().name
        if actual != goal:
            failures.append([index, goal, actual])
    classifier.PerformInfinitePoint(1e-6)
    return dict(valid=s.isValid(), volume=s.Volume(), expected=8*EXPECTED[kind],
                extrusions=raw.count(b"SURFACE_OF_LINEAR_EXTRUSION("),
                cylinders=raw.count(b"CYLINDRICAL_SURFACE("), sha256=sha256(raw).hexdigest(),
                samples=len(samples), failures=failures, infinite=classifier.State().name)


def main(version):
    tmp = Path("target/occt_inner")/f"axis{version}.step"
    rows = []
    for axis, angles, shifts in [("x", ANGLES, (10**7, 10**9)),
                                 ("y", [-90, -52, 0, 24, 90], (0, 10**6, 10**7, 10**9))]:
        for angle in angles:
            for t in shifts:
                tx = (t, -2*t, 3*t) if axis == "x" else (-3*t, 2*t, t)
                kinds = ["cylinder", "shell", "bore"]
                if axis == "y":
                    kinds.append("quarter")
                for kind in kinds:
                    q = dict(kind=kind, angle=angle, t=t, axis=axis)
                    try:
                        q.update(probe(kind, angle, tx, axis, tmp))
                    except Exception as e:
                        q["exception"] = repr(e)
                    rows.append(q)
            print(axis, angle, len(rows), flush=True)
    (OUT/f"far_axes{version}.json").write_text(json.dumps(
        dict(environment=environment(), rows=rows), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
