"""OCCT round trips, edge samples and independent volume integrals."""
import hashlib
import json
import math

import cadquery as cq
import numpy as np
import OCP

from fixture_summary import text
from knot_motion import tight
from patch_second import parse
from rational_reference import OUT
from trim_roof import ROOT


def box(x, y, w, d):
    def axis(a, b, length):
        def integral(t):
            return t*t/(2*length)-t**3/(3*length**2)
        return integral(b)-integral(a)
    return w*d*8+32*axis(x, x+w, 12)*axis(y, y+d, 10)


def exact(name, solid):
    if name == "nurbcyl":
        return math.pi*54
    v = box(0, 0, 12, 10)
    if name in ["rect", "metres"]:
        return v-box(3, 3, 5, 4)
    if name == "notch":
        return v-box(3, 0, 5, 7)
    if name == "slot":
        return box(0, 0, 3, 10) if solid.Center().x < 3 else box(8, 0, 4, 10)
    if name == "round":
        # E[X^2] = E[Y^2] = r^2/4 and E[X^2 Y^2] = r^4/24
        # for offsets about the centre of a uniform disk.
        x, y = 5.5/12, .5
        a, b = x*(1-x), y*(1-y)
        avg = a*b-b/144-a/100+16/(24*144*100)
        return v-4*math.pi*(8+32*avg)
    assert name == "whole"
    return v


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def edge_samples(a, b):
    # Use each actual edge instead of extending the roof over its hole.
    points = [v.Center() for v in a.Vertices()]
    for edge in a.Edges():
        points.extend(edge.positions([.1, .3, .5, .7, .9]))
    target = cq.Compound.makeCompound(b.Edges())
    dist = [target.distance(cq.Vertex.makeVertex(*p.toTuple())) for p in points]
    return dict(count=len(dist), maximum=max(dist), rms=float(np.linalg.norm(dist)/math.sqrt(len(dist))),
                worst=points[int(np.argmax(dist))].toTuple())


def props(s):
    return dict(valid=s.isValid(), solids=len(s.Solids()), shells=len(s.Shells()),
                faces=len(s.Faces()), edges=len(s.Edges()), volume=s.Volume(), tight=tight(s))


def compare(source, f):
    body = cq.importers.importStep(str(f)).val()
    row = props(body)
    row.update(file=f.name, sha256=digest(f), delta=row["tight"][0]-tight(source)[0],
               boundary=[edge_samples(a, b) for a, b in [(source, body), (body, source)]])
    row["passed"] = (row["valid"] and row["solids"] == row["shells"] == 1 and
                     row["edges"] == len(source.Edges()) and row["faces"] == len(source.Faces())
                     and abs(row["delta"]) < 1e-5 and max(q["maximum"] for q in row["boundary"]) < 1e-6)
    return row


def main():
    records = []
    for name in ["whole", "rect", "metres", "notch", "slot", "round", "nurbcyl"]:
        f = ROOT/(name+".step")
        refs = cq.importers.importStep(str(f)).val().Solids()
        logs = {}
        for tag, suffix in [("before", "135"), ("after", "_pose138")]:
            raw = text(f"trim/{name}{suffix}.log")
            logs[tag] = [parse(x) for x in raw.splitlines() if x.startswith(("part=", "repeat=", "display=", "frozen="))]
        for i, ref in enumerate(refs):
            rows = dict(name=name, index=i, source=props(ref), exact=exact(name, ref), sha256=digest(f))
            assert ref.isValid()
            for tag, data in logs.items():
                records_i = [r for r in data if r.get("part", r.get("repeat", r.get("display", r.get("frozen")))) == i]
                assert len(records_i) == (7 if tag == "before" else 10)
                rows[tag] = records_i
            moved = ref.rotate((0, 0, 0), (0, 0, 1), 23).translate((3, -7, 4))
            for key, folder, label, expected in [
                    ("old", "before", "out", ref), ("new", "", "out", ref),
                    ("repeat", "", "third", ref), ("moved", "", "pose", moved)]:
                path = ROOT/folder/f"{name}_{i}_{label}.step"
                rows[key] = compare(expected, path)
                print(name, i, key, rows[key]["passed"], rows[key]["delta"],
                      max(r["maximum"] for r in rows[key]["boundary"]), flush=True)
            records.append(rows)
    native = ROOT/"native.step"
    result = dict(ocp=OCP.__version__, cadquery=cq.__version__, rows=records,
                  native=props(cq.importers.importStep(str(native)).val()),
                  native_log=text("trim/whole_pose138.log").splitlines()[-2:])
    (OUT/"trim138.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
