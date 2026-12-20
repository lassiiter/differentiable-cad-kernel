"""Held-out compound rotations, dimensions and placements for periodic STEP walls."""
import json
from hashlib import sha256
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.gp import gp_Pnt
from scipy.spatial.transform import Rotation

from far_axes import OUT, environment, single

SEED = 502730


def part(kind, r, h, angles, tx):
    m = solidgrad.Model()
    body = m.cylinder(r, h)
    if kind == "bore":
        stock = m.cube(6*r, 5*r, h).translate(-3*r, -2.5*r, 0)
        body = stock.difference(m.cylinder(r, h+2).translate(0, 0, -1))
    if kind == "tube":
        body = body.difference(m.cylinder(r*.5, h+2).translate(0, 0, -1))
    return m.compile(body.rotate(*angles).translate(*tx))


def stations(kind, r, h):
    for t in [.14, .39, .78]:
        for radius in [.12, .33, .66, .91, 1.12, 1.71, 4.2]:
            inside = dict(bore=1 < radius < 2.5, tube=.5 < radius < 1, solid=radius < 1)
            for a in np.arange(4)*np.pi/2+.2826:
                yield [radius*r*np.cos(a), radius*r*np.sin(a), t*h], inside[kind]


def control(kind, r, h):
    stock = cq.Solid.makeCylinder(r, h)
    if kind == "bore":
        stock = cq.Solid.makeBox(6*r, 5*r, h, (-3*r, -2.5*r, 0))
        stock = stock.cut(cq.Solid.makeCylinder(r, h+2, (0, 0, -1)))
    if kind == "tube":
        stock = stock.cut(cq.Solid.makeCylinder(r*.5, h+2, (0, 0, -1)))
    assert stock.isValid() and len(stock.Solids()) == 1
    expected = dict(bore=30-np.pi, tube=.75*np.pi, solid=np.pi)[kind]*r*r*h
    assert abs(stock.Volume()/expected-1) < 1e-10
    assert all(stock.isInside(tuple(q), 1e-7) == want for q, want in stations(kind, r, h))
    return stock.Volume()


def inspect(path, kind, r, h, angles, tx, ref):
    raw = path.read_bytes()
    obj = dict(hash=sha256(raw).hexdigest(), seams=raw.count(b"SEAM_CURVE("),
               cylinders=raw.count(b"CYLINDRICAL_SURFACE("),
               extrusions=raw.count(b"SURFACE_OF_LINEAR_EXTRUSION("))
    s = single(path)
    clf = BRepClass3d_SolidClassifier(s.wrapped)
    rot = Rotation.from_euler("XYZ", angles, degrees=True)
    failures = []
    for i, (q, want) in enumerate(stations(kind, r, h)):
        clf.Perform(gp_Pnt(*(rot.apply(q)+tx)), 1e-6)
        state = clf.State().name
        if state != ("TopAbs_IN" if want else "TopAbs_OUT"):
            failures.append([i, state])
    clf.PerformInfinitePoint(1e-6)
    # The expected center lies at mid-height even when the bore is empty.
    ideal = rot.apply([0., 0., h/2])+tx
    obj.update(valid=s.isValid(), volume=s.Volume(), infinite=clf.State().name,
               failures=failures, relative=s.Volume()/ref-1,
               center_error=float(np.linalg.norm(np.array(s.Center().toTuple())-ideal)),
               edge_tolerance=max(BRep_Tool.Tolerance_s(e.wrapped) for e in s.Edges()))
    return obj


def main(version, stage):
    rng = np.random.default_rng(SEED)
    rows = []
    folder = Path(f"target/occt_inner/compound{version}_{stage}")
    folder.mkdir(exist_ok=True)
    for i in range(30):
        r = rng.uniform(1.25, 6.0)
        h = rng.uniform(4., 21.)
        angles = rng.uniform(-180., 180., 3).tolist()
        tx = rng.uniform(-3., 3., 3)*[0., 1e7, 1e9, 1e9, 1e9][i%5]
        for kind in ["solid", "bore", "tube"]:
            path = folder/f"{i:02d}_{kind}.step"
            ref = control(kind, r, h)
            row = dict(name=path.name, kind=kind, r=r, h=h, angles=angles, tx=tx.tolist(), reference=ref)
            try:
                if stage == "direct":
                    part(kind, r, h, angles, tx).export_step([], path)
                row.update(inspect(path, kind, r, h, angles, tx, ref))
            except Exception as e:
                row["exception"] = repr(e)
            rows.append(row)
        if i%5 == 4:
            print(i+1, sum(not x.get("valid") for x in rows), sum(x.get("volume", 0)<0 for x in rows), flush=True)
            (OUT/f"compound_{stage}{version}.json").write_text(json.dumps(
                dict(environment=environment(), rows=rows, seed=SEED), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
