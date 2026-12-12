"""Validate original tilted solids and one native STEP round trip with OCCT."""
import json
from hashlib import sha256
from pathlib import Path
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.gp import gp_Pnt

from far_axes import EXPECTED, OUT, environment, labels, model, single


def check(path, kind, angle, axis, tx):
    txt = path.read_bytes()
    obj = dict(sha256=sha256(txt).hexdigest(), seams=txt.count(b"SEAM_CURVE("),
               pcurves=txt.count(b"PCURVE("), cylinders=txt.count(b"CYLINDRICAL_SURFACE("),
               extrusions=txt.count(b"SURFACE_OF_LINEAR_EXTRUSION("))
    try:
        shape = single(path)
        cl = BRepClass3d_SolidClassifier(shape.wrapped)
        failures = []
        for i, (pt, state) in enumerate(labels(kind, angle, tx, axis)):
            cl.Perform(gp_Pnt(*pt), 1e-6)
            if cl.State().name != state:
                failures.append([i, state, cl.State().name])
        cl.PerformInfinitePoint(1e-6)
        obj.update(valid=shape.isValid(), volume=shape.Volume(), failures=failures,
                   infinite=cl.State().name, error=shape.Volume()-8*EXPECTED[kind],
                   edge_tol=max(BRep_Tool.Tolerance_s(e.wrapped) for e in shape.Edges()))
    except Exception as exc:
        obj.update(exception=repr(exc))
    return obj


def main(version, stage):
    root = Path(f"target/occt_inner/tilt{version}_{stage}")
    root.mkdir(exist_ok=True)
    rows = []
    for n in (190, 192):
        data = json.loads((OUT/f"tilt{n}.json").read_text())
        for i, item in enumerate(data["rows"]):
            axis, kind, angle = (item[k] for k in ("axis", "kind", "angle"))
            tx = item.get("tx", [1e9, -2e9, 3e9] if axis == "x" else [-3e9, 2e9, 1e9])
            path = root/f"{n}_{i:03d}.step"
            if stage == "direct":
                model(kind, angle, tx, axis).export_step([], path)
            q = check(path, kind, angle, axis, tx)
            row = dict(group=n, name=path.name, axis=axis, kind=kind, angle=angle, tx=tx, **q)
            if not q.get("valid") or q.get("volume", 0) <= 0 or q["cylinders"]:
                print(path.name, kind, angle, q.get("valid"), q.get("volume"), q["seams"], flush=True)
            rows.append(row)
    print(len(rows), sum(q["seams"] for q in rows), sum(len(q.get("failures", [])) for q in rows))
    (OUT/f"tilt_{stage}{version}.json").write_text(json.dumps(
        dict(environment=environment(), rows=rows), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
