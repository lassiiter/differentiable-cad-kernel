"""Inspect the two split torus meridians of a filleted disk segment in STEP."""
import json
from pathlib import Path
import sys

import cadquery as cq
import numpy as np
from OCP.BRep import BRep_Tool

from mixed import program
from models import SCRATCH, environment, serialize
from operations import attempt


def inspect(x, merged):
    h, r, a, _ = x
    file = SCRATCH/"split_seam.step"
    program("split_chord", x).export_step(x, file)
    body = cq.importers.importStep(str(file)).val()
    tol = {k: max(BRep_Tool.Tolerance_s(e.wrapped) for e in entities)
           for k, entities in [("vertex", body.Vertices()), ("edge", body.Edges()),
                               ("face", body.Faces())]}
    seams = []
    for e in body.Edges():
        p, q = np.array([v.toTuple() for v in (e.startPoint(), e.endPoint())])
        # The sketch split is at the maximum x. Each of the two seams
        # connects x=a to x=a-r in the y=0 plane.
        if np.max(abs(np.sort([p[0], q[0]])-[a-r, a])) > 1e-7 or max(abs(p[1]), abs(q[1])) > 1e-7:
            continue
        z = r if (p[2]+q[2]) < h else h-r
        coords = np.array([e.positionAt(i/32).toTuple() for i in range(33)])
        radial = np.linalg.norm(coords-[a-r, 0., z], axis=1)
        seams.append(dict(z=z, kind=e.geomType(), endpoints=[p, q], midpoint=coords[16],
                          max_mm=max(abs(radial-r).max(), abs(coords[:, 1]).max()),
                          length=e.Length(), tolerance=BRep_Tool.Tolerance_s(e.wrapped)))
    valid = body.isValid() and len(body.Solids()) == len(body.Shells()) == 1
    expected = [] if merged else [r, h-r]
    tori = sum(f.geomType() == "TORUS" for f in body.Faces())
    ok = (valid and sorted(e["z"] for e in seams) == expected and max(tol.values()) < 1e-5
          and tori == (2 if merged else 4)
          and all(e["max_mm"] < 1e-7 and e["kind"] == "CIRCLE"
                  and abs(e["length"]-np.pi*r/2) < 1e-7 for e in seams))
    return dict(ok=ok, valid=valid, tori=tori, max_tolerances=tol, seams=seams)


if __name__ == "__main__":
    data = dict(environment=environment(), cases=[])
    for c in [3.5, -4.5, -9.5]:
        x = np.array([15., 2.5, 12., c])
        row = attempt(lambda: inspect(x, "--merged" in sys.argv[2:]))
        row.update(x=x)
        print(c, row["ok"], row.get("exception", ""), row.get("max_tolerances", {}))
        data["cases"].append(row)
    Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))
