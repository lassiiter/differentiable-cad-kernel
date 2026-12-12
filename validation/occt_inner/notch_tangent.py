"""Check the tangent and near-tangent slot from the coplanar merge test."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import numpy as np

from models import environment


def run(w):
    block = cq.Solid.makeBox(40., 40., 10.)
    plate = block.cut(cq.Solid.makeCylinder(8., 30., (20., 20., -10.)))
    half = plate.cut(cq.Solid.makeBox(60., 60., 30., (-10., 20., -10.)))
    obj = half.cut(cq.Solid.makeBox(w, 50., 4., (2., -5., 3.)))
    expected = 8000.-320*pi-80*w
    assert obj.isValid() and len(obj.Solids()) == 1 and abs(obj.Volume()-expected) < 1e-8
    folded = []
    for edge in obj.Edges():
        p = edge.Center()
        if edge.geomType() != "LINE":
            continue
        normals = [face.normalAt(p).toTuple() for face in obj.Faces()
                   if any(e.isSame(edge) for e in face.Edges())]
        if len(normals) == 2 and np.dot(*normals) < -.9:
            folded.append(dict(normals=normals, endpoints=sorted(v.toTuple() for v in edge.Vertices())))
    assert len(folded) == int(w == 10.)
    if folded:
        assert np.allclose(folded[0]["endpoints"], [[12, 20, 3], [12, 20, 7]], atol=1e-9, rtol=0)
    return dict(width=w, exact=expected, volume=obj.Volume(), valid=obj.isValid(), folded=folded)


if __name__ == "__main__":
    out = dict(environment=environment(), cases=[run(w) for w in (9.9, 10.)])
    print(out["cases"])
    Path(sys.argv[1]).write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
