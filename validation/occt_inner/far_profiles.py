"""Check placement invariance and fresh derivatives for extruded L brackets."""
from collections import Counter
import json
import math
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from models import environment
from rational_reference import OUT

PARAMS = np.array([14.25, 4.5, 1.25])
N = 96
ANGLE = 31.


def program(kind, t, defaults=PARAMS, angle=ANGLE):
    m = solidgrad.Model()
    w, h, r = [m.param(k, v) for k, v in zip(("width", "height", "radius"), defaults)]
    a = (m.sketch().move_to(0, 0).line_to(w, 0).line_to(w, 5).line_to(7, 5)
         .line_to(7, 11).line_to(0, 11).close())
    if kind == "rect":
        a.rect_hole(3-r, 5, 2*r, 3)
    if kind == "round":
        a.circle_hole(3, 6.5, r)
    return m.compile(a.extrude(h).rotate(0, 0, angle).translate(t, -2*t, 3*t))


def reference(kind, x):
    w, h, r = x
    box = cq.Solid.makeBox
    solid = box(w, 5, h).fuse(box(7, 6, h, (0, 5, 0))).clean()
    if kind == "rect":
        solid = solid.cut(box(2*r, 3, h+2, (3-r, 5, -1)))
    if kind == "round":
        solid = solid.cut(cq.Solid.makeCylinder(r, h+2, (3, 6.5, -1)))
    solid = solid.rotate((0, 0, 0), (0, 0, 1), ANGLE)
    assert solid.isValid() and len(solid.Solids()) == 1
    return solid


def check(kind, t, ref, fd):
    model = program(kind, t)

    def capture(x):
        return model.capture(x, circle_segments=N, height_segments=2)

    a = capture(PARAMS)
    pos = np.frombuffer(a.vertices_f64_bytes(), np.float64).reshape(-1, 3)
    faces = np.frombuffer(a.triangles_u32_bytes(), np.uint32).reshape(-1, 3).astype(int)
    edges = Counter((int(i), int(j)) for tri in faces for i, j in zip(tri, np.roll(tri, -1)))
    bad = sum(i == j or v != 1 or edges[j, i] != 1 for (i, j), v in edges.items())
    local = pos - [t, -2*t, 3*t]
    shell = cq.Compound.makeCompound(ref.Faces())
    boundary = max(shell.distance(cq.Vertex.makeVertex(*p)) for p in local)
    v = torch.tensor(local, dtype=torch.float64, requires_grad=True)
    volume = solidgrad.mass_properties(v, torch.tensor(faces))["volume"]
    g = torch.autograd.grad(volume, v)[0].numpy()
    p = dict(t=t, vertices=len(pos), triangles=len(faces), bad_edges=bad,
             euler=len(pos)-len(edges)//2+len(faces), boundary=boundary,
             signed=a.volume, volume_error=a.volume-ref.Volume(), local=float(volume.detach()),
             native_mass=a.mass_properties())
    try:
        grad = np.array(a.backward_bytes(g.tobytes())[0])
        p.update(grad=grad.tolist(), occt_gap=(grad-fd).tolist())
    except Exception as e:
        p["backward_error"] = repr(e)
    p["fresh"] = []
    for step in (.002, .001):
        slopes = [(capture(PARAMS+d).volume-capture(PARAMS-d).volume)/(2*step)
                  for d in np.eye(3)*step]
        p["fresh"].append(dict(step=step, slopes=slopes))
    return p


def finite(val):
    if isinstance(val, dict):
        return {k: finite(v) for k, v in val.items()}
    if isinstance(val, (tuple, list)):
        return [finite(v) for v in val]
    if isinstance(val, float) and not math.isfinite(val):
        return None
    return val


def main(version):
    rows = {}
    for kind in ("plain", "rect", "round"):
        ref = reference(kind, PARAMS)
        fd = {}
        for step in (.002, .001):
            fd[str(step)] = [(reference(kind, PARAMS+d).Volume()-reference(kind, PARAMS-d).Volume())/(2*step)
                             for d in np.eye(3)*step]
        rows[kind] = dict(reference=ref.Volume(), occt_fd=fd, trials=[])
        for t in (0., 1e5, 1e7, 1e9):
            try:
                p = check(kind, t, ref, fd["0.001"])
            except Exception as e:
                p = dict(t=t, error=repr(e))
            print(kind, {k:v for k,v in p.items() if k not in ("native_mass","fresh","local","occt_gap")}, flush=True)
            rows[kind]["trials"].append(p)
    (OUT/f"far_profiles{version}.json").write_text(json.dumps(
        dict(environment=environment(), rows=finite(rows)), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
