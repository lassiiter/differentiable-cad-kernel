"""All-edge blends on extruded mixed lines and arcs, in millimeters."""
from collections import Counter
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from models import SCRATCH, environment, moments, serialize
from operations import attempt, mesh_check, step_check
import operations

KINDS = ["stadium", "rounded_box", "arch", "half_disk"]
X = np.array([15., 2.5, 12.])
N = 128


def reference(kind, x):
    h, r, a = map(float, x[:3])
    b = 18.
    w = cq.Workplane("XY")
    if kind in ("chord", "split_chord"):
        c = float(x[3])
        y = np.sqrt(a*a-c*c)
        body = w.moveTo(c, -y).threePointArc((a, 0), (c, y)).close().extrude(h)
    elif kind == "stadium":
        body = w.slot2D(2*(a+b), 2*a).extrude(h)
    elif kind == "lens":
        y = np.sqrt(.84)*a
        path = w.moveTo(0, -y).threePointArc((.6*a, 0), (0, y))
        body = path.threePointArc((-.6*a, 0), (0, -y)).close().extrude(h)
    elif kind == "rounded_box":
        body = w.box(2*b, 2*a, h, centered=(True, True, False)).edges("|Z").fillet(6.)
    else:
        path = w.moveTo(0, -a).threePointArc((a, 0), (0, a))
        if kind == "arch":
            path = path.lineTo(-b, a).lineTo(-b, -a)
        body = path.close().extrude(h)
    solid = body.edges().fillet(r).val()
    assert solid.isValid() and len(solid.Solids()) == len(solid.Shells()) == 1
    return solid


def program(kind, x):
    m = solidgrad.Model()
    h, r, a = [m.param(k, float(v)) for k, v in zip(["height", "blend", "width_half"], x)]
    b = 18.
    s = m.sketch()
    if kind in ("chord", "split_chord"):
        c = m.param("chord", float(x[3]))
        y = solidgrad.sqrt(a*a-c*c)
        s.move_to(c, -y)
        if kind == "split_chord":
            s.arc_to(a, 0, center=(0, 0))
        s.arc_to(c, y, center=(0, 0)).line_to(c, -y)
    elif kind == "stadium":
        s.move_to(-b, -a).line_to(b, -a).arc_to(b, a, center=(b, 0))
        s.line_to(-b, a).arc_to(-b, -a, center=(-b, 0))
    elif kind == "lens":
        y = a * float(np.sqrt(.84))
        s.move_to(0, -y).arc_to(0, y, center=(-.4*a, 0)).arc_to(0, -y, center=(.4*a, 0))
    elif kind == "rounded_box":
        c = 6.
        s.move_to(c-b, -a).line_to(b-c, -a).arc_to(b, c-a, center=(b-c, c-a))
        s.line_to(b, a-c).arc_to(b-c, a, center=(b-c, a-c))
        s.line_to(c-b, a).arc_to(-b, a-c, center=(c-b, a-c))
        s.line_to(-b, c-a).arc_to(c-b, -a, center=(c-b, c-a))
    else:
        s.move_to(0, -a).arc_to(0, a, center=(0, 0))
        if kind == "arch":
            s.line_to(-b, a).line_to(-b, -a)
        s.line_to(0, -a)
    return m.compile(s.extrude(h).fillet(r))


def metrics(v, f):
    a, b, c = v[f.long()].unbind(1)
    area = torch.linalg.cross(b-a, c-a).norm(dim=1).sum()/2
    return torch.stack([moments(v, f)[0], area])


def gradient(p, x, kind, n):
    def native(t):
        return p(t, circle_segments=n, height_segments=2, mesh_dtype=torch.float64,
                 retain_handle=True)

    t = torch.tensor(x, requires_grad=True)
    v, f, meta = native(t)
    y = metrics(v, f)
    g = np.stack([torch.autograd.grad(q, t, retain_graph=True)[0].numpy() for q in y])
    row = dict(segments=n, vertices=len(v), values=y.detach().numpy(), jac=g, probes=[])
    def sample(z):
        ref = reference(kind, z)
        vf, ff, _ = native(torch.tensor(z))
        buf = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        frozen = torch.tensor(np.frombuffer(buf, dtype=np.float64).reshape(-1, 3))
        return dict(x=z, same_faces=torch.equal(f, ff), frozen=metrics(frozen, f).numpy(),
                    fresh=metrics(vf, ff).numpy(), occt=np.array([ref.Volume(), ref.Area()]))

    for h in [1e-4, 5e-5]:
        for i, e in enumerate(h*np.eye(len(x))):
            left, right = sample(x-e), sample(x+e)
            fd = {k: (right[k]-left[k])/(2*h) for k in ["fresh", "frozen", "occt"]}
            rel = {k: abs(v-g[:, i])/np.maximum(abs(v), .01) for k, v in fd.items()}
            ok = all(max(v) < (.002 if k == "occt" else 1e-5) for k, v in rel.items())
            row["probes"].append(dict(h=h, i=i, minus=left, plus=right, fd=fd, relative=rel, ok=ok))
    row["ok"] = all(q["ok"] for q in row["probes"])
    return row


def trial(kind, x, n):
    p = program(kind, x)
    ref = reference(kind, x)
    path = SCRATCH/f"mixed_{kind}.step"
    operations.SEGMENTS = n
    row = dict(kind=kind, x=x, ref_faces=Counter(f.geomType() for f in ref.Faces()),
               volume=ref.Volume(), area=ref.Area(), step=attempt(lambda: step_check(p, x, path, ref)),
               mesh=attempt(lambda: mesh_check(p, x, ref)))
    if row["step"].get("valid"):
        out = cq.importers.importStep(str(path)).val()
        d = [boundary(out, ref), boundary(ref, out)]
        row.update(faces=Counter(f.geomType() for f in out.Faces()),
                   boundary=dict(to_ref=d[0], from_ref=d[1], ok=max(q["max_mm"] for q in d)<1e-6))
    if row["mesh"]["ok"]:
        row["grad"] = attempt(lambda: gradient(p, x, kind, n))
    row["ok"] = all(row.get(k, {}).get("ok") for k in ["step", "mesh", "boundary", "grad"])
    return row


if __name__ == "__main__":
    output = Path(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else N
    data = dict(environment=environment(), parameters=["height", "blend", "half width"],
                metrics=["volume", "area"], limits=operations.LIMITS, segments=n, cases=[])
    for kind in (sys.argv[3:] or KINDS):
        q = attempt(lambda: trial(kind, X, n))
        print(kind, q["ok"], q.get("exception", ""), {k: v.get("exception", v["ok"])
              for k, v in q.items() if isinstance(v, dict) and "ok" in v}, flush=True)
        data["cases"].append(q)
        output.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))
