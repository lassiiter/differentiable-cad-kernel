"""Differentiate a flange with six tied bolt radii and a movable top plane."""
from collections import Counter
import json
import math
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from models import environment, moments, serialize

X = np.array([4., 6.])
NAMES = ["bolt_radius", "flange_height"]
SEGMENTS = 32
STEPS = [1e-4, 5e-5]


def build(r, h, m=None):
    def cyl(radius, height, n):
        return (m.cylinder(radius, height, segments=n) if m
                else cq.Solid.makeCylinder(float(radius), float(height)))

    def move(body, x, y, z):
        return body.translate(x, y, z) if m else body.translate((x, y, z))

    hub = cyl(15., 30., 64)
    flange = cyl(35., h, 64)
    bore = move(cyl(6., 40., 32), 0., 0., -5.)
    body = (hub | flange)-bore if m else hub.fuse(flange).cut(bore)
    for i in range(6):
        a = math.tau*i/6
        bolt = move(cyl(r, 10., 24), 25*math.cos(a), 25*math.sin(a), -2.)
        body = body-bolt if m else body.cut(bolt)
    if not m:
        assert body.isValid() and len(body.Solids()) == 1
    return body


def measure(v, f):
    a, b, c = v[f.long()].unbind(1)
    areas = torch.linalg.cross(b-a, c-a).norm(dim=1)/2
    return moments(v, f)[0], areas.sum(), areas.min(), areas.max()


def main(path):
    m = solidgrad.Model()
    p = m.compile(build(*[m.param(k, v) for k, v in zip(NAMES, X)], m))
    x = torch.tensor(X, dtype=torch.float64, requires_grad=True)

    def native(z):
        v, f, _ = p(z, circle_segments=SEGMENTS, mesh_dtype=torch.float64)
        return v, f, measure(v, f)

    v, f, obs = native(x)
    counts = Counter((i, j) for t in f.tolist() for i, j in zip(t, t[1:]+t[:1]))
    bad = sum(n != 1 or counts[j, i] != 1 for (i, j), n in counts.items())
    jac = np.stack([torch.autograd.grad(q, x, retain_graph=True)[0].numpy() for q in obs[:2]])
    cap = p.capture(X, circle_segments=SEGMENTS)
    faces = torch.tensor(np.frombuffer(cap.triangles_u32_bytes(), np.uint32).reshape(-1, 3),
                         dtype=torch.long)
    assert torch.equal(faces, f.long())

    def frozen(z):
        raw = cap.evaluate_frozen_f64_bytes(z.tolist())
        w = torch.tensor(np.frombuffer(raw, np.float64).reshape(-1, 3), dtype=torch.float64)
        return [q.item() for q in measure(w, faces)[:2]]

    def occt(z):
        shape = build(*z)
        return [shape.Volume(), shape.Area()]

    r, h = X
    analytic = math.pi*np.array([[-12*r*h, 35**2-15**2-6*r**2],
                                 [12*h-24*r, 2*(35-15)+12*r]])
    rows = []
    for step in STEPS:
        for j, delta in enumerate(np.eye(2)*step):
            samples = []
            for z in [X+delta, X-delta]:
                w, g, values = native(torch.tensor(z, dtype=torch.float64))
                samples.append(dict(parameters=z, vertices=len(w), triangles=len(g),
                                    identical_indices=torch.equal(f, g),
                                    fresh=[q.item() for q in values[:2]],
                                    frozen=frozen(z), occt=occt(z)))
            fd = {k: (np.array(samples[0][k])-samples[1][k])/(2*step)
                  for k in ("fresh", "frozen", "occt")}
            relative = {k: abs(jac[:, j]/val-1) for k, val in fd.items()}
            oracle = abs(fd["occt"]/analytic[:, j]-1)
            ok = (max(relative["frozen"]) < 1e-5 and max(relative["fresh"]) < 1e-5 and
                  max(relative["occt"]) < .002 and max(oracle) < 1e-7)
            rows.append(dict(step=step, column=NAMES[j], samples=samples, fd=fd,
                             relative=relative, occt_vs_analytic=oracle, ok=ok))
            print(NAMES[j], step, relative, flush=True)
    data = dict(environment=environment(), names=NAMES, x=X, segments=SEGMENTS,
                observables=["volume_mm3", "area_mm2"], vertices=len(v), triangles=len(f),
                bad_directed_edges=bad, min_area=obs[2].item(), max_area=obs[3].item(),
                measured=[q.item() for q in obs[:2]], reference=occt(X), analytic=analytic,
                autograd=jac, probes=rows,
                ok=not bad and obs[2].item() > 1e-10 and all(row["ok"] for row in rows))
    path.write_text(json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n")
    return int(not data["ok"])


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1])))
