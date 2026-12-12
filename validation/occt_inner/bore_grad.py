"""Independent inward-offset integrals and mesh, frozen and OCCT stencils."""
import json
from math import pi
from pathlib import Path
import sys

import numpy as np
import torch

from bores import CASES, KEYS, X, holes, program, reference
from models import environment, moments, serialize
from operations import attempt

# Normalize finite differences by a physical scale for each output to
# accommodate zero partials, e.g. volume w.r.t. bore translation.
SCALE = np.array([100., 10., .1, .1, .1])
LIMIT = dict(frozen=1e-6, fresh=1e-6, occt=.002, formula=.002, occt_fd=1e-7)


def analytic(kind, z):
    h, r, b, x, y = z.unbind()
    w = 20-r
    if kind == "disk":
        A, L = pi*w*w, 2*pi*w
    elif kind == "half":
        t = torch.acos(r/w)
        d = torch.sqrt(w*w-r*r)
        A, L = w*w*t-r*d, 2*(w*t+d)
    else:
        c = 6-r if kind == "rounded" else 0.
        A = (48-2*r)*(32-2*r) - (4-pi)*c*c
        L = 2*(80-4*r) - (8-2*pi)*c
    H = h-2*r
    V = (A + L*r + pi*r*r)*H + 2*A*r + pi*L*r*r/2 + 4*pi*r**3/3
    S = (L + 2*pi*r)*H + 2*A + pi*L*r + 4*pi*r*r
    mx = my = 0.
    for cx, cy, a in holes(kind, b, x, y):
        # Subtract a cylinder with a quarter-circle flare at either end.
        R = a+r
        removed = pi*a*a*H + 2*pi*R*R*r - pi*pi*R*r*r + 4*pi*r**3/3
        V = V-removed
        S = S-2*pi*R*R + 2*pi*a*H + 2*pi*pi*R*r - 4*pi*r*r
        mx = mx-cx*removed
        my = my-cy*removed
    # The half disk is asymmetric. Compare its centroid only against OCCT.
    return torch.stack([V, S] if kind == "half" else [V, S, mx/V, my/V, h/2])


def metrics(v, f):
    m = moments(v, f)
    a, b, c = v[f.long()].unbind(1)
    area = torch.linalg.cross(b-a, c-a).norm(dim=1).sum()/2
    return torch.cat([m[:1], area[None], m[1:4]])


def check(kind, z, n):
    return check_model(program(kind, z), z, n, lambda t: reference(kind, t), lambda t: analytic(kind, t))


def check_model(p, z, n, make_ref, formula_at, steps=(1e-4, 5e-5), *, observe=None):
    def native(t):
        return p(t, circle_segments=n, height_segments=2, mesh_dtype=torch.float64,
                 retain_handle=True)
    def occt(t):
        if observe is not None:
            return observe(t)
        ref = make_ref(t)
        return np.array([ref.Volume(), ref.Area(), *ref.Center().toTuple()])
    x = torch.tensor(z, requires_grad=True)
    v, f, meta = native(x)
    def jac(y):
        return np.stack([torch.autograd.grad(q, x, retain_graph=True)[0].numpy() for q in y])
    m, formula = metrics(v, f), formula_at(x)
    g, expected = jac(m), jac(formula)
    size = len(expected)
    val = occt(z)
    def relative(a, b):
        return abs(a-b)/np.maximum(abs(b), SCALE[:len(b)])
    value_err = relative(val[:size], formula.detach().numpy())
    out = dict(vertices=len(v), mesh=m.detach().numpy(), occt=val, analytic=formula.detach().numpy(),
               jac=g, expected=expected, occt_value_error=value_err, probes=[])
    def sample(t):
        vf, ff, _ = native(torch.tensor(t))
        buf = meta.handle.evaluate_frozen_f64_bytes(t.tolist())
        frozen = torch.tensor(np.frombuffer(buf, dtype=np.float64).reshape(-1, 3))
        return dict(x=t, same_faces=torch.equal(f, ff), fresh=metrics(vf, ff).numpy(),
                    frozen=metrics(frozen, f).numpy(), occt=occt(t))
    for h in steps:
        for i, e in enumerate(h*np.eye(len(z))):
            lo, hi = sample(z-e), sample(z+e)
            fd = {k: (hi[k]-lo[k])/(2*h) for k in ("fresh", "frozen", "occt")}
            rel = {k: relative(g[:, i], q) for k, q in fd.items()}
            rel["formula"] = relative(g[:size, i], expected[:, i])
            rel["occt_fd"] = relative(fd["occt"][:size], expected[:, i])
            out["probes"].append(dict(i=i, h=h, minus=lo, plus=hi, fd=fd, relative=rel,
                                      ok=all(max(q)<LIMIT[k] for k, q in rel.items())))
    out["ok"] = max(value_err)<1e-10 and all(q["ok"] for q in out["probes"])
    return out


if __name__ == "__main__":
    path = Path(sys.argv[1])
    n = int(sys.argv[2])
    data = dict(environment=environment(), parameters=KEYS, segments=n, limits=LIMIT, scale=SCALE,
                metrics=["volume", "area", "cx", "cy", "cz"], cases=[])
    for kind in (sys.argv[3:] or CASES):
        row = attempt(lambda: check(kind, X, n))
        row.update(kind=kind, x=X)
        print(kind, row["ok"], row.get("exception", ""),
              {k: max(max(q["relative"][k]) for q in row["probes"]) for k in LIMIT}
              if "probes" in row else "", flush=True)
        data["cases"].append(row)
        path.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))
