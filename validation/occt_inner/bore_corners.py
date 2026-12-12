"""Track the unit directions of a rectangular plate's eight spherical corners."""
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
import torch

from bores import X, program
from models import environment, serialize


def check(n):
    p = program("plate", X)
    t = torch.tensor(X, requires_grad=True)
    def native(z):
        return p(z, circle_segments=n, height_segments=2, mesh_dtype=torch.float64,
                 retain_handle=True)
    v, f, meta = native(t)
    def corners(x, xyz):
        h, r = x[:2]
        for signs in product([-1, 1], repeat=3):
            s = np.array(signs)
            center = s*([24., 16., h/2]-r)+[0., 0., h/2]
            ray = (xyz-center)/r
            idx = np.flatnonzero(np.all(ray*s >= -1e-9, axis=1)
                                 & (abs(np.linalg.norm(ray, axis=1)-1)<1e-8))
            yield idx, ray[idx], s
    raw = v.detach().numpy()
    base = list(corners(X, raw))
    rng = np.random.default_rng(195)
    w = np.zeros_like(raw)
    expected = 0.
    for idx, rays, s in base:
        w[idx] = rng.normal(size=rays.shape)/np.sqrt(len(w))
        expected += ((rays-s)*w[idx]).sum()
    ad = torch.autograd.grad((v*torch.tensor(w)).sum(), t)[0][1].item()
    def sample(delta):
        z = X.copy()
        z[1] += delta
        vv, ff, _ = native(torch.tensor(z))
        buf = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        frozen = np.frombuffer(buf, dtype=np.float64).reshape(-1, 3)
        checks = []
        fresh = 0.
        for (idx, rays, s), (ids, moved, _) in zip(base, corners(z, vv.numpy())):
            dist, order = cKDTree(moved).query(rays)
            checks.append(dict(sign=s, base=len(idx), moved=len(ids), unique=len(np.unique(order)),
                               max_direction_error=dist.max()))
            fresh += (vv.numpy()[ids[order]]*w[idx]).sum()
        return dict(delta=delta, fresh=fresh, frozen=(frozen*w).sum(), checks=checks,
                    same_faces=torch.equal(f, ff), ok=all(
                        d["base"] == d["moved"] == d["unique"] and d["max_direction_error"]<1e-9
                        for d in checks))
    row = dict(segments=n, ad=ad, expected=expected, probes=[])
    for h in [1e-4, 5e-5]:
        lo, hi = sample(-h), sample(h)
        fd = {k: (hi[k]-lo[k])/(2*h) for k in ["fresh", "frozen"]}
        row["probes"].append(dict(h=h, lo=lo, hi=hi, fd=fd, ok=lo["ok"] and hi["ok"]
                                  and max(abs(ad-q) for q in fd.values()) < 1e-7))
    row["ok"] = abs(ad-expected)<1e-7 and all(d["ok"] for d in row["probes"])
    return row


if __name__ == "__main__":
    data = dict(environment=environment(), x=X, seed=195, cases=[])
    for n in [32, 128]:
        r = check(n)
        print(n, r["ok"], r["ad"], r["expected"], r["probes"][0]["fd"], flush=True)
        data["cases"].append(r)
        Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
