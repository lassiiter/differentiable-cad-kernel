"""Separate polygon approximation from integration error in hollow boss arrays."""
from collections import Counter
import json
import math
from pathlib import Path
import sys

import numpy as np
import torch
from scipy.spatial import cKDTree

from models import environment, exact, moments, serialize
from operations import attempt, LIMITS, physical
from raised import INPUT, parameters, program, reference

COUNTS = (96, 128, 192, 256, 384, 512)


def discrete(seed, p, n):
    """Use observed integer counts only, verifying all ring coordinates."""
    w, depth, h, u, drop, pitch, a, b, rise = parameters(seed)
    r, x, z = (u*u+drop*drop)/(2*u), w/2, h-drop
    bridge = "gap_width" in seed
    nx = 4 if bridge else 2
    side = p[(abs(p[:, 1]-depth/2)<1e-8) & (p[:, 0] <= -x+u+1e-8) & (p[:, 2] >= z-1e-8)]
    count = len(side)-1
    theta = math.asin(drop/r)
    assert count >= math.ceil(n*theta/math.tau-1e-9)
    t = np.linspace(0, theta, count+1)
    rail = np.column_stack((r-x-r*np.cos(t), z+r*np.sin(t)))
    tree = cKDTree(p)
    max_dist = 0.
    for sign in ((1, -1) if bridge else (1,)):
        for y in (-depth/2, depth/2):
            dist, ids = tree.query(np.column_stack((sign*rail[:, 0], np.full(count+1, y), rail[:, 1])))
            assert len(set(ids)) == count+1
            max_dist = max(max_dist, dist.max())
    # Green integrals in XZ for the load-bearing section.
    pts = [(-x, 0)]
    if bridge:
        g, l = seed["gap_width"]/2, seed["gap_height"]
        pts.extend([(-g, 0), (-g, l), (g, l), (g, 0)])
    pts.append((x, 0))
    pts.extend(rail*[-1, 1] if bridge else [(x, h)])
    pts.extend(rail[::-1])
    q = np.array(pts)
    s = np.roll(q, -1, axis=0)
    cross = q[:, 0]*s[:, 1]-q[:, 1]*s[:, 0]
    area = cross.sum()/2
    surface = 2*area+depth*np.linalg.norm(s-q, axis=1).sum()
    mx, mz = cross@(q+s)/6
    xx, zz = cross@(q*q+q*s+s*s)/12
    xz = cross@(2*q[:, 0]*q[:, 1]+2*s[:, 0]*s[:, 1]+q[:, 0]*s[:, 1]+s[:, 0]*q[:, 1])/24
    vol = area*depth
    first = depth*np.array([mx, 0., mz])
    raw = depth*np.array([[xx, 0., xz], [0., area*depth**2/12, 0.], [xz, 0., zz]])
    # The centroid and transverse covariance of a regular polygon do
    # not depend on its angular origin. Check spacing at both elevations.
    counts = {}
    for i in range(nx):
        for j in (-1, 1):
            cx = (i-(nx-1)/2)*pitch + (0 if bridge else u/2)
            cy = j*pitch/2
            rel = p[:, :2]-[cx, cy]
            rho = np.linalg.norm(rel, axis=1)
            for name, radius, sign in (("boss", a, 1), ("bore", b, -1)):
                for height in (h, h+rise):
                    ring = rel[(abs(p[:, 2]-height)<1e-8) & (abs(rho-radius)<1e-8)]
                    k = len(ring)
                    assert k >= n and k == counts.setdefault(name, k), (k, n, counts)
                    phi = np.sort(np.arctan2(ring[:, 1], ring[:, 0]))
                    err = max(abs(np.diff(np.r_[phi, phi[0]+math.tau])-math.tau/k))
                    max_dist = max(max_dist, err*radius)
                alpha = math.tau/k
                mass = sign*rise*k*radius**2*math.sin(alpha)/2
                surface += rise*2*k*radius*math.sin(alpha/2)
                c = np.array([cx, cy, h+rise/2])
                var = radius**2*(2+math.cos(alpha))/12
                vol += mass
                first += mass*c
                raw += mass*(np.outer(c, c)+np.diag([var, var, rise**2/12]))
    center = first/vol
    cov = raw/vol-np.outer(center, center)
    return dict(target=np.r_[vol, center, cov[np.triu_indices(3)]], surface=surface,
                counts=dict(shoulder=count, **counts), spacing_error_mm=max_dist)


def probe(seed, model, target, n):
    x = torch.tensor(list(seed.values()), dtype=torch.float64)
    v, f, _ = model(x, circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    areas = torch.linalg.cross(b-a, c-a).norm(dim=1).numpy()/2
    edges = Counter((i, j) for tri in f.tolist() for i, j in zip(tri, tri[1:]+tri[:1]))
    bad = sum(k != 1 or edges[j, i] != 1 for (i, j), k in edges.items())
    y = moments(v, f).numpy()
    occt = physical(y, areas.sum(), *target, "mesh")
    poly = discrete(seed, v.numpy(), n)
    delta = y-poly["target"]
    da = areas.sum()-poly["surface"]
    ok = (not bad and areas.min() > 1e-12 and max(abs(delta)) < 1e-7 and abs(da) < 1e-7
          and poly["spacing_error_mm"] < 1e-8)
    return dict(ok=ok, vertices=len(v), triangles=len(f), bad_directed_edges=bad, min_area=areas.min(),
                occt=occt, polygon=poly, error=delta, area_error=da)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), limits=LIMITS, cases={})
    for key in sys.argv[2:] or INPUT:
        seed = INPUT[key]["dimensions_mm"]
        m, ref = program(seed), reference(seed)
        target = exact(ref), ref.Area()
        rows = []
        for n in COUNTS:
            row = attempt(lambda: probe(seed, m, target, n))
            row.update(segments=n)
            rows.append(row)
            print(key, n, row["ok"], row.get("exception", "")[:140],
                  row.get("occt", {}).get("error", {}).get("covariance_mm2"))
        data["cases"][key] = dict(rows=rows, reference=target,
                                  ok=all(r["ok"] for r in rows) and rows[-1]["occt"]["ok"])
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"].values())))
