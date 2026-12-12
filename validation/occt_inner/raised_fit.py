"""Recover one- and two-shoulder parts using measurements of OCCT solids."""
from pathlib import Path
import json
import sys

import numpy as np
import torch

from models import SCRATCH, environment, serialize
from operations import attempt
from pocket_fit import solve_model
from raised import INPUT, program, reference, compare

# Independent shop dimensions. The first variables are clearances to
# keep posts inside the shelf and the short side above the base.
KEYS = ["x_margin", "y_margin", "stub", "inset", "drop", "pitch",
        "boss_radius", "wall", "rise", "gap_width", "gap_height"]
OBS = ["width", "depth", "height", "top_area", "top_perimeter", "abs_y_centroid",
       "shelf_and_floor_area", "shelf_level", "volume", "base_area", "ceiling_level"]
SCALE = [50., 30., 40., 100., 200., 10., 1200., 40., 60000., 1500., 20.]
BOUNDS = [[.25, 1., .02, 9., 26., 13., 3., .5, 2., 25., 11.],
          [7., 9., 6., 21., 43., 20., 5.8, 1.8, 6., 40., 24.]]
STARTS = [[2., 6., 3., 13., 31., 17., 4., 1.5, 4.5, 30., 16.],
          [4., 3., 1.5, 18., 38., 15., 4.8, .9, 3., 37., 21.]]
LIMIT = .05


def physical(t):
    dx, dy, stub, u, drop, p, a, wall, rise = t[:9]
    n = 2 if len(t) == 11 else 1
    w = n*u+(2*n-1)*p+2*(a+dx)
    d = dict(width=w, depth=p+2*(a+dy), height=drop+stub+rise,
             inset=u, drop=drop, pitch=p, boss_radius=a, bore_radius=a-wall, rise=rise)
    if n == 2:
        d.update(gap_width=t[9], gap_height=t[10])
    return d


def observe(s):
    bb = s.BoundingBox()
    layers = {}
    for face in s.Faces():
        box = face.BoundingBox()
        if box.zlen < 1e-6:
            layers.setdefault(round(face.Center().z, 8), []).append(face)
    levels = sorted(layers)
    assert len(levels) in (3, 4)
    top = layers[levels[-1]]
    area = lambda fs: sum(f.Area() for f in fs)
    y = sum(f.Area()*abs(f.Center().y) for f in top)/area(top)
    value = [bb.xlen, bb.ylen, bb.zlen, area(top), sum(e.Length() for f in top for e in f.Edges()),
             y, area(layers[levels[-2]]), levels[-2], s.Volume()]
    if len(levels) == 4:
        value.extend([area(layers[levels[0]]), levels[1]])
    return np.array(value)


def measure(model, t, n):
    v, faces, _ = model(torch.stack(list(physical(t).values())), circle_segments=n,
                        height_segments=2, mesh_dtype=torch.float64)
    f = faces.long()
    a, b, c = v[f].unbind(1)
    cross = torch.linalg.cross(b-a, c-a)
    area = cross.norm(dim=1)/2
    volume = (a*cross).sum()/6
    z = v[f, 2]
    flat = z.amax(1)-z.amin(1) < 1e-8
    levels = torch.unique(z[flat, 0].detach().round(decimals=7))
    assert len(levels) == (4 if len(t) == 11 else 3)
    layer = lambda i: flat & ((z[:, 0]-levels[i]).abs()<1e-6)
    top, shelf = layer(-1), layer(-2)
    edges = f[top][:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2).sort(dim=1).values
    edge, counts = torch.unique(edges, dim=0, return_counts=True)
    assert counts.max() == 2
    i, j = edge[counts==1].T
    length = (v[i]-v[j]).norm(dim=1).sum()
    center = (v[f[top], 1].mean(1).abs()*area[top]).sum()/area[top].sum()
    value = [*(v.amax(0)-v.amin(0)), area[top].sum(), length, center,
             area[shelf].sum(), z[shelf].mean(), volume]
    if len(t) == 11:
        value.extend([area[layer(0)].sum(), z[layer(1)].mean()])
    return torch.stack(value)


def fit(start, target, segments, method, path, measurement=measure):
    model = program(physical(start)) if method == "dcad" else None
    read = lambda t: observe(reference(physical(t)))
    row = solve_model(model, start, target, read, [b[:len(start)] for b in BOUNDS], segments,
                      measurement=measurement, scale=np.array(SCALE[:len(start)]))
    d = physical(row["prediction"])
    row.update(dimensions=d, residual_observed=read(row["prediction"])-target)
    if model:
        for kind, delta in (("fit", 0.), ("edit", 2.)):
            changed = d | dict(height=d["height"]+delta)
            model.export_step(list(changed.values()), path)
            row[kind] = compare(path, reference(changed))
            row["ok"] &= row[kind]["ok"]
    return row


if __name__ == "__main__":
    out, segments, method = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    assert method in ("occt", "dcad")
    data = dict(environment=environment(), method=method, segments=segments, keys=KEYS,
                observables=OBS, scale=SCALE, bounds=BOUNDS, limit_mm=LIMIT, cases=[])
    for key in sys.argv[4:] or ["H01_fit", "I01_fit"]:
        secret = INPUT[key]["dimensions_mm"]
        target = observe(reference(secret))
        for seed in STARTS:
            start = seed[:len(target)]
            row = attempt(lambda: fit(start, target, segments, method, SCRATCH/f"{out.stem}.step"))
            if "dimensions" in row:
                errors = {k: abs(v-secret[k]) for k,v in row["dimensions"].items()}
                row.update(error_mm=errors)
                row["ok"] &= max(errors.values()) < LIMIT
            row.update(key=key, start=start, target=target, withheld=secret)
            data["cases"].append(row)
            print(key, method, row["ok"], row.get("nfev"), row.get("error_mm",row.get("exception","")[:320]))
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))
