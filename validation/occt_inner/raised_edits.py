"""Check frozen radius edits against regular-polygon ring area and volume."""
from pathlib import Path
import json
from math import pi, sin
import sys

import numpy as np
import torch

from models import environment, serialize
from operations import attempt
from raised import INPUT, program
from raised_density import COUNTS, discrete


def measures(points, faces):
    a, b, c = points[faces].transpose(1, 0, 2)
    cross = np.cross(b-a, c-a)
    return cross, np.linalg.norm(cross, axis=1).sum()/2, np.einsum("ij,ij->", a, cross)/6


def check(seed, m, count):
    x = torch.tensor(list(seed.values()), dtype=torch.float64)
    v, f, cap = m(x, circle_segments=count, height_segments=2, mesh_dtype=torch.float64,
                  retain_handle=True)
    p, faces = v.numpy(), f.numpy()
    poly = discrete(seed, p, count)
    orig, area, vol = measures(p, faces)
    orig32 = measures(p.astype(np.float32).astype(float), faces)[0]
    moves = []
    rings = 8 if "gap_width" in seed else 4
    for name, sign in (("boss", 1), ("bore", -1)):
        k = poly["counts"][name]
        for step in (-.0009, .0009):
            d = seed.copy()
            radius = d[name+"_radius"]
            d[name+"_radius"] += step
            raw = cap.handle.evaluate_frozen_f64_bytes(list(d.values()))
            w = np.frombuffer(raw, np.float64).reshape(-1, 3)
            new, surface, volume = measures(w, faces)
            new32 = measures(w.astype(np.float32).astype(float), faces)[0]
            # Horizontal caps cancel exactly. Perimeter changes on the
            # selected cylindrical walls, volume changes have opposite signs.
            scale = rings*seed["rise"]*k
            da = surface-area-scale*2*step*sin(pi/k)
            dv = volume-vol-sign*scale*(2*radius+step)*step*sin(2*pi/k)/2
            flipped = np.flatnonzero((orig*new).sum(1) <= 0)
            rounded = np.flatnonzero((orig32*new32).sum(1) <= 0)
            moves.append(dict(parameter=name, step=step, flipped=flipped.tolist(),
                              flipped_f32=rounded.tolist(), area_error_mm2=da, volume_error_mm3=dv,
                              ok=not len(flipped) and not len(rounded) and abs(da)<1e-8 and abs(dv)<1e-7))
    return dict(moves=moves, triangles=len(faces), ok=all(r["ok"] for r in moves))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), cases={})
    for key in sys.argv[2:] or INPUT:
        seed = INPUT[key]["dimensions_mm"]
        model = program(seed)
        rows = []
        for n in COUNTS:
            r = attempt(lambda: check(seed, model, n))
            rows.append(dict(segments=n, **r))
            if not r["ok"]:
                print(key, n, str(r)[:220])
        data["cases"][key] = dict(rows=rows, ok=all(r["ok"] for r in rows))
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
        print(key, data["cases"][key]["ok"])
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
