"""Check whether a base cap triangulation can survive a sweep-order switch.

This reuses just the cap indices on fresh f32 vertices. It is a diagnostic,
not a solver handle or an authorization to reuse a real capture.
"""

import argparse
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from probe_joined_phase import cases
from validate_joined_motion import run

TIES = (1.875, 28.125)
DEGREES = (.00001, .001, .1, 1., 3., 6., 12., 24., 48., 90., 180.)


def surface(q, n):
    m = q[n]
    xyz = np.array(m["xyz"], dtype=np.float32).astype(float).reshape(-1, 3)
    idx = np.array(m["indices"]).reshape(-1, 3)
    ids = np.array(m["faces"])
    walls = np.array(q["walls"])
    rails = np.vstack((walls[:, 96:0:-1, :3].reshape(-1, 3), walls[:, 97:193, :3].reshape(-1, 3)))
    distances, stations = cKDTree(xyz).query(rails)
    if distances.max() >= 2e-6 or len(set(stations)) != len(rails):
        raise ValueError("ambiguous station")
    return xyz, stations, [idx[ids == face] for face in q["caps"]]


def boundary(triangles):
    edges = Counter((u, v) for a, b, c in triangles for u, v in ((a, b), (b, c), (c, a)))
    reverse = Counter({(v, u): count for (u, v), count in edges.items()})
    return edges-reverse


def check(base, edited):
    old, first, caps = base
    xyz, current, other = edited
    fixed = np.ones(len(old), dtype=bool)
    fixed[first] = False
    material = (old.shape == xyz.shape and np.array_equal(first, current)
                and np.array_equal(old[fixed], xyz[fixed]))
    if not material:
        return dict(material=False, safe=False)
    minima, discrepancies = [], []
    same = True
    for a, b in zip(caps, other, strict=True):
        same &= np.array_equal(a, b)
        if boundary(a) != boundary(b):
            return dict(material=True, boundary=False, safe=False)
        # The phase study keeps stock axes fixed and drills along Z.
        sign = -1 if old[a[0, 0], 2] < 4 else 1

        def areas(indices):
            p, q, r = xyz[indices].transpose(1, 0, 2)
            if np.any(p[:, 2] != p[0, 2]) or np.any(q[:, 2] != p[:, 2]) or np.any(r[:, 2] != p[:, 2]):
                raise ValueError("unexpected non-planar cap")
            return sign*np.cross(q-p, r-p)[:, 2]/2

        actual, ref = areas(a), areas(b)
        if ref.min() <= 0:
            raise ValueError("inverted fresh reference")
        minima.append(float(actual.min()))
        discrepancies.append(float(abs(actual.sum()-ref.sum())))
    area = min(minima)
    error = max(discrepancies)
    return dict(material=True, boundary=True, same=bool(same), min_mm2=area, error_mm2=error,
                safe=area > 0 and error < 1e-8)


def probe(row, worker, previous):
    def get(x):
        request = {**row, "x": x, "path": "", "read_back": True}
        print(json.dumps(request), file=worker.stdin, flush=True)
        q = json.loads(worker.stdout.readline())
        return {n: surface(q, n) for n in ("24", "48")}

    base = get(row["x"])
    edits = []
    for p in previous[row["id"], row["reverse"]]["probes"]:
        for e in p["ends"]:
            if e["24"]["layout"] and e["48"]["layout"]:
                continue
            x = row["x"].copy()
            i = p["parameter"]
            x[i] += e["sign"]*p["h"]
            edits.append((dict(parameter=i, h=p["h"], sign=e["sign"]), x))
    for magnitude in DEGREES:
        for sign in (-1, 1):
            degrees = sign*magnitude
            angle = math.radians(row["angle"]+degrees)
            d = -.95 if row["reverse"] else .95
            u, v = d*math.cos(angle), d*math.sin(angle)
            x = row["x"].copy()
            x[5:7], x[10:12] = [6.-u, 5.-v], [6.+u, 5.+v]
            edits.append((dict(degrees=degrees), x))
    probes = []
    for q, x in edits:
        new = get(x)
        q.update({n: check(base[n], new[n]) for n in base})
        probes.append(q)
    row["probes"] = probes
    return all(p[n]["safe"] for p in probes if "parameter" in p for n in base)


def targets():
    yield from (q for q in cases() if q["angle"] in TIES)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("phase", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prev = {(r["id"], r["reverse"]): r for r in json.loads(args.phase.read_bytes())["rows"]}
    ok = run(args.binary, args.output, lambda r, p: probe(r, p, prev), targets)
    raise SystemExit(0 if ok else 1)
