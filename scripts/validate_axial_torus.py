"""Analytical and STEP checks for intersection of a ring torus and an axial half-space."""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import random
import resource
import statistics
import subprocess
import tempfile
import time

import cadquery as cq
import numpy as np
import torch

import solidgrad
import solidgrad._solidgrad


def cases(held_out):
    if held_out:
        rng = random.Random(681934)
        for _ in range(24):
            r = rng.uniform(0.5, 8)
            yield r*rng.uniform(1.3, 6), r, r*rng.uniform(-0.85, 0.85), rng.uniform(-70, 70), rng.uniform(-70, 70)
    else:
        for s in (0.25, 1, 10):
            for h in (-1, 0, 1):
                yield 5*s, 2*s, h*s, 0, 0
        yield 5, 2, 0.4, 35, -25


def model(x, reverse):
    m = solidgrad.Model()
    R, r, h, ax, ay = [m.param(name, v) for name, v in zip(["major", "tube", "offset", "ax", "ay"], x)]
    size = 6*(x[0]+x[1])

    def pose(solid):
        return solid.rotate(ax, 0, 0).rotate(0, ay, 0)

    torus = pose(m.torus(R, r))
    box = pose(m.cube(size, size, size).translate(-size/2, -size/2, h-size))
    a, b = (box, torus) if reverse else (torus, box)
    return m.compile(a.intersection(b))


def reference(x):
    R, r, h, ax, ay = x
    a, b = math.radians(ax), math.radians(ay)
    n = np.array([math.cos(a)*math.sin(b), -math.sin(a), math.cos(a)*math.cos(b)])
    d = math.sqrt((r-h)*(r+h))
    area = r*r*math.acos(-h/r) + h*d
    return 2*math.pi*R*area, n*(-2*d**3/(3*area)), [R-d, R+d]


def check(x, reverse, folder):
    return check_program(model(x, reverse), x, reverse, folder, reference(x))


def check_program(p, x, reverse, folder, analytic):
    theta = p.initial_theta(requires_grad=False)
    expected, center, radii = analytic
    row = dict(x=x, reverse=reverse, expected_mm3=expected, ok=False)
    times = []
    for _ in range(6):
        start = time.perf_counter()
        try:
            v, f, _ = p.forward(theta, circle_segments=64, mesh_dtype=torch.float64)
        except solidgrad.CadBuildError as exc:
            row["error"] = str(exc)[:180]
        times.append(1000*(time.perf_counter()-start))
    row["forward_ms"] = statistics.median(times[1:])
    if "error" in row:
        return row
    try:
        a, b, c = v[f.long()].unbind(1)
        volume = float((a*torch.cross(b, c, dim=1)).sum()/6)
        edges = Counter((i, j) for tri in f.tolist() for i, j in zip(tri, tri[1:] + tri[:1]))
        paired = bool(edges) and all(i != j and count == edges[j, i] == 1 for (i, j), count in edges.items())
        mesh = v.numpy()
        graph = [[] for _ in mesh]
        for i, j in edges:
            graph[i].append(j)
        seen, stack = set(), [0] if len(mesh) else []
        while stack:
            i = stack.pop()
            if i not in seen:
                seen.add(i)
                stack.extend(graph[i])
        row.update(vertices=len(v), triangles=len(f), paired=paired, connected=len(seen) == len(mesh),
                   mesh_rel=abs(volume/expected - 1))
        path = p.export_step(theta, folder / "cut.step")
        shape = cq.importers.importStep(str(path)).val()
        rings = sorted(e.radius() for e in shape.Edges() if e.geomType() == "CIRCLE" and e.IsClosed())
        row.update(valid=shape.isValid(), solids=len(shape.Solids()), radii=rings,
                   volume_rel=abs(shape.Volume(1e-9)/expected - 1),
                   center_mm=float(np.linalg.norm(np.array(shape.Center().toTuple()) - center)))
        row["ok"] = bool(row["valid"] and row["solids"] == 1 and paired and row["connected"]
                         and row["mesh_rel"] < 0.01 and row["volume_rel"] < 1e-6
                         and row["center_mm"] < 1e-5*x[1]/2 and len(rings) == 2
                         and np.allclose(rings, radii, rtol=1e-6, atol=0))
    except Exception as exc:
        row["error"] = repr(exc)[:200]
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--held-out", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  held_out=args.held_out, rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for x in cases(args.held_out):
            for reverse in (False, True):
                row = check(x, reverse, Path(tmp))
                rows.append(row)
                report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))
