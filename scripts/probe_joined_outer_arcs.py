"""Measure rigid correspondence and chord error on the rounded vertical edge at XY zero."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np

from validate_drilled_rounds import matrix


POSES = [(0., 0.), (23., -47.), (126., -31.), (-78., 156.)]


def inputs():
    for scope in ("one", "vertical"):
        for r in (.625, 1.25, 1.375):
            for a, b in POSES:
                x = [12., 10., 8., r, 1., 5., 5., a, b, 1., 6.9, 5.]
                yield dict(scope=scope, x=x, shift=[2.75, -1.125, 3.25])


def inspect(row, mesh, n, original):
    x = row["x"]
    r = x[3]
    xyz = np.array(mesh["xyz"], dtype=np.float32).astype(float).reshape(-1, 3)
    p = (xyz-row["shift"]) @ matrix([*x[:4], *x[7:9]])
    count = max(int(n), math.ceil(math.pi/math.acos(1-.001/r)))
    steps = math.ceil(count/4)
    u = np.linspace(0., math.pi/2., steps+1)
    ref = r*(1-np.column_stack([np.cos(u), np.sin(u)]))
    caps = []
    for z in (0., x[2]):
        xy = p[(abs(p[:, 2]-z) < 2e-6) & (p[:, :2] < r+2e-6).all(1), :2]
        angles = np.arctan2(r-xy[:, 1], r-xy[:, 0])
        order = np.argsort(angles)
        gap = float(np.diff(angles[order]).max())
        actual = xy[order]
        err = np.linalg.norm(actual-ref, axis=1) if len(ref) == len(actual) else None
        caps.append(dict(segments=len(actual)-1, expected=steps, sag_mm=r*(1-math.cos(gap/2)),
                         error_mm=None if err is None else float(err.max())))
    return dict(caps=caps, layout=mesh["indices"] == original["indices"] and mesh["faces"] == original["faces"],
                open=mesh["open"], overused=mesh["overused"])


def run(path, output):
    rows = []
    with subprocess.Popen([path.resolve()], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as p:
        for i, row in enumerate(inputs()):
            print(json.dumps(dict(**row, path="", read_back=True)), file=p.stdin, flush=True)
            q = json.loads(p.stdout.readline())
            if i % len(POSES) == 0:
                original = q
            for n in ("24", "48"):
                row[n] = inspect(row, q[n], n, original[n])
            rows.append(row)
        p.stdin.close()
        if p.wait():
            raise RuntimeError("worker failed")
    data = dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(), rows=rows)
    output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
    for n in ("24", "48"):
        arcs = [q for r in rows for q in r[n]["caps"]]
        print(n, "matches", sum(q["error_mm"] is not None and q["error_mm"] < 2e-6 for q in arcs),
              "of", len(arcs), "worst sag", max(q["sag_mm"] for q in arcs),
              "layouts", sum(r[n]["layout"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.binary, args.output)
