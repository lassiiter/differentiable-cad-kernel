"""Isolate f32 output rounding from ordinary difference and conditioning errors."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from validate_drilled_rounds import matrix
from validate_joined_caps import programs, confirmation, run
from validate_joined_motion import K, PARAMS, errors, sample, steps


def cases():
    yield from programs()
    yield from confirmation()


def projected(x, rot, shift, fields):
    """Round positions and recover inward radial normals on the two cylinders."""
    xyz = fields[:, :3].astype(np.float32).astype(float)
    local = (xyz-shift) @ rot
    centers = np.repeat([x[5:7], x[10:12]], K, axis=0)
    radial = np.tile(centers, (2, 1))-local[:, :2]
    normal = radial/np.linalg.norm(radial, axis=1)[:, None]
    return np.column_stack((xyz, normal @ rot[:, :2].T))


def probe(row, worker):
    print(json.dumps(dict(**row, read_back=True, path="")), file=worker.stdin, flush=True)
    data = json.loads(worker.stdout.readline())
    walls = np.array(data["walls"])
    lo = walls[:, K-1::-1, :].reshape(-1, 6)
    hi = walls[:, K:, :].reshape(-1, 6)
    base = np.vstack([lo, hi])
    x = np.array(row["x"])
    rot = matrix([*x[:4], *x[7:9]])
    shift = row["shift"]
    rounded = projected(x, rot, shift, base)
    for n in ("24", "48"):
        xyz = np.array(data[n]["xyz"], dtype=np.float32).reshape(-1, 3)
        points = set(map(tuple, xyz))
        if any(tuple(p) not in points for p in rounded[:, :3]):
            raise ValueError("station absent from f32 output")
    row["base_error"] = errors(rounded, base)

    def residual(y):
        lower = sample(y.astype(np.longdouble))
        upper = lower.copy()
        upper[:, 2] = y[2]
        field = np.vstack([lower, upper]).astype(float)
        field[:, :3] = field[:, :3] @ rot.T+shift
        field[:, 3:] = field[:, 3:] @ rot.T
        return projected(y, rot, shift, field)-field

    row["probes"] = []
    for i, h in product(PARAMS, steps(abs(row["gap"]))):
        delta = h*np.eye(12)[i]
        slope = (residual(x+delta)-residual(x-delta))/(2*h)
        row["probes"].append(dict(parameter=i, h=h, rounding=errors(slope, np.zeros_like(slope))))
    return all(max(q["rounding"]) < 1e-6 for q in row["probes"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output, probe, cases) else 1)
