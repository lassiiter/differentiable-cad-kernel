"""Match the proposed cap triangles against actual welded mesh indices."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from validate_joined_caps import confirmation, programs, run


def partition(q, n):
    mesh = q[n]
    walls = np.array(q["walls"])
    lo = walls[:, 96:0:-1, :3].reshape(192, 3)
    hi = walls[:, 97:193, :3].reshape(192, 3)
    xyz = np.array(mesh["xyz"]).reshape(-1, 3)
    dist, idx = cKDTree(xyz).query(np.vstack([lo, hi]))
    if dist.max() > 2e-6 or len(set(idx)) != 384:
        raise ValueError("could not match all posed stations to distinct vertices")
    indices = np.array(mesh["indices"]).reshape(-1, 3)
    caps = indices[np.isin(mesh["faces"], q["caps"])]
    faces = set(map(tuple, np.sort(caps, axis=1)))
    counts = []
    for side, ring in enumerate(idx.reshape(2, 192)):
        # Look down the normal of this particular cap.
        if side == 0:
            ring = ring[(-np.arange(192)) % 192]
        for j in (0, 96):
            def has(i, k, l):
                return tuple(sorted((ring[i % 192], ring[k % 192], ring[l % 192]))) in faces

            count = int(has(j, j+1, j-1))
            for i in range(1, 24):
                if not (has(j-i, j-i-1, j+i) and has(j+i, j-i-1, j+i+1)):
                    break
                count += 1
            counts.append(count)
    return dict(depth=counts, max_mm=float(dist.max()))


def inspect(row, worker):
    print(json.dumps(dict(**row, path="", read_back=True)), file=worker.stdin, flush=True)
    q = json.loads(worker.stdout.readline())
    row["base"] = {n: partition(q, n) for n in ("24", "48")}
    return all(min(m["depth"]) >= 18 for m in row["base"].values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    source = confirmation if args.confirm else programs
    raise SystemExit(0 if run(args.binary, args.output, inspect, source) else 1)
