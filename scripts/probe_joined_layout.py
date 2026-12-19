"""Locate every changed oriented triangle using fresh, posed vertex positions."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from validate_joined_motion import run


def triangles(m):
    indices = iter(m["indices"])
    return Counter((f, min((a, b, c), (b, c, a), (c, a, b))) for f, (a, b, c) in
                   zip(m["faces"], zip(indices, indices, indices, strict=True), strict=True))


def compare(a, b, caps):
    xyz, moved = (np.array(q["xyz"]).reshape(-1, 3) for q in (a, b))
    d, ids = cKDTree(xyz).query(moved, k=2)
    identity = len(xyz) == len(moved) and np.array_equal(ids[:, 0], np.arange(len(moved)))
    old, new = triangles(a), triangles(b)
    removed, added = old-new, new-old
    changed = sorted({f for f, _ in removed} | {f for f, _ in added})
    return dict(identity=identity, max_mm=float(d[:, 0].max()), second_mm=float(d[:, 1].min()),
                removed=removed.total(), added=added.total(), faces=changed,
                only_caps=bool(changed) and set(changed).issubset(caps))


def probe(row, worker, source):
    def sample(x):
        print(json.dumps({**row, "path": "", "read_back": True, "x": x}), file=worker.stdin, flush=True)
        return json.loads(worker.stdout.readline())

    key = row["seed"], row["id"], row["reverse"]
    changes = []
    base = None
    for q in source[key]["probes"]:
        for end in q["ends"]:
            failed = [n for n in ("24", "48") if not end[n]["layout"]]
            if not failed:
                continue
            if base is None:
                base = sample(row["x"])
            i = q["parameter"]
            x = row["x"].copy()
            x[i] += q["h"]*end["sign"]
            value = sample(x)
            result = dict(parameter=i, h=q["h"], sign=end["sign"], caps=base["caps"])
            for n in failed:
                result[n] = compare(base[n], value[n], base["caps"])
            changes.append(result)
    row["changes"] = changes
    return all(m["identity"] and m["only_caps"] and m["removed"] == m["added"]
               and m["max_mm"] < m["second_mm"]
               for c in changes for n in ("24", "48") if (m := c.get(n)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("fresh", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = {(r["seed"], r["id"], r["reverse"]): r for r in json.loads(args.fresh.read_bytes())["rows"]}
    if len(source) != 112:
        raise ValueError("need all signed edits")
    raise SystemExit(0 if run(args.binary, args.output, lambda r, p: probe(r, p, source)) else 1)
