"""Distinguish a different diagonal from a cyclic or row permutation."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import solidgrad._solidgrad

from validate_bore_web import active, part, cases, steps


def canonical(ids):
    """Preserve winding and multiplicity, ignore cyclic shifts and row order."""
    rows = np.frombuffer(ids, dtype=np.uint32).reshape(-1, 3)
    index = (rows.argmin(1)[:, None]+np.arange(3)) % 3
    rotated = np.take_along_axis(rows, index, axis=1)
    return rotated[np.lexsort(rotated.T[::-1])]


def inspect(r):
    x, shift, scope = r["x"], r["shift"], r["scope"]
    p = part(scope, x, shift)
    params = active(scope, x)
    n = r["segments"]
    base = p.capture(params, circle_segments=n)
    ids = base.triangles_u32_bytes()
    changes = []
    count = 0
    for i in range(len(params)):
        for h in steps(r["gap"]):
            for sign in (1, -1):
                y = params.copy()
                y[i] += sign*h
                fresh = p.capture(y, circle_segments=n)
                count += 1
                if base.same_mesh_layout(fresh):
                    continue
                other = fresh.triangles_u32_bytes()
                same = np.array_equal(canonical(ids), canonical(other))
                moved = int((np.frombuffer(ids, np.uint32).reshape(-1, 3) !=
                             np.frombuffer(other, np.uint32).reshape(-1, 3)).any(1).sum())
                changes.append(dict(parameter=i, h=h, sign=sign, same_oriented_faces=same, changed_rows=moved))
    return dict(**r, edits=count, changes=changes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for r in cases("motion", True):
        if r["id"] in (1, 3):
            row = inspect(r)
            data["rows"].append(row)
            print(r["id"], r["segments"], len(row["changes"]), flush=True)
    args.output.write_text(json.dumps(data, indent=2)+"\n")
