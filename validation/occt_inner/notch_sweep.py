"""Exercise the wall and cap on two additional widths, heights and wall offsets."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from port_notch import PARAM, SCALE, LIMIT, SCRATCH, run, attempt, build, environment, serialize

TRIALS = [[23., 1.4, 3.8, 7.25], [13.2, 3.05, 1.75, 11.5]]


def audit(kind, x, path):
    row = run(kind, x, path)
    model = build(kind, x, True)
    checks = []
    for n in (128, 192):
        v, f, _ = model(torch.tensor(x), circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
        a, b, c = v[f.long()].unbind(1)
        area = torch.linalg.cross(b-a, c-a).norm(dim=1)/2
        near = (v[:, 0]-x[3]).abs() < 1e-8
        beyond = near & (v[:, 1].abs() > x[2]+1e-8)
        checks.append(dict(n=n, vertices=len(v), triangles=len(f), min_area=float(area.min()),
                           remote=int(beyond.sum()), flat=int((area < 1e-12).sum())))
    row["counts"] = checks
    row["ok"] &= all(c["flat"] == c["remote"] == 0 for c in checks)
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, scale=SCALE, limits=LIMIT,
                segments=192, cases={})
    for i, z in enumerate(TRIALS):
        for kind in ("solid", "hollow"):
            key = f"{kind}{i}"
            x = np.array(z)
            row = attempt(lambda: audit(kind, x, SCRATCH/f"{out.stem}_{key}.step"))
            row["x"] = x
            data["cases"][key] = row
            print(key, row["ok"], row.get("counts", []), row.get("exception", "")[:100], flush=True)
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
