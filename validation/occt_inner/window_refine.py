"""Re-fit from the two native estimates at higher tessellation densities."""
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np
import torch

from models import SCRATCH, environment, exact, moments, serialize
from operations import attempt, physical
from port_fit import compare
from window_fit import program, ref, solve_model, observe, BOUNDS, EDIT


def audit(p, x, n):
    s = ref(x)
    v, f, _ = p(torch.tensor(x), circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    areas = torch.linalg.cross(b-a, c-a).norm(dim=1).numpy()/2
    counts = Counter((i, j) for tri in f.tolist() for i, j in zip(tri, tri[1:]+tri[:1]))
    bad = sum(q != 1 or counts[j, i] != 1 for (i, j), q in counts.items())
    row = physical(moments(v, f).numpy(), areas.sum(), exact(s), s.Area(), "mesh")
    row.update(vertices=len(v), triangles=len(f), min_area=areas.min(), bad_directed_edges=bad)
    row["ok"] &= bad == 0 and areas.min() > 1e-12
    return row


def refine(start, observed, path, n):
    m = program(start)
    row = solve_model(m, start, observed, observe, BOUNDS, n)
    for key, x in [("fit", row["prediction"]), ("edit", row["prediction"]+EDIT)]:
        row[key] = compare(m, x, path, ref)
        row[key]["refined_mesh"] = audit(m, x, n)
        row["ok"] &= row[key]["ok"] and row[key]["refined_mesh"]["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    old = json.loads((out.parent/"window_fit98.json").read_text())
    obs = np.array(old["target"])
    assert old["environment"]["sha256"] == environment()["sha256"]
    starts = [np.array(r["prediction"]) for r in old["cases"] if r["method"] == "dcad"]
    cases = []
    for n in [384, 768, 1536]:
        for i, start in enumerate(starts):
            r = attempt(lambda: refine(start, obs, SCRATCH/f"{out.stem}.step", n))
            r.update(start=start, index=i, segments=n)
            if "prediction" in r:
                starts[i] = r["prediction"]
                r["error"] = abs(r["prediction"] - old["withheld"])
            print(n, i, r["ok"], r.get("nfev"), r.get("error", r.get("exception")), flush=True)
            cases.append(r)
            data = dict(environment=environment(), cases=cases, source="window_fit98.json")
            out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in cases)))
