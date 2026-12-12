"""Full positions, split normals and forward and reverse arc derivatives."""
from pathlib import Path
import sys
import json

import numpy as np
import torch

from crest import NAMES, CASES, make
from models import environment, serialize
from operations import attempt
from trim_fields import LIMIT, SEED, check_model


def test(kind, z, n=192):
    program = make(kind, z, True)
    case = dict(kind=kind, x=z)
    checks = check_model(case, n, "roundoff", program, NAMES)
    v, _, _, _, _, meta = program.forward_with_normals(
        torch.tensor(z, requires_grad=True, dtype=torch.float64),
        circle_segments=n, height_segments=2, mesh_dtype=torch.float64, retain_handle=True)
    handle = meta.handle
    def at(t):
        return np.frombuffer(handle.evaluate_frozen_f64_bytes(t.tolist()), "<f8").reshape(-1, 3)
    forward = []
    for h in (1e-4, 5e-5):
        for i, step in enumerate(h*np.eye(len(z))):
            fd = (at(z+step)-at(z-step))/(2*h)
            ad = np.frombuffer(handle.forward_velocities_bytes(i), "<f8").reshape(-1, 3)
            diff = np.linalg.norm(fd-ad, axis=1)
            j = diff.argmax()
            forward.append(dict(h=h, i=i, max=diff[j], count=sum(diff >= LIMIT),
                                at=v[j].detach().numpy(), fd=fd[j], ad=ad[j], ok=diff[j] < LIMIT))
    return dict(segments=n, field=checks, forward=forward, ok=checks["ok"] and all(r["ok"] for r in forward))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=NAMES, seed=SEED, limit=LIMIT, cases={})
    for kind in sys.argv[2:] or CASES:
        z = np.array(CASES[kind])
        row = attempt(lambda: test(kind, z))
        row["x"] = z
        print(kind, row["ok"], row.get("exception"), [v["count"] for v in row.get("forward", [])])
        data["cases"][kind] = row
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
