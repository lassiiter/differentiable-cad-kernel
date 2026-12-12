"""Probe the sampling transition when a trimmed circular wall reaches pi."""
import json
from pathlib import Path
import sys

import numpy as np
import torch
from scipy.spatial import cKDTree

from mixed import metrics, program, reference
from mixed_fields import grid
from mixed_integrals import parallel_body
from models import environment, serialize
from operations import attempt


def transition(kind):
    x = np.array([15., 2.5, 12., -2.5])
    p = program(kind, x)
    def native(z):
        return p(torch.tensor(z, requires_grad=True), circle_segments=32, height_segments=2,
                 mesh_dtype=torch.float64, retain_handle=True)
    v, f, info = native(x)
    def points(z, counts=None):
        h, r, a, c = z
        return grid([h, r, a, 0.], c, counts=counts)[0]
    def assignment(z, positions):
        pos = points(z)
        dist, ids = cKDTree(pos).query(positions.detach().numpy())
        assert len(pos) == len(positions) == len(np.unique(ids))
        return ids, dist.max()
    idx, base_error = assignment(x, v)
    assert base_error < 1e-8
    def sample(offset):
        z = x.copy()
        z[3] += offset
        ref = reference(kind, z)
        exact = parallel_body(kind, torch.tensor(z)).numpy()
        w, tri, _ = native(z)
        def replay():
            raw = info.handle.evaluate_frozen_f64_bytes(z.tolist())
            q = torch.tensor(np.frombuffer(raw, dtype=np.float64).reshape(-1, 3))
            # Keep the angular sampling of the exact half-turn. The
            # fresh corner count can change without a B-rep change.
            error = np.linalg.norm(q.numpy()-points(z, (192, 8))[idx], axis=1).max()
            return dict(ok=error<1e-8, values=metrics(q, f).numpy(), max_mm=error)
        moved = attempt(replay)
        changed = len(v) != len(w)
        err = abs(np.array([ref.Volume(), ref.Area()])/exact-1)
        _, fresh_error = assignment(z, w)
        rejected = changed and "TopologyChangedError" in moved.get("exception", "")
        return dict(offset=offset, reference=[ref.Volume(), ref.Area()], analytic=exact,
                    fresh=metrics(w, tri).detach().numpy(), vertices=len(w), faces=len(tri),
                    frozen=moved, changed=changed, fresh_max_mm=fresh_error,
                    ok=err.max()<1e-10 and fresh_error<1e-8
                    and (moved["ok"] if offset>=0 else rejected))
    samples = [sample(d) for d in [-1e-4, -1e-5, 0., 1e-5, 1e-4]]
    return dict(x=x, samples=samples, ok=all(r["ok"] for r in samples))


if __name__ == "__main__":
    data = dict(environment=environment(), segments=32, cases=[], metrics=["volume", "area"])
    for kind in ["chord", "split_chord"]:
        row = attempt(lambda: transition(kind))
        row.update(kind=kind)
        print(kind, row["ok"], row.get("exception", ""),
              [(q["vertices"], q["ok"], q["frozen"].get("exception", "")[:110])
               for q in row.get("samples", [])], flush=True)
        data["cases"].append(row)
    Path(sys.argv[1]).write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
