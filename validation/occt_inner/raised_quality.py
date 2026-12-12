"""Check renderer precision, face orientation and triangle conditioning."""
from pathlib import Path
import json
import sys

import numpy as np
import torch

from models import environment, serialize
from operations import attempt
from raised import INPUT, program


def quality(v, f, n, indices):
    a, b, c = v[f.long()].double().unbind(1)
    cross = torch.linalg.cross(b-a, c-a)
    area2 = cross.norm(dim=1)
    base = torch.stack([(p-q).norm(dim=1) for p, q in ((a,b), (b,c), (a,c))]).amax(dim=0)
    # Compare every triangle with all three of its own split normals.
    dot = (cross[:, None, :]*n[indices.long()].double()).sum(2)
    bad = torch.nonzero(dot.amin(dim=1) <= 0).flatten()
    i = int((area2/base).argmin())
    error = (n.double().norm(dim=1)-1).abs().max().item()
    return dict(nonpositive=len(bad), min_altitude_mm=(area2/base).min().item(),
                min_area_mm2=area2.min().item()/2, worst=v[f[i].long()].tolist(),
                normal_error=error, ok=len(bad) == 0 and error < 1e-6 and area2.min().item() > 2e-12)


def test(m, x, n):
    def run(dtype):
        return m.forward_with_normals(torch.tensor(x, dtype=torch.float64), circle_segments=n,
                                      height_segments=2, mesh_dtype=dtype)[:4]
    v, f, norm, indices = run(torch.float64)
    vf, ff, nf, af = run(torch.float32)
    assert torch.equal(f, ff) and torch.equal(af, indices)
    a, b = quality(v, f, norm, indices), quality(vf, ff, nf, af)
    return dict(vertices=len(v), triangles=len(f), f64=a, f32=b,
                positions_round=torch.equal(v.float(), vf), normals_round=torch.equal(norm.float(), nf),
                ok=a["ok"] and b["ok"])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), cases={})
    for k in sys.argv[2:] or INPUT:
        d = INPUT[k]["dimensions_mm"]
        m = program(d)
        rows = []
        for n in (96, 128, 192, 256, 384, 512):
            row = attempt(lambda: test(m, list(d.values()), n))
            row["segments"] = n
            rows.append(row)
        print(k, [(q["segments"], q.get("exception", "")[:80],
                   [q.get(key, {}).get("nonpositive") for key in ("f64", "f32")])
                  for q in rows if not q["ok"]])
        data["cases"][k] = dict(rows=rows, ok=all(r["ok"] for r in rows))
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"].values())))
