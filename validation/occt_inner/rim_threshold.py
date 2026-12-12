"""Stress adjacent 3:2 angular densities at constant Boolean topology."""
from math import cos, pi
from pathlib import Path
import json
import sys

import numpy as np
import torch

from bore_density import make, exact, PARAM
from models import environment, serialize, moments
from operations import attempt
from trim_fields import check_model


def radius(count):
    # The unrounded canonical sag count lies halfway between integers.
    return .001/(1-cos(pi/(count-.5)))


def trial(k):
    z = np.array([radius(3*k//2), radius(k), 16.])
    m = make(0., z, True)
    rows = []
    for delta in (0., 1e-4, -1e-4, 5e-5, -5e-5):
        x = torch.tensor(z+[0., delta, 0.])
        v, f, meta = m(x, circle_segments=128, height_segments=2, mesh_dtype=torch.float64,
                       retain_handle=True)
        a = f.numpy().astype(np.int64)
        b = np.roll(a, -1, axis=1)
        codes = np.sort((len(v)*a+b).ravel())
        back = np.sort((len(v)*b+a).ravel())
        missing = np.setdiff1d(codes, back).size
        excess = len(codes)-len(np.unique(codes))
        err = abs((moments(v, f)[0]/exact(0., x)[0]).item()-1)
        rows.append(dict(delta=delta, vertices=len(v), triangles=len(f), missing=missing,
                         excess=excess, signature=meta.handle.signature.as_tuple(),
                         volume_rel=err, ok=not (missing or excess) and err < .001))
    stable = len({(r["vertices"], r["triangles"]) for r in rows}) == 1
    topology = len({r["signature"] for r in rows}) == 1
    field = attempt(lambda: check_model(dict(kind="ratio", x=z), 128, "roundoff", m, PARAM))
    return dict(x=z, rows=rows, stable=stable, topology=topology, field=field,
                ok=field["ok"] and stable and topology and all(r["ok"] for r in rows))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), cases={})
    for k in (150, 200, 240):
        row = attempt(lambda: trial(k))
        print(k, row["ok"], row.get("topology"), row.get("exception"),
              [(r["vertices"], r["missing"]) for r in row.get("rows", [])])
        data["cases"][k] = row
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
