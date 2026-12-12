"""Rotation sensitivity of cap triangulation for one or two through cutters."""
import json
from pathlib import Path
import sys

import numpy as np
import torch
from scipy.spatial.transform import Rotation

import openings
from models import environment, serialize
from opening_sharp import AXIS, PARAMS, Z, build
from openings import compare
from operations import attempt

ANGLES = [0., 1e-4, 15.75, 31., 48.5, 90., 115.2, 144.3, -44.9, 179.999, 180.]


def probe(pair, before, a, p):
    z = Z.copy()
    z[-1] = a
    class Native:
        def __call__(self, t, **kw):
            return p(torch.cat([t[:5], t[6:]]), **kw)

        def export_step(self, t, path):
            return p.export_step(np.delete(t,5), path)
    kind = "pair" if pair else "boolean"
    row = compare(kind, np.insert(z, 5, 0.), None, p=Native())
    v, f, _ = p(torch.tensor(z), circle_segments=128, mesh_dtype=torch.float64)
    tri = v[f.long()]
    l, m, r = tri.unbind(1)
    area = torch.linalg.cross(m-l,r-l).norm(dim=1)/2
    i = int(area.argmin())
    rotation = Rotation.from_rotvec(np.radians(a)*np.array(AXIS)/np.linalg.norm(AXIS))
    row.update(min_area64=float(area[i]), index=i, face=f[i].numpy(),
               triangle_mm=tri[i].numpy(), local_mm=rotation.inv().apply(tri[i].numpy()))
    row["ok"] &= row["min_area64"] > 1e-12
    return row


if __name__ == "__main__":
    path = Path(sys.argv[1])
    openings.SCRATCH = openings.SCRATCH/path.stem
    openings.SCRATCH.mkdir(exist_ok=True, parents=True)
    data = dict(environment=environment(), parameters=PARAMS, x=Z, axis=AXIS,
                angles=ANGLES, segments=128, cases=[])
    for pair in (False, True):
        for before in (False, True):
            p = build(pair, before)
            for angle in ANGLES:
                row = attempt(lambda:probe(pair, before, angle, p))
                row.update(pair=pair, rotate_first=before, angle=angle)
                if not row["ok"]:
                    print(pair, before, angle, row.get("min_area64"), row.get("exception",""),flush=True)
                data["cases"].append(row)
                path.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))
