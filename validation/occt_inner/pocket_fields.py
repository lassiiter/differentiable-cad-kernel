"""Check positions and normals of inward and outward quarter-turns."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation

from bore_fields import check_grid, LIMIT, N, SEED
from models import environment, serialize
from operations import attempt
from pocket_grad import CASES, program


def grid(kind, t):
    h, a, d, x, y, *extra = t[:-1]
    r = t[-1]
    theta = np.arange(384)*np.pi/192
    unit = np.stack([np.cos(theta), np.sin(theta)], axis=1)
    pos, normal = [], []

    def add(rad, z, slope, nz, keep=slice(None)):
        xy = np.array([x, y])+unit*rad
        pos.append(np.column_stack([xy, np.full(len(xy), z)])[keep])
        normal.append(np.column_stack([unit*slope, np.full(len(xy), nz)])[keep])

    def segment(radius, low, high, floor):
        add(radius, (low+high)/2, -1., 0., np.arange(384)%192 != 0)
        for side, sign in enumerate((-1., 1.)):
            for phi in np.linspace(0., np.pi/2, N//4+1):
                s, c = np.sin(phi), np.cos(phi)
                offset = -1 if side==floor else 1
                z = low+r*(1-s) if side==0 else high-r*(1-s)
                add(radius+offset*r*(1-c), z, -c, offset*sign*s)
    if kind == "bottom":
        segment(a, 0., d, 1)
    else:
        segment(a, h-d, h, 0)
    if extra:
        segment(extra[0], 0., h-d, None)
    return np.vstack(pos), np.vstack(normal)


def check(kind, x, pose):
    def rotation(t):
        axis = np.array([1., -2., 3.])
        return Rotation.from_rotvec(axis/np.linalg.norm(axis)*np.radians(t[-1]))

    def positions(t):
        if not pose:
            return grid(kind, t)
        rot = rotation(t)
        return tuple(rot.apply(a) for a in grid(kind, t[:-1]))

    def select(t, vertices):
        if pose:
            vertices = rotation(t).inv().apply(vertices)
            t = t[:-1]
        return np.linalg.norm(vertices[:, :2]-t[3:5], axis=1)<=t[1]+t[-1]+1e-7
    model = program(kind, x[:-1], x[-1]) if pose else program(kind, x)
    return check_grid(model, x, positions, select)


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(), segments=N, seed=SEED, limit=LIMIT, cases=[])
    pose = "--pose" in sys.argv[2:]
    data.update(pose=pose, axis=[1., -2., 3.])
    cases = list(CASES.items())
    if pose:
        cases = [("top", CASES["top"]+[r]) for r in [1.9, 2., 2.1]]
    for kind, z in cases:
        x = np.array(z+([32.] if pose else [1.]))
        row = attempt(lambda: check(kind, x, pose))
        row.update(kind=kind, x=x)
        print(kind, row["ok"], row.get("exception", ""), row.get("samples"), row.get("inside"),
              row.get("max_mm"), row.get("max_normal"), flush=True)
        data["cases"].append(row)
        dest.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))
