"""Half-disk fillet fields, with a varying spherical contact angle."""
import math
import json
from pathlib import Path
import sys

import solidgrad
import numpy as np
from scipy.spatial.transform import Rotation

from arc_material import SEG, AXIS, LIMITS, SEED, differential
from models import environment, serialize
from operations import attempt


def program(x):
    m = solidgrad.Model()
    h, r, a, angle = [m.param(k, float(t)) for k, t in zip("hrat", x)]
    sk = m.sketch().move_to(0, -a).arc_to(0, a, center=(0, 0)).line_to(0, -a)
    return m.compile(sk.extrude(h).fillet(r).rotate_axis(tuple(AXIS), angle))


def grid(x, chord=0., split=False, counts=None):
    h, r, a, angle = x
    cut = chord+r
    d = math.sqrt((a-r)**2-cut**2)
    theta = math.atan2(d, cut)
    xyz, normals = [], []

    def add(xy, z, n, nz):
        xyz.append(np.column_stack((xy, np.full(len(xy), z))))
        normals.append(np.column_stack((n, np.full(len(n), nz))))

    for side in [0, -1, 1]:
        # The curved wall spans [-theta, theta]. The two vertical
        # fillets share its endpoints and reach the flat side at pi.
        k = math.ceil(384*theta/math.pi) if not side else math.ceil(SEG*(math.pi-theta)/math.tau)
        if split and not side:
            k = 2*math.ceil(192*theta/math.pi)
        if counts is not None:
            k = counts[int(side != 0)]
        t = np.linspace(-theta, theta, k+1) if not side else side*np.linspace(theta, math.pi, k+1)[1:]
        u = np.column_stack((np.cos(t), np.sin(t)))
        core = u*(a-r) if not side else np.tile([cut, side*d], (k, 1))
        inner = slice(1, -1) if not side else slice(0, -1)
        if split and not side:
            # Wall midpoints are inserted only inside each arc, never
            # on the two end meridians or on the split between patches.
            inner = np.delete(np.arange(1, k), k//2-1)
        add((core+r*u)[inner], h/2, u[inner], 0.)
        for j in range(SEG//4+1):
            if j == SEG//4 and side:
                continue
            phi = math.tau*j/SEG
            v = u*math.cos(phi)
            z = r*(1-math.sin(phi))
            for sign in [-1, 1]:
                add(core+r*v, z if sign < 0 else h-z, v, sign*math.sin(phi))
    # The flat side's two rim strips connect their end meridians directly.
    rot = Rotation.from_rotvec(AXIS/np.linalg.norm(AXIS)*np.radians(angle))
    return rot.apply(np.vstack(xyz)), rot.apply(np.vstack(normals))


if __name__ == "__main__":
    output = Path(sys.argv[1])
    data = dict(environment=environment(), limits=LIMITS, segments=SEG, seed=SEED,
                parameters=["height", "blend", "radius", "pose_deg"], cases=[])
    for vals in [[15., 2.5, 12., 0.], [19., 3.2, 14.7, 37.], [11., 1., 8., -64.]]:
        x = np.array(vals)
        row = attempt(lambda: differential(program(x), x, grid))
        row["x"] = x
        print(vals, row["ok"], row.get("vertices"), row.get("analytic"), row.get("exception", ""),
              row.get("max_mm"), row.get("max_normal"), flush=True)
        data["cases"].append(row)
        output.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
