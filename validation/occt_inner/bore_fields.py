"""Check every modeled bore sample against an independent toroidal grid."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import torch

from bores import CASES, KEYS, X, holes, program
from models import environment, serialize
from operations import attempt

N = 32
AXIS = np.array([1., -2., 3.])
SEED = 248
LIMIT = 1e-7


def grid(kind, t):
    h, r, b, x, y, angle = t
    theta = np.arange(384)*np.pi/192
    unit = np.stack([np.cos(theta), np.sin(theta)], axis=1)
    pos, normal = [], []
    def add(rad, z, slope, nz, keep):
        xy = np.array([cx, cy])+unit*rad
        pos.append(np.column_stack([xy, np.full(len(xy), z)])[keep])
        normal.append(np.column_stack([unit*slope, np.full(len(xy), nz)])[keep])
    for cx, cy, a in holes(kind, b, x, y):
        # Vertical-wall interior rows exclude both split seams.
        add(a, h/2, -1., 0., np.arange(384)%192 != 0)
        for phi in np.linspace(0., np.pi/2, N//4+1):
            rho = a+r*(1-np.cos(phi))
            z = r*(1-np.sin(phi))
            for sign in [-1., 1.]:
                add(rho, z if sign < 0 else h-z, -np.cos(phi), sign*np.sin(phi), slice(None))
    rot = Rotation.from_rotvec(AXIS/np.linalg.norm(AXIS)*np.radians(angle))
    return rot.apply(np.vstack(pos)), rot.apply(np.vstack(normal))


def check(kind, x, rotate_first):
    p = program(kind, x, rotate_first=rotate_first)
    def select(z, vv):
        h, r, radius, cx, cy, angle = z
        q = Rotation.from_rotvec(AXIS/np.linalg.norm(AXIS)*np.radians(angle)).inv().apply(vv)
        near = np.zeros(len(q), dtype=bool)
        for x0, y0, rad in holes(kind, radius, cx, cy):
            near |= np.linalg.norm(q[:, :2]-[x0, y0], axis=1) <= rad+r+1e-7
        return near
    return check_grid(p, x, lambda z: grid(kind, z), select)


def check_grid(p, x, expected, select):
    def native(z):
        return p.forward_with_normals(z, circle_segments=N, height_segments=2,
                                      mesh_dtype=torch.float64, retain_handle=True)
    def match(z, v, f, n, af):
        a, b = expected(z)
        vv = v.detach().numpy()
        err, ids = cKDTree(vv).query(a)
        inv = np.full(len(v), -1)
        inv[ids] = np.arange(len(ids))
        lookup = np.full(len(n), -1)
        lookup[af.numpy()] = f.numpy()
        assert np.all(lookup >= 0) and np.array_equal(lookup[af.numpy()], f.numpy())
        corner = np.flatnonzero(inv[lookup] >= 0)
        at = inv[lookup[corner]]
        ne = np.linalg.norm(n.detach().numpy()[corner]-b[at], axis=1)
        # Select vertices independently by the radial envelope in local space.
        near = select(z, vv)
        report = dict(samples=len(ids), inside=int(sum(near)), unique=len(np.unique(ids)),
                      corners=len(corner), max_mm=err.max(), max_normal=ne.max())
        report["ok"] = (np.array_equal(np.sort(ids), np.flatnonzero(near))
                        and err.max()<1e-8 and ne.max()<1e-8)
        return report, ids, corner, at

    t = torch.tensor(x, requires_grad=True)
    v, f, n, af, _, meta = native(t)
    row, ids, corner, at = match(x, v, f, n, af)
    if not row["ok"]:
        return row
    rng = np.random.default_rng(SEED)
    w = [rng.normal(size=(len(i), 3))/np.sqrt(len(i)) for i in [ids, corner]]
    jac = np.stack([torch.autograd.grad((q*torch.tensor(weight)).sum(), t, retain_graph=True)[0].numpy()
                    for q, weight in zip([v[ids], n[corner]], w)])
    row.update(jac=jac, probes=[])
    def dot(pos, normals):
        return np.array([(pos*w[0]).sum(), (normals*w[1]).sum()])
    def sample(z):
        a, b = expected(z)
        vf, ff, nf, aa, *_ = native(torch.tensor(z))
        stats, idx, cc, mm = match(z, vf, ff, nf, aa)
        assert stats["ok"]
        normals = np.empty_like(a)
        normals[mm] = nf.numpy()[cc]
        assert len(np.unique(mm)) == len(a)
        def replay(fn):
            return np.frombuffer(fn(z.tolist()), np.float64).reshape(-1, 3)
        handle = meta.handle
        return dict(x=z, analytic=dot(a, b[at]), fresh=dot(vf.numpy()[idx], normals[at]),
                    frozen=dot(replay(handle.evaluate_frozen_f64_bytes)[ids],
                               replay(handle.evaluate_frozen_normals_f64_bytes)[corner]),
                    same_faces=torch.equal(ff, f), stats=stats)
    for h in [1e-5, 5e-6]:
        for i, e in enumerate(h*np.eye(len(x))):
            left, right = sample(x-e), sample(x+e)
            fd = {k: (right[k]-left[k])/(2*h) for k in ("fresh", "analytic", "frozen")}
            err = {k: abs(v-jac[:, i]) for k, v in fd.items()}
            row["probes"].append(dict(h=h, i=i, left=left, right=right, fd=fd, absolute=err,
                                      ok=all(max(d)<LIMIT for d in err.values())))
    row["ok"] = all(q["ok"] for q in row["probes"])
    return row


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=KEYS+["angle_deg"], axis=AXIS, seed=SEED,
                segments=N, limit=LIMIT, cases=[])
    data["rotate_first"] = "--rotate-first" in sys.argv[2:]
    for kind in (["boolean"] if "--boolean" in sys.argv[2:] else CASES):
        x = np.append(X, dict(plate=0., rounded=37., pair=-64., disk=13., half=-22., boolean=29.)[kind])
        row = attempt(lambda: check(kind, x, data["rotate_first"]))
        row.update(kind=kind, x=x)
        print(kind, row["ok"], row.get("exception", ""), row.get("samples"), row.get("inside"),
              row.get("max_mm"), row.get("max_normal"), flush=True)
        data["cases"].append(row)
        dest.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
