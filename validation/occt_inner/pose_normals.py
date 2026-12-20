"""World-space positions, inverse-transpose normals and two independent VJPs."""

import json
from pathlib import Path
import sys

import solidgrad
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import torch

from geometry import central
from helix_samples import surface
from models import environment, serialize
from pose import NAMES, shape

X = np.array([1., 3.5, 24., 1.1, .42])
SEG = 32
TOL = dict(position_mm=1e-8, normal=1e-8, atol=1e-7, rtol=1e-5)
SEED = 681


def world(z, stretch):
    r, shift, angle, scale, tilt = z
    # 17 path panels with four samples each and a final ring.
    u, t = np.meshgrid(np.arange(SEG)*2*np.pi/SEG, np.linspace(0., 1., 69))
    pts, n, tangent = surface([r, 8., 6., 12., 2.], u.ravel(), t.ravel())
    factors = np.array([scale, .91, 1.15] if stretch else [scale]*3)
    orient = Rotation.from_euler("zyx", [-17., angle, 13.], degrees=True).as_matrix()
    axis = np.array([1., -2., 3.])
    rot = Rotation.from_rotvec(axis/np.linalg.norm(axis)*np.deg2rad(angle)).as_matrix()
    pivot = np.array([.3, -.7, .2])
    plane = np.array([1.2, -1.7, 2.])
    a = np.array([1., tilt, -.36])
    reflect = np.eye(3) - 2*np.outer(a, a)/(a@a)
    linear = reflect @ rot @ orient @ np.diag(factors)
    offset = reflect @ (rot @ (orient @ [shift, -2., 1.3] - pivot) + pivot - plane) + plane
    normals = np.vstack([n, -tangent[:SEG], tangent[-SEG:]]) @ np.linalg.inv(linear)
    return pts@linear.T + offset, normals/np.linalg.norm(normals, axis=1)[:, None]


def trial(kind):
    stretch = kind.endswith("Stretch")
    m = solidgrad.Model()
    p = m.compile(shape(kind, [m.param(name, v) for name, v in zip(NAMES, X)], m))
    x = torch.tensor(X, dtype=torch.float64, requires_grad=True)
    v, f, n, af, _, meta = p.forward_with_normals(x, circle_segments=SEG, height_segments=2,
                                                   retain_handle=True, mesh_dtype=torch.float64)
    # Match points and identify cap normals by the triangle's stations.
    points, normals = world(X, stretch)
    error, idx = cKDTree(points).query(v.detach().numpy())
    assert len(idx) == len(points) == len(np.unique(idx))
    ids = idx[f.numpy()]
    corners = np.full(len(n), -1)
    corners[af.numpy()] = ids
    assert np.array_equal(corners[af.numpy()], ids) and np.all(corners >= 0)
    for end in [0, 68]:
        mask = np.all(ids//SEG == end, axis=1)
        assert mask.sum() == SEG-2
        corners[af.numpy()[mask]] = len(v)+int(end != 0)*SEG+ids[mask]%SEG
    normal_error = np.linalg.norm(n.detach().numpy()-normals[corners], axis=1).max()
    rng = np.random.default_rng(SEED)
    weights = [rng.normal(size=a.shape)/np.sqrt(len(a)) for a in (v, n)]
    jac = np.stack([torch.autograd.grad((a*torch.from_numpy(w)).sum(), x, retain_graph=True)[0].numpy()
                    for a, w in zip((v, n), weights)])
    checks = []
    for mode in ["analytic", "frozen"]:
        def observe(z):
            if mode == "analytic":
                positions, directions = world(z, stretch)
                values = [positions[idx], directions[corners]]
            else:
                values = [np.frombuffer(fn(z.tolist()), np.float64).reshape(-1, 3)
                          for fn in [meta.handle.evaluate_frozen_f64_bytes,
                                     meta.handle.evaluate_frozen_normals_f64_bytes]]
            return np.array([(a*w).sum() for a, w in zip(values, weights)])
        for h in [5e-6, 1e-6]:
            fd = central(observe, X, h)
            ratio = abs(fd-jac)/(TOL["atol"]+TOL["rtol"]*abs(fd))
            checks.append(dict(mode=mode, h=h, fd=fd, max_ratio=ratio.max(),
                               ok=bool((ratio <= 1).all())))
    return dict(vertices=len(v), corners=len(n), max_mm=error.max(), max_normal=normal_error,
                jac=jac, checks=checks, ok=bool(error.max() < TOL["position_mm"]
                    and normal_error < TOL["normal"] and all(c["ok"] for c in checks)))


if __name__ == "__main__":
    data = dict(environment=environment(), parameters=NAMES, x=X, segments=SEG, seed=SEED,
                limits=TOL, losses=["position", "normal"], cases={})
    for case in ["SweepHelix", "SweepHelixStretch"]:
        row = trial(case)
        data["cases"][case] = row
        print(case, row["ok"], row["max_mm"], row["max_normal"],
              max(c["max_ratio"] for c in row["checks"]))
        Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize,
                                               allow_nan=False)+"\n", encoding="utf8")
    assert all(c["ok"] for c in data["cases"].values())
