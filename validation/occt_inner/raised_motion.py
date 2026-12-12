"""Independent regular ring and arc samples, with complex-step derivatives."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.spatial import cKDTree
import torch

from models import environment, serialize
from operations import attempt
from raised import INPUT, parameters, program

SEED = 243098
STEP = 1e-22
LIMIT = 1e-6


def oracle(d, counts):
    w, depth, h, u, drop, pitch, outer, inner, rise = parameters(d)
    bridge = "gap_width" in d
    x, y, z = w/2, depth/2, h-drop
    radius = (u*u+drop*drop)/(2*u)
    theta = np.arcsin(drop/radius)
    points, slots = [], []
    up, down = (0, 0, 1), (0, 0, -1)

    def emit(p, *normals):
        points.append(p)
        slots.extend([(*p, *normal) for normal in normals])

    for side in (-1, 1):
        vertical = (side, 0, 0)
        for end in (-1, 1):
            wall = (0, end, 0)
            emit((side*x, end*y, 0), vertical, down, wall)
            if bridge:
                notch = (side*d["gap_width"]/2, end*y)
                emit((*notch, 0), (-side, 0, 0), down, wall)
                emit((*notch, d["gap_height"]), (-side, 0, 0), down, wall)
            elif side > 0:
                emit((x, end*y, h), vertical, up, wall)
        if side > 0 and not bridge:
            continue
        n = counts["shoulder"]
        for i in range(n+1):
            t = theta*i/n
            nx, nz = side*np.cos(t), np.sin(t)
            px, pz = side*(x-radius)+radius*nx, z+radius*nz
            for end in (-1, 1):
                normals = [(nx, 0, nz), (0, end, 0)]
                if i == n:
                    normals.append(up)
                emit((px, end*y, pz), *normals)
            if 0 < i < n:
                emit((px, 0, pz), (nx, 0, nz))

    cols = 4 if bridge else 2
    for col in range(cols):
        cx = (col-(cols-1)/2)*pitch+(0 if bridge else u/2)
        for cy in (-pitch/2, pitch/2):
            for name, r, sign in (("boss", outer, 1), ("bore", inner, -1)):
                n = counts[name]
                for t in 2*np.pi*np.arange(n)/n:
                    a, b = np.cos(t), np.sin(t)
                    xy = (cx+r*a, cy+r*b)
                    radial = (sign*a, sign*b, 0)
                    emit((*xy, h), radial, up)
                    emit((*xy, h+rise/2), radial)
                    emit((*xy, h+rise), radial, up)
    return np.array(points), np.array(slots)


def check(d, counts):
    x = np.array(list(d.values()))
    t = torch.tensor(x, requires_grad=True)
    v, f, n, af, _, meta = program(d).forward_with_normals(
        t, circle_segments=96, height_segments=2, mesh_dtype=torch.float64, retain_handle=True)
    idx = np.full(len(n), -1, dtype=int)
    idx[af.numpy()] = f.numpy()
    assert np.all(idx >= 0) and np.array_equal(idx[af.numpy()], f.numpy())
    pos, normals = v.detach().numpy(), n.detach().numpy()
    p, s = oracle(d, counts)
    dp, ip = cKDTree(p).query(pos)
    ds, inds = cKDTree(s).query(np.c_[pos[idx], normals])
    nominal = dict(points=[len(v), len(p)], slots=[len(n), len(s)],
                   max_mm=dp.max(), max_slot=ds.max(), matched=len(set(inds)))
    assert len(v) == len(p) == len(set(ip)) and len(s) == len(set(inds)), nominal
    assert max(dp.max(), ds.max()) < 1e-8, (nominal, pos[idx[ds.argmax()]], normals[ds.argmax()])
    # Equal tangent normals may occupy more than one corner slot.
    rng = np.random.default_rng(SEED)
    weights, native = [], []
    for field in (v, n):
        w = rng.normal(size=(3, *field.shape))
        w /= np.linalg.norm(w, axis=(1, 2), keepdims=True)
        weights.append(w)
        native.append(np.stack([torch.autograd.grad((torch.tensor(q)*field).sum(), t,
                                                    retain_graph=True)[0].numpy() for q in w]))
    native = np.array(native)
    probes = []
    for i, name in enumerate(d):
        changed = dict(d)
        changed[name] += 1j*STEP
        pv, sn = oracle(changed, counts)
        vel = pv.imag[ip]/STEP
        dn = sn.imag[inds, 3:]/STEP
        expected = np.stack([np.einsum("ij,kij->k", a, b)
                             for a, b in zip((vel, dn), weights)])
        actual = np.frombuffer(meta.handle.forward_velocities_bytes(i), "<f8").reshape(-1, 3)
        error = np.linalg.norm(actual-vel, axis=1)
        projected = np.max(abs(native[:, :, i]-expected), axis=1)
        probes.append(dict(name=name, actual=native[:, :, i], expected=expected,
                           projected=projected, max_velocity=error.max(), worst=pos[error.argmax()],
                           ok=error.max() < LIMIT and max(projected) < LIMIT))
    return dict(nominal=nominal, counts=counts, probes=probes, ok=all(p["ok"] for p in probes))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    density = json.loads(Path(sys.argv[2]).read_text())
    data = dict(environment=environment(), seed=SEED, complex_step=STEP, limit=LIMIT, cases={})
    assert data["environment"]["sha256"] == density["environment"]["sha256"]
    for key in sys.argv[3:] or INPUT:
        first = density["cases"][key]["rows"][0]
        assert first["segments"] == 96
        row = attempt(lambda: check(INPUT[key]["dimensions_mm"], first["polygon"]["counts"]))
        print(key, row["ok"], row.get("exception", "")[:280],
              [q["name"] for q in row.get("probes", []) if not q["ok"]])
        data["cases"][key] = row
        out.write_text(json.dumps(data, default=serialize, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
