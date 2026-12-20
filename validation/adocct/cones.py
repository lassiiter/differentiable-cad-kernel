"""Compare the same lateral samples of test_shallow_cones, independent of cap meshing."""

import io
import json
import math
import os
import subprocess
import sys
from itertools import product
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(
    0,
    str(Path(os.environ.get("D", HERE.parents[1]))),
)
from tests.differentiation.test_shallow_cones import tilted_frustum


def cases():
    for sweep in (360.0, 227.5):
        for rim in (7.9995, 8.0005):
            yield 8.0, rim, 18.0, sweep, (3.5, -2.0, 1.0), 0.27, -0.42
        yield 32.0, 31.998, 72.0, sweep, (1.75, -2.0, 1.0), -0.64, 0.57


def reference(base, rim, height, sweep, o, yaw, t):
    c, s = math.cos(t), math.sin(t)
    rot = np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])
    points = []
    for v, j in product((0.0, 0.5, 1.0), range(1, 64)):
        phi = yaw + math.radians(sweep) * j / 64
        a, b = math.cos(phi), math.sin(phi)
        r = base + v * (rim - base)
        p = np.array([a * r, b * r, height * v]) @ rot.T + o
        n = np.array([a, b, (base - rim) / height]) @ rot.T
        points.append([*p, *(n / np.linalg.norm(n))])
    data = np.array(points)
    return (
        data,
        np.cross([1.0, 0.0, 0.0], data[:, :3] - o),
        np.cross([1.0, 0.0, 0.0], data[:, 3:]),
    )


def run_ad(base, rim, height, sweep, o, yaw, t):
    raw = subprocess.run(
        [HERE / "cone"],
        input=" ".join(map(str, [base, rim, height, sweep, *o, yaw, t])) + "\n",
        capture_output=True,
        text=True,
        check=True,
        timeout=45,
        env=dict(os.environ, LD_LIBRARY_PATH=str(HERE / "build/lin64/gcc/lib")),
    )
    a = np.loadtxt(io.StringIO(raw.stdout)).reshape(189, 6, 2)
    return a[:, :, 0], a[:, :3, 1], a[:, 3:, 1], a[:, :, 1].mean(0)


def run_dc(spec, ref):
    p = tilted_frustum(*spec)
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, af, _, meta = p.forward_with_normals(
        t,
        circle_segments=64,
        height_segments=2,
        mesh_dtype=torch.float64,
        retain_handle=True,
    )
    indices = np.empty(len(n), dtype=int)
    indices[af.numpy()] = f.numpy()
    corners = torch.cat([v[indices], n], 1)
    distance = np.linalg.norm(
        corners.detach().numpy()[None, :, :] - ref[:, None, :], axis=2
    )
    match = distance.argmin(axis=1)
    assert len(np.unique(match)) == 189
    q = corners[match]
    h = meta.handle
    velocity = np.frombuffer(h.forward_velocities_bytes(0, 1e-6), np.float64).reshape(
        -1, 3
    )

    def normals(step):
        return np.frombuffer(
            h.evaluate_frozen_normals_f64_bytes((t + step).tolist()), np.float64
        ).reshape(-1, 3)

    dn = (normals(1e-5) - normals(-1e-5)) / 2e-5
    means = np.array(
        [torch.autograd.grad(y, t, retain_graph=True)[0].item() for y in q.mean(0)]
    )
    return q.detach().numpy(), velocity[indices[match]], dn[match], means


def metrics(output, ref):
    q, v, n, mean = output
    exact, dv, dn = ref
    err = lambda x: float(np.linalg.norm(x, axis=1).max())
    grad = np.concatenate([dv, dn], axis=1).mean(0)
    return {
        "point": err(q[:, :3] - exact[:, :3]),
        "normal": err(q[:, 3:] - exact[:, 3:]),
        "velocity": err(v - dv),
        "normal_rate": err(n - dn),
        "mean_grad": float(abs(mean - grad).max()),
    }


if __name__ == "__main__":
    for args in cases():
        ref = reference(*args)
        entry = {"args": args, "dcad": metrics(run_dc(args, ref[0]), ref)}
        if "--dcad" not in sys.argv and "--solidgrad" not in sys.argv:
            entry["adocct"] = metrics(run_ad(*args), ref)
        print(json.dumps(entry, allow_nan=False), flush=True)
