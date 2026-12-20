"""Independent point and normal fields, frozen FD and weighted reverse products."""

import json

import solidgrad
import numpy as np
import torch

from models import SCRATCH, environment, serialize

STEPS = [1e-5, 2e-6]
LIMIT = 1e-7


def build(kind, values):
    m = solidgrad.Model()
    x = [m.param(f"x{i}", v) for i, v in enumerate(values)]
    if kind == "sphere":
        return m.compile(m.sphere(x[0]).translate(*x[1:]))
    return m.compile(m.sweep_circle(*x[:2], path_center=x[2:5], path_normal=x[5:]))


def fields(kind, x, pts):
    """Implicit field and first variations for each vertex in the captured gauge."""
    count = len(x)
    dp = np.zeros((count, *pts.shape))
    dn = np.zeros_like(dp)
    start = 1 if kind == "sphere" else 2
    dp[start:start+3] = np.eye(3)[:, None, :]
    offset = pts - x[start:start+3]
    if kind == "sphere":
        section = offset
    else:
        length = np.linalg.norm(x[5:])
        axis = x[5:]/length
        radial = offset - (offset @ axis)[:, None]*axis
        dp[1] = radial/np.linalg.norm(radial, axis=1)[:, None]
        section = offset - x[1]*dp[1]
    distance = np.linalg.norm(section, axis=1)
    unit = section/distance[:, None]
    dp[0] = unit
    if kind == "ring":
        # Parallel transport of the meridian. Rotation about the symmetry
        # axis is a change of sampling coordinates on the same surface.
        for k, delta in enumerate(np.eye(3)):
            omega = np.cross(axis, delta)/length
            dp[5+k] = np.cross(omega, offset)
            dn[5+k] = np.cross(omega, unit)
    return unit, np.max(abs(distance-x[0])), dp, dn


def run(kind, x, segments):
    p = build(kind, x)
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, n, attr, _, meta = p.forward_with_normals(theta, circle_segments=segments, retain_handle=True)
    handle = meta.handle
    pts = v.detach().numpy()
    true, residual, dp, dn = fields(kind, x, pts)
    a, b = attr.numpy().flatten(), f.numpy().flatten()
    remap = np.full(len(n), -1)
    remap[a] = b
    assert min(remap) >= 0 and np.array_equal(remap[a], b)
    dn = dn[:, remap]
    n_error = np.max(abs(true[remap]-n.detach().numpy()))
    rng = np.random.default_rng(263)
    row = dict(kind=kind, x=x, segments=segments, vertices=len(v), normals=len(n),
               boundary_max_mm=residual, normal_max_abs=n_error, products=[], frozen=[])

    for name, y, expected in [("position", v, dp), ("normal", n, dn)]:
        # Dense weights stress every node, with independent position and normal losses.
        weights = rng.standard_normal(tuple(y.shape))/np.sqrt(len(y))
        loss = (y*torch.from_numpy(weights)).sum()
        grad = torch.autograd.grad(loss, theta, retain_graph=True)[0].numpy()
        reference = np.einsum("ij,kij->k", weights, expected)
        row["products"].append(dict(field=name, grad=grad, reference=reference,
                                     max_abs=np.max(abs(grad-reference))))

    def frozen(t, field):
        fn = (handle.evaluate_frozen_f64_bytes if field == "position"
              else handle.evaluate_frozen_normals_f64_bytes)
        return np.frombuffer(fn(t.tolist()), np.float64).reshape(-1, 3)

    for h in STEPS:
        for name, expected in [("position", dp), ("normal", dn)]:
            error = []
            for i, delta in enumerate(np.eye(len(x))*h):
                fd = (frozen(x+delta, name)-frozen(x-delta, name))/(2*h)
                error.append(np.max(abs(fd-expected[i])))
            row["frozen"].append(dict(field=name, h=h, max_per_parameter=error, max_abs=max(error)))
    row["ok"] = bool(max(residual, n_error, *(r["max_abs"] for r in
                                              row["products"] + row["frozen"])) <= LIMIT)
    return row


def main():
    data = dict(environment=environment(), limit=LIMIT, seed=263, cases=[])
    SCRATCH.mkdir(exist_ok=True, parents=True)
    for kind, x, segments in [
        ("sphere", [7., 3., -5., 7.], 128), ("sphere", [0.5, -15., 21., 12.], 48),
        ("sphere", [50., 120., -111., 25.], 64),
        ("ring", [2., 10., 3., -5., 7., 1., 2., 3.], 64),
        ("ring", [2., 10., 3., -5., 7., 0., 0., -1.], 64),
        ("ring", [2., 10., 3., -5., 7., 1., 0., 0.], 64),
    ]:
        try:
            row = run(kind, np.array(x), segments)
        except Exception as exc:
            row = dict(kind=kind, x=x, segments=segments, ok=False, exception=repr(exc))
        data["cases"].append(row)
        print(kind, segments, row["ok"], row.get("exception", ""),
              [c["max_abs"] for c in row.get("products", [])], flush=True)
        (SCRATCH/"normals.json").write_text(json.dumps(data, indent=2, default=serialize,
                                                        allow_nan=False)+"\n", encoding="utf8")
    assert all(row["ok"] for row in data["cases"])


if __name__ == "__main__":
    main()
