"""Five-profile elliptical shoulder. Test authored landmarks and the ruled volume."""

import json
import math

import cadquery as cq
import solidgrad
import numpy as np
from scipy.spatial import cKDTree
import torch

from models import SCRATCH, environment, exact, moments, serialize
from operations import step_check


def rings(x):
    h, r, b = x
    return [(r, b*r, 0.), (.92*r, .92*b*r, .28*h), (r, b*r, .6*h),
            (.45*r, .45*r, .82*h), (.45*r, .45*r, h)]


def reference(x, n):
    t = np.arange(n)*2*np.pi/n
    pts = [np.column_stack((a*np.cos(t), b*np.sin(t), np.full(n, z))) for a, b, z in rings(x)]
    wires = [cq.Wire.makePolygon([cq.Vector(*p) for p in row], close=True) for row in pts]
    solid = cq.Solid.makeLoft(wires, ruled=True)
    if not solid.isValid():
        raise ValueError("Invalid OCCT ruled loft")
    return solid, np.vstack(pts)


def program(x, n):
    m = solidgrad.Model()
    args = [m.param(name, value) for name, value in zip(["height", "radius", "ratio"], x)]
    t = [math.tau*i/n for i in range(n)]
    profiles = [dict(origin=(0., 0., z), points=[(a*math.cos(u), b*math.sin(u)) for u in t])
                for a, b, z in rings(args)]
    return m.compile(m.loft(profiles))


def analytic(x, n):
    # Each ring is an affine image of the same regular n-gon. Integrate
    # the product of the two linearly interpolated semiaxes exactly.
    sections = rings(x)
    volume = 0.
    for (a, b, z), (c, d, w) in zip(sections, sections[1:]):
        volume += (w-z)*(2*a*b+a*d+c*b+2*c*d)/6
    volume *= n*math.sin(math.tau/n)/2
    squared = sum(n*((a*a+b*b)/2+z*z) for a, b, z in sections)
    return torch.stack([squared, volume])


def trial(x, n):
    body, pts = reference(x, n)
    p = program(x, n)
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, meta = p(theta, circle_segments=96, height_segments=2, retain_handle=True)
    d, idx = cKDTree(v.detach().numpy()).query(pts)
    assert max(d) < 1e-8 and len(np.unique(idx)) == len(pts)
    def observe(vertices, faces=f, landmarks=idx):
        return torch.stack([vertices[landmarks].square().sum(), moments(vertices, faces)[0]])
    def jac(y):
        return torch.stack([torch.autograd.grad(z, theta, retain_graph=True)[0] for z in y]).numpy()
    expected = analytic(theta, n)
    actual = observe(v)
    row = dict(count=n, vertices=len(v), triangles=len(f), landmark_max_mm=max(d),
               analytic=expected.detach().numpy(), reference=exact(body), mesh=actual.detach().numpy(),
               truth=jac(expected), jac=jac(actual), step=step_check(p, x, SCRATCH/f"loft{n}.step", body),
               derivatives=[], rebuilt_connectivity_changes=0)
    def values(t, mode):
        if mode == "fresh":
            vertices, faces, _ = p(t, circle_segments=96, height_segments=2)
            # The cap may choose a different planar diagonal on a fresh
            # build. Use that build's own triangles and rematch landmarks
            # by proximity to their unperturbed locations.
            row["rebuilt_connectivity_changes"] += int(not torch.equal(f, faces))
            dist, ids = cKDTree(vertices.numpy()).query(pts)
            assert max(dist) < .01 and len(np.unique(ids)) == len(pts)
            return observe(vertices, faces, ids).numpy()
        else:
            raw = meta.handle.evaluate_frozen_f64_bytes(t.tolist())
            vertices = torch.tensor(np.frombuffer(raw, np.float64).reshape(-1, 3), dtype=torch.float64)
        return observe(vertices).detach().numpy()
    for mode, steps in [("frozen", [5e-6, 1e-6]), ("fresh", [1e-4, 1e-5])]:
        for h in steps:
            try:
                fd = np.stack([(values(theta.detach()+e, mode)-values(theta.detach()-e, mode))/(2*h)
                               for e in h*torch.eye(3, dtype=torch.float64)]).T
                row["derivatives"].append(dict(mode=mode, h=h, fd=fd,
                                               ok=bool(np.allclose(fd, row["jac"], atol=.002, rtol=1e-5))))
            except Exception as exc:
                row["derivatives"].append(dict(mode=mode, h=h, ok=False, exception=repr(exc)))
    row["ok"] = bool(row["step"]["ok"] and np.allclose(row["mesh"], row["analytic"], rtol=.001)
                     and np.isclose(body.Volume(), row["analytic"][1], rtol=1e-7)
                     and np.allclose(row["jac"][0], row["truth"][0], rtol=1e-6)
                     and np.allclose(row["jac"][1], row["truth"][1], rtol=.002)
                     and all(c["ok"] for c in row["derivatives"]))
    return row


def main():
    x = np.array([200., 48., .6])
    data = dict(environment=environment(), x=x, objectives=["landmark sum of squares", "volume"],
                circle_segments=96, height_segments=2, cases=[])
    SCRATCH.mkdir(exist_ok=True, parents=True)
    for n in [16, 32]:
        try:
            row = trial(x, n)
        except Exception as exc:
            row = dict(count=n, ok=False, exception=repr(exc))
        data["cases"].append(row)
        print(n, row["ok"], row.get("exception", ""), row.get("jac", ""))
        (SCRATCH/"loft.json").write_text(json.dumps(data, indent=2, default=serialize,
                                                     allow_nan=False)+"\n", encoding="utf8")
    assert all(row["ok"] for row in data["cases"])


if __name__ == "__main__":
    main()
