"""Exact sampled frustum positions and corner normals using an independent axial chart."""
import json
import sys

import numpy as np
import torch

from models import environment, serialize
from operations import attempt
from trim_fields import pair, roundoff_pair
from turn_rates import program, OUT, NAMES

N = 64


def native(p, x, keep=False):
    t = torch.tensor(x, dtype=torch.float64, requires_grad=keep)
    v, f, n, af, _, meta = p.forward_with_normals(
        t, circle_segments=N, height_segments=2, mesh_dtype=torch.float64, retain_handle=keep)
    lookup = np.full(len(n), -1)
    lookup[af.numpy()] = f.numpy()
    assert min(lookup) >= 0
    return t, (v, n), lookup, meta.handle


def chart(x, v, n, lookup):
    _, _, h, yaw, tilt, dx, *sweep = x
    c, s = np.cos(tilt), np.sin(tilt)
    local = (v-[dx, -2., 1.]) @ np.array([[1., 0., 0.], [0., c, -s], [0., s, c]])
    radius = np.linalg.norm(local[:, :2], axis=1)
    angle = (np.arctan2(local[:, 1], local[:, 0]) - yaw) % (2*np.pi)
    angle[angle > 2*np.pi-1e-8] = 0.
    j = np.rint(angle*N / np.deg2rad(sweep[0] if sweep else 360.))
    z = np.rint(2*local[:, 2]/h)/2
    on_wall = radius > 1e-8
    j[~on_wall] = 0.  # no angular coordinate at a disk center
    assert np.all((z>=0)&(z<=1)) and np.all((j>=0)&(j<=N))

    def values(t, labels=None):
        a, b, h, yaw, tilt, dx, *sweep = t
        arc = np.deg2rad(1.)*sweep[0] if sweep else 2*np.pi
        u = yaw + arc*j/N
        zero = u*0.
        r = (a+(b-a)*z)*on_wall
        def rotate(x, y, z):
            c, s = np.cos(tilt), np.sin(tilt)
            return np.column_stack((x, y*c-z*s, y*s+z*c))
        pos = rotate(r*np.cos(u), r*np.sin(u), h*z) + [dx, -2., 1.]
        options = [rotate(h*np.cos(u), h*np.sin(u), zero+a-b)/np.sqrt(h*h+(a-b)**2)]
        options.extend(rotate(zero, zero, zero+sign) for sign in [-1., 1.])
        if sweep:
            options.extend([rotate(zero+np.sin(yaw), zero-np.cos(yaw), zero),
                            rotate(zero-np.sin(yaw+arc), zero+np.cos(yaw+arc), zero)])
        normals = np.stack(options)[:, lookup]
        if labels is None:
            return np.linalg.norm(normals-n, axis=2).argmin(axis=0)
        return pos, normals[labels, np.arange(len(n))]

    labels = values(x)
    return lambda t: values(t, labels)


def check(x):
    p = program(x)
    t, tensors, lookup, handle = native(p, x, True)
    base = [q.detach().numpy() for q in tensors]
    exact = chart(x, *base, lookup)
    error = lambda a, b: np.linalg.norm(a-b, axis=-1).max()
    primal = [error(a, b) for a,b in zip(exact(x), base)]
    assert max(primal) < 1e-7, primal
    # Complex step on elementary expressions, no B-rep or finite subtraction.
    jac = [np.stack(v).imag/1e-25 for v in zip(*(exact(x+1j*e) for e in 1e-25*np.eye(len(x))))]
    rng = np.random.default_rng(19577)
    weights = [rng.standard_normal((3, *a.shape)) for a in base]
    projections = []
    for w, q, j in zip(weights, tensors, jac):
        w /= np.linalg.norm(w, axis=(1, 2), keepdims=True)
        g = np.stack([torch.autograd.grad((q*torch.tensor(u)).sum(), t, retain_graph=True)[0].numpy()
                      for u in w])
        target = np.einsum("ijk,ljk->li", j, w)
        projections.append(dict(native=g, analytic=target, maximum=abs(g-target).max()))

    def sample(a):
        _, (v, n), ids, _ = native(p, a)
        fresh = (v.numpy()[pair(base[0], v.numpy())], n.numpy()[roundoff_pair(
            np.c_[base[0][lookup],base[1]], np.c_[v.numpy()[ids],n.numpy()])])
        replay = [np.frombuffer(fn(a.tolist()),np.float64).reshape(-1,3) for fn in
                  [handle.evaluate_frozen_f64_bytes, handle.evaluate_frozen_normals_f64_bytes]]
        return fresh, replay

    probes = []
    for h in [1e-5, 5e-6]:
        for k,e in enumerate(h*np.eye(len(x))):
            a,b = sample(x+e),sample(x-e)
            errors = [[error((u-v)/(2*h),j[k]) for u,v,j in zip(l,r,jac)] for l,r in zip(a,b)]
            probes.append(dict(h=h, name=NAMES[k], fresh=errors[0], frozen=errors[1]))
    return dict(primal=primal, projections=projections, probes=probes,
                ok=all(q["maximum"] < 1e-6 for q in projections)
                and all(max(q["fresh"]+q["frozen"]) < 1e-6 for q in probes))


def run(version):
    rows = []
    for r in json.loads((OUT/f"turn_rates{version}.json").read_text())["rows"]:
        a = attempt(lambda: check(np.array(r["x"])))
        print(r["x"][1], len(r["x"]), a["ok"], str(a.get("exception",""))[:150], flush=True)
        rows.append(dict(x=r["x"], **a))
    (OUT/f"turn_chart{version}.json").write_text(
        json.dumps(dict(environment=environment(), rows=rows), default=serialize,
                   allow_nan=False, indent=2)+"\n")
    return all(a["ok"] for a in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))
