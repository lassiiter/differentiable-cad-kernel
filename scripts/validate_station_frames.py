"""Separate the motion of successive corners and their two extrusion endpoints."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad
import solidgrad._solidgrad
from probe_prism_slide import vectors
from validate_opening_replay import measure, valid


def cases():
    for i, (hole, sign, transform) in enumerate(itertools.product(
            (False, True), (-1, 1), ("rotate", "axis", "scale", "mirror"))):
        yield dict(id=i, hole=hole, transform=transform, x=[3., 6., .7, sign*8., .21, 2.5, 32.])


def rings(a, b, hole, bend=0.):
    profile = [(0., 0.), (a, bend), (b, 0.-bend), (10., 0.), (10., 7.), (0., 7.)]
    if hole:
        return [(-2., -2.), (12., -2.), (12., 9.), (-2., 9.)], [profile]
    return profile, []


def build(r, *, bend=0.):
    m = solidgrad.Model()
    a, b, dx, h, tilt, tx, angle = [m.param(k, x) for k, x in zip(
        ("a", "b", "dx", "h", "tilt", "tx", "angle"), r["x"], strict=True)]
    outer, holes = rings(a, b, r["hole"], bend)
    solid = m.extrude(outer, (dx, -.3, h), origin=(tx, 0., 1.), x_dir=(1., 0., tilt), holes=holes)
    if r["transform"] == "mirror":
        solid = solid.mirror((1., 0., 0.), (1., 0., 0.))
    if r["transform"] == "scale":
        solid = solid.scale(1.1, .9, 1.25)
    if r["transform"] == "axis":
        solid = solid.rotate_axis((0., 0., 1.), angle, origin=(1., 2., 0.))
    else:
        solid = solid.rotate(0., 0., angle)
    return m.compile(solid)


def reference(r, x):
    a, b, dx, h, tilt, tx, angle = x
    outer, holes = rings(a, b, r["hole"])
    u, v = np.array(outer+sum(holes, [])).T
    u /= np.sqrt(1+tilt**2)
    base = np.stack([tx+u, v, 1+u*tilt], axis=1)
    q = np.concatenate([base, base+[dx, -.3, h]])
    if r["transform"] == "mirror":
        q[:, 0] = 2-q[:, 0]
    if r["transform"] == "scale":
        q *= [1.1, .9, 1.25]
    origin = np.array([1., 2., 0.]) if r["transform"] == "axis" else np.zeros(3)
    c, s = np.cos(angle*np.pi/180), np.sin(angle*np.pi/180)
    return (q-origin) @ np.array([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]])+origin


def check(r):
    p = build(r)
    x = np.array(r["x"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        v, f, n, a, _, meta = p.forward_with_normals(u, mesh_dtype=u.dtype, retain_handle=True)
        if not valid(measure(v.detach(), f, n.detach(), a)):
            raise ValueError("invalid mesh")
        return v, n, meta.handle

    v, n, base = sample(t)
    r["seeding"] = base.analytical_seeding_stats()
    points = reference(r, x)
    distances = np.linalg.norm(v.detach().numpy()[:, None]-points, axis=2)
    indices = distances.argmin(axis=1)
    r["position_mm"] = float(distances.min(axis=1).max())
    if len(v) != len(points) or len(np.unique(indices)) != len(v) or r["position_mm"] >= 1e-9:
        raise ValueError("station correspondence failed")
    dv = np.stack([reference(r, x+1e-20j*e)[indices].imag/1e-20 for e in np.eye(len(x))])
    vel = np.stack([vectors(base.forward_velocities_bytes(i, 1e-6)) for i in range(len(x))])
    r["velocity_error"] = float(abs(vel-dv).max())
    rng = np.random.default_rng(10081+r["id"])
    r["loads"] = []
    for top, j in itertools.product((False, True), (0, 1)):
        station = (len(v)//2 if top else 0)+(5 if r["hole"] else 1)+j
        k = int(np.flatnonzero(indices == station)[0])
        w = torch.tensor(rng.normal(size=3))
        grad, = torch.autograd.grad(v[k]@w, t, retain_graph=True)
        err = lambda rates: float(abs(grad.numpy()-rates[:, k]@w.numpy()).max())
        r["loads"].append(dict(top=top, station=j, reverse=err(dv), adjoint=err(vel)))
    w = torch.tensor(rng.normal(size=n.shape)/len(n))
    gn, = torch.autograd.grad((n*w).sum(), t)
    r["directions"] = []
    for i, e in enumerate(torch.eye(len(x), dtype=t.dtype)):
        for step in (1e-5, 5e-6):
            q = dict(i=i, step=step)
            ends = []
            for sign in (1., -1.):
                u = t.detach()+sign*step*e
                a, b, fresh = sample(u)
                if not base.same_mesh_layout(fresh):
                    raise ValueError(f"mesh layout changed at {i}, {sign*step}")
                ends.append([a.numpy(), b.numpy(), vectors(base.evaluate_frozen_f64_bytes(u.tolist())),
                             vectors(base.evaluate_frozen_normals_f64_bytes(u.tolist()))])
            dp, dn, fp, fn = [(a-b)/(2*step) for a, b in zip(*ends, strict=True)]
            for key, pos, normal in (("fresh", dp, dn), ("frozen", fp, fn)):
                q[key] = float(abs(pos-vel[i]).max())
                q[key+"_normal"] = abs(gn[i].item()-float((normal*w.numpy()).sum()))
            r["directions"].append(q)
    return passed(r)


def passed(r):
    return (r["seeding"]["local_probe_steps"] == r["seeding"]["full_fallback_params"] == 0
            and r["position_mm"] < 1e-9 and r["velocity_error"] < 1e-6
            and len(r["loads"]) == 4 and all(q["reverse"] < 1e-6 and q["adjoint"] < 1e-9 for q in r["loads"])
            and len(r["directions"]) == 2*len(r["x"])
            and all(max(q[k] for k in ("fresh", "frozen", "fresh_normal", "frozen_normal")) < 1e-6
                    for q in r["directions"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for row in cases():
        try:
            row["ok"] = check(row)
        except Exception as exc:
            row.update(error=repr(exc)[:300], ok=False)
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(row["id"], row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
