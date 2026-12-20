"""Track editable vertices along nearly straight spans of outer and inner loops."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import random
import subprocess

import numpy as np
import torch

import solidgrad
import solidgrad._solidgrad
from probe_prism_slide import OFFSETS, vectors
from validate_opening_replay import measure, valid


SEED = 683729
ADDITIONAL = 462113


def cases(confirmation=False, seed=SEED):
    if confirmation:
        rng = random.Random(seed)
        for i in range(24):
            yield dict(id=i, hole=i%2 == 1, tilted=True, reverse=i%4 >= 2,
                       scale=10**rng.uniform(-1, 2), angle=rng.uniform(-150., 150.),
                       bend=(-1 if i%3 == 0 else 1)*10**rng.uniform(-8, -5))
        return
    for i, (hole, tilted, reverse, scale, bend) in enumerate(itertools.product(
            (False, True), (False, True), (False, True), (.1, 1., 100.), (0., 1e-6, 1e-4))):
        yield dict(id=i, hole=hole, tilted=tilted, reverse=reverse, scale=scale, bend=bend)


def offsets():
    for i, y in enumerate(OFFSETS):
        yield dict(id=i, hole=False, tilted=False, reverse=False, scale=1., bend=y)


def build(r):
    s = r["scale"]
    x, y = 4*s, r["bend"]*s
    m = solidgrad.Model()
    k = m.param("station", x)
    profile = [(0., 0.), (k, y), (10*s, 0.), (10*s, 7*s), (0., 7*s)]
    if r["reverse"]:
        profile.reverse()
    box = [(-2*s, -2*s), (12*s, -2*s), (12*s, 9*s), (-2*s, 9*s)]
    delta = np.array([.7 if r["tilted"] else 0., -.3 if r["tilted"] else 0., -8. if r["reverse"] else 8.])*s
    solid = m.extrude(box if r["hole"] else profile, delta.tolist(), holes=[profile] if r["hole"] else [])
    angle = r.get("angle", 29. if r["tilted"] else 0.)
    if angle:
        solid = solid.rotate(0., 0., angle)
    p = m.compile(solid)
    return p, x, y, delta, angle


def check(r):
    s = r["scale"]
    p, x, y, delta, angle = build(r)
    c, z = np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))
    turn = np.array([[c, z, 0.], [-z, c, 0.], [0., 0., 1.]])
    expected = (np.array([x, y, 0.])+np.stack([np.zeros(3), delta])) @ turn
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        v, f, n, a, _, meta = p.forward_with_normals(u, mesh_dtype=u.dtype, retain_handle=True)
        if not valid(measure(v.detach(), f, n.detach(), a)):
            raise ValueError("invalid mesh")
        return v, n, meta.handle

    v, n, base = sample(t)
    target = np.zeros_like(v.detach().numpy())
    for station in expected:
        mask = np.linalg.norm(v.detach().numpy()-station, axis=1) < 1e-9*s
        if mask.sum() != 1:
            raise ValueError("ambiguous or missing station")
        target[mask] = turn[0]
    rng = np.random.default_rng(6731+r["id"])
    w = torch.tensor(target/2.)
    b = torch.tensor(rng.normal(size=n.shape)/len(n))
    r["seeding"] = base.analytical_seeding_stats()
    r["edits"] = []
    for h in (1e-5, 5e-6):
        ends = []
        for sign in (1., -1.):
            u = t.detach()+sign*h
            pos, normals, fresh = sample(u)
            if not fresh.same_mesh_layout(base):
                raise ValueError("changed mesh layout")
            ends.append([pos.numpy(), normals.numpy(), vectors(base.evaluate_frozen_f64_bytes(u.tolist())),
                         vectors(base.evaluate_frozen_normals_f64_bytes(u.tolist()))])
        dv, dn, fv, fn = [(a-b)/(2*h) for a, b in zip(*ends, strict=True)]
        r["edits"].append(dict(h=h, fresh=float(abs(dv-target).max()), frozen=float(abs(fv-target).max()),
                               normal=float((b*torch.from_numpy(dn)).sum()), normal_frozen=float((b*torch.from_numpy(fn)).sum())))
    velocity = vectors(base.forward_velocities_bytes(0, 1e-6))
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((n*b).sum(), t)
    r.update(velocity_error=float(abs(velocity-target).max()), gradient=gv.item(), normal=gn.item(),
             adjoint_error=abs(gv.item()-float((w*torch.tensor(velocity)).sum())))
    return passed(r)


def passed(r):
    return (r["velocity_error"] < 1e-6 and abs(r["gradient"]-1) < 1e-6 and r["adjoint_error"] < 1e-9
            and r["seeding"]["local_probe_steps"] == r["seeding"]["full_fallback_params"] == 0
            and [q["h"] for q in r["edits"]] == [1e-5, 5e-6]
            and all(max(q["fresh"], q["frozen"], abs(r["normal"]-q["normal"]),
                        abs(r["normal"]-q["normal_frozen"])) < 1e-6 for q in r["edits"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--confirmation", dest="seed", action="store_const", const=SEED)
    choice.add_argument("--additional", dest="seed", action="store_const", const=ADDITIONAL)
    choice.add_argument("--offsets", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    if args.seed is not None:
        report["seed"] = args.seed
    for row in offsets() if args.offsets else cases(args.seed is not None, args.seed or SEED):
        try:
            row["ok"] = check(row)
        except Exception as exc:
            row.update(error=repr(exc)[:300], ok=False)
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(row["id"], row["ok"], row.get("error", ""))
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
