"""Compare moving open shells with independently transformed corners and axis normals."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import random
import subprocess
import tempfile

import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from probe_shell_replay import corners
from validate_loft_motion import vectors
from validate_opening_replay import measure, valid
from validate_shell_faces import FACES, reference, stocks
from validate_spline_exchange import compare

SEED = 952613


def cases(reserved):
    if not reserved:
        for x, pose in stocks(False):
            yield [*x, *pose, 5., -7., 3.]
        return
    rng = random.Random(SEED)
    for _ in range(12):
        yield [*[rng.uniform(10, 40) for _ in range(3)], rng.uniform(.5, 2.),
               rng.uniform(-70, 70), rng.uniform(-90, 90),
               *[rng.uniform(-20, 20) for _ in range(3)]]


def build(x, side):
    m = dc.Model()
    a, b, c, t, rx, rz, dx, dy, dz = [m.param(k, v) for k, v in zip("abctuvxyz", x, strict=True)]
    body = m.cube(a, b, c).rotate(rx, 0., 0.).rotate(0., 0., rz).translate(dx, dy, dz)
    return m.compile(body.shell_open(t, [{"name": "n0:"+FACES[side]}]))


def exact(x, side):
    # Right-handed rotations. Preserve imaginary perturbations of angles.
    a, b = x[4:6]*(np.pi/180.)
    c, d = np.cos([a, b])
    s, t = np.sin([a, b])
    rx = np.array([[1., 0., 0.], [0., c, -s], [0., s, c]])
    rz = np.array([[d, -t, 0.], [t, d, 0.], [0., 0., 1.]])
    axes = (rz @ rx).T
    points = corners(x[:4], (0., 0.), side) @ axes + x[6:]
    return points, np.vstack((axes, -axes))


def check(row, path, probe_h):
    x = np.array(row["x"])
    side = row["id"] % 6
    p = build(x, side)
    for label, y in (("step", x), ("edit", x+[.25, -.1, .15, .1, 2., -3., 1., 1., -2.])):
        volume, center = reference(y[:4], y[4:6], side)
        row[label] = compare(p.export_step(y.tolist(), path), volume, center+y[6:])
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, mesh_dtype=u.dtype, retain_handle=True, probe_h=probe_h)

    v, f, n, attr, _, meta = sample(theta)
    handle = meta.handle
    row["seeding"] = handle.analytical_seeding_stats(probe_h)
    row["mesh"] = measure(v.detach(), f, n.detach(), attr)
    ref, axes = exact(x, side)
    vi = torch.cdist(v.detach(), torch.from_numpy(ref)).argmin(1).numpy()
    ni = torch.cdist(n.detach(), torch.from_numpy(axes)).argmin(1).numpy()
    if len(v) != 16 or len(set(vi)) != 16 or len(set(ni)) != 6:
        raise ValueError("shell does not contain all corners and normal directions")
    errors = {}

    def compare_error(key, a, b):
        value = float(np.max(np.abs(a-b)))
        if not np.isfinite(value):
            raise ValueError(key)
        errors[key] = max(errors.get(key, 0.), value)

    compare_error("corners_mm", v.detach().numpy(), ref[vi])
    compare_error("normals", n.detach().numpy(), axes[ni])
    gen = torch.Generator().manual_seed(217)
    w, z = [torch.randn(u.shape, dtype=u.dtype, generator=gen)/len(u) for u in (v, n)]
    i, j, k = v[f.long()].unbind(1)
    vol = (i*torch.cross(j, k, dim=1)).sum()/6
    grad, = torch.autograd.grad(vol, theta, retain_graph=True)
    gv, = torch.autograd.grad((v*w).sum(), theta, retain_graph=True)
    gn, = torch.autograd.grad((n*z).sum(), theta)
    expected = reference(x[:4], x[4:6], side)[0]
    row["volume_rel"] = abs(vol.item()/expected-1)
    row["volume_gradient"] = grad.tolist()
    row["position_reverse"] = gv.tolist()
    row["normal_reverse"] = gn.tolist()
    row["motion"] = errors
    row["signed_edits"] = 0
    for r, direction in enumerate(np.eye(9)):
        perturbed = x+1e-20j*direction
        dv, dn = [a.imag/1e-20 for a in exact(perturbed, side)]
        dv, dn = dv[vi], dn[ni]
        if r < 4:
            dg = reference(perturbed[:4], x[4:6], side)[0].imag/1e-20
            compare_error("volume_gradient_rel", grad[r].item()/dg, 1.)
        else:
            compare_error("pose_volume_gradient", grad[r].item(), 0.)
        velocity = vectors(handle.forward_velocities_bytes(r, probe_h)).numpy()
        compare_error("velocity", velocity, dv)
        compare_error("formula_rv", gv[r].item(), (dv*w.numpy()).sum())
        compare_error("formula_rn", gn[r].item(), (dn*z.numpy()).sum())
        for h in (1e-5, 5e-6):
            fresh, frozen = [], []
            for sign in (1, -1):
                u = torch.from_numpy(x+sign*h*direction)
                a, g, b, indices, _, other = sample(u)
                if not handle.same_mesh_layout(other.handle):
                    raise ValueError(f"layout change at {r=} {h=} {sign=}")
                q = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
                normals = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
                if not valid(measure(a, g, b, indices)) or not valid(measure(q, f, normals, attr)):
                    raise ValueError(f"invalid mesh at {r=} {h=} {sign=}")
                fresh.append((a.numpy(), b.numpy()))
                frozen.append((q.numpy(), normals.numpy()))
                row["signed_edits"] += 1
            for label, (plus, minus) in (("fresh", fresh), ("frozen", frozen)):
                av, an = [(a-b)/(2*h) for a, b in zip(plus, minus, strict=True)]
                compare_error(label+"_dv", av, dv)
                compare_error(label+"_dn", an, dn)
                compare_error(label+"_forward", velocity, av)
                compare_error(label+"_rv", gv[r].item(), (av*w.numpy()).sum())
                compare_error(label+"_rn", gn[r].item(), (an*z.numpy()).sum())
    row["accuracy"] = bool(row["step"]["ok"] and row["edit"]["ok"] and valid(row["mesh"])
                           and max(row["volume_rel"], *errors.values()) < 1e-6)
    return row["accuracy"] and not any(row["seeding"][k] for k in ("local_probe_steps", "full_fallback_params"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--probe-h", type=float, default=1e-6)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), seed=SEED if args.reserved else None,
                  probe_h=args.probe_h, rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, x in enumerate(cases(args.reserved)):
            row = dict(id=i, x=x, face=FACES[i % 6], ok=False)
            try:
                row["ok"] = check(row, Path(tmp)/"box.step", args.probe_h)
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(i, row["ok"], row.get("accuracy"), row.get("error", ""), flush=True)
    raise SystemExit(int(not all(row["ok"] for row in report["rows"])))
