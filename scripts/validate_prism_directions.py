"""Independent prism corners, split normals and mixed motion for the cap studies."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad._solidgrad
from validate_loft_motion import vectors
from validate_opening_replay import measure, valid
from validate_polygon_extrusion import cases, model, SEED, CONFIRMATION


def corners(x, kind):
    w, d, dx, dy, h, offset, tilt, rx, rz = x[:9]
    outline = [(0., 0.), (w, 0.)]
    if kind != "box":
        outline.extend([(w, x[9]), (6., x[9]), (6., d)])
    else:
        outline.append((w, d))
    outline.append((0., d))
    if kind in ("one", "two"):
        cx, side = x[10:]
        for a in ([cx, w-cx] if kind == "two" else [cx]):
            outline.extend((a+i*side, 2+j*side) for i in (-1, 1) for j in (-1, 1))
    u, v = np.array(outline).T
    u = u/np.sqrt(1+tilt*tilt)
    start = np.stack([u+offset, v-1, 2+u*tilt], axis=1)
    px, py, pz = np.concatenate((start, start+[dx, dy, h])).T
    sa, sb = np.sin(np.array([rx, rz])*np.pi/180)
    ca, cb = np.cos(np.array([rx, rz])*np.pi/180)
    py, pz = ca*py-sa*pz, sa*py+ca*pz
    return np.stack([cb*px-sb*py, sb*px+cb*py, pz], axis=1)


def check(r):
    program = model(r)
    x = np.array(r["x"])
    t = program.initial_theta(dtype=torch.float64, requires_grad=True)
    rng = np.random.default_rng(9071+r["id"])
    d = rng.normal(size=len(x))
    d /= np.linalg.norm(d)
    direction = torch.tensor(d)
    r["direction"] = d.tolist()

    def sample(u, probe=1e-6):
        return program.forward_with_normals(u, circle_segments=32, probe_h=probe,
                                            mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t.detach())
    ref = corners(x, r["kind"])
    distance = np.linalg.norm(v.numpy()[:, None]-ref, axis=2)
    index = distance.argmin(axis=1)
    if len(index) != len(ref) or len(np.unique(index)) != len(ref) or distance.min(axis=1).max() >= 1e-9:
        raise ValueError("corners do not match one to one")

    def evaluate(y):
        points = corners(y, r["kind"])[index]
        # A planar face has one direction for all its triangle corners.
        # Normalize with the analytic dot product for complex steps.
        p, q, z = points[f.numpy()].transpose(1, 0, 2)
        tri = np.cross(q-p, z-p)
        unit = tri/np.sqrt((tri*tri).sum(axis=1, keepdims=True))
        normals = np.zeros(n.shape, dtype=y.dtype)
        np.add.at(normals, a.numpy(), unit[:, None])
        normals /= np.sqrt((normals*normals).sum(axis=1, keepdims=True))
        return points, normals

    points, normals = evaluate(x)
    r["position_mm"] = float(abs(points-v.numpy()).max())
    r["normal"] = float(abs(normals-n.numpy()).max())
    w, z = [torch.tensor(rng.normal(size=u.shape)/len(u)) for u in (v, n)]
    rates = [evaluate(x+1e-20j*e) for e in np.eye(len(x))]
    dv, dn = [torch.from_numpy(np.stack(values).imag/1e-20) for values in zip(*rates)]
    target = (dv*w).sum((1, 2))
    target_normal = (dn*z).sum((1, 2))
    r["probes"] = []
    for probe in (1e-4, 1e-8, 1e-6):
        pv, _, pn, _, _, m = sample(t, probe)
        handle = m.handle
        gv, = torch.autograd.grad((pv*w).sum(), t, retain_graph=True)
        gn, = torch.autograd.grad((pn*z).sum(), t)
        vel = torch.stack([vectors(handle.forward_velocities_bytes(i, probe)) for i in range(len(x))])
        mixed = torch.einsum("i,ijk->jk", direction, vel)
        errors = dict(velocity=float((vel-dv).abs().max()), reverse=float((gv-target).abs().max()),
                      normal=float((gn-target_normal).abs().max()),
                      adjoint=float(abs(gv@direction-(mixed*w).sum())))
        r["probes"].append(dict(probe=probe, errors=errors, seeding=handle.analytical_seeding_stats(probe)))
    r["mixed"] = []
    for h in (1e-5, 5e-6):
        ends = []
        for sign in (1, -1):
            u = t.detach()+sign*h*direction
            p, g, q, b, _, fresh = sample(u)
            if not (meta.handle.same_mesh_layout(fresh.handle) and valid(measure(p, g, q, b))):
                raise ValueError("invalid mixed edit or layout change")
            fp = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
            fn = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
            if not valid(measure(fp, f, fn, a)):
                raise ValueError("invalid mixed replay")
            ends.append((p, q, fp, fn))
        dp, dz, fp, fn = [(plus-minus)/(2*h) for plus, minus in zip(*ends)]
        errors = {}
        for name, pos, norm in (("fresh", dp, dz), ("frozen", fp, fn)):
            errors[name+"_velocity"] = float((pos-mixed).abs().max())
            errors[name+"_reverse"] = float(abs(gv@direction-(w*pos).sum()))
            errors[name+"_normal"] = float(abs(gn@direction-(z*norm).sum()))
        r["mixed"].append(dict(h=h, errors=errors))
    return (r["position_mm"] < 1e-9 and r["normal"] < 1e-9
            and all(max(p["errors"].values()) < 1e-6 for p in r["probes"]+r["mixed"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    seeds = (CONFIRMATION,) if args.confirmation else (None, SEED)
    for seed in seeds:
        for r in cases(seed is not None, seed or SEED):
            r["seed"] = seed
            try:
                r["ok"] = check(r)
            except Exception as exc:
                r.update(ok=False, error=repr(exc)[:320])
            report["rows"].append(r)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(r["seed"], r["id"], r["ok"], r.get("error", ""), flush=True)
    raise SystemExit(int(len(report["rows"]) != 24*len(seeds) or not all(r["ok"] for r in report["rows"])))
