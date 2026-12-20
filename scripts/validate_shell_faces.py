"""Compare open-box face references, volume gradients, local motion and STEP centroids."""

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
from validate_loft_motion import motion_errors
from validate_opening_replay import measure, valid
from validate_spline_exchange import compare

SEED = 683971
FACES = ("left", "right", "front", "back", "bottom", "top")


def stocks(reserved):
    rng = random.Random(SEED)
    for i in range(12):
        if reserved:
            yield [rng.uniform(10, 40) for _ in range(3)]+[rng.uniform(.5, 2.)], [
                rng.uniform(-70, 70), rng.uniform(-90, 90)]
        else:
            yield [30., 24., 12., 1.5], ([27., -43.] if i >= 6 else [0., 0.])


def rotation(pose):
    a, b = np.deg2rad(pose)
    c, d = np.cos([a, b])
    s, t = np.sin([a, b])
    return np.array([[d, -t*c, t*s], [t, d*c, -d*s], [0., s, c]])


def direction(side):
    return (1 if side % 2 else -1)*np.eye(3)[side//2]


def reference(x, pose, side):
    # Remove a void whose center shifts half a thickness toward the opening.
    dims, t = np.array(x[:3]), x[3]
    normal = direction(side)
    full, void = dims.prod(), (dims-(2-abs(normal))*t).prod()
    amount = full-void
    center = dims/2-normal*t*void/(2*amount)
    return amount, rotation(pose) @ center


def model(x, pose, side, mode):
    m = dc.Model()
    a, b, c, t = [m.param(name, v) for name, v in zip("abct", x, strict=True)]
    box = m.cube(a, b, c).rotate(pose[0], 0., 0.).rotate(0., 0., pose[1])
    n = direction(side)
    r = rotation(pose)
    selector = {"normal": (r @ n * (1+side)).tolist()}
    if mode == "point":
        selector["point"] = (r @ (np.array(x[:3])*(1+n)/2)).tolist()
    elif mode == "name":
        selector = {"name": "n0:"+FACES[side]}
    return m.compile(box.shell_open(t, [selector]))


def check(row, path, probe_h=1e-6):
    x, pose, side = row["x"], row["pose"], row["id"] % 6
    p = model(x, pose, side, row["mode"])
    y = [x[0]+.25, x[1]-.1, x[2]+.15, x[3]+.1]
    for key, u in (("step", x), ("edit", y)):
        try:
            row[key] = compare(p.export_step(u, path), *reference(u, pose, side))
        except Exception as exc:
            row[key] = dict(ok=False, error=repr(exc)[:400])
    expected = reference(x, pose, side)[0]
    grad = np.array([reference(x+1e-20j*e, pose, side)[0].imag/1e-20 for e in np.eye(4)])
    row.update(expected_mm3=float(expected), expected_gradient=grad.tolist())
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    base = None

    def sample(u):
        nonlocal base
        v, f, n, a, _, meta = p.forward_with_normals(
            u, circle_segments=24, mesh_dtype=u.dtype, retain_handle=True, probe_h=probe_h)
        if u is t:
            base = meta.handle
            if hasattr(base, "analytical_seeding_stats"):
                row["seeding"] = base.analytical_seeding_stats(probe_h)
            row["mesh"] = measure(v.detach(), f, n.detach(), a)
            i, j, k = v[f.long()].unbind(1)
            vol = (i*torch.cross(j, k, dim=1)).sum()/6
            g, = torch.autograd.grad(vol, t, retain_graph=True)
            row.update(volume_rel=abs(vol.item()/expected-1), gradient=g.tolist(),
                       gradient_rel=float(np.max(np.abs(g.detach().numpy()/grad-1))))
        elif not base.same_mesh_layout(meta.handle):
            raise ValueError("changed position indices, normal indices or face ownership")
        return v, f, n, meta

    row["differences"] = motion_errors(sample, t, *sample(t), probe_h=probe_h)
    return bool(row["step"]["ok"] and row["edit"]["ok"] and valid(row["mesh"])
                and max(row["volume_rel"], row["gradient_rel"]) < 1e-6
                and all(v < 1e-6 for d in row["differences"] for k, v in d.items() if k != "delta"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--probe-h", type=float, default=1e-6)
    args = parser.parse_args()
    report = dict(probe_h=args.probe_h,
                  revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), seed=SEED if args.reserved else None, rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, (x, pose) in enumerate(stocks(args.reserved)):
            for mode in ("name", "point", "normal"):
                row = dict(id=i, x=x, pose=pose, mode=mode, face=FACES[i % 6], ok=False)
                try:
                    row["ok"] = check(row, Path(tmp)/"box.step", args.probe_h)
                except Exception as exc:
                    row["error"] = repr(exc)[:400]
                report["rows"].append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(i, mode, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(row["ok"] for row in report["rows"])))
