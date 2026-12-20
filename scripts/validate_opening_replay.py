"""Check both directions of center edits across through-cut grid transitions."""

import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess

import torch

import solidgrad._solidgrad
from validate_roof_cuts import model

SEED = 971362


def cases(reserved):
    if not reserved:
        for n in (24, 48):
            for name, gap in (("ray", 12/128), ("band", 24/(n+2)**2),
                              ("control", .003), ("near", 2.1e-5)):
                yield name, n, "right", [8., 2., 2., 2., 2., 10.-gap, 5., 2., 0., 0.], 1e-5
        return
    rng = random.Random(SEED)
    for i in range(16):
        side = ("right", "top", "left", "bottom")[i % 4]
        stock = [rng.uniform(6, 10), *(rng.uniform(-2, 2) for _ in range(4))]
        r, offset = rng.uniform(1.3, 2.2), rng.uniform(-1, 1)
        rx, rz = rng.uniform(-55, 55), rng.uniform(-55, 55)
        start, finish = rng.uniform(3e-5, 9e-5), rng.uniform(1.01e-5, 1.15e-5)
        half = (start-finish)/2
        for name, gap in (("near", finish+half), ("control", .003)):
            cx = {"right": 12-r-gap, "left": r+gap}.get(side, 6+offset)
            cy = {"top": 10-r-gap, "bottom": r+gap}.get(side, 5+offset)
            for n in (24, 48):
                yield name, n, side, [*stock, cx, cy, r, rx, rz], half


def measure(v, f, normals, attrs):
    a, b, c = v[f.long()].unbind(1)
    tri = torch.cross(b-a, c-a, dim=1)
    length = tri.norm(dim=1)
    cosine = (tri[:, None]*normals[attrs.long()]).sum(-1)/length.clamp_min(1e-300)[:, None]
    edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
    ids = edges[:, 0]*len(v)+edges[:, 1]
    rev = edges[:, 1]*len(v)+edges[:, 0]
    return dict(vertices=len(v), triangles=len(f), signed_mm3=float((a*tri).sum()/6),
                closed=torch.equal(ids.sort().values, rev.sort().values) and len(ids.unique()) == len(ids),
                min_cos=float(cosine.min()), min_area_mm2=float(length.min()/2),
                disagree=int((cosine <= 0.).any(1).sum()))


def valid(data):
    return data["closed"] and data["min_cos"] > 0. and data["signed_mm3"] > 0.


def replay(source, dest, theta, name):
    _, f, _, attrs, _, m = source
    fresh, g, normals, idx, _, b = dest
    same = torch.equal(f, g) and torch.equal(attrs, idx)
    result = dict(same_indices=same, same_signature=m.signature == b.signature, ok=False)
    samples = {}
    errors = {}
    for kind, fn in (("positions", m.handle.evaluate_frozen_f64_bytes),
                     ("normals", m.handle.evaluate_frozen_normals_f64_bytes)):
        try:
            data = fn(theta.tolist())
            samples[kind] = torch.frombuffer(bytearray(data), dtype=theta.dtype).reshape(-1, 3)
        except Exception as exc:
            errors[kind] = repr(exc)[:400]
    if errors:
        result.update(errors=errors, ok=name != "control" and len(errors) == 2
                      and all("recapture" in e.lower() for e in errors.values()))
    else:
        z, h = samples["positions"], samples["normals"]
        result["mesh"] = measure(z, f, h, attrs)
        if same and z.shape == fresh.shape and h.shape == normals.shape:
            result.update(position_mm=float((fresh-z).abs().max()),
                          normal=float((normals-h).abs().max()))
        # The two layout switches can have a different valid discretization.
        aligned = same and result.get("position_mm", 1.) < 1e-7 and result.get("normal", 1.) < 1e-7
        result["ok"] = valid(result["mesh"]) and (aligned or name in ("ray", "band"))
    return result


def check(row):
    p = model(row["x"], row["circle"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    dt = torch.zeros_like(t)
    side = row["side"]
    dt[5 if side in ("left", "right") else 6] = row["half_mm"] * (1 if side in ("right", "top") else -1)
    a, b = [p.forward_with_normals(u, circle_segments=row["segments"], mesh_dtype=t.dtype,
                                   retain_handle=True) for u in (t-dt, t+dt)]
    row.update(start=measure(*a[:4]), finish=measure(*b[:4]),
               forward=replay(a, b, t+dt, row["case"]), reverse=replay(b, a, t-dt, row["case"]))
    return (valid(row["start"]) and valid(row["finish"])
            and all(row[d]["same_signature"] and row[d]["ok"] for d in ("forward", "reverse")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  seed=SEED if args.reserved else None, rows=[])
    for i, (name, n, side, x, half) in enumerate(cases(args.reserved)):
        for circle in (False, True):
            row = dict(id=i, case=name, segments=n, side=side, x=x, half_mm=half, circle=circle, ok=False)
            try:
                row["ok"] = check(row)
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(i, circle, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
