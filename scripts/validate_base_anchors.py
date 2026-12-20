"""Cross the angular bisectors of adjacent sampled stations on two equal bores."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_divider import pair
from validate_opening_replay import measure, replay, valid
from validate_three_bores import model


def sample(i):
    # Unit circular quadrant, from the axial toward the transverse direction.
    t = i/96.
    a, b, c = (1-t)**2, math.sqrt(2.)*(1-t)*t, t*t
    return (a+b)/(a+b+c), (c+b)/(a+b+c)


def placement(axis, station):
    x = pair(axis, .01, 0.)
    (a, b), (c, d) = sample(station), sample(station+1)
    x[12-axis] += (x[11+axis]-x[5+axis])*(b+d)/(a+c)
    return x


def cases():
    for axis, station, n in itertools.product((1, 0), range(19), (24, 48)):
        x = placement(axis, station)
        k = 12-axis
        yield dict(axis=axis, station=station, segments=n, x=x, parameter=k, half_mm=1e-6)


def check(row):
    p = model(row["x"], [0, 1, 2])
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    dt = torch.zeros_like(t)
    dt[row["parameter"]] = row["half_mm"]

    def mesh(u):
        return p.forward_with_normals(u, circle_segments=row["segments"], mesh_dtype=t.dtype, retain_handle=True)

    left, right = mesh(t-dt), mesh(t+dt)
    row["same_layout"] = left[-1].handle.same_mesh_layout(right[-1].handle)
    row["forward"] = replay(left, right, t+dt, "control")
    row["reverse"] = replay(right, left, t-dt, "control")
    row["fresh"] = [measure(*mesh[:4]) for mesh in (left, right)]
    row["rounded"] = [measure(v.float().double(), f, n, a) for v, f, n, a, *_ in (left, right)]
    f, g = left[1], right[1]
    if f.shape == g.shape:
        changed = (f != g).any(1)
        row["changed"] = int(changed.sum())
        row["base_only"] = all(bool((v[idx[changed].long(), 2] == 0.).all())
                               for v, idx, *_ in (left, right))
    return (row["same_layout"] and all(valid(q) for q in row["fresh"]+row["rounded"])
            and all(row[k]["ok"] and row[k]["same_signature"] for k in ("forward", "reverse")))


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
        if not row["ok"]:
            print(row["axis"], row["station"], row["segments"], row.get("changed"), row.get("error", ""), flush=True)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
