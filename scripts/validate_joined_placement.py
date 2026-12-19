"""Independent placement, pose adjoints and display readback on the retained mesh."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from check_bore_study import require
from validate_drilled_rounds import matrix
from validate_joined_gradients import (accurate, cases, edit, independent, inspect, maximum,
                                       run, weight)


def placement(row):
    # Keep every X tilt beyond 90 degrees with nonzero world shifts.
    x = row["x"]
    return [126.+x[7]/2, -31.+x[8]/2, 2.75, -1.125, 3.25]


def request(row, proc, timing=False):
    x = edit(row)
    msg = dict(**row, path="", gradient=[x[4:7], x[9:12]], placement=placement(row), timing=timing)
    print(json.dumps(msg), file=proc.stdin, flush=True)
    return json.loads(proc.stdout.readline())


def placed(row, x):
    target = placement(row)
    y = x.copy()
    y[7:9] = target[:2]
    return independent(dict(shift=target[2:], gap=row["gap"]), y)


def pose_check(row, state, slot):
    p, n = np.array(state["p"]), np.array(state["n"])
    indices = np.array(state["i"]).reshape(-1, 3)
    x = row["x"]
    a, b, *shift = placement(row)
    previous = matrix([*x[:4], *x[7:9]])
    new = matrix([*x[:4], a, b])
    R = new @ previous.T
    p0, n0 = map(np.array, state["source"])
    expected = (p0-row["shift"]) @ R.T+shift
    normal = n0 @ R.T
    # Contrast with transport of the old f32 slots before widening.
    rounded = (p0.astype(np.float32).astype(float)-row["shift"]) @ R.T+shift
    error = [maximum(p-expected), maximum(n-normal)]
    out = p.astype(np.float32).astype(float)
    rebuilt = np.array(state["fresh"]["xyz"], dtype=np.float32).astype(float).reshape(-1, 3)
    nearest, match = cKDTree(rebuilt).query(out)
    same = (out.shape == rebuilt.shape and len(set(match)) == len(out))
    require(len(set(map(tuple, out))) == len(p), "duplicate f32 positions")
    e, f, g = out[indices].transpose(1, 0, 2)
    cross = np.cross(f-e, g-e)
    axes = cross/np.linalg.norm(cross, axis=1)[:, None]
    cos = float(np.min(np.sum(n.reshape(-1, 3, 3)*axes[:, None], axis=2)))
    # Volume rate from the actual triangle sum. Recenter by a constant
    # before evaluating each triple product to keep cancellation small.
    tri = p[indices]-p.mean(0)
    vol = np.cross(np.roll(tri, -1, axis=1), np.roll(tri, -2, axis=1))/6.
    fp, fn = weight(len(p), 0)+p/2048., weight(len(n), 11)+n/16.
    axes = (new[:, 0], np.array([0., 0., 1.]))
    probes = []
    for j, (rate, adjoint, fd) in enumerate(zip(state["rates"][6:], state["angle"]+state["translation"],
                                                state["fd"], strict=True)):
        dp, dn = map(np.array, rate)
        if j < 2:
            axis = axes[j]*np.pi/180.
            vp = np.cross(axis, expected-shift)
            vn = np.cross(axis, normal)
        else:
            vp = np.broadcast_to(np.eye(3)[j-2], p.shape)
            vn = np.zeros_like(n)
            require(not np.any(dn), "translation changed normals")
        direct = float(np.sum(fp*dp)+np.sum(fn*dn))
        ref = float(np.sum(fp*vp)+np.sum(fn*vn))
        probes.append(dict(errors=[maximum(dp-vp), maximum(dn-vn)], forward=direct, pull=adjoint,
                           reference=ref, volume=float((dp[indices]*vol).sum()), fd=fd))
    fixed = ~np.isin(np.arange(len(p0)), slot)
    require(np.count_nonzero(~fixed) == 384, "unexpected outer stock")
    stock_error = maximum((rounded-expected)[fixed])
    return dict(field=error, rounded_stock=stock_error, rounded=maximum(rounded-expected), cosine=cos, fresh_bijective=same,
                fresh_changed=state["fresh"]["changed"], fresh_max_mm=float(nearest.max()),
                fresh_identical=np.array_equal(out, rebuilt), collapse_refused=state["collapse_refused"],
                axes=probes)


def passes(state):
    q = state["placement"]
    return (accurate(state) and max(q["field"]) < 1e-7 and q["cosine"] > 0 and q["collapse_refused"]
            and q["fresh_bijective"] and q["fresh_max_mm"] < 2e-6 and len(q["axes"]) == 5
            and all(max(*r["errors"], abs(r["volume"]), abs(r["forward"]-r["pull"]),
                        abs(r["reference"]-r["pull"]), *r["fd"][0], *r["fd"][1]) < 1e-6
                    for r in q["axes"]))


def probe(row, proc):
    data = request(row, proc)
    refs = [placed(row, x) for x in (row["x"], edit(row))]
    ok = True
    for key in ("24", "48"):
        results = row[key] = []
        previous = None
        for state, ref in zip(data[key], refs, strict=True):
            columns = state["rates"]
            # Reuse the six tool gates in the new world frame.
            state["rates"] = state["rates"][:6]
            state["replay_us"] = state["place_us"]
            stats, previous = inspect(state, ref, previous)
            state["rates"] = columns
            stats["placement"] = pose_check(row, state, previous[1])
            stats["place_us"] = stats.pop("replay_us")
            results.append(stats)
            ok &= passes(stats)
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output, probe, cases) else 1)
