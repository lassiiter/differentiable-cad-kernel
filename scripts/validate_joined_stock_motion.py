"""Check native box and fillet motion on the retained, placed joined mesh."""

import argparse
import json
from pathlib import Path

import numpy as np

from check_bore_study import require
from validate_joined_gradients import identity, independent, K, maximum, weight
from validate_joined_stock import cohort, directions, matrix, mixed, reference, RES, run


def request(row, proc, timing=False):
    print(json.dumps(dict(**row, dimensions=mixed(row)[:4], path="", timing=timing)),
          file=proc.stdin, flush=True)
    return json.loads(proc.stdout.readline())


def outside(row, x, p, n, ids, slot, wall):
    """Use distances to the inset box to reconstruct exterior normals and rates."""
    size = np.array(x[:3])
    r = x[3]
    shape = row["scope"]
    high = p > size/2
    outer = np.ones(len(p), dtype=bool)
    outer[slot] = False
    rounded = outer.copy()
    if shape == "one":
        rounded &= ~high[:, :2].any(1)
    if shape == "plain":
        rounded[:] = False
    dims = 3 if shape == "all" else 2
    radial = np.zeros_like(p)
    if rounded.any():
        q = p[rounded, :dims]
        offset = q-np.clip(q, r, size[:dims]-r)
        radial[rounded, :dims] = offset/r
        require(maximum(np.linalg.norm(offset, axis=1)-r) < 1e-7, "radius")
    # For planar triangles all three points are on a common support.
    # On curved triangles use each point's own radial direction.
    faces = p[ids].reshape(-1, 3, 3)
    flat = (abs(faces-size) < 1e-8).all(1).astype(float)-(abs(faces) < 1e-8).all(1)
    expected = np.repeat(flat, 3, axis=0)
    curved = ~expected.any(1) & ~wall
    expected[curved] = radial[ids[curved]]
    normal = maximum(expected[~wall]-n[~wall])
    rates = np.zeros((4, *p.shape))
    for i in range(3):
        rates[i, :, i] = high[:, i]
    rates[:2, slot] = 0.
    rates[3, rounded, :dims] = radial[rounded, :dims]+np.where(high[rounded, :dims], -1., 1.)
    target = high*size+r*rates[3]
    return rates, normal, maximum(target[outer]-p[outer])


def inspect(row, x, state, ref, base):
    R = matrix([*x[:4], *x[7:9]])
    p, n = np.array(state["p"]), np.array(state["n"])
    local = (p-row["shift"]) @ R
    ids = np.array(state["i"])
    faces = np.repeat(state["faces"], 3)
    stations, _, cols = ref
    slot, corner, _ = identity(p, ids, faces, stations)
    wall = corner >= 0
    require(len(ids) == 6*len(p) == len(n) and wall.sum() == 1152, "shape")
    rates, normal, stock = outside(row, x, local, n @ R, ids, slot, wall)
    expected = rates @ R.T
    require(state["i"] == base["i"] and state["faces"] == base["faces"] and
            state["n"] == base["n"], "split normals or layout moved")
    delta = np.subtract(x[:4], row["x"][:4])
    transported = np.array(base["p"])+np.tensordot(delta, expected, axes=1)
    errors = [normal, stock, maximum(p-transported), maximum(n[wall]-stations[corner[wall], 3:]),
              maximum(p[slot]-stations[:, :3]), *state["fresh"]]
    fp = weight(len(p), 0)+p/2048.
    fn = weight(len(n), 11)+n/16.
    torque = np.cross(p-row["shift"], fp).sum(0)+np.cross(n, fn).sum(0)
    angles = np.array([R[:, 0], [0., 0., 1.]]) @ torque*np.pi/180.
    pose_error = max(maximum(angles-state["angles"]), maximum(fp.sum(0)-state["shift"]))
    # Contract independent complex-step wall columns after stock edits.
    unique = np.delete(np.arange(2*K), (K-1, 2*K-1))
    force = fp[slot[unique]]+fp[slot[unique+2*K]]
    tools = [float((force*cs[unique, :3]).sum()+(fn[wall]*cs[corner[wall], 3:]).sum())
             for _, cs, _, _ in cols]
    tool_error = maximum(np.ravel(state["tools"])-tools)
    fresh_error = maximum(np.array(state["tools"])-state["fresh_tools"])
    tri = ids.reshape(-1, 3)
    q = p[tri]-p.mean(0)
    dual = np.cross(np.roll(q, -1, axis=1), np.roll(q, -2, axis=1))/6.
    exact = reference(row["scope"], x, row["shift"])["gradient"]
    profiles = []
    require(len(state["pull"]) == 4 and (row["scope"] != "plain" or state["pull"][3] == 0.), "radius")
    for i, values, fd in zip(directions(row), state["rates"], state["fd"], strict=True):
        dp = np.asarray(values)
        profiles.append(dict(parameter=i, velocity=maximum(dp-expected[i]), fd=fd, pull=state["pull"][i],
                             forward=float((dp*fp).sum()), reference=float((expected[i]*fp).sum()),
                             slope=float((dp[tri]*dual).sum()), exact=exact[i]))
    return dict(vertices=len(p), errors=errors, pose_error=pose_error, tool_error=tool_error,
                fresh_error=fresh_error, profiles=profiles, push_us=state["push_us"],
                replay_us=state["replay_us"], pull_us=state["pull_us"])


def passes(state, n):
    return (max(state["errors"]) < 1e-7 and
            max(state["tool_error"], state["pose_error"], state["fresh_error"]) < 1e-6 and
            all(max(p["velocity"], abs(p["pull"]-p["reference"]), abs(p["pull"]-p["forward"]),
                    *p["fd"][0], *p["fd"][1]) < 1e-6 and
                (n == "24" or abs(p["slope"]-p["exact"]) < .01*max(1., abs(p["exact"])))
                for p in state["profiles"]))


def probe(row, proc):
    result = request(row, proc)
    ok = True
    inputs = [(x, independent(row, x)) for x in (row["x"], mixed(row))]
    for n in RES:
        q = result[n]
        states = [inspect(row, x, s, ref, q["states"][0])
                  for s, (x, ref) in zip(q["states"], inputs, strict=True)]
        row[n] = dict(capture_us=q["capture_us"], guards=q["guards"], states=states)
        ok &= q["guards"] and all(passes(s, n) for s in states)
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output, probe, cohort) else 1)
