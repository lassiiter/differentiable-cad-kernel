"""Validate placed, indexed velocities and reverse contractions at two tool settings."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from check_bore_study import require
from probe_joined_phase import cases as angles
from validate_drilled_rounds import matrix
from validate_joined_caps import confirmation, programs, run
from validate_joined_motion import K, PARAMS, extrapolate, maximum, reference, sample, steps


def cases():
    yield from programs()
    yield from confirmation()
    yield from angles()


def edit(row):
    x = row["x"].copy()
    x[4] += steps(abs(row["gap"]))[0]
    return x


def request(row, proc, timing=False):
    x = edit(row)
    msg = dict(**row, path="", gradient=[x[4:7], x[9:12]], timing=timing)
    print(json.dumps(msg), file=proc.stdin, flush=True)
    return json.loads(proc.stdout.readline())


def independent(row, values):
    x = np.array(values)
    rot = matrix([*x[:4], *x[7:9]])

    def place(field):
        return np.hstack((field[:, :3] @ rot.T, field[:, 3:] @ rot.T))

    fields = sample(x.astype(np.longdouble))
    upper = fields.copy()
    upper[:, 2] = x[2]
    base = place(np.vstack((fields, upper)))
    base[:, :3] += row["shift"]
    h1, h2 = steps(abs(row["gap"]))
    exact = np.insert(reference("plain", x, row["shift"])["gradient"], 3, 0.)
    columns = []
    for i in PARAMS:
        e = np.eye(12)[i]
        cs = sample(x.astype(np.clongdouble)+1e-20j*e).imag/1e-20
        probes = []
        for h in (h1, h2):
            fd = (sample(x+h*e)-sample(x-h*e))/(2*h)
            probes.append((h, place(fd), place(extrapolate(x, e, h))))
        columns.append((i, place(cs), probes, float(exact[i])))
    return base, rot[:, 2], columns


def identity(p, ids, faces, base):
    # Infer correspondence independently by placed coordinates. A shared
    # junction occurs twice per layer with one slot but two wall owners.
    distances, slot = cKDTree(p).query(base[:, :3])
    require(max(distances) < 1e-7 and len(set(slot)) == 4*(K-1), "station identity")
    layers = slot.reshape(2, 2, K)
    owners = []
    corner = np.full(len(ids), -1)
    for owner in range(2):
        stations = layers[:, owner, :].ravel()
        matches = [f for f in np.unique(faces) if set(ids[faces == f]) == set(stations)]
        require(len(matches) == 1, "wall tag")
        owners.append(int(matches[0]))
        lookup = np.full(len(p), -1)
        lookup[stations] = np.tile(np.arange(K)+K*owner, 2)
        mask = faces == matches[0]
        corner[mask] = lookup[ids[mask]]
    require(len(set(owners)) == 2 and len(set(corner[corner >= 0])) == 2*K, "lost wall")
    # Every mobile slot also has a cap normal.
    cap = (corner < 0) & np.isin(ids, slot)
    require(set(ids[cap]) == set(slot), "missing cap")
    return slot, corner, cap


def weight(count, offset):
    return ((np.arange(count)[:, None]*17+np.arange(3)*31+offset) % 103-51.)/512.


def inspect(state, ref, previous=None):
    base, axis, columns = ref
    p, n = np.array(state["p"]), np.array(state["n"])
    ids = np.array(state["i"])
    faces = np.repeat(state["faces"], 3)
    slot, corner, cap = identity(p, ids, faces, base)
    wall = corner >= 0
    fixed = ~np.isin(np.arange(len(p)), slot)
    if previous:
        before, before_slot, before_corner = previous
        require(state["i"] == before["i"] and state["faces"] == before["faces"]
                and np.array_equal(before_slot, slot) and np.array_equal(before_corner, corner)
                and np.array_equal(p[fixed], np.asarray(before["p"])[fixed])
                and np.array_equal(n[~wall], np.asarray(before["n"])[~wall]), "retained identity")
    signs = np.where(np.isin(ids[cap], slot[:2*K]), -1., 1.)
    errors = [maximum(p[slot]-base[:, :3]), maximum(n[wall]-base[corner[wall], 3:]),
              maximum(n[cap]-signs[:, None]*axis)]
    require(maximum(np.linalg.norm(n, axis=1)-1) < 1e-10, "normal length")
    # Position and corner gradients of a mixed linear plus quadratic loss.
    fp, fn = weight(len(p), 0)+p/2048., weight(len(n), 11)+n/16.
    owners = np.arange(2*K)
    owners[K-1], owners[-1] = K, 0
    unique = np.flatnonzero(owners == np.arange(2*K))
    # Sum top and bottom position forces once per physical slot.
    weights = np.zeros((2*K, 6))
    weights[unique, :3] = fp[slot[unique]]+fp[slot[unique+2*K]]
    np.add.at(weights[:, 3:], corner[wall], fn[wall])
    # Differentiate signed volume on the actual retained triangles.
    tri = ids.reshape(-1, 3)
    xyz = p[tri]-p[0]
    dv = np.cross(np.roll(xyz, -1, axis=1), np.roll(xyz, -2, axis=1))/6.
    volume = np.zeros_like(p)
    np.add.at(volume, ids, dv.reshape(-1, 3))
    probes = []
    for column, ((i, cs, samples, exact), (positions, normals)) in enumerate(
            zip(columns, state["rates"], strict=True)):
        dp, dn = np.asarray(positions), np.asarray(normals)
        require(dp.shape == p.shape and dn.shape == n.shape and not np.any(dp[fixed])
                and not np.any(dn[~wall]), "moving fixed field")

        def compare(field):
            return [maximum(dp[slot]-np.tile(field[:, :3], (2, 1))),
                    maximum(dn[wall]-field[corner[wall], 3:])]

        dual = state["pull"][column//3][column % 3]
        direct = float((fp*dp).sum()+(fn*dn).sum())
        pull = float((weights*cs).sum())
        slope = float((volume*dp).sum())
        scales = [maximum(cs[:, :3]), maximum(cs[:, 3:])]
        err = compare(cs)
        probes.append(dict(parameter=i, complex_step=err, scales=scales,
                           relative=[a/b if b else None for a, b in zip(err, scales)],
                           forward=direct, pull=dual, reference=pull, gradient=slope, exact=exact,
                           steps=[dict(h=h, ordinary=compare(fd), extended=compare(ext))
                                  for h, fd, ext in samples]))
    result = dict(errors=errors, vertices=len(p), corners=len(n), wall_corners=int(wall.sum()),
                  replay_us=state["replay_us"], push_us=state["push_us"],
                  pull_us=state["pull_us"], probes=probes)
    return result, (state, slot, corner)


def accurate(state):
    return (max(state["errors"]) < 1e-7 and all(
        max(*q["complex_step"], abs(q["pull"]-q["forward"]), abs(q["pull"]-q["reference"]),
            *(max(s["extended"]) for s in q["steps"])) < 1e-6
        and abs(q["gradient"]-q["exact"]) < .01*max(1., abs(q["exact"])) for q in state["probes"]))


def probe(row, proc):
    data = request(row, proc)
    refs = [independent(row, x) for x in (row["x"], edit(row))]
    ok = True
    for n in ("24", "48"):
        current = row[n] = dict(capture_us=data[n]["capture_us"], states=[])
        previous = None
        for state, ref in zip(data[n]["states"], refs, strict=True):
            stats, previous = inspect(state, ref, previous)
            current["states"].append(stats)
            ok &= accurate(stats)
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output, probe, cases) else 1)
