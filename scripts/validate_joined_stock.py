"""Read fresh meshes and edited STEP solids for the joined stock study."""

import argparse
from functools import partial
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from probe_joined_reuse import surface
from validate_bore_web import matrix, reference
from validate_joined_bores import run as geometry
from validate_joined_gradients import cases, run

SCOPES = ("plain", "one", "vertical", "all")
RES = ("24", "48")
CRITICAL = .001/(1-math.cos(math.pi/80))


def mixed(row):
    x = row["x"].copy()
    for i, h in enumerate((.375, -.25, .125, .025)):
        if i < 3 or row["scope"] != "plain":
            x[i] += h
    return x


def cohort(scope=None, edited=False):
    for row in cases():
        if row["gap"] < 0 and scope in (None, row["scope"]):
            if edited:
                row["x"] = mixed(row)
            yield row


def directions(row):
    return range(3+(row["scope"] != "plain"))


def schedule(row):
    for i, h in product(directions(row), (-1e-4, 1e-4, -1e-5, 1e-5)):
        x = row["x"].copy()
        x[i] += h
        yield dict(parameter=i, h=h), x
    yield dict(mixed=True), mixed(row)
    if row["scope"] in ("one", "vertical"):
        for h in (-1e-5, 1e-5):
            x = row["x"].copy()
            x[3] = CRITICAL+h
            yield dict(threshold=h), x


def read(row, x, proc):
    msg = dict(row, x=x, read_back=True, path="")
    print(json.dumps(msg), file=proc.stdin, flush=True)
    return json.loads(proc.stdout.readline())


def local_map(row, x, sample, n):
    """Screen possible motion from the known construction and read-back rail IDs."""
    xyz, rail, _ = surface(sample, n)
    R = matrix([*x[:4], *x[7:9]])
    local = (xyz-row["shift"]) @ R
    lengths = np.array(x[:3])
    upper = local > lengths/2
    offset = local-upper*lengths
    outer = np.ones(len(xyz), dtype=bool)
    outer[rail] = False
    limit = np.array([x[3], x[3], x[3] if row["scope"] == "all" else 0.])
    if row["scope"] == "plain":
        limit[:] = 0
    if np.any(abs(offset[outer]) > limit+2e-6):
        raise ValueError("unbound stock sample")
    field = np.zeros((4, *xyz.shape))
    for i in range(3):
        field[i, :, i] = upper[:, i]
    field[:2, rail] = 0.
    if row["scope"] != "plain":
        field[3, outer] = offset[outer]/x[3]
    # Rounding at a nominally fixed endpoint must not imply radius motion.
    field[3, :, limit == 0] = 0.
    field[3, abs(offset) < 2e-6] = 0.
    idx = np.array(sample[n]["indices"]).reshape(-1, 3)
    tri = local[idx]-lengths/2
    dual = np.cross(np.roll(tri, -1, axis=1), np.roll(tri, -2, axis=1))/6.
    slopes = [float((dual*field[i, idx]).sum()) for i in directions(row)]
    ref = reference(row["scope"], x, row["shift"])
    return xyz, rail, field @ R.T, dict(vertices=len(xyz), slopes=slopes,
                                        exact=list(map(float, ref["gradient"][:len(slopes)])),
                                        mass=sample[n]["mass"], volume=ref["mm3"])


def compare(row, x, base, plan, edited, n):
    m = edited[n]
    v, rails, _ = surface(edited, n)
    xyz, ids, rates, _ = plan
    delta = np.subtract(x[:4], row["x"][:4])
    target = xyz+np.tensordot(delta, rates, axes=1)
    dist, ind = cKDTree(v).query(target)
    same = len(v) == len(target)
    result = dict(vertices=len(v), open=m["open"], overused=m["overused"],
                  volume_error=abs(m["mass"]/reference(row["scope"], x, row["shift"])["mm3"]-1),
                  rails=bool(np.array_equal(ids, rails)),
                  layout=m["indices"] == base[n]["indices"] and m["faces"] == base[n]["faces"],
                  bijective=same and len(set(ind)) == len(target),
                  nearest=float(dist.max()), indexed=None, minimum_cosine=None)
    if same:
        result["indexed"] = float(np.linalg.norm(target-v, axis=1).max())
        idx = np.array(base[n]["indices"]).reshape(-1, 3)

        def normals(p):
            a, b, c = p[idx].transpose(1, 0, 2)
            cross = np.cross(b-a, c-a)
            return cross/np.linalg.norm(cross, axis=1)[:, None]

        result["minimum_cosine"] = float(np.min(np.sum(normals(xyz)*normals(v), axis=1)))
    return result


def matches(q, resized):
    if q["open"] or q["overused"] or q["volume_error"] >= .01:
        return False
    if resized:
        return not q["layout"] and not q["bijective"] and q["indexed"] is None
    return (q["rails"] and q["bijective"] and q["indexed"] < 5e-6
            and q["minimum_cosine"] > 0)


def probe(row, proc):
    base = read(row, row["x"], proc)
    plan = {n: local_map(row, row["x"], base, n) for n in RES}
    row["base"] = {n: plan[n][-1] for n in RES}
    trials = []
    ok = True
    for trial, x in schedule(row):
        edited = read(row, x, proc)
        if trial.get("mixed"):
            row["mixed"] = {n: local_map(row, x, edited, n)[-1] for n in RES}
        for n in RES:
            trial[n] = compare(row, x, base, plan[n], edited, n)
            ok &= matches(trial[n], trial.get("threshold", 0.) > 0)
        trials.append(trial)
    row["trials"] = trials
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("scope", choices=(*SCOPES, "step"))
    args = parser.parse_args()
    if args.scope == "step":
        ok = geometry(args.binary, args.output, True, partial(cohort, edited=True))
    else:
        ok = run(args.binary, args.output, probe, partial(cohort, args.scope))
    raise SystemExit(0 if ok else 1)
